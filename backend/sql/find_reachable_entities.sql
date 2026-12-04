-- Step 6: exact level-synchronous BFS. No weight or adjustment dependencies.
CREATE OR REPLACE FUNCTION "Data".find_reachable_entities(
    p_start_id text, p_start_type text, p_max_hops integer DEFAULT 3,
    p_target_type text DEFAULT NULL, p_graph_method text DEFAULT 'B'
) RETURNS TABLE(entity_id text, entity_type text, hops integer, path jsonb)
LANGUAGE plpgsql VOLATILE SECURITY INVOKER SET search_path=pg_catalog AS $$
DECLARE
    st text := lower(trim(p_start_type));
    tt text := lower(trim(p_target_type));
    gm text := upper(trim(p_graph_method));
    graph_view text;
    entity_table text;
    entity_key text;
    start_exists boolean;
    depth integer := 0;
    added bigint;
BEGIN
    IF p_start_id IS NULL OR trim(p_start_id)='' THEN RAISE EXCEPTION 'Start ID must not be empty'; END IF;
    IF st IS NULL OR st NOT IN ('protein','gene','disease','domain','go_term') OR
       (tt IS NOT NULL AND tt NOT IN ('protein','gene','disease','domain','go_term')) THEN
        RAISE EXCEPTION 'Invalid entity type'; END IF;
    IF p_max_hops IS NULL OR p_max_hops<0 THEN RAISE EXCEPTION 'max_hops must be nonnegative'; END IF;
    IF gm IS NULL OR gm NOT IN ('A','B') THEN RAISE EXCEPTION 'Invalid graph method'; END IF;
    -- Same lock order as Step 3D/4D/5D, preventing relationship changes during BFS.
    PERFORM pg_advisory_xact_lock_shared(341,3);
    LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO",
        "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE;
    IF gm='B' AND NOT EXISTS (SELECT 1 FROM "Data".graph_weight_status s WHERE s.singleton AND s.ready) THEN
        RAISE EXCEPTION 'Materialized graph freshness not certified. Run deploy_graph_weights.py --refresh-only --refresh-graph';
    END IF;
    graph_view := CASE gm WHEN 'A' THEN 'graph_edges_live' ELSE 'graph_edges_materialized' END;
    entity_table := CASE st WHEN 'protein' THEN 'Protein' WHEN 'gene' THEN 'Gene' WHEN 'disease' THEN 'Disease' WHEN 'domain' THEN 'Domain' ELSE 'GO_Term' END;
    entity_key := CASE st WHEN 'protein' THEN 'protein_id' WHEN 'gene' THEN 'ensembl_gene_id' WHEN 'disease' THEN 'disease_id' WHEN 'domain' THEN 'domain_id' ELSE 'go_id' END;
    EXECUTE format('SELECT EXISTS (SELECT 1 FROM "Data".%I WHERE %I=%L)',entity_table,entity_key,p_start_id) INTO start_exists;
    IF NOT start_exists THEN RAISE EXCEPTION 'Start entity not found: % %',st,p_start_id; END IF;
    -- First discovery fixes the shortest hop distance. Only one parent is retained.
    CREATE TEMP TABLE IF NOT EXISTS pg_temp.bfs_seen (
        node_type text NOT NULL, node_id text NOT NULL, depth integer NOT NULL,
        parent_type text, parent_id text, relation text,
        PRIMARY KEY(node_type,node_id)
    ) ON COMMIT DROP;
    CREATE INDEX IF NOT EXISTS bfs_seen_depth ON pg_temp.bfs_seen(depth);
    TRUNCATE pg_temp.bfs_seen;
    INSERT INTO pg_temp.bfs_seen(node_type,node_id,depth) VALUES(st,p_start_id,0);
    WHILE depth<p_max_hops LOOP
        -- Only expand the current level. Choose a deterministic parent among
        -- equally short alternatives; no dependence on weight or physical order.
        EXECUTE format($q$
            INSERT INTO pg_temp.bfs_seen(node_type,node_id,depth,parent_type,parent_id,relation)
            SELECT DISTINCT ON (e.target_type COLLATE "C",e.target_id COLLATE "C")
                e.target_type,e.target_id,$1+1,f.node_type,f.node_id,e.relationship_type
            FROM pg_temp.bfs_seen f
            JOIN "Data".%I e ON e.source_type=f.node_type AND e.source_id=f.node_id
            WHERE f.depth=$1
              AND NOT EXISTS (SELECT 1 FROM pg_temp.bfs_seen s WHERE s.node_type=e.target_type AND s.node_id=e.target_id)
            ORDER BY e.target_type COLLATE "C",e.target_id COLLATE "C",
                     f.node_type COLLATE "C",f.node_id COLLATE "C",e.relationship_type COLLATE "C"
            ON CONFLICT (node_type,node_id) DO NOTHING
        $q$,graph_view) USING depth;
        GET DIAGNOSTICS added=ROW_COUNT;
        EXIT WHEN added=0;
        depth:=depth+1;
    END LOOP;
    -- Reconstruct paths only for requested output entities, following parent pointers.
    -- Each recursive step decreases depth; the seed is never returned.
    RETURN QUERY
    WITH RECURSIVE chains(out_type,out_id,out_depth,cur_type,cur_id,cur_depth,edges) AS (
        SELECT s.node_type,s.node_id,s.depth,s.node_type,s.node_id,s.depth,'[]'::jsonb
        FROM pg_temp.bfs_seen s WHERE s.depth>0 AND (tt IS NULL OR s.node_type=tt)
        UNION ALL
        SELECT c.out_type,c.out_id,c.out_depth,s.parent_type,s.parent_id,s.depth-1,
            jsonb_build_array(jsonb_build_object('source_type',s.parent_type,'source_id',s.parent_id,
                'target_type',s.node_type,'target_id',s.node_id,'relationship_type',s.relation)) || c.edges
        FROM chains c JOIN pg_temp.bfs_seen s ON s.node_type=c.cur_type AND s.node_id=c.cur_id
        WHERE c.cur_depth>0
    )
    SELECT c.out_id,c.out_type,c.out_depth,c.edges FROM chains c WHERE c.cur_depth=0
    ORDER BY c.out_depth,c.out_type COLLATE "C",c.out_id COLLATE "C";
END;
$$;
REVOKE ALL ON FUNCTION "Data".find_reachable_entities(text,text,integer,text,text) FROM PUBLIC, anon, authenticated;
