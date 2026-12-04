-- Step 8: exact score-ranked distinct simple connections between two entities.
CREATE OR REPLACE FUNCTION "Data".find_connecting_paths(
    p_start_id text, p_start_type text, p_end_id text, p_end_type text,
    p_n integer DEFAULT 5, p_max_hops integer DEFAULT 3,
    p_graph_method text DEFAULT 'B', p_weight_mode text DEFAULT 'original',
    p_adjustment_mode text DEFAULT 'none'
) RETURNS TABLE(rank integer, score double precision, hops integer, path jsonb)
LANGUAGE plpgsql VOLATILE SECURITY INVOKER SET search_path=pg_catalog AS $$
DECLARE
    st text := lower(trim(p_start_type)); et text := lower(trim(p_end_type));
    gm text := upper(trim(p_graph_method)); wm text := lower(trim(p_weight_mode));
    am text := lower(trim(p_adjustment_mode)); graph_view text;
    types text[] := ARRAY['protein','gene','disease','domain','go_term'];
    tables text[] := ARRAY['Protein','Gene','Disease','Domain','GO_Term'];
    keys text[] := ARRAY['protein_id','ensembl_gene_id','disease_id','domain_id','go_id'];
    idx integer; exists_node boolean; d integer; added bigint;
    coefficients double precision[]; c record; edge record;
    base double precision; effective double precision; sc double precision; a double precision;
    forward_connected boolean; next_key text; emitted integer := 0;
BEGIN
    IF p_start_id IS NULL OR trim(p_start_id)='' OR p_end_id IS NULL OR trim(p_end_id)='' THEN RAISE EXCEPTION 'Both entity IDs are required'; END IF;
    IF st IS NULL OR NOT(st=ANY(types)) OR et IS NULL OR NOT(et=ANY(types)) THEN RAISE EXCEPTION 'Invalid entity type'; END IF;
    IF (st,p_start_id)=(et,p_end_id) THEN RAISE EXCEPTION 'Start and end must be distinct entities'; END IF;
    IF p_n IS NULL OR p_n<1 OR p_max_hops IS NULL OR p_max_hops NOT BETWEEN 1 AND 8 THEN RAISE EXCEPTION 'n must be positive; max_hops must be 1 to 8'; END IF;
    IF gm IS NULL OR gm NOT IN ('A','B') OR wm IS NULL OR wm NOT IN ('original','inverse-degree','normalized') OR am IS NULL OR am NOT IN ('none','schema','neighborhood') THEN RAISE EXCEPTION 'Invalid graph, weight or adjustment mode'; END IF;
    PERFORM pg_advisory_xact_lock_shared(341,3);
    LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO", "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE;
    IF (gm='B' OR wm<>'original' OR am='neighborhood') AND NOT EXISTS (SELECT 1 FROM "Data".graph_weight_status s WHERE s.singleton AND s.ready) THEN
        RAISE EXCEPTION 'Graph/cache stale. Run deploy_graph_weights.py --refresh-only --refresh-graph'; END IF;
    idx:=array_position(types,st);
    EXECUTE format('SELECT EXISTS(SELECT 1 FROM "Data".%I WHERE %I=$1)',tables[idx],keys[idx]) INTO exists_node USING p_start_id;
    IF NOT exists_node THEN RAISE EXCEPTION 'Start entity not found'; END IF;
    idx:=array_position(types,et);
    EXECUTE format('SELECT EXISTS(SELECT 1 FROM "Data".%I WHERE %I=$1)',tables[idx],keys[idx]) INTO exists_node USING p_end_id;
    IF NOT exists_node THEN RAISE EXCEPTION 'End entity not found'; END IF;
    graph_view:=CASE gm WHEN 'A' THEN 'graph_edges_live' ELSE 'graph_edges_materialized' END;
    IF am<>'none' THEN
        coefficients:="Data".graph_schema_adjustments(et);
        IF coefficients IS NULL OR cardinality(coefficients)<>11 THEN RAISE EXCEPTION 'Invalid schema vector'; END IF;
    END IF;
    -- The graph contains both directions. Reverse BFS is an admissible lower
    -- bound on remaining hops, even if weights are directionally adjusted.
    CREATE TEMP TABLE IF NOT EXISTS pg_temp.connecting_distance(node_type text,node_id text,depth integer NOT NULL,PRIMARY KEY(node_type,node_id)) ON COMMIT DROP;
    CREATE INDEX IF NOT EXISTS connecting_distance_depth ON pg_temp.connecting_distance(depth);
    TRUNCATE pg_temp.connecting_distance;
    INSERT INTO pg_temp.connecting_distance VALUES(et,p_end_id,0);
    FOR d IN 1..(p_max_hops-1) LOOP
        EXECUTE format($q$
            INSERT INTO pg_temp.connecting_distance
            SELECT DISTINCT e.target_type,e.target_id,$1 FROM pg_temp.connecting_distance f
            JOIN "Data".%I e ON e.source_type=f.node_type AND e.source_id=f.node_id
            WHERE f.depth=$1-1 AND NOT EXISTS(SELECT 1 FROM pg_temp.connecting_distance v WHERE v.node_type=e.target_type AND v.node_id=e.target_id)
            ON CONFLICT DO NOTHING$q$,graph_view) USING d;
        GET DIAGNOSTICS added=ROW_COUNT; EXIT WHEN added=0;
    END LOOP;
    CREATE TEMP TABLE IF NOT EXISTS pg_temp.connecting_queue(
        queue_id bigint GENERATED ALWAYS AS IDENTITY PRIMARY KEY,
        node_type text NOT NULL,node_id text NOT NULL,depth integer NOT NULL,
        value double precision NOT NULL,visited_keys text[] NOT NULL,order_key text[] NOT NULL,edges jsonb NOT NULL
    ) ON COMMIT DROP;
    CREATE INDEX IF NOT EXISTS connecting_queue_priority ON pg_temp.connecting_queue(value DESC,depth,order_key COLLATE "C",queue_id);
    CREATE TEMP TABLE IF NOT EXISTS pg_temp.connecting_forward(node_type text,node_id text,has_forward boolean NOT NULL,PRIMARY KEY(node_type,node_id)) ON COMMIT DROP;
    TRUNCATE pg_temp.connecting_queue,pg_temp.connecting_forward;
    INSERT INTO pg_temp.connecting_queue(node_type,node_id,depth,value,visited_keys,order_key,edges)
    VALUES(st,p_start_id,0,1,ARRAY[jsonb_build_array(st,p_start_id)::text],ARRAY[]::text[],'[]'::jsonb);
    LOOP
        SELECT q.* INTO c FROM pg_temp.connecting_queue q ORDER BY q.value DESC,q.depth,q.order_key COLLATE "C",q.queue_id LIMIT 1;
        EXIT WHEN NOT FOUND;
        DELETE FROM pg_temp.connecting_queue q WHERE q.queue_id=c.queue_id;
        IF (c.node_type,c.node_id)=(et,p_end_id) THEN
            emitted:=emitted+1; rank:=emitted; score:=c.value; hops:=c.depth; path:=c.edges; RETURN NEXT;
            EXIT WHEN emitted>=p_n; CONTINUE;
        END IF;
        IF c.depth>=p_max_hops THEN CONTINUE; END IF;
        FOR edge IN EXECUTE format($q$
            SELECT DISTINCT e.target_type,e.target_id,e.relationship_type,e.weight FROM "Data".%I e
            JOIN pg_temp.connecting_distance r ON r.node_type=e.target_type AND r.node_id=e.target_id
            WHERE e.source_type=$1 AND e.source_id=$2 AND r.depth<=$3
        $q$,graph_view) USING c.node_type,c.node_id,p_max_hops-c.depth-1
        LOOP
            next_key:=jsonb_build_array(edge.target_type,edge.target_id)::text;
            IF next_key=ANY(c.visited_keys) THEN CONTINUE; END IF;
            base:=CASE WHEN wm='original' THEN edge.weight ELSE "Data".graph_effective_weight(edge.relationship_type,c.node_type,c.node_id,edge.target_id,edge.weight,wm) END;
            IF base IS NULL OR NOT(base BETWEEN 0 AND 1) THEN RAISE EXCEPTION 'Invalid base weight'; END IF;
            sc:=0; a:=0; forward_connected:=NULL;
            IF am<>'none' THEN
                sc:=coefficients["Data".graph_schema_transition_index(c.node_type,edge.target_type)];
                IF sc IS NULL THEN RAISE EXCEPTION 'Unknown schema transition'; END IF;
                a:=sc;
                IF am='neighborhood' AND sc>=0 AND edge.target_type<>et THEN
                    SELECT f.has_forward INTO forward_connected FROM pg_temp.connecting_forward f WHERE f.node_type=edge.target_type AND f.node_id=edge.target_id;
                    IF NOT FOUND THEN
                        forward_connected:="Data".graph_has_forward_neighbor(edge.target_type,edge.target_id,coefficients);
                        INSERT INTO pg_temp.connecting_forward VALUES(edge.target_type,edge.target_id,forward_connected);
                    END IF;
                    a:="Data".graph_neighborhood_coefficient(sc,forward_connected,false);
                END IF;
            END IF;
            effective:="Data".graph_adjust_weight(base,a);
            IF effective IS NULL OR NOT(effective BETWEEN 0 AND 1) THEN RAISE EXCEPTION 'Invalid effective weight'; END IF;
            -- Never merge two prefixes ending at the same node: they are distinct paths.
            INSERT INTO pg_temp.connecting_queue(node_type,node_id,depth,value,visited_keys,order_key,edges)
            VALUES(edge.target_type,edge.target_id,c.depth+1,c.value*effective,
                array_append(c.visited_keys,next_key),c.order_key||ARRAY[edge.relationship_type,edge.target_type,edge.target_id],
                c.edges||jsonb_build_array(jsonb_build_object('source_type',c.node_type,'source_id',c.node_id,
                'target_type',edge.target_type,'target_id',edge.target_id,'relationship_type',edge.relationship_type,
                'source_evidence',edge.weight,'base_weight',base,'schema_adjustment',sc,
                'has_forward_neighbor',forward_connected,'adjustment',a,'weight',effective)));
        END LOOP;
    END LOOP;
END;
$$;
REVOKE ALL ON FUNCTION "Data".find_connecting_paths(text,text,text,text,integer,integer,text,text,text) FROM PUBLIC, anon, authenticated;
