-- Step 7: exact relationship sequences, with union/intersection of endpoint sets.
CREATE OR REPLACE FUNCTION "Data".find_relationship_paths(
    p_start_id text, p_start_type text, p_patterns jsonb,
    p_combine text DEFAULT 'all', p_graph_method text DEFAULT 'B',
    p_allow_start_revisit boolean DEFAULT false
) RETURNS TABLE(entity_id text, entity_type text, matched_count integer, matches jsonb)
LANGUAGE plpgsql VOLATILE SECURITY INVOKER SET search_path=pg_catalog AS $$
DECLARE
    st text := lower(trim(p_start_type));
    gm text := upper(trim(p_graph_method));
    cm text := lower(trim(p_combine));
    graph_view text; entity_table text; entity_key text; start_exists boolean;
    pat jsonb; step_value jsonb; rel text; a text; b text; current_type text;
    next_type text; final_type text; branch_count integer; branch_no integer:=0;
    step_no integer; previous_cte text; current_cte text;
    ctes text := ''; branches text := ''; stmt text;
BEGIN
    IF p_start_id IS NULL OR trim(p_start_id)='' THEN RAISE EXCEPTION 'Start ID must not be empty'; END IF;
    IF st IS NULL OR st NOT IN ('protein','gene','disease','domain','go_term') THEN RAISE EXCEPTION 'Invalid start type'; END IF;
    IF gm IS NULL OR gm NOT IN ('A','B') THEN RAISE EXCEPTION 'Invalid graph method'; END IF;
    IF cm IS NULL OR cm NOT IN ('all','any') THEN RAISE EXCEPTION 'combine must be all or any'; END IF;
    IF p_allow_start_revisit IS NULL THEN RAISE EXCEPTION 'allow_start_revisit must be boolean'; END IF;
    IF p_patterns IS NULL OR jsonb_typeof(p_patterns) IS DISTINCT FROM 'array' THEN RAISE EXCEPTION 'patterns must be an array of relationship arrays'; END IF;
    branch_count:=jsonb_array_length(p_patterns);
    IF branch_count NOT BETWEEN 1 AND 16 THEN RAISE EXCEPTION 'Provide 1 to 16 relationship paths'; END IF;
    graph_view:=CASE gm WHEN 'A' THEN 'graph_edges_live' ELSE 'graph_edges_materialized' END;
    -- Build one chain of relational stages per pattern. Each stage retains one
    -- deterministic witness for every reachable endpoint at that exact position.
    FOR pat IN SELECT value FROM jsonb_array_elements(p_patterns) LOOP
        IF jsonb_typeof(pat) IS DISTINCT FROM 'array' THEN RAISE EXCEPTION 'Each pattern must be an array'; END IF;
        IF jsonb_array_length(pat) NOT BETWEEN 1 AND 8 THEN RAISE EXCEPTION 'Each pattern must have 1 to 8 edges'; END IF;
        branch_no:=branch_no+1; step_no:=0; current_type:=st;
        previous_cte:=format('rp_%s_0',branch_no);
        ctes:=ctes || CASE WHEN ctes='' THEN '' ELSE ', ' END || format('%I AS (SELECT $1::text AS node_id, ''[]''::jsonb AS path)',previous_cte);
        FOR step_value IN SELECT value FROM jsonb_array_elements(pat) LOOP
            IF jsonb_typeof(step_value) IS DISTINCT FROM 'string' THEN RAISE EXCEPTION 'Relationship names must be strings'; END IF;
            rel:=step_value #>> '{}';
            CASE rel
                WHEN 'protein_gene' THEN a:='protein'; b:='gene';
                WHEN 'protein_domain' THEN a:='protein'; b:='domain';
                WHEN 'protein_go' THEN a:='protein'; b:='go_term';
                WHEN 'domain_go' THEN a:='domain'; b:='go_term';
                WHEN 'gene_disease' THEN a:='gene'; b:='disease';
                WHEN 'interaction' THEN a:='protein'; b:='protein';
                ELSE RAISE EXCEPTION 'Unknown relationship: %',rel;
            END CASE;
            IF current_type=a THEN next_type:=b;
            ELSIF current_type=b THEN next_type:=a;
            ELSE RAISE EXCEPTION 'Pattern % step %: % cannot leave %',branch_no,step_no+1,rel,current_type;
            END IF;
            step_no:=step_no+1; current_cte:=format('rp_%s_%s',branch_no,step_no);
            ctes:=ctes || format($q$, %I AS (
                SELECT DISTINCT ON (e.target_id COLLATE "C") e.target_id AS node_id,
                    f.path || jsonb_build_array(jsonb_build_object(
                        'source_type',e.source_type,'source_id',e.source_id,
                        'target_type',e.target_type,'target_id',e.target_id,
                        'relationship_type',e.relationship_type)) AS path
                FROM %I f JOIN "Data".%I e
                    ON e.source_id=f.node_id AND e.source_type=%L
                    AND e.target_type=%L AND e.relationship_type=%L
                WHERE ($2 OR e.target_type<>$3 OR e.target_id<>$1)
                ORDER BY e.target_id COLLATE "C", f.node_id COLLATE "C"
            )$q$,current_cte,previous_cte,graph_view,current_type,next_type,rel);
            current_type:=next_type; previous_cte:=current_cte;
        END LOOP;
        IF final_type IS NULL THEN final_type:=current_type;
        ELSIF final_type<>current_type THEN RAISE EXCEPTION 'All patterns must end at the same entity type'; END IF;
        branches:=branches || CASE WHEN branches='' THEN '' ELSE ' UNION ALL ' END ||
            format('SELECT node_id, %s AS pattern_index, %L::jsonb AS relationships, path FROM %I',branch_no,pat::text,previous_cte);
    END LOOP;
    -- Match the existing graph locking and freshness conventions.
    PERFORM pg_advisory_xact_lock_shared(341,3);
    LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO",
        "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE;
    IF gm='B' AND NOT EXISTS (SELECT 1 FROM "Data".graph_weight_status s WHERE s.singleton AND s.ready) THEN
        RAISE EXCEPTION 'Materialized graph freshness not certified. Run deploy_graph_weights.py --refresh-only --refresh-graph';
    END IF;
    entity_table:=CASE st WHEN 'protein' THEN 'Protein' WHEN 'gene' THEN 'Gene' WHEN 'disease' THEN 'Disease' WHEN 'domain' THEN 'Domain' ELSE 'GO_Term' END;
    entity_key:=CASE st WHEN 'protein' THEN 'protein_id' WHEN 'gene' THEN 'ensembl_gene_id' WHEN 'disease' THEN 'disease_id' WHEN 'domain' THEN 'domain_id' ELSE 'go_id' END;
    EXECUTE format('SELECT EXISTS (SELECT 1 FROM "Data".%I WHERE %I=$1)',entity_table,entity_key) INTO start_exists USING p_start_id;
    IF NOT start_exists THEN RAISE EXCEPTION 'Start entity not found: % %',st,p_start_id; END IF;
    stmt:=format($q$WITH %s, matched AS (%s)
        SELECT m.node_id, %L::text, count(*)::integer,
            jsonb_agg(jsonb_build_object('pattern_index',m.pattern_index,'relationships',m.relationships,'path',m.path) ORDER BY m.pattern_index)
        FROM matched m GROUP BY m.node_id
        HAVING count(*) >= %s
        ORDER BY m.node_id COLLATE "C"$q$,ctes,branches,final_type,CASE cm WHEN 'all' THEN branch_count ELSE 1 END);
    RETURN QUERY EXECUTE stmt USING p_start_id,p_allow_start_revisit,st;
END;
$$;
REVOKE ALL ON FUNCTION "Data".find_relationship_paths(text,text,jsonb,text,text,boolean) FROM PUBLIC, anon, authenticated;
