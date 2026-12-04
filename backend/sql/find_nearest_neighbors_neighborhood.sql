-- Eight-argument overload; existing six- and seven-argument functions remain untouched.
-- No SQL defaults, so legacy calls remain unambiguous.
CREATE OR REPLACE FUNCTION "Data".find_nearest_neighbors(
    p_start_id text, p_start_type text, p_n integer, p_target_type text,
    p_max_hops integer, p_graph_method text, p_weight_mode text, p_adjustment_mode text
)
RETURNS TABLE(rank integer, entity_id text, entity_type text, score double precision, hops integer, path jsonb)
LANGUAGE plpgsql VOLATILE SECURITY INVOKER SET search_path=pg_catalog AS $$
DECLARE
    start_type text := lower(trim(p_start_type));
    target_type_requested text := lower(trim(p_target_type));
    graph_method text := upper(trim(p_graph_method));
    weight_mode text := lower(trim(p_weight_mode));
    adjustment_mode text := lower(trim(p_adjustment_mode));
    adjustment_values double precision[];
    transition_index integer;
    adjustment double precision;
    schema_coefficient double precision;
    forward_connected boolean;
    base_weight double precision;
    current_node record;
    edge record;
    next_weight double precision;
    next_score double precision;
    next_hops integer;
    emitted integer := 0;
BEGIN
    IF p_start_id IS NULL OR trim(p_start_id)='' THEN RAISE EXCEPTION 'Start ID must not be empty'; END IF;
    IF start_type IS NULL OR start_type NOT IN ('protein','gene','disease','domain','go_term') OR
       target_type_requested IS NULL OR target_type_requested NOT IN ('protein','gene','disease','domain','go_term') THEN
        RAISE EXCEPTION 'Invalid entity type';
    END IF;
    IF p_n IS NULL OR p_n<1 OR p_max_hops IS NULL OR p_max_hops<1 THEN RAISE EXCEPTION 'n and max_hops must be positive'; END IF;
    IF graph_method IS NULL OR graph_method NOT IN ('A','B') THEN RAISE EXCEPTION 'Invalid graph method'; END IF;
    IF weight_mode IS NULL OR weight_mode NOT IN ('original','inverse-degree','normalized') THEN RAISE EXCEPTION 'Invalid weight mode'; END IF;

    IF adjustment_mode IS NULL OR adjustment_mode NOT IN ('none','schema','neighborhood') THEN RAISE EXCEPTION 'Invalid adjustment mode'; END IF;
    IF adjustment_mode='none' THEN
        RETURN QUERY SELECT q.rank,q.entity_id,q.entity_type,q.score,q.hops,q.path
        FROM "Data".find_nearest_neighbors(p_start_id,start_type,p_n,target_type_requested,p_max_hops,graph_method,weight_mode) q;
        RETURN;
    END IF;
    adjustment_values:="Data".graph_schema_adjustments(target_type_requested);
    IF adjustment_values IS NULL OR cardinality(adjustment_values)<>11 THEN RAISE EXCEPTION 'Invalid schema adjustment vector'; END IF;

    -- Shared lock coordinates with cache refresh. SHARE locks prevent base
    -- relationship edits during this transaction (static graph workload).
    PERFORM pg_advisory_xact_lock_shared(341,3);
    LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO",
        "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE;
    IF weight_mode<>'original' OR graph_method='B' OR adjustment_mode='neighborhood' THEN
        IF NOT EXISTS (SELECT 1 FROM "Data".graph_weight_status s WHERE s.singleton AND s.ready) THEN
            RAISE EXCEPTION 'Derived graph weights or materialized graph are stale. Run deploy_graph_weights.py --refresh-only --refresh-graph';
        END IF;
    END IF;

    -- Distinct names from the existing six-argument search's temporary tables.
    CREATE TEMP TABLE IF NOT EXISTS pg_temp.schema_adjusted_search_queue (
        node_type text NOT NULL, node_id text NOT NULL, hop_count integer NOT NULL,
        node_score double precision NOT NULL, node_path jsonb NOT NULL,
        visited boolean NOT NULL DEFAULT false,
        PRIMARY KEY(node_type,node_id,hop_count)
    ) ON COMMIT DROP;
    CREATE INDEX IF NOT EXISTS schema_adjusted_search_priority ON pg_temp.schema_adjusted_search_queue
        (node_score DESC,hop_count ASC,node_type COLLATE "C",node_id COLLATE "C") WHERE NOT visited;
    CREATE TEMP TABLE IF NOT EXISTS pg_temp.schema_adjusted_search_returned (
        node_type text NOT NULL,node_id text NOT NULL,PRIMARY KEY(node_type,node_id)
    ) ON COMMIT DROP;
    TRUNCATE pg_temp.schema_adjusted_search_queue,pg_temp.schema_adjusted_search_returned;
    IF adjustment_mode='neighborhood' THEN
        CREATE TEMP TABLE IF NOT EXISTS pg_temp.neighborhood_forward_cache (
            node_type text NOT NULL, node_id text NOT NULL, has_forward boolean NOT NULL,
            PRIMARY KEY(node_type,node_id)
        ) ON COMMIT DROP;
        TRUNCATE pg_temp.neighborhood_forward_cache;
    END IF;
    INSERT INTO pg_temp.schema_adjusted_search_queue(node_type,node_id,hop_count,node_score,node_path)
    VALUES(start_type,p_start_id,0,1.0,'[]'::jsonb);

    LOOP
        SELECT q.* INTO current_node FROM pg_temp.schema_adjusted_search_queue q
        WHERE NOT q.visited ORDER BY q.node_score DESC,q.hop_count,q.node_type COLLATE "C",q.node_id COLLATE "C" LIMIT 1;
        EXIT WHEN NOT FOUND;
        UPDATE pg_temp.schema_adjusted_search_queue q SET visited=true
        WHERE q.node_type=current_node.node_type AND q.node_id=current_node.node_id AND q.hop_count=current_node.hop_count;

        IF current_node.node_type=target_type_requested AND
            (current_node.node_type,current_node.node_id)<>(start_type,p_start_id) THEN
            INSERT INTO pg_temp.schema_adjusted_search_returned(node_type,node_id) VALUES(current_node.node_type,current_node.node_id)
                ON CONFLICT DO NOTHING;
            IF FOUND THEN
                emitted:=emitted+1;
                rank:=emitted; entity_id:=current_node.node_id; entity_type:=current_node.node_type;
                score:=current_node.node_score; hops:=current_node.hop_count; path:=current_node.node_path;
                RETURN NEXT;
                EXIT WHEN emitted>=p_n;
            END IF;
        END IF;
        IF current_node.hop_count>=p_max_hops THEN CONTINUE; END IF;
        next_hops:=current_node.hop_count+1;

        -- Identical neighbor selection for all weight modes. Existing final-hop
        -- target filter retained; no additional schema/target pruning introduced.
        FOR edge IN
            SELECT x.* FROM (
                SELECT e.target_type,e.target_id,e.relationship_type,e.weight
                FROM "Data".graph_edges_live e
                WHERE graph_method='A' AND e.source_type=current_node.node_type AND e.source_id=current_node.node_id
                  AND (next_hops<p_max_hops OR e.target_type=target_type_requested)
                UNION ALL
                SELECT e.target_type,e.target_id,e.relationship_type,e.weight
                FROM "Data".graph_edges_materialized e
                WHERE graph_method='B' AND e.source_type=current_node.node_type AND e.source_id=current_node.node_id
                  AND (next_hops<p_max_hops OR e.target_type=target_type_requested)
            ) x ORDER BY x.target_type COLLATE "C",x.target_id COLLATE "C",x.relationship_type COLLATE "C"
        LOOP
            IF weight_mode='original' THEN next_weight:=edge.weight;
            ELSE next_weight:="Data".graph_effective_weight(edge.relationship_type,current_node.node_type,current_node.node_id,edge.target_id,edge.weight,weight_mode); END IF;
            IF next_weight IS NULL OR NOT (next_weight BETWEEN 0 AND 1) THEN RAISE EXCEPTION 'Invalid effective edge weight'; END IF;
            base_weight:=next_weight;
            transition_index:="Data".graph_schema_transition_index(current_node.node_type,edge.target_type);
            IF transition_index IS NULL THEN RAISE EXCEPTION 'Unknown schema transition: % -> %',current_node.node_type,edge.target_type; END IF;
            adjustment:=adjustment_values[transition_index];
            IF adjustment IS NULL THEN RAISE EXCEPTION 'Missing schema adjustment'; END IF;
            schema_coefficient:=adjustment;
            forward_connected:=NULL;
            -- Skip checks when the result cannot change (away or target arrival).
            IF adjustment_mode='neighborhood' AND adjustment>=0 AND edge.target_type<>target_type_requested THEN
                SELECT c.has_forward INTO forward_connected FROM pg_temp.neighborhood_forward_cache c
                  WHERE c.node_type=edge.target_type AND c.node_id=edge.target_id;
                IF NOT FOUND THEN
                    forward_connected:="Data".graph_has_forward_neighbor(edge.target_type,edge.target_id,adjustment_values);
                    INSERT INTO pg_temp.neighborhood_forward_cache VALUES(edge.target_type,edge.target_id,forward_connected);
                END IF;
                adjustment:="Data".graph_neighborhood_coefficient(adjustment,forward_connected,false);
            END IF;
            next_weight:="Data".graph_adjust_weight(base_weight,adjustment);
            next_score:=current_node.node_score*next_weight;
            -- A state with at least this score and at most this many hops is
            -- sufficient to dominate it. Keeping hop-specific states is essential.
            IF EXISTS (SELECT 1 FROM pg_temp.schema_adjusted_search_queue q
                WHERE q.node_type=edge.target_type AND q.node_id=edge.target_id
                  AND q.hop_count<=next_hops AND q.node_score>=next_score) THEN CONTINUE; END IF;
            INSERT INTO pg_temp.schema_adjusted_search_queue AS q (node_type,node_id,hop_count,node_score,node_path)
            VALUES(edge.target_type,edge.target_id,next_hops,next_score,
                current_node.node_path || jsonb_build_array(jsonb_build_object(
                    'source_type',current_node.node_type,'source_id',current_node.node_id,
                    'target_type',edge.target_type,'target_id',edge.target_id,
                    'relationship_type',edge.relationship_type,'weight',next_weight,'source_evidence',edge.weight,'base_weight',base_weight,'adjustment',adjustment) ||
                    CASE WHEN adjustment_mode='neighborhood' THEN jsonb_build_object(
                        'schema_adjustment',schema_coefficient,'has_forward_neighbor',forward_connected)
                    ELSE '{}'::jsonb END))
            ON CONFLICT(node_type,node_id,hop_count) DO UPDATE SET node_score=EXCLUDED.node_score,node_path=EXCLUDED.node_path
                WHERE NOT q.visited AND EXCLUDED.node_score>q.node_score;
        END LOOP;
    END LOOP;
END;
$$;
REVOKE ALL ON FUNCTION "Data".find_nearest_neighbors(text,text,integer,text,integer,text,text,text) FROM PUBLIC, anon, authenticated;
