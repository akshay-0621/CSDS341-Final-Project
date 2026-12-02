
BEGIN;


DROP FUNCTION IF EXISTS
    "Data".find_nearest_neighbors(
        TEXT, TEXT, INTEGER, TEXT, INTEGER
    );


CREATE OR REPLACE FUNCTION "Data".find_nearest_neighbors(
    p_start_id TEXT,
    p_start_type TEXT,
    p_n INTEGER,
    p_target_type TEXT,
    p_max_hops INTEGER DEFAULT 8,
    p_graph_method TEXT DEFAULT 'B'
)
RETURNS TABLE (
    rank INTEGER,
    entity_id TEXT,
    entity_type TEXT,
    score DOUBLE PRECISION,
    hops INTEGER,
    path JSONB
)
LANGUAGE plpgsql
VOLATILE
SECURITY INVOKER
AS $$
DECLARE
    current_node RECORD;
    neighbor RECORD;

    new_score DOUBLE PRECISION;
    new_hops INTEGER;
    new_path JSONB;

    result_count INTEGER := 0;

BEGIN

    -- ==========================================
    -- 1. Normalize and validate inputs
    -- ==========================================

    p_start_id := TRIM(p_start_id);
    p_start_type := LOWER(TRIM(p_start_type));
    p_target_type := LOWER(TRIM(p_target_type));

    IF p_start_id IS NULL OR p_start_id = '' THEN
        RAISE EXCEPTION
            'Starting ID cannot be empty';
    END IF;

    IF p_start_type IS NULL OR p_start_type NOT IN (
        'protein', 'gene', 'disease',
        'domain', 'go_term'
    ) THEN
        RAISE EXCEPTION
            'Invalid starting entity type';
    END IF;

    IF p_target_type IS NULL OR p_target_type NOT IN (
        'protein', 'gene', 'disease',
        'domain', 'go_term'
    ) THEN
        RAISE EXCEPTION
            'Invalid target entity type';
    END IF;

    IF p_n IS NULL OR p_n <= 0 THEN
        RAISE EXCEPTION
            'n must be a positive integer';
    END IF;

    IF p_max_hops IS NULL OR p_max_hops <= 0 THEN
        RAISE EXCEPTION
            'max_hops must be a positive integer';
    END IF;

    p_graph_method := UPPER(TRIM(p_graph_method));

    IF p_graph_method IS NULL
    OR p_graph_method NOT IN ('A', 'B')
    THEN
        RAISE EXCEPTION
            'graph_method must be A or B';
    END IF;


    -- ==========================================
    -- 2. Create temporary priority queue
    -- ==========================================

    CREATE TEMP TABLE IF NOT EXISTS
        graph_search_hop_queue (

        node_type TEXT NOT NULL,
        node_id TEXT NOT NULL,
        best_score DOUBLE PRECISION NOT NULL,
        hop_count INTEGER NOT NULL,
        node_path JSONB NOT NULL,
        visited BOOLEAN NOT NULL DEFAULT FALSE,

        PRIMARY KEY (
            node_type,
            node_id,
            hop_count
        )

    ) ON COMMIT DROP;

    TRUNCATE TABLE pg_temp.graph_search_hop_queue;


    -- Index for efficient priority queue retrieval

    CREATE INDEX IF NOT EXISTS idx_hop_search_priority

    ON pg_temp.graph_search_hop_queue (
        best_score DESC,
        hop_count ASC,
        node_type ASC,
        node_id ASC
    )

    WHERE visited = FALSE;


    -- Track entities already returned so that
    -- each entity appears only once in the results.

    CREATE TEMP TABLE IF NOT EXISTS
        graph_search_returned (

        node_type TEXT NOT NULL,
        node_id TEXT NOT NULL,

        PRIMARY KEY (node_type, node_id)

    ) ON COMMIT DROP;

    TRUNCATE TABLE pg_temp.graph_search_returned;


    -- ==========================================
    -- 3. Initialize starting entity
    -- ==========================================

    INSERT INTO pg_temp.graph_search_hop_queue (
        node_type,
        node_id,
        best_score,
        hop_count,
        node_path,
        visited
    )
    VALUES (
        p_start_type,
        p_start_id,
        1.0,
        0,
        '[]'::JSONB,
        FALSE
    );


    -- ==========================================
    -- 4. Maximum-product Dijkstra traversal
    -- ==========================================

    WHILE result_count < p_n LOOP

        -- Retrieve strongest unvisited state

        SELECT q.*
        INTO current_node

        FROM pg_temp.graph_search_hop_queue q

        WHERE q.visited = FALSE

        ORDER BY
            q.best_score DESC,
            q.hop_count ASC,
            q.node_type ASC,
            q.node_id ASC

        LIMIT 1;


        -- Stop when no reachable states remain

        EXIT WHEN NOT FOUND;


        -- Mark current state as finalized

        UPDATE pg_temp.graph_search_hop_queue q

        SET visited = TRUE

        WHERE q.node_type = current_node.node_type
          AND q.node_id = current_node.node_id
          AND q.hop_count = current_node.hop_count;


        -- ======================================
        -- 5. Return matching target entities
        -- ======================================

        IF current_node.node_type = p_target_type

           AND NOT (
               current_node.node_type = p_start_type
               AND current_node.node_id = p_start_id
           )

           AND NOT EXISTS (
               SELECT 1
               FROM pg_temp.graph_search_returned r
               WHERE r.node_type = current_node.node_type
                 AND r.node_id = current_node.node_id
           )

        THEN

            INSERT INTO pg_temp.graph_search_returned
            VALUES (
                current_node.node_type,
                current_node.node_id
            );

            result_count := result_count + 1;

            rank := result_count;
            entity_id := current_node.node_id;
            entity_type := current_node.node_type;
            score := current_node.best_score;
            hops := current_node.hop_count;
            path := current_node.node_path;

            RETURN NEXT;

            EXIT WHEN result_count >= p_n;

        END IF;


        -- ======================================
        -- 6. Enforce maximum hop count
        -- ======================================

        IF current_node.hop_count >= p_max_hops THEN
            CONTINUE;
        END IF;


        -- ======================================
        -- 7. Retrieve adjacent entities
        -- ======================================

        FOR neighbor IN

            SELECT
                e.target_type,
                e.target_id,
                e.relationship_type,
                e.weight

            FROM "Data".graph_edges_live e

            WHERE p_graph_method = 'A'
            AND e.source_type = current_node.node_type
            AND e.source_id = current_node.node_id
            AND (
                current_node.hop_count + 1 < p_max_hops
                OR e.target_type = p_target_type
            )

            UNION ALL

            SELECT
                e.target_type,
                e.target_id,
                e.relationship_type,
                e.weight

            FROM "Data".graph_edges_materialized e

            WHERE p_graph_method = 'B'
            AND e.source_type = current_node.node_type
            AND e.source_id = current_node.node_id
            AND (
                current_node.hop_count + 1 < p_max_hops
                OR e.target_type = p_target_type
            )

            ORDER BY
                target_type,
                target_id,
                relationship_type

        LOOP

            -- Validate edge weight

            IF neighbor.weight IS NULL
               OR NOT (
                   neighbor.weight BETWEEN 0 AND 1
               )
            THEN

                RAISE EXCEPTION
                    'Invalid edge weight: %',
                    neighbor.weight;

            END IF;


            -- Calculate cumulative path score

            new_score :=
                current_node.best_score
                * neighbor.weight;

            new_hops :=
                current_node.hop_count + 1;


            -- Skip dominated states.
            -- A path with an equal or stronger score
            -- and fewer or equal hops is sufficient.

            IF EXISTS (

                SELECT 1
                FROM pg_temp.graph_search_hop_queue q

                WHERE q.node_type = neighbor.target_type
                  AND q.node_id = neighbor.target_id
                  AND q.hop_count <= new_hops
                  AND q.best_score >= new_score

            ) THEN

                CONTINUE;

            END IF;


            -- Extend relationship path

            new_path :=
                current_node.node_path
                || jsonb_build_array(

                    jsonb_build_object(

                        'source_type',
                        current_node.node_type,

                        'source_id',
                        current_node.node_id,

                        'target_type',
                        neighbor.target_type,

                        'target_id',
                        neighbor.target_id,

                        'relationship_type',
                        neighbor.relationship_type,

                        'weight',
                        neighbor.weight

                    )

                );


            -- Insert or update the best path
            -- for this entity at this hop count.

            INSERT INTO pg_temp.graph_search_hop_queue AS q (
                node_type,
                node_id,
                best_score,
                hop_count,
                node_path,
                visited
            )
            VALUES (
                neighbor.target_type,
                neighbor.target_id,
                new_score,
                new_hops,
                new_path,
                FALSE
            )

            ON CONFLICT (
                node_type,
                node_id,
                hop_count
            )

            DO UPDATE SET

                best_score = EXCLUDED.best_score,
                node_path = EXCLUDED.node_path

            WHERE q.visited = FALSE
              AND EXCLUDED.best_score > q.best_score;

        END LOOP;

    END LOOP;

    RETURN;

END;
$$;


-- Restrict public execution of the new signature.

REVOKE EXECUTE ON FUNCTION
    "Data".find_nearest_neighbors(
        TEXT, TEXT, INTEGER, TEXT, INTEGER, TEXT
    )
FROM PUBLIC, anon, authenticated;

COMMIT;
