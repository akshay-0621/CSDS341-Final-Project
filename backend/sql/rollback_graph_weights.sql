-- Remove only objects added by Step 3D. The old function and both graph views remain.
SELECT pg_advisory_xact_lock(341,3);
DROP FUNCTION IF EXISTS "Data".find_nearest_neighbors(text,text,integer,text,integer,text,text);
DO $$
DECLARE t text;
BEGIN
    FOREACH t IN ARRAY ARRAY['Protein_Gene','Protein_Domain','Protein_GO','Domain_GO','Gene_Disease','Interaction'] LOOP
        EXECUTE format('DROP TRIGGER IF EXISTS graph_weights_invalidate ON "Data".%I',t);
    END LOOP;
END;
$$;
DROP FUNCTION IF EXISTS "Data".invalidate_graph_weights();
DROP FUNCTION IF EXISTS "Data".graph_effective_weight(text,text,text,text,double precision,text);
DROP FUNCTION IF EXISTS "Data".graph_percentile_weight(smallint,double precision);
DROP FUNCTION IF EXISTS "Data".refresh_graph_weights(boolean);
DROP VIEW IF EXISTS "Data".graph_weight_source;
DROP TABLE IF EXISTS "Data".graph_weight_status;
DROP TABLE IF EXISTS "Data".graph_weight_percentiles;
DROP TABLE IF EXISTS "Data".graph_weight_degrees;
