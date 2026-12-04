-- Step 5D: binary forward connectivity; no persistent tables.
-- Uses the Step 4D vector ordering and Step 3D degree cache keys.
CREATE OR REPLACE FUNCTION "Data".graph_has_forward_neighbor(
    p_type text, p_id text, p_coefficients double precision[]
) RETURNS boolean LANGUAGE plpgsql STABLE STRICT SECURITY INVOKER SET search_path=pg_catalog AS $$
BEGIN
    IF cardinality(p_coefficients) <> 11 THEN RAISE EXCEPTION 'Invalid schema vector'; END IF;
    CASE p_type
      WHEN 'protein' THEN
        RETURN EXISTS (SELECT 1 FROM "Data".graph_weight_degrees d
          WHERE d.entity_id=p_id AND d.endpoint_side=1 AND
            ((d.relationship_code=1 AND p_coefficients[2]>0) OR
             (d.relationship_code=2 AND p_coefficients[6]>0) OR
             (d.relationship_code=3 AND p_coefficients[8]>0)));
      WHEN 'gene' THEN
        IF p_coefficients[3]>0 AND EXISTS (SELECT 1 FROM "Data".graph_weight_degrees d
          WHERE d.relationship_code=1 AND d.endpoint_side=2 AND d.entity_id=p_id) THEN RETURN true; END IF;
        IF p_coefficients[4]>0 THEN
          RETURN EXISTS (SELECT 1 FROM "Data"."Gene_Disease" gd WHERE gd.ensembl_gene_id=p_id);
        END IF;
        RETURN false;
      WHEN 'disease' THEN
        IF p_coefficients[5]>0 THEN
          RETURN EXISTS (SELECT 1 FROM "Data"."Gene_Disease" gd WHERE gd.disease_id=p_id);
        END IF;
        RETURN false;
      WHEN 'domain' THEN
        RETURN EXISTS (SELECT 1 FROM "Data".graph_weight_degrees d
          WHERE d.entity_id=p_id AND
            ((d.relationship_code=2 AND d.endpoint_side=2 AND p_coefficients[7]>0) OR
             (d.relationship_code=4 AND d.endpoint_side=1 AND p_coefficients[10]>0)));
      WHEN 'go_term' THEN
        RETURN EXISTS (SELECT 1 FROM "Data".graph_weight_degrees d
          WHERE d.entity_id=p_id AND d.endpoint_side=2 AND
            ((d.relationship_code=3 AND p_coefficients[9]>0) OR
             (d.relationship_code=4 AND p_coefficients[11]>0)));
      ELSE RAISE EXCEPTION 'Unknown entity type: %',p_type;
    END CASE;
END;
$$;

CREATE OR REPLACE FUNCTION "Data".graph_neighborhood_coefficient(
    p_schema double precision, p_forward boolean, p_at_target boolean
) RETURNS double precision LANGUAGE sql IMMUTABLE STRICT PARALLEL SAFE SET search_path=pg_catalog AS $$
SELECT CASE WHEN p_at_target OR p_schema<0 THEN p_schema
            WHEN p_forward THEN 0.3::double precision
            WHEN p_schema>0 THEN -0.3::double precision
            ELSE 0.0::double precision END;
$$;
REVOKE ALL ON FUNCTION "Data".graph_has_forward_neighbor(text,text,double precision[]) FROM PUBLIC, anon, authenticated;
REVOKE ALL ON FUNCTION "Data".graph_neighborhood_coefficient(double precision,boolean,boolean) FROM PUBLIC, anon, authenticated;
