-- Step 4D: only the 55 directed coefficients are deployed; no distance matrix.
-- Row order is the directed transition index below. Columns are target types.
CREATE OR REPLACE FUNCTION "Data".graph_schema_transition_index(p_source text,p_neighbor text)
RETURNS integer LANGUAGE sql IMMUTABLE STRICT PARALLEL SAFE SET search_path=pg_catalog AS $$
SELECT CASE p_source || '>' || p_neighbor
    WHEN 'protein>protein' THEN 1
    WHEN 'protein>gene' THEN 2
    WHEN 'gene>protein' THEN 3
    WHEN 'gene>disease' THEN 4
    WHEN 'disease>gene' THEN 5
    WHEN 'protein>domain' THEN 6
    WHEN 'domain>protein' THEN 7
    WHEN 'protein>go_term' THEN 8
    WHEN 'go_term>protein' THEN 9
    WHEN 'domain>go_term' THEN 10
    WHEN 'go_term>domain' THEN 11
    ELSE NULL END;
$$;

-- Return just the eleven coefficients needed for this query.
CREATE OR REPLACE FUNCTION "Data".graph_schema_adjustments(p_target text)
RETURNS double precision[] LANGUAGE sql IMMUTABLE STRICT PARALLEL SAFE SET search_path=pg_catalog AS $$
SELECT CASE p_target
    WHEN 'protein' THEN ARRAY[0.0, -0.3, 0.3, -0.3, 0.3, -0.3, 0.3, -0.3, 0.3, 0.0, 0.0]::double precision[]
    WHEN 'gene' THEN ARRAY[0.0, 0.3, -0.3, -0.3, 0.3, -0.3, 0.3, -0.3, 0.3, 0.0, 0.0]::double precision[]
    WHEN 'disease' THEN ARRAY[0.0, 0.3, -0.3, 0.3, -0.3, -0.3, 0.3, -0.3, 0.3, 0.0, 0.0]::double precision[]
    WHEN 'domain' THEN ARRAY[0.0, -0.3, 0.3, -0.3, 0.3, 0.3, -0.3, 0.0, 0.0, -0.3, 0.3]::double precision[]
    WHEN 'go_term' THEN ARRAY[0.0, -0.3, 0.3, -0.3, 0.3, 0.0, 0.0, 0.3, -0.3, 0.3, -0.3]::double precision[]
    ELSE NULL END;
$$;

CREATE OR REPLACE FUNCTION "Data".graph_adjust_weight(p_base double precision,p_adjustment double precision)
RETURNS double precision LANGUAGE plpgsql IMMUTABLE STRICT PARALLEL SAFE SET search_path=pg_catalog AS $$
BEGIN
    IF NOT (p_base BETWEEN 0 AND 1) OR NOT (p_adjustment BETWEEN -1 AND 1) THEN
        RAISE EXCEPTION 'Invalid base weight or adjustment';
    END IF;
    IF p_adjustment >= 0 THEN
        RETURN p_base + p_adjustment * (1 - p_base);
    END IF;
    RETURN p_base * (1 + p_adjustment);
END;
$$;
REVOKE ALL ON FUNCTION "Data".graph_schema_transition_index(text,text) FROM PUBLIC, anon, authenticated;
REVOKE ALL ON FUNCTION "Data".graph_schema_adjustments(text) FROM PUBLIC, anon, authenticated;
REVOKE ALL ON FUNCTION "Data".graph_adjust_weight(double precision,double precision) FROM PUBLIC, anon, authenticated;
