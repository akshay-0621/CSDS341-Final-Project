-- Step 3D. Derived graph statistics only; original biological rows/views are unchanged.
-- PostgreSQL 15+; deploy as the existing trusted database owner.
CREATE TABLE IF NOT EXISTS "Data".graph_weight_degrees (
    relationship_code smallint NOT NULL CHECK (relationship_code BETWEEN 1 AND 4),
    endpoint_side smallint NOT NULL CHECK (endpoint_side IN (1,2)),
    entity_id text NOT NULL,
    degree integer NOT NULL CHECK (degree > 0),
    PRIMARY KEY (relationship_code, endpoint_side, entity_id)
);

-- Each bucket holds up to 128 distinct keys. This avoids one indexed row per
-- distinct Open Targets score, while preserving double precision ranks.
CREATE TABLE IF NOT EXISTS "Data".graph_weight_percentiles (
    relationship_code smallint NOT NULL CHECK (relationship_code BETWEEN 2 AND 6),
    min_key double precision NOT NULL,
    score_keys double precision[] NOT NULL,
    weights double precision[] NOT NULL,
    PRIMARY KEY (relationship_code, min_key),
    CHECK (cardinality(score_keys) BETWEEN 1 AND 128),
    CHECK (cardinality(score_keys) = cardinality(weights))
);
CREATE TABLE IF NOT EXISTS "Data".graph_weight_status (
    singleton boolean PRIMARY KEY DEFAULT true CHECK (singleton),
    ready boolean NOT NULL DEFAULT false,
    refreshed_at timestamptz,
    edge_count bigint
);
INSERT INTO "Data".graph_weight_status(singleton,ready) VALUES (true,false)
ON CONFLICT (singleton) DO NOTHING;

ALTER TABLE "Data".graph_weight_degrees ENABLE ROW LEVEL SECURITY;
ALTER TABLE "Data".graph_weight_percentiles ENABLE ROW LEVEL SECURITY;
ALTER TABLE "Data".graph_weight_status ENABLE ROW LEVEL SECURITY;
REVOKE ALL ON "Data".graph_weight_degrees, "Data".graph_weight_percentiles,
    "Data".graph_weight_status FROM PUBLIC, anon, authenticated;

-- No mutation of biological data. Statement triggers only invalidate derived data.
CREATE OR REPLACE FUNCTION "Data".invalidate_graph_weights()
RETURNS trigger LANGUAGE plpgsql SECURITY DEFINER SET search_path = pg_catalog AS $$
BEGIN
    UPDATE "Data".graph_weight_status SET ready=false WHERE singleton AND ready;
    RETURN NULL;
END;
$$;
REVOKE ALL ON FUNCTION "Data".invalidate_graph_weights() FROM PUBLIC, anon, authenticated;

DO $$
DECLARE t text;
BEGIN
    FOREACH t IN ARRAY ARRAY['Protein_Gene','Protein_Domain','Protein_GO','Domain_GO','Gene_Disease','Interaction'] LOOP
        EXECUTE format('DROP TRIGGER IF EXISTS graph_weights_invalidate ON "Data".%I',t);
        EXECUTE format('CREATE TRIGGER graph_weights_invalidate AFTER INSERT OR UPDATE OR DELETE OR TRUNCATE ON "Data".%I FOR EACH STATEMENT EXECUTE FUNCTION "Data".invalidate_graph_weights()',t);
    END LOOP;
END;
$$;

-- Canonical edge representation for statistics. Each original relationship is
-- counted once, not twice. Types/weights match the existing graph view.
CREATE OR REPLACE VIEW "Data".graph_weight_source WITH (security_invoker=true) AS
SELECT 1::smallint AS relationship_code, protein_id::text AS a, ensembl_gene_id::text AS b, 1::double precision AS evidence FROM "Data"."Protein_Gene"
UNION ALL SELECT 2::smallint, protein_id::text, domain_id::text, 1::double precision FROM "Data"."Protein_Domain"
UNION ALL SELECT 3::smallint, protein_id::text, go_id::text, 1::double precision FROM "Data"."Protein_GO"
UNION ALL SELECT 4::smallint, domain_id::text, go_id::text, 1::double precision FROM "Data"."Domain_GO"
UNION ALL SELECT 5::smallint, ensembl_gene_id::text, disease_id::text, association_score::double precision FROM "Data"."Gene_Disease"
UNION ALL SELECT 6::smallint, protein1::text, protein2::text, combined_score::double precision / 1000.0 FROM "Data"."Interaction";
REVOKE ALL ON "Data".graph_weight_source FROM PUBLIC, anon, authenticated;

CREATE OR REPLACE FUNCTION "Data".refresh_graph_weights(p_refresh_graph boolean DEFAULT false)
RETURNS void LANGUAGE plpgsql SECURITY INVOKER SET search_path = pg_catalog AS $$
DECLARE expected_count bigint;
BEGIN
    -- Coordinate with Step 3D searches. Base writes blocked during refresh.
    PERFORM pg_advisory_xact_lock(341, 3);
    LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO",
        "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE;
    IF EXISTS (SELECT 1 FROM "Data".graph_weight_source s WHERE s.evidence IS NULL OR NOT (s.evidence BETWEEN 0 AND 1)) THEN
        RAISE EXCEPTION 'Invalid source evidence: expected finite weights in [0,1]';
    END IF;
    IF EXISTS (SELECT 1 FROM "Data"."Interaction" WHERE protein1 >= protein2) THEN
        RAISE EXCEPTION 'Interaction must contain canonical, non-self undirected edges';
    END IF;
    SELECT count(*) INTO expected_count FROM "Data".graph_weight_source;
    IF p_refresh_graph THEN
        REFRESH MATERIALIZED VIEW "Data".graph_edges_materialized;
        ANALYZE "Data".graph_edges_materialized;
    END IF;
    -- Exact multiset parity. If B is stale, abort before changing the caches.
    IF EXISTS (
        SELECT 1 FROM (
          SELECT source_type,source_id,target_type,target_id,relationship_type,weight FROM "Data".graph_edges_live
          EXCEPT ALL
          SELECT source_type,source_id,target_type,target_id,relationship_type,weight FROM "Data".graph_edges_materialized
        ) q
    ) OR EXISTS (
        SELECT 1 FROM (
          SELECT source_type,source_id,target_type,target_id,relationship_type,weight FROM "Data".graph_edges_materialized
          EXCEPT ALL
          SELECT source_type,source_id,target_type,target_id,relationship_type,weight FROM "Data".graph_edges_live
        ) q
    ) THEN
        RAISE EXCEPTION 'Graph A/B differ. Rerun deployment with --refresh-graph';
    END IF;
    IF (SELECT count(*) FROM "Data".graph_edges_live) <> 2*expected_count THEN
        RAISE EXCEPTION 'Graph does not have exactly two directions per relationship';
    END IF;
    -- Validate supported relation labels and original evidence against canonical rows.
    IF EXISTS (
        SELECT 1 FROM "Data".graph_edges_live e WHERE e.relationship_type NOT IN
          ('protein_gene','protein_domain','protein_go','domain_go','gene_disease','interaction')
          OR e.relationship_type IS NULL OR e.weight IS NULL OR NOT (e.weight BETWEEN 0 AND 1)
    ) THEN RAISE EXCEPTION 'Unexpected graph relationship label or evidence'; END IF;

    -- Verify the graph uses the same canonical endpoints and exact evidence
    -- as the cache source. Equal total counts plus no multiset excess imply equality.
    IF EXISTS (
      WITH typed AS (
        SELECT s.*, m.source_type,m.target_type,m.relationship_type
        FROM "Data".graph_weight_source s
        JOIN (VALUES (1,'protein','gene','protein_gene'),
                     (2,'protein','domain','protein_domain'),
                     (3,'protein','go_term','protein_go'),
                     (4,'domain','go_term','domain_go'),
                     (5,'gene','disease','gene_disease'),
                     (6,'protein','protein','interaction'))
          m(code,source_type,target_type,relationship_type) ON m.code=s.relationship_code
      ), expected AS (
        SELECT source_type,a AS source_id,target_type,b AS target_id,relationship_type,evidence AS weight FROM typed
        UNION ALL
        SELECT target_type,b,source_type,a,relationship_type,evidence FROM typed
      )
      SELECT 1 FROM (
        SELECT * FROM expected
        EXCEPT ALL
        SELECT source_type,source_id,target_type,target_id,relationship_type,weight FROM "Data".graph_edges_live
      ) diff
    ) THEN RAISE EXCEPTION 'Live graph differs from canonical base relationships/evidence; inspect its definition before deploying weights'; END IF;

    TRUNCATE "Data".graph_weight_degrees, "Data".graph_weight_percentiles;
    INSERT INTO "Data".graph_weight_degrees(relationship_code,endpoint_side,entity_id,degree)
    SELECT relationship_code, 1, a, count(*)::integer FROM "Data".graph_weight_source WHERE relationship_code<=4 GROUP BY relationship_code,a
    UNION ALL
    SELECT relationship_code, 2, b, count(*)::integer FROM "Data".graph_weight_source WHERE relationship_code<=4 GROUP BY relationship_code,b;
    ANALYZE "Data".graph_weight_degrees;

    -- Rank integer degree products (negative to give rare edges higher scores).
    -- For scored relations, rank the actual source evidence. Frequency of each
    -- key is included, so ranks are over EDGES, not over distinct scores.
    WITH edge_keys AS (
      SELECT s.relationship_code,
        CASE WHEN s.relationship_code<=4 THEN -(da.degree::bigint*db.degree::bigint)::double precision
             ELSE s.evidence END AS k,
        CASE WHEN s.relationship_code<=4 THEN exp(-CASE s.relationship_code WHEN 3 THEN 0.125 ELSE 0.100 END
                     *(ln(da.degree::double precision)+ln(db.degree::double precision)))
             ELSE s.evidence END AS raw_weight
      FROM "Data".graph_weight_source s
      LEFT JOIN "Data".graph_weight_degrees da ON da.relationship_code=s.relationship_code AND da.endpoint_side=1 AND da.entity_id=s.a
      LEFT JOIN "Data".graph_weight_degrees db ON db.relationship_code=s.relationship_code AND db.endpoint_side=2 AND db.entity_id=s.b
      WHERE s.relationship_code BETWEEN 2 AND 6
    ), frequencies AS (
      SELECT relationship_code,k,count(*) AS n,min(raw_weight) AS raw_weight FROM edge_keys GROUP BY relationship_code,k
    ), ranks AS (
      SELECT *, (sum(n) OVER(PARTITION BY relationship_code ORDER BY k ROWS UNBOUNDED PRECEDING))::double precision
                 -(n-1)::double precision/2 AS midrank,
                (row_number() OVER(PARTITION BY relationship_code ORDER BY k)-1)/128 AS bucket
      FROM frequencies
    ), bounds AS (
      SELECT *, min(midrank) OVER(PARTITION BY relationship_code) AS lo,
                max(midrank) OVER(PARTITION BY relationship_code) AS hi FROM ranks
    ), normalized AS (
      SELECT relationship_code,k,bucket,
        CASE WHEN hi=lo THEN raw_weight ELSE 0.05+0.95*(midrank-lo)/(hi-lo) END AS w FROM bounds
    )
    INSERT INTO "Data".graph_weight_percentiles(relationship_code,min_key,score_keys,weights)
    SELECT relationship_code,min(k),array_agg(k ORDER BY k),array_agg(w ORDER BY k)
    FROM normalized GROUP BY relationship_code,bucket;
    ANALYZE "Data".graph_weight_percentiles;
    UPDATE "Data".graph_weight_status SET ready=true,refreshed_at=clock_timestamp(),edge_count=expected_count WHERE singleton;
END;
$$;
REVOKE ALL ON FUNCTION "Data".refresh_graph_weights(boolean) FROM PUBLIC, anon, authenticated;

CREATE OR REPLACE FUNCTION "Data".graph_percentile_weight(p_code smallint,p_key double precision)
RETURNS double precision LANGUAGE plpgsql STABLE STRICT SECURITY INVOKER SET search_path=pg_catalog AS $$
DECLARE keys double precision[]; vals double precision[]; lo integer; hi integer; mid integer;
BEGIN
    SELECT b.score_keys,b.weights INTO keys,vals FROM "Data".graph_weight_percentiles b
    WHERE b.relationship_code=p_code AND b.min_key<=p_key ORDER BY b.min_key DESC LIMIT 1;
    IF NOT FOUND THEN RAISE EXCEPTION 'Missing percentile bucket for relationship %, key %. Refresh graph weights.',p_code,p_key; END IF;
    lo:=1; hi:=cardinality(keys);
    WHILE lo<=hi LOOP
        mid:=(lo+hi)/2;
        IF keys[mid]=p_key THEN RETURN vals[mid];
        ELSIF keys[mid]<p_key THEN lo:=mid+1;
        ELSE hi:=mid-1; END IF;
    END LOOP;
    RAISE EXCEPTION 'Missing percentile key for relationship %, key %. Refresh graph weights.',p_code,p_key;
END;
$$;
REVOKE ALL ON FUNCTION "Data".graph_percentile_weight(smallint,double precision) FROM PUBLIC, anon, authenticated;

CREATE OR REPLACE FUNCTION "Data".graph_effective_weight(
    p_relationship text,p_source_type text,p_source_id text,p_target_id text,
    p_evidence double precision,p_mode text)
RETURNS double precision LANGUAGE plpgsql STABLE STRICT SECURITY INVOKER SET search_path=pg_catalog AS $$
DECLARE r smallint; a_type text; a_side smallint; b_side smallint; da integer; db integer; alpha double precision;
BEGIN
    IF p_mode='original' THEN RETURN p_evidence; END IF;
    IF p_mode NOT IN ('inverse-degree','normalized') THEN RAISE EXCEPTION 'Invalid weight mode: %',p_mode; END IF;
    CASE p_relationship
        WHEN 'protein_gene' THEN r:=1; a_type:='protein'; alpha:=0.025;
        WHEN 'protein_domain' THEN r:=2; a_type:='protein'; alpha:=0.100;
        WHEN 'protein_go' THEN r:=3; a_type:='protein'; alpha:=0.125;
        WHEN 'domain_go' THEN r:=4; a_type:='domain'; alpha:=0.100;
        WHEN 'gene_disease' THEN r:=5;
        WHEN 'interaction' THEN r:=6;
        ELSE RAISE EXCEPTION 'Unexpected relationship: %',p_relationship;
    END CASE;
    IF r>=5 THEN
        IF p_mode='inverse-degree' THEN RETURN p_evidence; END IF;
        RETURN "Data".graph_percentile_weight(r,p_evidence);
    END IF;
    a_side:=CASE WHEN p_source_type=a_type THEN 1 ELSE 2 END;
    b_side:=3-a_side;
    SELECT d.degree INTO da FROM "Data".graph_weight_degrees d WHERE d.relationship_code=r AND d.endpoint_side=a_side AND d.entity_id=p_source_id;
    SELECT d.degree INTO db FROM "Data".graph_weight_degrees d WHERE d.relationship_code=r AND d.endpoint_side=b_side AND d.entity_id=p_target_id;
    IF da IS NULL OR db IS NULL THEN RAISE EXCEPTION 'Missing degree for %: % -> %. Refresh graph weights.',p_relationship,p_source_id,p_target_id; END IF;
    IF p_mode='normalized' AND r<>1 THEN RETURN "Data".graph_percentile_weight(r,-(da::bigint*db::bigint)::double precision); END IF;
    RETURN p_evidence*exp(-alpha*(ln(da::double precision)+ln(db::double precision)));
END;
$$;
REVOKE ALL ON FUNCTION "Data".graph_effective_weight(text,text,text,text,double precision,text) FROM PUBLIC, anon, authenticated;
