
-- ============================================================
-- Protein Relationship Analyzer
-- CSDS 341 - Fall 2026
-- PostgreSQL / Supabase Database Schema
-- ============================================================

BEGIN;

CREATE SCHEMA IF NOT EXISTS "Data";

-- ============================================================
-- 1. ENTITY TABLES
-- ============================================================

-- Gene
CREATE TABLE "Data"."Gene" (
    ensembl_gene_id VARCHAR(32) PRIMARY KEY,
    gene_name TEXT,
    description TEXT,
    gene_type VARCHAR(64),
    chromosome VARCHAR(64)
);

-- Protein
CREATE TABLE "Data"."Protein" (
    protein_id VARCHAR(20) PRIMARY KEY,
    entry_name TEXT NOT NULL,
    protein_name TEXT,
    protein_existence SMALLINT
        CHECK (protein_existence BETWEEN 1 AND 5),
    sequence TEXT NOT NULL,
    length INTEGER
        CHECK (length > 0),
    molecular_weight INTEGER
        CHECK (molecular_weight > 0),
    crc64 VARCHAR(32),
    primary_gene_id VARCHAR(32),

    FOREIGN KEY (primary_gene_id)
        REFERENCES "Data"."Gene"(ensembl_gene_id)
);

-- Disease
CREATE TABLE "Data"."Disease" (
    disease_id VARCHAR(64) PRIMARY KEY,
    disease_name TEXT NOT NULL,
    description TEXT
);

-- Domain
CREATE TABLE "Data"."Domain" (
    domain_id VARCHAR(20) PRIMARY KEY,
    domain_name TEXT NOT NULL,
    short_name TEXT,
    domain_type VARCHAR(64),
    description TEXT,
    protein_count INTEGER
        CHECK (protein_count >= 0)
);

-- Gene Ontology Term
CREATE TABLE "Data"."GO_Term" (
    go_id VARCHAR(10) PRIMARY KEY,
    go_name TEXT NOT NULL,
    go_category VARCHAR(32) NOT NULL
        CHECK (
            go_category IN (
                'biological_process',
                'molecular_function',
                'cellular_component'
            )
        )
);

-- ============================================================
-- 2. RELATIONSHIP TABLES
-- ============================================================

-- Protein-Gene
CREATE TABLE "Data"."Protein_Gene" (
    protein_id VARCHAR(20) NOT NULL,
    ensembl_gene_id VARCHAR(32) NOT NULL,

    PRIMARY KEY (protein_id, ensembl_gene_id),

    FOREIGN KEY (protein_id)
        REFERENCES "Data"."Protein"(protein_id),

    FOREIGN KEY (ensembl_gene_id)
        REFERENCES "Data"."Gene"(ensembl_gene_id)
);

-- Gene-Disease
CREATE TABLE "Data"."Gene_Disease" (
    ensembl_gene_id VARCHAR(32) NOT NULL,
    disease_id VARCHAR(64) NOT NULL,

    association_score DOUBLE PRECISION NOT NULL
        CHECK (association_score BETWEEN 0 AND 1),

    evidence_count INTEGER
        CHECK (evidence_count >= 0),

    PRIMARY KEY (ensembl_gene_id, disease_id),

    FOREIGN KEY (ensembl_gene_id)
        REFERENCES "Data"."Gene"(ensembl_gene_id),

    FOREIGN KEY (disease_id)
        REFERENCES "Data"."Disease"(disease_id)
);

-- Protein-Domain
CREATE TABLE "Data"."Protein_Domain" (
    protein_id VARCHAR(20) NOT NULL,
    domain_id VARCHAR(20) NOT NULL,

    PRIMARY KEY (protein_id, domain_id),

    FOREIGN KEY (protein_id)
        REFERENCES "Data"."Protein"(protein_id),

    FOREIGN KEY (domain_id)
        REFERENCES "Data"."Domain"(domain_id)
);

-- Protein-GO
CREATE TABLE "Data"."Protein_GO" (
    protein_id VARCHAR(20) NOT NULL,
    go_id VARCHAR(10) NOT NULL,

    PRIMARY KEY (protein_id, go_id),

    FOREIGN KEY (protein_id)
        REFERENCES "Data"."Protein"(protein_id),

    FOREIGN KEY (go_id)
        REFERENCES "Data"."GO_Term"(go_id)
);

-- Domain-GO
CREATE TABLE "Data"."Domain_GO" (
    domain_id VARCHAR(20) NOT NULL,
    go_id VARCHAR(10) NOT NULL,

    PRIMARY KEY (domain_id, go_id),

    FOREIGN KEY (domain_id)
        REFERENCES "Data"."Domain"(domain_id),

    FOREIGN KEY (go_id)
        REFERENCES "Data"."GO_Term"(go_id)
);

-- Protein-Protein Interaction
CREATE TABLE "Data"."Interaction" (
    protein1 VARCHAR(20) NOT NULL,
    protein2 VARCHAR(20) NOT NULL,

    combined_score SMALLINT NOT NULL
        CHECK (combined_score BETWEEN 0 AND 1000),

    PRIMARY KEY (protein1, protein2),

    FOREIGN KEY (protein1)
        REFERENCES "Data"."Protein"(protein_id),

    FOREIGN KEY (protein2)
        REFERENCES "Data"."Protein"(protein_id),

    CHECK (protein1 < protein2)
);

-- ============================================================
-- 3. REVERSE-TRAVERSAL INDEXES
-- ============================================================
-- PostgreSQL automatically creates B-tree indexes for
-- primary keys.
--
-- Additional composite indexes support efficient traversal
-- from the second endpoint of each relationship.

CREATE INDEX idx_protein_gene_reverse
    ON "Data"."Protein_Gene"
    USING BTREE (ensembl_gene_id, protein_id);

CREATE INDEX idx_gene_disease_reverse
    ON "Data"."Gene_Disease"
    USING BTREE (disease_id, ensembl_gene_id)
    INCLUDE (association_score);

CREATE INDEX idx_protein_domain_reverse
    ON "Data"."Protein_Domain"
    USING BTREE (domain_id, protein_id);

CREATE INDEX idx_protein_go_reverse
    ON "Data"."Protein_GO"
    USING BTREE (go_id, protein_id);

CREATE INDEX idx_domain_go_reverse
    ON "Data"."Domain_GO"
    USING BTREE (go_id, domain_id);

CREATE INDEX idx_interaction_reverse
    ON "Data"."Interaction"
    USING BTREE (protein2, protein1)
    INCLUDE (combined_score);

-- ============================================================
-- 4. GRAPH A: LIVE ADJACENCY VIEW
-- ============================================================
-- Each biological relationship is represented in both
-- traversal directions.
--
-- Annotation relationships receive unit weights.
-- Gene-Disease relationships retain association scores.
-- Interaction scores are divided by 1000.

CREATE VIEW "Data".graph_edges_live
WITH (security_invoker = true)
AS

-- Protein -> Gene
SELECT
    'protein'::TEXT AS source_type,
    protein_id::TEXT AS source_id,
    'gene'::TEXT AS target_type,
    ensembl_gene_id::TEXT AS target_id,
    'protein_gene'::TEXT AS relationship_type,
    1.0::DOUBLE PRECISION AS weight
FROM "Data"."Protein_Gene"

UNION ALL

-- Gene -> Protein
SELECT
    'gene',
    ensembl_gene_id::TEXT,
    'protein',
    protein_id::TEXT,
    'protein_gene',
    1.0::DOUBLE PRECISION
FROM "Data"."Protein_Gene"

UNION ALL

-- Gene -> Disease
SELECT
    'gene',
    ensembl_gene_id::TEXT,
    'disease',
    disease_id::TEXT,
    'gene_disease',
    association_score::DOUBLE PRECISION
FROM "Data"."Gene_Disease"

UNION ALL

-- Disease -> Gene
SELECT
    'disease',
    disease_id::TEXT,
    'gene',
    ensembl_gene_id::TEXT,
    'gene_disease',
    association_score::DOUBLE PRECISION
FROM "Data"."Gene_Disease"

UNION ALL

-- Protein -> Domain
SELECT
    'protein',
    protein_id::TEXT,
    'domain',
    domain_id::TEXT,
    'protein_domain',
    1.0::DOUBLE PRECISION
FROM "Data"."Protein_Domain"

UNION ALL

-- Domain -> Protein
SELECT
    'domain',
    domain_id::TEXT,
    'protein',
    protein_id::TEXT,
    'protein_domain',
    1.0::DOUBLE PRECISION
FROM "Data"."Protein_Domain"

UNION ALL

-- Protein -> GO Term
SELECT
    'protein',
    protein_id::TEXT,
    'go_term',
    go_id::TEXT,
    'protein_go',
    1.0::DOUBLE PRECISION
FROM "Data"."Protein_GO"

UNION ALL

-- GO Term -> Protein
SELECT
    'go_term',
    go_id::TEXT,
    'protein',
    protein_id::TEXT,
    'protein_go',
    1.0::DOUBLE PRECISION
FROM "Data"."Protein_GO"

UNION ALL

-- Domain -> GO Term
SELECT
    'domain',
    domain_id::TEXT,
    'go_term',
    go_id::TEXT,
    'domain_go',
    1.0::DOUBLE PRECISION
FROM "Data"."Domain_GO"

UNION ALL

-- GO Term -> Domain
SELECT
    'go_term',
    go_id::TEXT,
    'domain',
    domain_id::TEXT,
    'domain_go',
    1.0::DOUBLE PRECISION
FROM "Data"."Domain_GO"

UNION ALL

-- Protein -> Protein
SELECT
    'protein',
    protein1::TEXT,
    'protein',
    protein2::TEXT,
    'interaction',
    (combined_score::NUMERIC / 1000.0)::DOUBLE PRECISION
FROM "Data"."Interaction"

UNION ALL

-- Reverse Protein -> Protein
SELECT
    'protein',
    protein2::TEXT,
    'protein',
    protein1::TEXT,
    'interaction',
    (combined_score::NUMERIC / 1000.0)::DOUBLE PRECISION
FROM "Data"."Interaction";

-- ============================================================
-- 5. GRAPH B: MATERIALIZED ADJACENCY VIEW
-- ============================================================
-- Graph B physically stores the directional adjacency
-- records produced by Graph A.
--
-- Graph B is the default representation for all four
-- graph search algorithms.

CREATE MATERIALIZED VIEW "Data".graph_edges_materialized
AS
SELECT
    source_type,
    source_id,
    target_type,
    target_id,
    relationship_type,
    weight
FROM "Data".graph_edges_live
WITH NO DATA;

-- ============================================================
-- 6. COVERING ADJACENCY INDEX
-- ============================================================
-- Supports typed entity lookups and index-only retrieval
-- of complete adjacency records.

CREATE INDEX idx_graph_adjacency
    ON "Data".graph_edges_materialized
    USING BTREE (source_type, source_id)
    INCLUDE (
        target_type,
        target_id,
        relationship_type,
        weight
    );

-- ============================================================
-- 7. WEIGHTING CACHE TABLES
-- ============================================================

-- Relationship-specific endpoint degrees
CREATE TABLE "Data".graph_weight_degrees (
    relationship_code SMALLINT NOT NULL,
    endpoint_side SMALLINT NOT NULL,
    entity_id TEXT NOT NULL,
    degree INTEGER NOT NULL,

    PRIMARY KEY (
        relationship_code,
        endpoint_side,
        entity_id
    )
);

-- Compact percentile lookup blocks
CREATE TABLE "Data".graph_weight_percentiles (
    relationship_code SMALLINT NOT NULL,
    min_key DOUBLE PRECISION NOT NULL,
    score_keys DOUBLE PRECISION[] NOT NULL,
    weights DOUBLE PRECISION[] NOT NULL,

    PRIMARY KEY (
        relationship_code,
        min_key
    )
);

-- Derived graph and weighting cache status
CREATE TABLE "Data".graph_weight_status (
    singleton BOOLEAN PRIMARY KEY DEFAULT TRUE,
    ready BOOLEAN NOT NULL DEFAULT FALSE,
    refreshed_at TIMESTAMPTZ,
    edge_count BIGINT,

    CHECK (singleton)
);

INSERT INTO "Data".graph_weight_status (
    singleton,
    ready
)
VALUES (TRUE, FALSE);

COMMIT;

-- ============================================================
-- 8. POST-IMPORT INITIALIZATION
-- ============================================================
-- Execute the following after importing all canonical data
-- and deploying the graph weighting and search functions.
--
-- SELECT "Data".refresh_graph_weights(TRUE);
--
-- Alternatively, to populate only Graph B:
--
-- REFRESH MATERIALIZED VIEW
--     "Data".graph_edges_materialized;
--
-- ANALYZE "Data".graph_edges_materialized;
--
-- ============================================================
-- END OF SCHEMA
-- ============================================================
