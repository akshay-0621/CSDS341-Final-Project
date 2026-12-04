import logging
from app.graph_routes import router as graph_router

from fastapi import FastAPI, HTTPException, Query
from fastapi.middleware.cors import CORSMiddleware
from sqlalchemy import text
from sqlalchemy.exc import SQLAlchemyError

from app.database import engine

logger = logging.getLogger(__name__)

app = FastAPI(
    title="Protein Relationship Analyzer API",
    description="API for exploring protein, gene, disease, domain and GO data.",
    version="1.1.0",
    
)
app.include_router(graph_router)

app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:5173",
        "http://127.0.0.1:5173",
        "http://localhost:3000",
    ],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

TABLES = {
    "proteins": '"Data"."Protein"',
    "genes": '"Data"."Gene"',
    "diseases": '"Data"."Disease"',
    "domains": '"Data"."Domain"',
    "go-terms": '"Data"."GO_Term"',
    "interactions": '"Data"."Interaction"',
    "gene-diseases": '"Data"."Gene_Disease"',
    "protein-domains": '"Data"."Protein_Domain"',
    "protein-go": '"Data"."Protein_GO"',
    "protein-genes": '"Data"."Protein_Gene"',
    "domain-go": '"Data"."Domain_GO"',
}

DATASET_TABLES = {
    "Proteins": '"Data"."Protein"',
    "Genes": '"Data"."Gene"',
    "Domains": '"Data"."Domain"',
    "GO terms": '"Data"."GO_Term"',
    "Diseases": '"Data"."Disease"',
    "Interactions": '"Data"."Interaction"',
    "Protein-gene links": '"Data"."Protein_Gene"',
    "Protein-domain links": '"Data"."Protein_Domain"',
    "Protein-GO links": '"Data"."Protein_GO"',
    "Gene-disease links": '"Data"."Gene_Disease"',
    "Domain-GO links": '"Data"."Domain_GO"',
}


def _record_page(total: int, limit: int, offset: int, data: list[dict]) -> dict:
    return {
        "total_records": total,
        "limit": limit,
        "offset": offset,
        "records_returned": len(data),
        "data": data,
    }


def _protein_filter_sql() -> str:
    return """
        (:accession IS NULL OR p.protein_id ILIKE :accession)
        AND (:name IS NULL OR p.protein_name ILIKE :name OR p.entry_name ILIKE :name)
        AND (
            :gene IS NULL
            OR p.primary_gene_id ILIKE :gene
            OR EXISTS (
                SELECT 1
                FROM "Data"."Protein_Gene" pg_filter
                JOIN "Data"."Gene" g_filter
                  ON g_filter.ensembl_gene_id = pg_filter.ensembl_gene_id
                WHERE pg_filter.protein_id = p.protein_id
                  AND (
                    g_filter.gene_name ILIKE :gene
                    OR g_filter.ensembl_gene_id ILIKE :gene
                  )
            )
            OR EXISTS (
                SELECT 1
                FROM "Data"."Gene" g_primary
                WHERE g_primary.ensembl_gene_id = p.primary_gene_id
                  AND g_primary.gene_name ILIKE :gene
            )
        )
    """


@app.get("/")
def home():
    return {"message": "Protein Relationship Analyzer API is running!"}


@app.get("/api/health")
def health():
    try:
        with engine.connect() as connection:
            connection.execute(text("SELECT 1"))
        return {"status": "connected", "database": "Supabase"}
    except SQLAlchemyError:
        logger.exception("Database health check failed")
        raise HTTPException(status_code=503, detail="Database connection failed") from None


@app.get("/api/tables")
def get_tables():
    return {"tables": list(TABLES.keys()), "total": len(TABLES)}


@app.get("/api/dashboard/stats")
def dashboard_stats():
    try:
        with engine.connect() as connection:
            dataset_counts = connection.execute(
                text(
                    """
                    SELECT 'Proteins' AS dataset, COUNT(*) AS records FROM "Data"."Protein"
                    UNION ALL SELECT 'Genes', COUNT(*) FROM "Data"."Gene"
                    UNION ALL SELECT 'Domains', COUNT(*) FROM "Data"."Domain"
                    UNION ALL SELECT 'GO terms', COUNT(*) FROM "Data"."GO_Term"
                    UNION ALL SELECT 'Diseases', COUNT(*) FROM "Data"."Disease"
                    UNION ALL SELECT 'Interactions', COUNT(*) FROM "Data"."Interaction"
                    UNION ALL SELECT 'Protein-gene links', COUNT(*) FROM "Data"."Protein_Gene"
                    UNION ALL SELECT 'Protein-domain links', COUNT(*) FROM "Data"."Protein_Domain"
                    UNION ALL SELECT 'Protein-GO links', COUNT(*) FROM "Data"."Protein_GO"
                    UNION ALL SELECT 'Gene-disease links', COUNT(*) FROM "Data"."Gene_Disease"
                    UNION ALL SELECT 'Domain-GO links', COUNT(*) FROM "Data"."Domain_GO"
                    """
                )
            ).mappings().all()
            interacting_proteins = connection.execute(
                text(
                    """
                    SELECT COUNT(*)
                    FROM (
                        SELECT protein1 AS protein_id FROM "Data"."Interaction"
                        UNION
                        SELECT protein2 AS protein_id FROM "Data"."Interaction"
                    ) participants
                    """
                )
            ).scalar_one()
            representative_proteins = connection.execute(
                text(
                    """
                    SELECT p.protein_id, p.entry_name, p.protein_name, p.length,
                           g.gene_name
                    FROM "Data"."Protein" p
                    LEFT JOIN "Data"."Gene" g
                      ON g.ensembl_gene_id = p.primary_gene_id
                    ORDER BY p.protein_id
                    LIMIT 6
                    """
                )
            ).mappings().all()

        counts = {row["dataset"]: row["records"] for row in dataset_counts}
        return {
            "total_proteins": counts["Proteins"],
            "total_features": None,
            "total_domains": counts["Domains"],
            "interacting_proteins": interacting_proteins,
            "representative_proteins": [
                dict(row) for row in representative_proteins
            ],
            "datasets": [
                {"name": row["dataset"], "records": row["records"]}
                for row in dataset_counts
            ],
            "capabilities": {
                "protein_features": False,
                "organism": False,
                "subcellular_location": False,
            },
        }
    except SQLAlchemyError:
        logger.exception("Dashboard statistics query failed")
        raise HTTPException(status_code=500, detail="Could not load database statistics") from None


@app.get("/api/proteins/search")
def search_proteins(
    accession: str | None = Query(default=None, max_length=100),
    gene: str | None = Query(default=None, max_length=200),
    name: str | None = Query(default=None, max_length=300),
    organism: str | None = Query(default=None, max_length=200),
    limit: int = Query(default=25, ge=1, le=100),
    offset: int = Query(default=0, ge=0),
):
    if organism and organism.strip():
        raise HTTPException(
            status_code=422,
            detail="Organism filtering is unavailable: organism data is not stored in the Data schema.",
        )
    params = {
        "accession": f"%{accession.strip()}%" if accession and accession.strip() else None,
        "gene": f"%{gene.strip()}%" if gene and gene.strip() else None,
        "name": f"%{name.strip()}%" if name and name.strip() else None,
        "limit": limit,
        "offset": offset,
    }
    filter_sql = _protein_filter_sql()
    try:
        with engine.connect() as connection:
            total = connection.execute(
                text(f'SELECT COUNT(*) FROM "Data"."Protein" p WHERE {filter_sql}'),
                params,
            ).scalar_one()
            rows = connection.execute(
                text(
                    f"""
                    SELECT
                        p.protein_id,
                        p.entry_name,
                        p.protein_name,
                        p.protein_existence,
                        p.length,
                        p.molecular_weight,
                        p.crc64,
                        p.primary_gene_id,
                        COALESCE(primary_gene.gene_name, linked_gene.gene_name) AS gene_name,
                        annotations.go_terms AS function,
                        NULL::text AS organism,
                        NULL::text AS subcellular_location
                    FROM "Data"."Protein" p
                    LEFT JOIN "Data"."Gene" primary_gene
                      ON primary_gene.ensembl_gene_id = p.primary_gene_id
                    LEFT JOIN LATERAL (
                        SELECT string_agg(DISTINCT g.gene_name, ', ' ORDER BY g.gene_name) AS gene_name
                        FROM "Data"."Protein_Gene" pg
                        JOIN "Data"."Gene" g ON g.ensembl_gene_id = pg.ensembl_gene_id
                        WHERE pg.protein_id = p.protein_id
                    ) linked_gene ON TRUE
                    LEFT JOIN LATERAL (
                        SELECT string_agg(terms.go_name, '; ' ORDER BY terms.go_name) AS go_terms
                        FROM (
                            SELECT DISTINCT go.go_name
                            FROM "Data"."Protein_GO" pgo
                            JOIN "Data"."GO_Term" go ON go.go_id = pgo.go_id
                            WHERE pgo.protein_id = p.protein_id
                            ORDER BY go.go_name
                            LIMIT 6
                        ) terms
                    ) annotations ON TRUE
                    WHERE {filter_sql}
                    ORDER BY p.protein_id
                    LIMIT :limit OFFSET :offset
                    """
                ),
                params,
            ).mappings().all()
        return _record_page(total, limit, offset, [dict(row) for row in rows])
    except SQLAlchemyError:
        logger.exception("Protein search failed")
        raise HTTPException(status_code=500, detail="Could not search proteins") from None


@app.get("/api/proteins")
def get_proteins(
    limit: int = Query(default=25, ge=1, le=100),
    offset: int = Query(default=0, ge=0),
):
    return search_proteins(
        accession=None,
        gene=None,
        name=None,
        organism=None,
        limit=limit,
        offset=offset,
    )


@app.get("/api/proteins/{accession}/features")
def get_protein_features(accession: str):
    try:
        with engine.connect() as connection:
            exists = connection.execute(
                text('SELECT 1 FROM "Data"."Protein" WHERE protein_id = :accession'),
                {"accession": accession},
            ).first()
        if not exists:
            raise HTTPException(status_code=404, detail="Protein not found")
    except SQLAlchemyError:
        logger.exception("Protein feature availability lookup failed")
        raise HTTPException(status_code=500, detail="Could not check protein records") from None
    return {
        "available": False,
        "message": "Protein feature records are not loaded into the Data schema.",
        "data": [],
    }


@app.get("/api/proteins/{accession}/domains")
def get_protein_domains(accession: str):
    try:
        with engine.connect() as connection:
            exists = connection.execute(
                text('SELECT 1 FROM "Data"."Protein" WHERE protein_id = :accession'),
                {"accession": accession},
            ).first()
            if not exists:
                raise HTTPException(status_code=404, detail="Protein not found")
            rows = connection.execute(
                text(
                    """
                    SELECT d.domain_id, d.domain_name, d.short_name, d.domain_type,
                           d.description, d.protein_count
                    FROM "Data"."Protein_Domain" pd
                    JOIN "Data"."Domain" d ON d.domain_id = pd.domain_id
                    WHERE pd.protein_id = :accession
                    ORDER BY d.domain_id
                    """
                ),
                {"accession": accession},
            ).mappings().all()
        return {"data": [dict(row) for row in rows], "total_records": len(rows)}
    except HTTPException:
        raise
    except SQLAlchemyError:
        logger.exception("Protein domain lookup failed")
        raise HTTPException(status_code=500, detail="Could not load protein domains") from None


@app.get("/api/proteins/{accession}/interactions")
def get_protein_interactions(
    accession: str,
    limit: int = Query(default=25, ge=1, le=100),
    offset: int = Query(default=0, ge=0),
):
    try:
        with engine.connect() as connection:
            exists = connection.execute(
                text('SELECT 1 FROM "Data"."Protein" WHERE protein_id = :accession'),
                {"accession": accession},
            ).first()
            if not exists:
                raise HTTPException(status_code=404, detail="Protein not found")
            total = connection.execute(
                text(
                    """
                    SELECT COUNT(*) FROM "Data"."Interaction"
                    WHERE protein1 = :accession OR protein2 = :accession
                    """
                ),
                {"accession": accession},
            ).scalar_one()
            rows = connection.execute(
                text(
                    """
                    SELECT
                        other.protein_id,
                        other.entry_name,
                        other.protein_name,
                        interaction.combined_score,
                        CASE WHEN interaction.protein1 = :accession
                             THEN interaction.protein2 ELSE interaction.protein1 END AS related_accession
                    FROM "Data"."Interaction" interaction
                    JOIN "Data"."Protein" other
                      ON other.protein_id = CASE
                          WHEN interaction.protein1 = :accession THEN interaction.protein2
                          ELSE interaction.protein1
                      END
                    WHERE interaction.protein1 = :accession OR interaction.protein2 = :accession
                    ORDER BY interaction.combined_score DESC, other.protein_id
                    LIMIT :limit OFFSET :offset
                    """
                ),
                {"accession": accession, "limit": limit, "offset": offset},
            ).mappings().all()
        return _record_page(total, limit, offset, [dict(row) for row in rows])
    except HTTPException:
        raise
    except SQLAlchemyError:
        logger.exception("Protein interaction lookup failed")
        raise HTTPException(status_code=500, detail="Could not load protein interactions") from None


@app.get("/api/proteins/{accession}")
def get_protein(accession: str):
    try:
        with engine.connect() as connection:
            protein = connection.execute(
                text(
                    """
                    SELECT p.protein_id, p.entry_name, p.protein_name,
                           p.protein_existence, p.sequence, p.length,
                           p.molecular_weight, p.crc64, p.primary_gene_id,
                           primary_gene.gene_name
                    FROM "Data"."Protein" p
                    LEFT JOIN "Data"."Gene" primary_gene
                      ON primary_gene.ensembl_gene_id = p.primary_gene_id
                    WHERE p.protein_id = :accession
                    """
                ),
                {"accession": accession},
            ).mappings().first()
            if not protein:
                raise HTTPException(status_code=404, detail="Protein not found")

            genes = connection.execute(
                text(
                    """
                    SELECT DISTINCT g.ensembl_gene_id, g.gene_name, g.description,
                                    g.gene_type, g.chromosome
                    FROM "Data"."Gene" g
                    WHERE g.ensembl_gene_id = :primary_gene_id
                       OR g.ensembl_gene_id IN (
                            SELECT pg.ensembl_gene_id
                            FROM "Data"."Protein_Gene" pg
                            WHERE pg.protein_id = :accession
                       )
                    ORDER BY g.gene_name
                    """
                ),
                {"primary_gene_id": protein["primary_gene_id"], "accession": accession},
            ).mappings().all()
            domains = connection.execute(
                text(
                    """
                    SELECT d.domain_id, d.domain_name, d.short_name, d.domain_type,
                           d.description, d.protein_count
                    FROM "Data"."Protein_Domain" pd
                    JOIN "Data"."Domain" d ON d.domain_id = pd.domain_id
                    WHERE pd.protein_id = :accession
                    ORDER BY d.domain_id
                    """
                ),
                {"accession": accession},
            ).mappings().all()
            go_terms = connection.execute(
                text(
                    """
                    SELECT DISTINCT go.go_id, go.go_name, go.go_category
                    FROM "Data"."Protein_GO" pgo
                    JOIN "Data"."GO_Term" go ON go.go_id = pgo.go_id
                    WHERE pgo.protein_id = :accession
                    ORDER BY go.go_category, go.go_name
                    """
                ),
                {"accession": accession},
            ).mappings().all()
            diseases = connection.execute(
                text(
                    """
                    SELECT DISTINCT d.disease_id, d.disease_name, d.description,
                                    gd.association_score, gd.evidence_count,
                                    g.ensembl_gene_id, g.gene_name
                    FROM (
                        SELECT p.primary_gene_id AS ensembl_gene_id
                        FROM "Data"."Protein" p
                        WHERE p.protein_id = :accession
                          AND p.primary_gene_id IS NOT NULL
                        UNION
                        SELECT pg.ensembl_gene_id
                        FROM "Data"."Protein_Gene" pg
                        WHERE pg.protein_id = :accession
                    ) protein_genes
                    JOIN "Data"."Gene" g
                      ON g.ensembl_gene_id = protein_genes.ensembl_gene_id
                    JOIN "Data"."Gene_Disease" gd ON gd.ensembl_gene_id = g.ensembl_gene_id
                    JOIN "Data"."Disease" d ON d.disease_id = gd.disease_id
                    ORDER BY gd.association_score DESC NULLS LAST, d.disease_name
                    """
                ),
                {"accession": accession},
            ).mappings().all()
        return {
            "protein": dict(protein),
            "genes": [dict(row) for row in genes],
            "domains": [dict(row) for row in domains],
            "go_terms": [dict(row) for row in go_terms],
            "diseases": [dict(row) for row in diseases],
            "capabilities": {
                "sequence": protein["sequence"] is not None,
                "protein_features": False,
                "organism": False,
                "subcellular_location": False,
            },
        }
    except HTTPException:
        raise
    except SQLAlchemyError:
        logger.exception("Protein detail lookup failed")
        raise HTTPException(status_code=500, detail="Could not load protein details") from None


@app.get("/api/domains/{interpro_id}/proteins")
def get_domain_proteins(
    interpro_id: str,
    limit: int = Query(default=25, ge=1, le=100),
    offset: int = Query(default=0, ge=0),
):
    try:
        with engine.connect() as connection:
            domain = connection.execute(
                text(
                    """
                    SELECT domain_id, domain_name, short_name, domain_type,
                           description, protein_count
                    FROM "Data"."Domain"
                    WHERE domain_id = :interpro_id
                    """
                ),
                {"interpro_id": interpro_id},
            ).mappings().first()
            if not domain:
                raise HTTPException(status_code=404, detail="Domain not found")
            total = connection.execute(
                text('SELECT COUNT(*) FROM "Data"."Protein_Domain" WHERE domain_id = :interpro_id'),
                {"interpro_id": interpro_id},
            ).scalar_one()
            rows = connection.execute(
                text(
                    """
                    SELECT p.protein_id, p.entry_name, p.protein_name, p.length,
                           p.primary_gene_id, g.gene_name
                    FROM "Data"."Protein_Domain" pd
                    JOIN "Data"."Protein" p ON p.protein_id = pd.protein_id
                    LEFT JOIN "Data"."Gene" g ON g.ensembl_gene_id = p.primary_gene_id
                    WHERE pd.domain_id = :interpro_id
                    ORDER BY p.protein_id
                    LIMIT :limit OFFSET :offset
                    """
                ),
                {"interpro_id": interpro_id, "limit": limit, "offset": offset},
            ).mappings().all()
        return {
            "domain": dict(domain),
            **_record_page(total, limit, offset, [dict(row) for row in rows]),
        }
    except HTTPException:
        raise
    except SQLAlchemyError:
        logger.exception("Domain protein lookup failed")
        raise HTTPException(status_code=500, detail="Could not load associated proteins") from None


@app.get("/api/domains")
def get_domains(
    q: str | None = Query(default=None, max_length=300),
    interpro_id: str | None = Query(default=None, max_length=100),
    name: str | None = Query(default=None, max_length=300),
    limit: int = Query(default=25, ge=1, le=100),
    offset: int = Query(default=0, ge=0),
):
    search = f"%{q.strip()}%" if q and q.strip() else None
    id_search = f"%{interpro_id.strip()}%" if interpro_id and interpro_id.strip() else None
    name_search = f"%{name.strip()}%" if name and name.strip() else None
    where_sql = """
        (:search IS NULL OR domain_id ILIKE :search OR domain_name ILIKE :search
         OR short_name ILIKE :search)
        AND (:id_search IS NULL OR domain_id ILIKE :id_search)
        AND (:name_search IS NULL OR domain_name ILIKE :name_search OR short_name ILIKE :name_search)
    """
    params = {
        "search": search,
        "id_search": id_search,
        "name_search": name_search,
        "limit": limit,
        "offset": offset,
    }
    try:
        with engine.connect() as connection:
            total = connection.execute(
                text(f'SELECT COUNT(*) FROM "Data"."Domain" WHERE {where_sql}'),
                params,
            ).scalar_one()
            rows = connection.execute(
                text(
                    f"""
                    SELECT domain_id, domain_name, short_name, domain_type,
                           description, protein_count
                    FROM "Data"."Domain"
                    WHERE {where_sql}
                    ORDER BY domain_id
                    LIMIT :limit OFFSET :offset
                    """
                ),
                params,
            ).mappings().all()
        return _record_page(total, limit, offset, [dict(row) for row in rows])
    except SQLAlchemyError:
        logger.exception("Domain search failed")
        raise HTTPException(status_code=500, detail="Could not search domains") from None


@app.get("/api/search")
def global_search(
    q: str = Query(min_length=1, max_length=200),
    limit: int = Query(default=6, ge=1, le=10),
):
    search = f"%{q.strip()}%"
    try:
        with engine.connect() as connection:
            proteins = connection.execute(
                text(
                    """
                    SELECT protein_id, entry_name, protein_name
                    FROM "Data"."Protein"
                    WHERE protein_id ILIKE :q OR entry_name ILIKE :q OR protein_name ILIKE :q
                    ORDER BY protein_id
                    LIMIT :limit
                    """
                ),
                {"q": search, "limit": limit},
            ).mappings().all()
            domains = connection.execute(
                text(
                    """
                    SELECT domain_id, domain_name, short_name
                    FROM "Data"."Domain"
                    WHERE domain_id ILIKE :q OR domain_name ILIKE :q OR short_name ILIKE :q
                    ORDER BY domain_id
                    LIMIT :limit
                    """
                ),
                {"q": search, "limit": limit},
            ).mappings().all()
            genes = connection.execute(
                text(
                    """
                    SELECT ensembl_gene_id, gene_name, description
                    FROM "Data"."Gene"
                    WHERE ensembl_gene_id ILIKE :q OR gene_name ILIKE :q
                    ORDER BY ensembl_gene_id
                    LIMIT :limit
                    """
                ),
                {"q": search, "limit": limit},
            ).mappings().all()
            diseases = connection.execute(
                text(
                    """
                    SELECT disease_id, disease_name, description
                    FROM "Data"."Disease"
                    WHERE disease_id ILIKE :q OR disease_name ILIKE :q
                    ORDER BY disease_id
                    LIMIT :limit
                    """
                ),
                {"q": search, "limit": limit},
            ).mappings().all()
            go_terms = connection.execute(
                text(
                    """
                    SELECT go_id, go_name, go_category
                    FROM "Data"."GO_Term"
                    WHERE go_id ILIKE :q OR go_name ILIKE :q
                    ORDER BY go_id
                    LIMIT :limit
                    """
                ),
                {"q": search, "limit": limit},
            ).mappings().all()
        return {
            "query": q,
            "proteins": [dict(row) for row in proteins],
            "domains": [dict(row) for row in domains],
            "genes": [dict(row) for row in genes],
            "diseases": [dict(row) for row in diseases],
            "go_terms": [dict(row) for row in go_terms],
        }
    except SQLAlchemyError:
        logger.exception("Global search failed")
        raise HTTPException(status_code=500, detail="Could not search the database") from None


@app.get("/api/{resource}")
def get_records(
    resource: str,
    limit: int = Query(default=50, ge=1, le=500),
    offset: int = Query(default=0, ge=0),
):
    if resource not in TABLES:
        raise HTTPException(status_code=404, detail="Table not found")
    table = TABLES[resource]
    try:
        with engine.connect() as connection:
            records = connection.execute(
                text(f"SELECT * FROM {table} LIMIT :limit OFFSET :offset"),
                {"limit": limit, "offset": offset},
            ).mappings().all()
            total = connection.execute(text(f"SELECT COUNT(*) FROM {table}")).scalar_one()
        return {
            "table": resource,
            **_record_page(total, limit, offset, [dict(row) for row in records]),
        }
    except SQLAlchemyError:
        logger.exception("Generic table query failed for resource %s", resource)
        raise HTTPException(status_code=500, detail="Could not retrieve table records") from None
