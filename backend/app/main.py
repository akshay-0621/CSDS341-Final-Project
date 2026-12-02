
from fastapi import FastAPI, HTTPException, Query
from fastapi.middleware.cors import CORSMiddleware
from sqlalchemy import text
from app.database import engine

app = FastAPI(
    title="Protein Relationship Analyzer API",
    description="API for retrieving protein, gene, disease, domain and GO data.",
    version="1.0.0"
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:5173",
        "http://localhost:3000"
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


@app.get("/")
def home():
    return {
        "message": "Protein Relationship Analyzer API is running!"
    }


@app.get("/api/health")
def health():
    try:
        with engine.connect() as connection:
            connection.execute(text("SELECT 1"))

        return {
            "status": "connected",
            "database": "Supabase"
        }

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/tables")
def get_tables():
    return {
        "tables": list(TABLES.keys()),
        "total": len(TABLES)
    }


@app.get("/api/{resource}")
def get_records(
    resource: str,
    limit: int = Query(default=50, ge=1, le=500),
    offset: int = Query(default=0, ge=0)
):
    if resource not in TABLES:
        raise HTTPException(status_code=404, detail="Table not found")

    table = TABLES[resource]

    try:
        with engine.connect() as connection:
            result = connection.execute(
                text(f"SELECT * FROM {table} LIMIT :limit OFFSET :offset"),
                {"limit": limit, "offset": offset}
            )

            records = [dict(row) for row in result.mappings().all()]

            total = connection.execute(
                text(f"SELECT COUNT(*) FROM {table}")
            ).scalar_one()

        return {
            "table": resource,
            "total_records": total,
            "limit": limit,
            "offset": offset,
            "records_returned": len(records),
            "data": records
        }

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
