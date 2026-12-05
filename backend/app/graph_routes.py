
from fastapi import APIRouter, HTTPException, Query
from sqlalchemy import text
from app.database import engine

router = APIRouter(prefix="/api/graph", tags=["Graph Explorer"])


@router.get("/reachable")
def reachable_entities(
    start_id: str = Query(...),
    start_type: str = Query(...),
    max_hops: int = Query(2, ge=0, le=10),
    target_type: str | None = Query(None),
    graph_method: str = Query("A", pattern="^[AB]$"),
):
    """
    BFS traversal: find all entities reachable within max_hops.
    Target filtering is performed by the PostgreSQL function
    after traversal, not during traversal.
    """

    query = text("""
        SELECT *
        FROM "Data".find_reachable_entities(
            CAST(:start_id AS text),
            CAST(:start_type AS text),
            CAST(:max_hops AS integer),
            CAST(:target_type AS text),
            CAST(:graph_method AS text)
        )
        ORDER BY
            hops,
            entity_type COLLATE "C",
            entity_id COLLATE "C"
    """)

    try:
        with engine.connect() as connection:
            result = connection.execute(
                query,
                {
                    "start_id": start_id,
                    "start_type": start_type.lower(),
                    "max_hops": max_hops,
                    "target_type": target_type.lower() if target_type else None,
                    "graph_method": graph_method,
                },
            )

            rows = [dict(row._mapping) for row in result]

        return {
            "start_id": start_id,
            "start_type": start_type.lower(),
            "max_hops": max_hops,
            "target_type": target_type,
            "graph_method": graph_method,
            "count": len(rows),
            "results": rows,
        }

    except Exception as error:
        raise HTTPException(
            status_code=500,
            detail=f"BFS query failed: {str(error)}",
        )
