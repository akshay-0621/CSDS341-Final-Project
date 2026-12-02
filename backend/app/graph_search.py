
import os
import psycopg

from pathlib import Path
from dotenv import load_dotenv
from psycopg.rows import dict_row

load_dotenv(
    Path(__file__).resolve().parents[1] / ".env"
)


def find_nearest_neighbors(
    start_id: str,
    start_type: str,
    n: int,
    target_type: str,
    max_hops: int = 8,
    graph_method: str = "B"
) -> list[dict]:

    with psycopg.connect(
        os.environ["DATABASE_URL"],
        row_factory=dict_row
    ) as conn:

        with conn.cursor() as cursor:

            cursor.execute("""
                SELECT *
                FROM "Data".find_nearest_neighbors(
                    %s, %s, %s, %s, %s, %s
                )
                ORDER BY rank;
            """, (
                start_id,
                start_type,
                n,
                target_type,
                max_hops,
                graph_method
            ))

            return cursor.fetchall()
