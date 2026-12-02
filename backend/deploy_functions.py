import os
import psycopg

from pathlib import Path
from dotenv import load_dotenv

BASE_DIR = Path(__file__).resolve().parent

load_dotenv(BASE_DIR / ".env")

SQL_FILE = BASE_DIR / "sql" / "find_nearest_neighbors.sql"

sql = SQL_FILE.read_text(encoding="utf-8")

with psycopg.connect(os.environ["DATABASE_URL"]) as conn:

    with conn.cursor() as cursor:

        print("Connected to Supabase.")

        cursor.execute(sql)

    conn.commit()

print("Graph search function deployed successfully!")