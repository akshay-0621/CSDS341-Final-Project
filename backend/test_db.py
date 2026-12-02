
from app.database import engine
from sqlalchemy import text

def inspect_database():
    try:
        with engine.connect() as connection:
            print("\nDATABASE CONNECTION SUCCESSFUL!")

            query = text("""
                SELECT table_schema, table_name
                FROM information_schema.tables
                WHERE table_type = 'BASE TABLE'
                  AND table_schema NOT IN (
                      'pg_catalog',
                      'information_schema'
                  )
                ORDER BY table_schema, table_name;
            """)

            results = connection.execute(query).fetchall()

            if not results:
                print("\nNo tables found.")
                return

            for schema, table in results:
                print(f"\n--- {schema}.{table} ---")

                columns_query = text("""
                    SELECT column_name, data_type
                    FROM information_schema.columns
                    WHERE table_schema = :schema
                      AND table_name = :table
                    ORDER BY ordinal_position;
                """)

                columns = connection.execute(
                    columns_query,
                    {"schema": schema, "table": table}
                ).fetchall()

                for column, data_type in columns:
                    print(f"  {column}: {data_type}")

    except Exception as e:
        print("\nDatabase inspection failed:", e)


if __name__ == "__main__":
    inspect_database()
