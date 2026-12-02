
from app.database import engine
from sqlalchemy import text

def inspect_database():
    try:
        with engine.connect() as connection:
            print("\nDATABASE CONNECTION SUCCESSFUL!\n")

            query = text("""
                SELECT table_name, column_name, data_type
                FROM information_schema.columns
                WHERE table_schema = 'uniprot'
                ORDER BY table_name, ordinal_position;
            """)

            results = connection.execute(query)

            current_table = None

            for row in results:
                table, column, data_type = row

                if table != current_table:
                    current_table = table
                    print(f"\n--- {table} ---")

                print(f"  {column}: {data_type}")

    except Exception as e:
        print("Error:", e)


if __name__ == "__main__":
    inspect_database()
