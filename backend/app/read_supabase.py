
import argparse
import json

from sqlalchemy import text
from app.database import engine


# Tables in the custom Supabase Data schema
TABLES = {
    "proteins": '"Data"."Protein"',
    "genes": '"Data"."Gene"',
    "diseases": '"Data"."Disease"',
    "domains": '"Data"."Domain"',
    "go_terms": '"Data"."GO_Term"',
    "interactions": '"Data"."Interaction"',
    "gene_diseases": '"Data"."Gene_Disease"',
    "protein_domains": '"Data"."Protein_Domain"',
    "protein_go": '"Data"."Protein_GO"',
    "protein_genes": '"Data"."Protein_Gene"',
    "domain_go": '"Data"."Domain_GO"',
}


def read_data(table_name, limit=5, offset=0):

    if table_name not in TABLES:
        print("Invalid table name.")
        print("Available tables:", ", ".join(TABLES.keys()))
        return

    table = TABLES[table_name]

    try:
        with engine.connect() as connection:

            # Count total records
            count_query = text(
                f"SELECT COUNT(*) FROM {table}"
            )

            total = connection.execute(
                count_query
            ).scalar_one()

            # Retrieve records
            data_query = text(
                f"SELECT * FROM {table} LIMIT :limit OFFSET :offset"
            )

            result = connection.execute(
                data_query,
                {
                    "limit": limit,
                    "offset": offset
                }
            )

            records = [
                dict(row)
                for row in result.mappings().all()
            ]

            print("\n===================================")
            print("SUPABASE DATA RETRIEVAL SUCCESSFUL")
            print("===================================")

            print(f"Schema: Data")
            print(f"Table: {table_name}")
            print(f"Total records: {total}")
            print(f"Records retrieved: {len(records)}")
            print(f"Offset: {offset}")

            print("\nRETRIEVED DATA:\n")

            print(
                json.dumps(
                    records,
                    indent=4,
                    default=str
                )
            )

    except Exception as error:
        print("\nDATABASE ERROR:")
        print(error)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Read data from the Supabase Data schema"
    )

    parser.add_argument(
        "--table",
        default="proteins",
        choices=TABLES.keys(),
        help="Database table to retrieve"
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=5,
        help="Number of records to retrieve"
    )

    parser.add_argument(
        "--offset",
        type=int,
        default=0,
        help="Number of records to skip"
    )

    args = parser.parse_args()

    if args.limit < 1 or args.limit > 500 or args.offset < 0:
        parser.error("Limit must be 1-500 and offset must be nonnegative.")

    read_data(
        table_name=args.table,
        limit=args.limit,
        offset=args.offset
    )
