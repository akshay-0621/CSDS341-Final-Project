"""Deploy or remove Step 4D without changing Step 3D caches or graph views."""
import argparse
import os
from pathlib import Path
import psycopg
from dotenv import load_dotenv

BACKEND = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rollback', action='store_true')
    args = parser.parse_args()
    load_dotenv(BACKEND / '.env')
    url = os.environ.get('DATABASE_URL')
    if not url:
        raise SystemExit('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url) as conn, conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute('SELECT pg_database_size(current_database())')
        before = cur.fetchone()[0]
        print(f'Database before: {before/1024**2:.2f} MiB', flush=True)
        if args.rollback:
            cur.execute((BACKEND/'sql/rollback_schema_adjustment.sql').read_text(), prepare=False)
        else:
            cur.execute('''SELECT to_regprocedure('"Data".find_nearest_neighbors(text,text,integer,text,integer,text,text)'),
                                  to_regprocedure('"Data".graph_effective_weight(text,text,text,text,double precision,text)')''')
            if any(x is None for x in cur.fetchone()):
                raise RuntimeError('Step 3D functions must be deployed first')
            for name in ('schema_adjustment.sql','find_nearest_neighbors_adjusted.sql'):
                print('Deploying', name, flush=True)
                cur.execute((BACKEND/'sql'/name).read_text(), prepare=False)
            from test_schema_adjustment import test_matrix
            test_matrix(cur)
        cur.execute('SELECT pg_database_size(current_database())')
        print(f'Database size during transaction: {cur.fetchone()[0]/1024**2:.2f} MiB')
    print('Step 4D rollback committed.' if args.rollback else 'Step 4D deployment committed successfully.')

if __name__ == '__main__':
    main()
