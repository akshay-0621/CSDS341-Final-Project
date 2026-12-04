"""Deploy/refresh Step 3D from VS Code. Existing six-argument function preserved."""
import argparse
import os
from pathlib import Path
import psycopg
from dotenv import load_dotenv

BACKEND = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rollback', action='store_true', help='Remove only Step 3D database objects')
    parser.add_argument('--refresh-only', action='store_true', help='Refresh already deployed caches without reinstalling definitions')
    parser.add_argument('--refresh-graph', action='store_true', help='Refresh materialized graph before checking A/B parity')
    args = parser.parse_args()
    if args.rollback and (args.refresh_only or args.refresh_graph):
        parser.error('--rollback cannot be combined with refresh options')
    load_dotenv(BACKEND / '.env')
    url = os.environ.get('DATABASE_URL')
    if not url:
        raise SystemExit('DATABASE_URL missing from backend/.env')
    # Everything commits together, or rolls back on any error.
    with psycopg.connect(url) as conn:
        with conn.cursor() as cur:
            # Allow expensive graph validation and weight calculations.
            cur.execute("SET LOCAL statement_timeout = '15min'")

            cur.execute('SELECT pg_database_size(current_database())')
            before = cur.fetchone()[0]
            print(f'Database before: {before/1024**2:.2f} MiB', flush=True)
            if args.rollback:
                cur.execute((BACKEND / 'sql' / 'rollback_graph_weights.sql').read_text(), prepare=False)
                print('Step 3D objects removed; committing rollback migration.')
                return
            if not args.refresh_only:
                for name in ('graph_weights.sql', 'find_nearest_neighbors_weighted.sql'):
                    print(f'Deploying {name}', flush=True)
                    cur.execute((BACKEND / 'sql' / name).read_text(), prepare=False)
            print('Checking graph parity and rebuilding derived statistics...', flush=True)
            cur.execute('SELECT "Data".refresh_graph_weights(%s)', (args.refresh_graph,))
            cur.execute('SELECT ready,refreshed_at,edge_count FROM "Data".graph_weight_status')
            print('Cache status:', cur.fetchone())
            cur.execute('''SELECT c.relname, pg_total_relation_size(c.oid)
                           FROM pg_class c JOIN pg_namespace n ON n.oid=c.relnamespace
                           WHERE n.nspname='Data' AND c.relname IN
                           ('graph_weight_degrees','graph_weight_percentiles','graph_weight_status') ORDER BY c.relname''')
            sizes = cur.fetchall()
            for name, size in sizes:
                print(f'{name}: {size/1024**2:.2f} MiB (including indexes/TOAST)')
            print(f'Total new cache storage: {sum(s for _,s in sizes)/1024**2:.2f} MiB')
            cur.execute('SELECT pg_database_size(current_database())')
            print(f'Database size during transaction: {cur.fetchone()[0]/1024**2:.2f} MiB')
        # connection context commits here
    print('Deployment/refresh committed successfully.')

if __name__ == '__main__':
    main()
