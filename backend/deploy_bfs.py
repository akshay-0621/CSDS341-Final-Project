"""Install/rollback only Step 6, through the existing DATABASE_URL."""
import argparse
import os
from pathlib import Path
import psycopg
from dotenv import load_dotenv

ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rollback',action='store_true'); args=p.parse_args()
    load_dotenv(ROOT/'.env')
    url=os.getenv('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url) as conn, conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute('SELECT pg_database_size(current_database())')
        print(f'Database before: {cur.fetchone()[0]/1024**2:.2f} MiB')
        if not args.rollback:
            cur.execute('''SELECT to_regclass('"Data".graph_edges_live'),to_regclass('"Data".graph_edges_materialized'),to_regclass('"Data".graph_weight_status')''')
            if any(x is None for x in cur.fetchone()): raise RuntimeError('Deploy graph representations and Step 3D first')
        file='rollback_bfs.sql' if args.rollback else 'find_reachable_entities.sql'
        cur.execute((ROOT/'sql'/file).read_text(),prepare=False)
        if not args.rollback:
            # Execute the function, not just CREATE FUNCTION (PL/pgSQL is lazily planned).
            cur.execute('SELECT protein_id::text FROM "Data"."Protein" ORDER BY protein_id LIMIT 1')
            row=cur.fetchone()
            if not row: raise RuntimeError('No proteins available for smoke test')
            cur.execute('SELECT * FROM "Data".find_reachable_entities(%s,%s,0,NULL,%s)',(row[0],'protein','A'))
            if cur.fetchall(): raise RuntimeError('Zero-hop BFS must exclude seed')
            cur.execute('SELECT * FROM "Data".find_reachable_entities(%s,%s,1,NULL,%s)',(row[0],'protein','A'))
            if any(r[2]!=1 or len(r[3])!=1 for r in cur.fetchall()): raise RuntimeError('One-hop smoke test failed')
            print('Zero-hop and one-hop SQL smoke tests: PASS')
        cur.execute('SELECT pg_database_size(current_database())')
        print(f'Database size during transaction: {cur.fetchone()[0]/1024**2:.2f} MiB')
    print('Step 6 rollback committed.' if args.rollback else 'Step 6 BFS deployment committed successfully.')

if __name__=='__main__': main()
