"""Deploy Step 5D, or restore the shipped Step 4D search definition."""
import argparse
import os
from pathlib import Path
import psycopg
from dotenv import load_dotenv
from test_neighborhood_adjustment import test_rules,test_connectivity_samples
BACKEND=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--rollback',action='store_true'); args=p.parse_args()
    load_dotenv(BACKEND/'.env'); url=os.environ.get('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url) as conn, conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute('SELECT pg_database_size(current_database())'); print(f'Database before: {cur.fetchone()[0]/1024**2:.2f} MiB',flush=True)
        if args.rollback:
            cur.execute((BACKEND/'sql/rollback_neighborhood_adjustment.sql').read_text(),prepare=False)
        else:
            cur.execute('''SELECT to_regprocedure('"Data".find_nearest_neighbors(text,text,integer,text,integer,text,text,text)'),
                to_regprocedure('"Data".graph_schema_adjustments(text)'),to_regprocedure('"Data".graph_adjust_weight(double precision,double precision)'),
                to_regclass('"Data".graph_weight_degrees')''')
            if any(x is None for x in cur.fetchone()): raise RuntimeError('Deploy Steps 3D and 4D first')
            cur.execute('SELECT pg_advisory_xact_lock_shared(341,3)')
            cur.execute('''LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO", "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE''')
            cur.execute('SELECT EXISTS (SELECT 1 FROM "Data".graph_weight_status WHERE singleton AND ready)')
            if not cur.fetchone()[0]: raise RuntimeError('Refresh graph weights before deploying Step 5D')
            for name in ('neighborhood_adjustment.sql','find_nearest_neighbors_neighborhood.sql'):
                print('Deploying',name,flush=True); cur.execute((BACKEND/'sql'/name).read_text(),prepare=False)
            test_rules(cur); test_connectivity_samples(cur)
        cur.execute('SELECT pg_database_size(current_database())'); print(f'Database size during transaction: {cur.fetchone()[0]/1024**2:.2f} MiB',flush=True)
    print('Step 5D rollback committed.' if args.rollback else 'Step 5D deployment committed successfully.')

if __name__=='__main__': main()
