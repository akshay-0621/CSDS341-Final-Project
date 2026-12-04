"""Deploy or roll back Step 7 via DATABASE_URL in backend/.env."""
import argparse
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rollback',action='store_true');args=p.parse_args()
    import psycopg
    from psycopg.types.json import Jsonb
    from dotenv import load_dotenv
    load_dotenv(ROOT/'.env');url=os.getenv('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url) as conn,conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute('SELECT pg_database_size(current_database())');print(f'Database before: {cur.fetchone()[0]/1024**2:.2f} MiB')
        file='rollback_relationship_paths.sql' if args.rollback else 'find_relationship_paths.sql'
        cur.execute((ROOT/'sql'/file).read_text(),prepare=False)
        if not args.rollback:
            cur.execute('SELECT protein_id::text FROM "Data"."Protein_Gene" ORDER BY protein_id LIMIT 1')
            row=cur.fetchone()
            if row is None: raise RuntimeError('Protein_Gene is empty; cannot run smoke test')
            sid=row[0]
            cur.execute('SELECT ensembl_gene_id::text FROM "Data"."Protein_Gene" WHERE protein_id=%s',(sid,));expected={r[0] for r in cur.fetchall()}
            cur.execute('SELECT * FROM "Data".find_relationship_paths(%s,%s,%s,%s,%s,%s)',(sid,'protein',Jsonb([['protein_gene']]),'all','A',False))
            rows=cur.fetchall()
            if {r[0] for r in rows}!=expected or any(r[1]!='gene' or r[2]!=1 or len(r[3][0]['path'])!=1 for r in rows): raise RuntimeError('One-edge SQL smoke test failed')
            # Duplicate predicates are logically equivalent, but each must have a witness.
            cur.execute('SELECT * FROM "Data".find_relationship_paths(%s,%s,%s,%s,%s,%s)',(sid,'protein',Jsonb([['protein_gene'],['protein_gene']]),'all','A',False))
            rows=cur.fetchall()
            if {r[0] for r in rows}!=expected or any(r[2]!=2 or len(r[3])!=2 for r in rows): raise RuntimeError('AND smoke test failed')
            print('One-edge and AND SQL smoke tests: PASS')
        cur.execute('SELECT pg_database_size(current_database())');print(f'Database size during transaction: {cur.fetchone()[0]/1024**2:.2f} MiB')
    print('Step 7 rollback committed.' if args.rollback else 'Step 7 relationship-path deployment committed successfully.')

if __name__=='__main__':main()
