"""Deploy or roll back only connecting-path search, from backend/.env."""
import argparse,os
from pathlib import Path
from app.graph_connecting_paths import QUERY
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rollback',action='store_true');args=p.parse_args()
    import psycopg
    from psycopg.rows import dict_row
    from dotenv import load_dotenv
    load_dotenv(ROOT/'.env');url=os.getenv('DATABASE_URL')
    if not url:raise SystemExit('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url,row_factory=dict_row) as conn,conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute((ROOT/'sql'/('rollback_connecting_paths.sql' if args.rollback else 'find_connecting_paths.sql')).read_text(),prepare=False)
        if not args.rollback:
            cur.execute('SELECT protein_id::text AS p,domain_id::text AS d FROM "Data"."Protein_Domain" ORDER BY protein_id,domain_id LIMIT 1');r=cur.fetchone()
            if not r:raise RuntimeError('Protein_Domain empty')
            cur.execute(QUERY,(r['p'],'protein',r['d'],'domain',5,1,'A','original','none'));rows=cur.fetchall()
            assert len(rows)==1 and rows[0]['score']==1 and rows[0]['hops']==1 and rows[0]['path'][0]['target_id']==r['d']
            print('Direct canonical relationship smoke test: PASS')
    print('Connecting-path rollback committed.' if args.rollback else 'Step 8 connecting-path deployment committed.')
if __name__=='__main__':main()
