"""Validate all six combinations (A/B x three weighting modes) from VS Code."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
from time import perf_counter
import psycopg
from psycopg.rows import dict_row
from dotenv import load_dotenv

BACKEND = Path(__file__).resolve().parent
MODELS = {'original':'original__none', 'inverse-degree':'symmetric_mild__none',
          'normalized':'symmetric_mild__percentile_except_pg'}
# All correspond to queries in the Step 3C full benchmark (k=10, h=3).
CASES = [('protein','P31946','domain'), ('protein','P31946','protein'),
         ('gene','ENSG00000166913','disease'), ('protein','P31946','disease'),
         ('protein','P31946','go_term'), ('domain','IPR000308','protein'),
         ('disease','MONDO_0979350','gene'), ('go_term','GO:0008079','protein')]


def near(a,b):
    return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-14)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def validate_results(rows, source_type, source_id, target_type, n, hop_limit):
    check(len(rows)<=n, 'Too many results')
    seen=set()
    prev=None
    for i,row in enumerate(rows,1):
        check(row['rank']==i, 'Invalid rank')
        check(row['entity_type']==target_type, 'Wrong target type')
        node=(row['entity_type'],row['entity_id'])
        check(node!=(source_type,source_id) and node not in seen, 'Duplicate or starting result')
        seen.add(node)
        path=row['path'] if not isinstance(row['path'],str) else json.loads(row['path'])
        check(1<=row['hops']<=hop_limit and len(path)==row['hops'], 'Incorrect hop count')
        previous=(source_type,source_id)
        product=1.0
        for e in path:
            check((e['source_type'],e['source_id'])==previous,'Discontinuous path')
            previous=(e['target_type'],e['target_id'])
            weight=float(e['weight']); evidence=float(e['source_evidence'])
            check(0<=weight<=1 and 0<=evidence<=1,'Invalid weight or evidence')
            product*=weight
        check(previous==node and near(product,row['score']),'Path/score mismatch')
        if prev is not None:
            check(float(row['score'])<=float(prev['score']), 'Results not in descending score order')
            if row['score']==prev['score']:
                check((row['hops'],row['entity_id']) >= (prev['hops'],prev['entity_id']), 'Wrong exact-score tie order')
        prev=row


def load_reference(path):
    if not path.is_file():
        return None
    out={}
    with path.open(newline='',encoding='utf-8') as f:
        for r in csv.DictReader(f):
            if r['model'] not in MODELS.values() or int(r['max_hops'])!=3 or int(r['k'])!=10: continue
            key=(r['start_type'].lower(),r['start_id'],r['target_type'].lower(),r['model'])
            out.setdefault(key,[]).append(r)
    for rows in out.values(): rows.sort(key=lambda r:int(r['rank']))
    return out


def compare_reference(actual, expected):
    if len(actual)!=len(expected): return 'DIFFERENT result count'
    if not all(near(a['score'],b['score']) for a,b in zip(actual,expected)):
        return 'DIFFERENT scores (check graph snapshot and formulas)'
    if any(a['entity_id']!=b['entity_id'] or a['hops']!=int(b['hops']) for a,b in zip(actual,expected)):
        return 'SAME scores, DIFFERENT IDs/hops (inspect ties and paths)'
    return 'MATCH (IDs, scores, hops)'


def run_search(conn, case, graph, mode, timeout):
    st,sid,tt=case
    with conn.transaction():
        with conn.cursor() as cur:
            cur.execute("SELECT set_config('statement_timeout', %s, true)",(str(timeout*1000),))
            t=perf_counter()
            cur.execute('''SELECT * FROM "Data".find_nearest_neighbors(%s::text,%s::text,10,%s::text,3,%s::text,%s::text) ORDER BY rank''',
                        (sid,st,tt,graph,mode))
            rows=cur.fetchall(); elapsed=(perf_counter()-t)*1000
    validate_results(rows,st,sid,tt,10,3)
    return rows,elapsed


def test_formula_samples(conn):
    """Independent Python reference for all six relationships using actual edge
    multiplicities, including both orientations. This is an opt-in full scan."""
    import numpy as np
    from analysis.weight_statistics import RELATIONS, edge_query
    floor=.05
    labels={'Protein':'protein','Gene':'gene','Domain':'domain','GO_Term':'go_term','Disease':'disease'}
    with conn.transaction():
        with conn.cursor() as cur:
            # Same read snapshot for all checks. Lock base tables to exclude edits.
            cur.execute('SELECT pg_advisory_xact_lock_shared(341,3)')
            cur.execute('''LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO",
                "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE''')
            for relation,a,b,ac,bc,s,*_ in RELATIONS:
                # Override dict row factory for the existing tuple-based query.
                from psycopg.rows import tuple_row
                with conn.cursor(row_factory=tuple_row, binary=True) as raw:
                    raw.execute(edge_query(relation,a,b,ac,bc)); rows=raw.fetchall()
                if not rows:
                    print(relation, 'empty; skipped'); continue
                da=np.asarray([r[2] for r in rows],dtype=np.int64)
                db=np.asarray([r[3] for r in rows],dtype=np.int64)
                ev=np.asarray([r[4] for r in rows],dtype=np.float64)
                inv=ev*np.exp(-.5*s*(np.log(da)+np.log(db)))
                key=ev if s==0 else -(da*db)
                if relation=='Protein_Gene' or key.min()==key.max(): normalized=inv.copy()
                else:
                    _,ix,counts=np.unique(key,return_inverse=True,return_counts=True)
                    ranks=np.cumsum(counts)-(counts-1)/2
                    normalized=floor+(1-floor)*((ranks-ranks[0])/(ranks[-1]-ranks[0]))[ix]
                order=np.argsort(key)
                samples=sorted(set(int(order[i]) for i in [0,len(rows)//4,len(rows)//2,3*len(rows)//4,len(rows)-1]))
                for i in samples:
                    aid,bid=rows[i][:2]
                    for typ,src,dst in [(labels[a],aid,bid),(labels[b],bid,aid)]:
                        for mode,expected in [('original',ev[i]),('inverse-degree',inv[i]),('normalized',normalized[i])]:
                            cur.execute(
                                '''SELECT "Data".graph_effective_weight(
                                    %s,%s,%s,%s,%b::double precision,%s
                                ) AS w''',
                                (relation.lower(), typ, src, dst, float(ev[i]), mode)
                            )
                            check(near(cur.fetchone()['w'],expected),f'Formula mismatch: {relation} {src} {dst} {mode}')
                print(f'{relation}: formula samples and reverse directions PASS',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true',help='Run all eight selected benchmark queries; default is three')
    p.add_argument('--formula-check',action='store_true',help='Independently calculate expected weights from all base edges; compare sampled SQL weights')
    p.add_argument('--reference',type=Path,default=BACKEND/'analysis/results/ranking_benchmark/ranked_results.csv')
    p.add_argument('--timeout',type=int,default=120,help='Statement timeout in seconds')
    args=p.parse_args()
    if args.timeout<1: p.error('--timeout must be positive')
    load_dotenv(BACKEND/'.env')
    url=os.environ.get('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing')
    reference=load_reference(args.reference)
    print('Step 3C reference:',str(args.reference) if reference is not None else 'not found; reference comparison skipped')
    reference_differences=0
    with psycopg.connect(url,autocommit=True,row_factory=dict_row) as conn:
        if args.formula_check:
            conn.execute("SELECT set_config('statement_timeout', %s, false)",(str(args.timeout*1000),))
            test_formula_samples(conn)
        for case in CASES if args.full else CASES[:3]:
            print('\n',case,flush=True)
            for mode,model in MODELS.items():
                a,ta=run_search(conn,case,'A',mode,args.timeout)
                b,tb=run_search(conn,case,'B',mode,args.timeout)
                # The identical SQL algorithm and cache should give identical A/B rows.
                check(a==b,f'A/B mismatch: {case} {mode}')
                msg=''
                if reference is not None:
                    expected=reference.get((*case,model),[])
                    msg=compare_reference(a,expected)
                    if not msg.startswith('MATCH'): reference_differences+=1
                print(f'  {mode:15} A={ta:9.2f} ms B={tb:9.2f} ms rows={len(a):2d} A/B PASS {msg}',flush=True)
                if a:
                    print('    top:',a[0]['entity_id'],'score=',a[0]['score'],'hops=',a[0]['hops'])
    print('\nStructural and A/B checks passed.')
    if reference is not None:
        print(f'Step 3C comparisons requiring review: {reference_differences}')
        if reference_differences:
            print('Review the reported differences before declaring parity with the benchmark.')

if __name__=='__main__':
    main()
