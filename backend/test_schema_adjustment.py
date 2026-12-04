"""Validate Step 4D formulas, A/B parity, legacy parity and Step 4C reference results."""
import argparse
import csv
import math
import os
import time
from pathlib import Path
import psycopg
from dotenv import load_dotenv

BACKEND = Path(__file__).resolve().parent
TYPES = ('protein','gene','disease','domain','go_term')
EDGES = {('protein','protein'),('protein','gene'),('gene','protein'),('gene','disease'),('disease','gene'),('protein','domain'),('domain','protein'),('protein','go_term'),('go_term','protein'),('domain','go_term'),('go_term','domain')}
MODES = ('original','inverse-degree','normalized')
D = {(u,v): 0 if u==v else 1 if (u,v) in EDGES else 999 for u in TYPES for v in TYPES}
for k in TYPES:
    for u in TYPES:
        for v in TYPES:
            D[u,v] = min(D[u,v],D[u,k]+D[k,v])

def expected_a(u,v,t):
    return .3*(D[u,t]-D[v,t])

def adjust(w,a):
    return w+a*(1-w) if a>=0 else w*(1+a)

def close(a,b):
    return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12)

def test_matrix(cur):
    cur.execute('''SELECT s,n,t,"Data".graph_schema_transition_index(s,n),
        ("Data".graph_schema_adjustments(t))["Data".graph_schema_transition_index(s,n)]
        FROM unnest(%s::text[]) s CROSS JOIN unnest(%s::text[]) n CROSS JOIN unnest(%s::text[]) t''', (list(TYPES),)*3)
    seen=set(); indices={}
    for s,n,t,i,a in cur.fetchall():
        if (s,n) not in EDGES:
            assert i is None and a is None, (s,n,t,i,a)
        else:
            assert i is not None and 1<=i<=11 and close(a,expected_a(s,n,t)), (s,n,t,i,a)
            seen.add((s,n,t)); indices[s,n]=i
    assert len(seen)==55 and len(set(indices.values()))==11
    cur.execute('''SELECT w,a,"Data".graph_adjust_weight(w,a) FROM
        unnest(ARRAY[0.,.05,.25,.6,.95,1.]::double precision[]) w CROSS JOIN
        unnest(ARRAY[-.3,0.,.3]::double precision[]) a''')
    for w,a,out in cur.fetchall():
        assert 0<=out<=1 and close(out,adjust(w,a)), (w,a,out)
    print('55 directed coefficients and 18 bounded-linear formula cases: PASS',flush=True)

def search(conn,q,mode,method,adjustment=None):
    sid,st,tt,h,k=q
    args=(sid,st,k,tt,h,method,mode)
    placeholders='%s::text,%s::text,%s::integer,%s::text,%s::integer,%s::text,%s::text'
    if adjustment is not None:
        args+=(adjustment,); placeholders+=',%s::text'
    from psycopg.rows import dict_row
    start=time.perf_counter()
    with conn.transaction(), conn.cursor(row_factory=dict_row,binary=True) as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute(f'SELECT * FROM "Data".find_nearest_neighbors({placeholders}) ORDER BY rank',args)
        rows=cur.fetchall()
    return rows,(time.perf_counter()-start)*1000

def validate(rows,q,mode,adjustment):
    sid,st,tt,h,k=q
    assert len(rows)<=k
    assert len({r['entity_id'] for r in rows})==len(rows)
    previous=math.inf
    for i,r in enumerate(rows,1):
        assert r['rank']==i and r['entity_type']==tt and (tt,r['entity_id'])!=(st,sid)
        assert 0<=r['score']<=1 and r['score']<=previous+1e-12
        previous=r['score']
        assert 1<=r['hops']<=h and len(r['path'])==r['hops']
        current=(st,sid); product=1.
        for edge in r['path']:
            assert current==(edge['source_type'],edge['source_id'])
            current=(edge['target_type'],edge['target_id'])
            assert (edge['source_type'],edge['target_type']) in EDGES
            assert 0<=edge['source_evidence']<=1 and 0<=edge['weight']<=1
            if adjustment=='schema':
                a=expected_a(edge['source_type'],edge['target_type'],tt)
                assert close(edge['adjustment'],a) and 0<=edge['base_weight']<=1
                assert close(edge['weight'],adjust(edge['base_weight'],a))
                if mode=='original': assert close(edge['base_weight'],edge['source_evidence'])
            product*=edge['weight']
        assert current==(tt,r['entity_id']) and close(product,r['score'])

def same(a,b):
    return len(a)==len(b) and all(x['entity_id']==y['entity_id'] and x['hops']==y['hops'] and close(x['score'],y['score']) for x,y in zip(a,b))

def reference(folder):
    metrics=folder/'query_metrics.csv'; ranked=folder/'ranked_results.csv'
    if not metrics.is_file() or not ranked.is_file():
        raise SystemExit(f'Step 4C reference files not found in {folder}; use --reference-dir PATH')
    queries={}; expected={}; counts={}
    def selected(r):
        b,p=float(r['boost']),float(r['penalty'])
        return 'none' if (b,p)==(0,0) else 'schema' if (b,p)==(.3,.3) else None
    with metrics.open(newline='') as f:
        for r in csv.DictReader(f):
            adj=selected(r)
            if adj is None: continue
            q=(r['start_id'],r['start_type'].lower(),r['target_type'].lower(),int(r['max_hops']),int(r['k']))
            queries[r['query_id']]=q
            key=(r['query_id'],r['base_mode'],adj)
            counts[key]=int(r['results']); expected[key]=[]
    with ranked.open(newline='') as f:
        for r in csv.DictReader(f):
            adj=selected(r)
            if adj is None: continue
            expected[r['query_id'],r['base_mode'],adj].append({'entity_id':r['entity_id'],'score':float(r['score']),'hops':int(r['hops']),'rank':int(r['rank'])})
    for key,rows in expected.items():
        rows.sort(key=lambda r:r['rank']); assert len(rows)==counts[key],key
    return queries,expected

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true',help='Test all 90 Step 4C queries')
    p.add_argument('--reference-dir',type=Path,default=BACKEND/'analysis/results/schema_adjustment')
    args=p.parse_args()
    queries,expected=reference(args.reference_dir)
    ids=sorted(queries) if args.full else [q for q in ('Q001','Q076','Q077','Q078','Q079','Q080','Q081') if q in queries]
    if not ids: raise SystemExit('No benchmark queries selected')
    load_dotenv(BACKEND/'.env'); url=os.environ.get('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing from backend/.env')
    mismatches=[]; checks=0
    with psycopg.connect(url,autocommit=True) as conn:
        with conn.cursor() as cur: test_matrix(cur)
        for qid in ids:
            q=queries[qid]; print(f'\n{qid}: {q}',flush=True)
            for mode in MODES:
                for adj in ('none','schema'):
                    a,ta=search(conn,q,mode,'A',adj); b,tb=search(conn,q,mode,'B',adj)
                    validate(a,q,mode,adj); validate(b,q,mode,adj)
                    if not same(a,b): raise AssertionError(f'A/B mismatch: {qid} {mode} {adj}')
                    if adj=='none':
                        for method,new in [('A',a),('B',b)]:
                            old,_=search(conn,q,mode,method)
                            assert new==old, f'Legacy parity failed: {qid} {mode} {method}'
                    ref=expected[qid,mode,adj]; match=same(b,ref)
                    if not match: mismatches.append((qid,mode,adj))
                    checks+=1
                    print(f'  {mode:15} {adj:12} A={ta:9.2f} ms B={tb:9.2f} ms rows={len(b):2} A/B PASS reference={"MATCH" if match else "REVIEW"}',flush=True)
    print(f'\n{checks} A/B comparisons passed; {len(mismatches)} reference comparisons require review.')
    if mismatches:
        print(mismatches); raise SystemExit(1)

if __name__=='__main__': main()
