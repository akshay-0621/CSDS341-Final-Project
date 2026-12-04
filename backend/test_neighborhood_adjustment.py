"""Validate Step 5D against the actual Step 5C benchmark and live adjacency."""
import argparse
import csv
import os
from pathlib import Path
import psycopg
from dotenv import load_dotenv
from test_schema_adjustment import (TYPES, MODES, EDGES, expected_a, adjust,
                                    close, test_matrix, search, validate, same)

BACKEND = Path(__file__).resolve().parent
ADJUSTMENTS = ('none', 'schema', 'neighborhood')


def coefficient(s, forward, at_target):
    if at_target or s < 0:
        return s
    if forward:
        return .3
    return -.3 if s > 0 else 0.


def test_rules(cur):
    test_matrix(cur)
    cur.execute('''SELECT s,f,t,"Data".graph_neighborhood_coefficient(s,f,t)
        FROM unnest(ARRAY[-.3,0.,.3]::double precision[]) s
        CROSS JOIN unnest(ARRAY[false,true]) f CROSS JOIN unnest(ARRAY[false,true]) t''')
    rows = cur.fetchall()
    assert len(rows) == 12
    for s,f,t,a in rows:
        assert close(a, coefficient(s,f,t)), (s,f,t,a)
    print('12 binary coefficient cases: PASS', flush=True)


def reference(folder):
    queries, expected, counts = {}, {}, {}
    def key(r):
        a = r['adjustment_mode']
        if a == 'binary': a = 'neighborhood'
        elif a == 'schema-aware': a = 'schema'
        elif a not in ('none','schema','neighborhood'): return None
        return r['query_id'], r['base_mode'], a
    with (folder/'query_metrics.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            k = key(r)
            if k is None: continue
            q = (r['start_id'],r['start_type'].lower(),r['target_type'].lower(),int(r['max_hops']),int(r['k']))
            assert queries.setdefault(r['query_id'],q) == q
            assert k not in counts
            counts[k] = int(r['results']); expected[k] = []
    with (folder/'ranked_results.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            k = key(r)
            if k is None: continue
            expected[k].append(dict(entity_id=r['entity_id'],score=float(r['score']),hops=int(r['hops']),rank=int(r['rank'])))
    assert len(expected)==len(queries)*len(MODES)*len(ADJUSTMENTS)
    for k, rows in expected.items():
        rows.sort(key=lambda r:r['rank']); assert len(rows)==counts[k],k
        assert [r['rank'] for r in rows]==list(range(1,len(rows)+1)),k
    return queries,expected


def actual_forward(cur, typ, id_, target, memo):
    key = (typ,id_,target)
    if key not in memo:
        forward_types = [v for v in TYPES if (typ,v) in EDGES and expected_a(typ,v,target)>0]
        # Independent of the degree cache and helper: inspect live adjacency.
        cur.execute('''SELECT EXISTS (SELECT 1 FROM "Data".graph_edges_live e
            WHERE e.source_type=%s AND e.source_id=%s AND e.target_type=ANY(%s::text[]))''',
            (typ,id_,forward_types))
        truth = cur.fetchone()[0]
        cur.execute('''SELECT "Data".graph_has_forward_neighbor(%s,%s,"Data".graph_schema_adjustments(%s))''',(typ,id_,target))
        assert cur.fetchone()[0] == truth, key
        memo[key] = truth
    return memo[key]


def validate_binary(cur, rows, q, mode, memo):
    validate(rows,q,mode,'neighborhood')
    target=q[2]
    for row in rows:
        for e in row['path']:
            u,v=e['source_type'],e['target_type']
            s=expected_a(u,v,target)
            f=None if s<0 or v==target else actual_forward(cur,v,e['target_id'],target,memo)
            a=coefficient(s,bool(f),v==target)
            assert e['has_forward_neighbor'] is f, e
            assert close(e['schema_adjustment'],s) and close(e['adjustment'],a),e
            assert 0<=e['base_weight']<=1 and close(e['weight'],adjust(e['base_weight'],a)),e
            if mode=='original': assert close(e['base_weight'],e['source_evidence']),e


def test_connectivity_samples(cur):
    # Include positive and missing degrees from each type, and both Gene_Disease endpoints.
    tables = {'protein':('Protein','protein_id'),'gene':('Gene','ensembl_gene_id'),
              'disease':('Disease','disease_id'),'domain':('Domain','domain_id'),'go_term':('GO_Term','go_id')}
    from psycopg import sql
    memo={}
    for typ,(table,col) in tables.items():
        cur.execute(sql.SQL('SELECT {}::text FROM "Data".{} ORDER BY {} LIMIT 8').format(sql.Identifier(col),sql.Identifier(table),sql.Identifier(col)))
        ids=[r[0] for r in cur.fetchall()]
        for id_ in ids:
            for t in TYPES: actual_forward(cur,typ,id_,t,memo)
    cur.execute('''SELECT ensembl_gene_id::text,disease_id::text FROM "Data"."Gene_Disease" LIMIT 8''')
    for g,d in cur.fetchall():
        assert actual_forward(cur,'gene',g,'disease',memo)
        assert actual_forward(cur,'disease',d,'gene',memo)
    cur.execute('''SELECT g.ensembl_gene_id::text FROM "Data"."Gene" g WHERE NOT EXISTS
        (SELECT 1 FROM "Data"."Gene_Disease" d WHERE d.ensembl_gene_id=g.ensembl_gene_id) LIMIT 8''')
    for (g,) in cur.fetchall(): assert not actual_forward(cur,'gene',g,'disease',memo)
    print(f'{len(memo)} sampled connectivity checks against live graph: PASS',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true')
    p.add_argument('--binary-only',action='store_true',help='Skip control searches to reduce runtime')
    p.add_argument('--reference-dir',type=Path,default=BACKEND/'analysis/results/neighborhood_adjustment')
    args=p.parse_args(); queries,expected=reference(args.reference_dir)
    ids=sorted(queries) if args.full else [q for q in ('Q001','Q076','Q077','Q078','Q079','Q080','Q081') if q in queries]
    assert ids,'No representative queries found'
    load_dotenv(BACKEND/'.env'); url=os.environ.get('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing from backend/.env')
    checks=0; mismatches=[]; memo={}
    with psycopg.connect(url,autocommit=True) as conn:
        with conn.cursor() as cur:
            test_rules(cur); test_connectivity_samples(cur)
        for qid in ids:
            q=queries[qid]; print(f'\n{qid}: {q}',flush=True)
            for mode in MODES:
                for adj in (('neighborhood',) if args.binary_only else ADJUSTMENTS):
                    a,ta=search(conn,q,mode,'A',adj); b,tb=search(conn,q,mode,'B',adj)
                    if adj=='neighborhood':
                        with conn.cursor() as cur:
                            validate_binary(cur,a,q,mode,memo); validate_binary(cur,b,q,mode,memo)
                    else:
                        validate(a,q,mode,adj); validate(b,q,mode,adj)
                    assert same(a,b), (qid,mode,adj,'A/B mismatch')
                    match=same(b,expected[qid,mode,adj]); checks+=1
                    if not match: mismatches.append((qid,mode,adj))
                    print(f'  {mode:15} {adj:18} A={ta:9.2f} ms B={tb:9.2f} ms rows={len(b):2} A/B PASS reference={"MATCH" if match else "REVIEW"}',flush=True)
    print(f'\n{checks} A/B comparisons passed; {len(mismatches)} reference comparisons require review.')
    if mismatches: print(mismatches); raise SystemExit(1)

if __name__=='__main__': main()
