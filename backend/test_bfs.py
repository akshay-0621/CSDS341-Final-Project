"""Validate BFS against an independent queue traversal of canonical source tables.
Run --self-test without a database; normal/full modes require DATABASE_URL.
"""
import argparse
import csv
import os
import time
from collections import defaultdict, deque, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RELATIONS = [
    ('Protein_Gene','protein','gene','protein_id','ensembl_gene_id'),
    ('Protein_Domain','protein','domain','protein_id','domain_id'),
    ('Protein_GO','protein','go_term','protein_id','go_id'),
    ('Domain_GO','domain','go_term','domain_id','go_id'),
    ('Gene_Disease','gene','disease','ensembl_gene_id','disease_id'),
    ('Interaction','protein','protein','protein1','protein2'),
]


def reference(adj, start, max_hops, target=None):
    """Independent FIFO BFS. Filter after traversal, not before."""
    dist = {start: 0}
    q = deque([start])
    while q:
        u = q.popleft()
        if dist[u] >= max_hops:
            continue
        for v, _ in adj.get(u, ()):
            if v not in dist:
                dist[v] = dist[u] + 1
                q.append(v)
    return {v: h for v,h in dist.items() if v != start and (target is None or v[0] == target)}


def verify(rows, adj, start, max_hops, target, expected):
    actual = {}
    ordering = []
    for row in rows:
        node = row['entity_type'], row['entity_id']
        h = row['hops']; path = row['path']
        if node in actual or node == start or not 1 <= h <= max_hops or len(path) != h:
            raise AssertionError(f'Invalid result {node}, hops={h}')
        if target is not None and node[0] != target:
            raise AssertionError(f'Wrong target type {node}')
        u = start; seen = {start}
        for e in path:
            if (e['source_type'],e['source_id']) != u:
                raise AssertionError(f'Discontinuous path for {node}')
            v = e['target_type'],e['target_id']
            if v in seen or (v,e['relationship_type']) not in adj.get(u, ()):
                raise AssertionError(f'Invalid or repeated path edge {u} -> {v}')
            seen.add(v); u = v
        if u != node:
            raise AssertionError(f'Wrong path endpoint {node}')
        actual[node] = h; ordering.append((h,*node))
    if ordering != sorted(ordering):
        raise AssertionError('Result ordering is not deterministic hop/type/id order')
    if actual != expected:
        missing=set(expected)-set(actual); extra=set(actual)-set(expected)
        wrong=[v for v in actual.keys() & expected.keys() if actual[v]!=expected[v]]
        raise AssertionError(f'Reference mismatch: missing={len(missing)}, extra={len(extra)}, wrong distance={len(wrong)}')


def self_test():
    a=('protein','A'); b=('protein','B'); c=('gene','C'); d=('disease','D'); e=('protein','C'); isolated=('protein','isolated')
    adj=defaultdict(set)
    for u,v,r in [(a,b,'interaction'),(a,c,'protein_gene'),(b,c,'protein_gene'),(c,d,'gene_disease'),(b,e,'interaction')]:
        adj[u].add((v,r));adj[v].add((u,r))
    assert reference(adj,a,0)=={}
    assert reference(adj,a,1)=={b:1,c:1}
    assert reference(adj,a,2,'disease')=={d:2}
    assert reference(adj,a,3,'protein')=={b:1,e:2}
    assert reference(adj,isolated,3)=={}
    # Same textual ID with distinct type is a distinct entity.
    assert reference(adj,a,2)[c]==1 and reference(adj,a,2)[e]==2
    def edge(u,v,r): return dict(source_type=u[0],source_id=u[1],target_type=v[0],target_id=v[1],relationship_type=r)
    rows=[dict(entity_type='disease',entity_id='D',hops=2,path=[edge(a,c,'protein_gene'),edge(c,d,'gene_disease')])]
    verify(rows,adj,a,2,'disease',{d:2})
    try:
        verify([],adj,a,2,'disease',{d:2})
    except AssertionError: pass
    else: raise AssertionError('Missing-result test must fail')
    print('Python reference: cycles, duplicate routes, cross-type paths, zero hops, isolated nodes and completeness: PASS')


def load_adjacency(cur):
    from psycopg import sql
    adj=defaultdict(set)
    for r,a,b,ak,bk in RELATIONS:
        cur.execute(sql.SQL('SELECT {}::text AS a,{}::text AS b FROM {}').format(sql.Identifier(ak),sql.Identifier(bk),sql.Identifier('Data',r)))
        count=0
        while batch:=cur.fetchmany(10000):
            for row in batch:
                u=(a,row['a']); v=(b,row['b']); rel=r.lower()
                adj[u].add((v,rel)); adj[v].add((u,rel)); count+=1
        print(f'Loaded {r}: {count:,} canonical edges',flush=True)
    return adj


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true');p.add_argument('--full',action='store_true');p.add_argument('--repeats',type=int,default=1)
    args=p.parse_args(); self_test()
    if args.self_test:return
    if args.repeats<1:p.error('--repeats must be positive')
    import psycopg
    from psycopg.rows import dict_row
    from dotenv import load_dotenv
    from statistics import median
    load_dotenv(ROOT/'.env');url=os.getenv('DATABASE_URL')
    if not url:raise SystemExit('DATABASE_URL missing from backend/.env')
    # Default includes all types, target-filtered, same type, and 0 hops.
    queries=[('protein','P31946',3,'protein'),('protein','P31946',2,'disease'),
             ('protein','P31946',1,None),('protein','P31946',0,None),
             ('disease','MONDO_0979350',3,None),('gene','ENSG00000166913',3,'disease'),
             ('domain','IPR000308',2,'go_term')]
    if args.full:
        sample=ROOT/'analysis/results/neighborhood_adjustment/starting_entities.csv'
        if not sample.exists():raise SystemExit(f'Full benchmark requires {sample}')
        with sample.open() as f:
            queries.extend((r['start_type'].lower(),r['start_id'],h,None) for r in csv.DictReader(f) for h in (1,2,3))
        queries=list(dict.fromkeys(queries))
    output=ROOT/'analysis/results/bfs';output.mkdir(parents=True,exist_ok=True)
    metrics=[];depths=[]
    with psycopg.connect(url,row_factory=dict_row) as conn, conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        # Same locks as deployed BFS, keep reference and DB results on one static graph.
        cur.execute('SELECT pg_advisory_xact_lock_shared(341,3)')
        cur.execute('''LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO", "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE''')
        cur.execute('SELECT EXISTS (SELECT 1 FROM "Data".graph_weight_status WHERE singleton AND ready) AS ready')
        if not cur.fetchone()['ready']:raise RuntimeError('Refresh graph weights/materialized graph before A/B validation')
        adj=load_adjacency(cur)
        for qi,(st,sid,h,target) in enumerate(queries,1):
            expected=reference(adj,(st,sid),h,target)
            previous=None
            for gm in ('A','B'):
                times=[]
                for _ in range(args.repeats):
                    t=time.perf_counter()
                    cur.execute('''SELECT * FROM "Data".find_reachable_entities(%s::text,%s::text,%s::integer,%s::text,%s::text)
                                    ORDER BY hops,entity_type COLLATE "C",entity_id COLLATE "C"''',(sid,st,h,target,gm))
                    rows=cur.fetchall();times.append((time.perf_counter()-t)*1000)
                    verify(rows,adj,(st,sid),h,target,expected)
                    if gm=='A' and previous is None:previous=rows
                    elif rows!=previous:raise AssertionError('A/B or repeated-run path mismatch')
                metrics.append(dict(query=qi,start_type=st,start_id=sid,max_hops=h,target_type=target or 'all',graph_method=gm,results=len(rows),median_client_ms=median(times),repeats=args.repeats,reference='PASS'))
                for (kind,hop),count in sorted(Counter((r['entity_type'],r['hops']) for r in rows).items()):
                    depths.append(dict(query=qi,graph_method=gm,entity_type=kind,hops=hop,count=count))
                print(f'Q{qi:03} {st}:{sid} -> {target or "all"}, <= {h} hops: {gm} {len(rows):,} results, {median(times):.2f} ms reference PASS',flush=True)
            print('  A/B exact results and paths: PASS',flush=True)
    for name,records,fields in [('query_metrics.csv',metrics,list(metrics[0])),('depth_counts.csv',depths,['query','graph_method','entity_type','hops','count'])]:
        with (output/name).open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(records)
    print(f'{len(queries)} A/B comparisons passed; results: {output}')

if __name__=='__main__':main()
