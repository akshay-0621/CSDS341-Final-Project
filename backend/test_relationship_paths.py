"""Validate explicit relationship-path queries against canonical source tables."""
import argparse
import csv
import os
import time
from collections import defaultdict
from pathlib import Path
from statistics import median
from app.graph_relationship_paths import validate_patterns

ROOT=Path(__file__).resolve().parent
RELATIONS=[('Protein_Gene','protein','gene','protein_id','ensembl_gene_id'),
 ('Protein_Domain','protein','domain','protein_id','domain_id'),
 ('Protein_GO','protein','go_term','protein_id','go_id'),
 ('Domain_GO','domain','go_term','domain_id','go_id'),
 ('Gene_Disease','gene','disease','ensembl_gene_id','disease_id'),
 ('Interaction','protein','protein','protein1','protein2')]

def reference(adj,start,patterns,combine='all',allow=False):
    """Set propagation over each exact relationship sequence; no global visited set."""
    found=defaultdict(set)
    for i,pattern in enumerate(patterns,1):
        frontier={start}
        for relation in pattern:
            frontier={v for u in frontier for v in adj.get((u,relation),()) if allow or v!=start}
        for v in frontier: found[v].add(i)
    return {v:ids for v,ids in found.items() if combine=='any' or len(ids)==len(patterns)}

def verify(rows,adj,start,patterns,combine,allow,expected):
    actual={}; ordering=[]
    for row in rows:
        node=(row['entity_type'],row['entity_id']); ids=set()
        if node in actual:raise AssertionError('Duplicate endpoint')
        for match in row['matches']:
            i=match['pattern_index']
            if i in ids or not 1<=i<=len(patterns):raise AssertionError('Invalid pattern index')
            ids.add(i); pattern=patterns[i-1]
            if match['relationships']!=pattern or len(match['path'])!=len(pattern):raise AssertionError('Wrong relationship sequence')
            u=start
            for e,r in zip(match['path'],pattern):
                v=(e['target_type'],e['target_id'])
                if (e['source_type'],e['source_id'])!=u or e['relationship_type']!=r or v not in adj.get((u,r),()) or (not allow and v==start):raise AssertionError('Invalid witness edge')
                u=v
            if u!=node:raise AssertionError('Wrong endpoint')
        if row['matched_count']!=len(ids) or not ids:raise AssertionError('Wrong matched count')
        if [m['pattern_index'] for m in row['matches']]!=sorted(ids):raise AssertionError('Unordered witnesses')
        actual[node]=ids;ordering.append(node[1])
    if ordering!=sorted(ordering):raise AssertionError('Unordered endpoints')
    if actual!=expected:raise AssertionError(f'Reference mismatch: missing={len(expected.keys()-actual.keys())}, extra={len(actual.keys()-expected.keys())}, wrong matches={sum(actual[v]!=expected[v] for v in actual.keys() & expected.keys())}')

def self_test():
    p=lambda x:('protein',x)
    a,b,c,d=map(p,'ABCD'); domain=('domain','D'); go=('go_term','GO'); gene=('gene','G'); own=('gene','own'); disease=('disease','X')
    adj=defaultdict(set)
    def add(u,v,r):adj[u,r].add(v);adj[v,r].add(u)
    for u,v,r in [(a,domain,'protein_domain'),(b,domain,'protein_domain'),(c,domain,'protein_domain'),(a,go,'protein_go'),(b,go,'protein_go'),(d,go,'protein_go'),(domain,go,'domain_go'),(a,own,'protein_gene'),(b,gene,'protein_gene'),(gene,disease,'gene_disease'),(a,b,'interaction')]:add(u,v,r)
    pd=['protein_domain']*2;pg=['protein_go']*2
    assert reference(adj,a,[pd,pg],'all')=={b:{1,2}}
    assert reference(adj,a,[pd,pg],'any')=={b:{1,2},c:{1},d:{2}}
    assert reference(adj,domain,[['domain_go','protein_go']])=={a:{1},b:{1},d:{1}}
    assert reference(adj,a,[pd+['protein_gene']])=={gene:{1}}
    assert reference(adj,a,[pd+['protein_gene']],allow=True)=={gene:{1},own:{1}}
    assert reference(adj,a,[pd+['protein_domain','protein_domain']])=={b:{1},c:{1}} # repeated non-seed nodes allowed
    assert reference(adj,a,[['interaction','protein_gene','gene_disease']])=={disease:{1}}
    assert reference(adj,('protein','isolated'),[pd])=={}
    assert validate_patterns('protein',[pd,pg])[1]=='protein'
    for bad in [[],[[]],[['gene_disease']],[pd,['protein_gene']],[['unknown']],[['interaction']*9],['protein_go']]:
        try:validate_patterns('protein',bad)
        except ValueError:pass
        else:raise AssertionError(f'Invalid pattern accepted: {bad}')
    def edge(u,v,r):return dict(source_type=u[0],source_id=u[1],target_type=v[0],target_id=v[1],relationship_type=r)
    rows=[dict(entity_id='B',entity_type='protein',matched_count=2,matches=[dict(pattern_index=1,relationships=pd,path=[edge(a,domain,pd[0]),edge(domain,b,pd[1])]),dict(pattern_index=2,relationships=pg,path=[edge(a,go,pg[0]),edge(go,b,pg[1])])])]
    verify(rows,adj,a,[pd,pg],'all',False,{b:{1,2}})
    try:verify([],adj,a,[pd,pg],'all',False,{b:{1,2}})
    except AssertionError:pass
    else:raise AssertionError('Missing endpoint not detected')
    print('Reference tests: AND/OR, exact patterns, seed exclusion, repeated non-seed nodes, empty results, invalid patterns and witness validation: PASS')

def load_adjacency(cur):
    from psycopg import sql
    adj=defaultdict(set)
    for r,a,b,ak,bk in RELATIONS:
        cur.execute(sql.SQL('SELECT {}::text AS a,{}::text AS b FROM {}').format(sql.Identifier(ak),sql.Identifier(bk),sql.Identifier('Data',r)))
        count=0
        while batch:=cur.fetchmany(10000):
            for row in batch:
                u=(a,row['a']);v=(b,row['b']);rel=r.lower();adj[u,rel].add(v);adj[v,rel].add(u);count+=1
        print(f'Loaded {r}: {count:,} canonical edges',flush=True)
    return adj

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true');p.add_argument('--repeats',type=int,default=1);args=p.parse_args();self_test()
    if args.self_test:return
    if args.repeats<1:p.error('--repeats must be positive')
    import psycopg
    from psycopg.rows import dict_row
    from psycopg.types.json import Jsonb
    from dotenv import load_dotenv
    load_dotenv(ROOT/'.env');url=os.getenv('DATABASE_URL')
    if not url:raise SystemExit('DATABASE_URL missing from backend/.env')
    pd=['protein_domain']*2;pg=['protein_go']*2
    queries=[('domain','IPR000308',[['domain_go','protein_go']],'all',False),
      ('protein','P31946',[pd],'all',False),('protein','P31946',[pg],'all',False),
      ('protein','P31946',[pd,pg],'all',False),('protein','P31946',[pd,pg],'any',False),
      ('protein','P31946',[pd+['protein_gene']],'all',False),
      ('protein','P31946',[['protein_gene','gene_disease']],'all',False),
      ('protein','P31946',[['interaction','protein_gene','gene_disease']],'all',False),
      ('disease','MONDO_0979350',[['gene_disease','gene_disease']],'all',False),
      ('gene','ENSG00000166913',[['gene_disease']],'all',False),
      ('protein','P31946',[pd],'all',True),
      ('protein','P31946',[['protein_gene','gene_disease','gene_disease','protein_gene']],'all',False)]
    output=ROOT/'analysis/results/relationship_paths';output.mkdir(parents=True,exist_ok=True);metrics=[]
    with psycopg.connect(url,row_factory=dict_row) as conn,conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'")
        cur.execute('SELECT pg_advisory_xact_lock_shared(341,3)')
        cur.execute('''LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO", "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE''')
        cur.execute('SELECT EXISTS (SELECT 1 FROM "Data".graph_weight_status WHERE singleton AND ready) AS ready')
        if not cur.fetchone()['ready']:raise RuntimeError('Refresh graph weights/materialized graph before A/B validation')
        adj=load_adjacency(cur)
        for qi,(st,sid,patterns,combine,allow) in enumerate(queries,1):
            expected=reference(adj,(st,sid),patterns,combine,allow);previous=None
            for gm in ('A','B'):
                times=[]
                for _ in range(args.repeats):
                    t=time.perf_counter()
                    cur.execute('''SELECT * FROM "Data".find_relationship_paths(%s::text,%s::text,%s::jsonb,%s::text,%s::text,%s::boolean) ORDER BY entity_id COLLATE "C"''',(sid,st,Jsonb(patterns),combine,gm,allow))
                    rows=cur.fetchall();times.append((time.perf_counter()-t)*1000)
                    verify(rows,adj,(st,sid),patterns,combine,allow,expected)
                    if previous is None:previous=rows
                    elif rows!=previous:raise AssertionError('A/B or repeated-run witness mismatch')
                metrics.append(dict(query=qi,start_type=st,start_id=sid,patterns=repr(patterns),combine=combine,allow_start_revisit=allow,graph_method=gm,results=len(rows),matched_witnesses=sum(r['matched_count'] for r in rows),median_client_ms=median(times),repeats=args.repeats,reference='PASS'))
                print(f'Q{qi:02} {st}:{sid} {combine} {patterns} {gm}: {len(rows):,} entities, {median(times):.2f} ms reference PASS',flush=True)
            print('  A/B exact endpoints and witnesses: PASS',flush=True)
    with (output/'query_metrics.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(metrics[0]));writer.writeheader();writer.writerows(metrics)
    print(f'{len(queries)} A/B comparisons passed; results: {output}')

if __name__=='__main__':main()
