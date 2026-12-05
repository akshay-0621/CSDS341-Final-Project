
import argparse, csv, json, os, random, re, statistics, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WEIGHTS = ('original', 'inverse-degree', 'normalized')
ADJUSTMENTS = ('none', 'schema', 'neighborhood')
REL = {'protein_domain': ('protein','domain'), 'protein_go': ('protein','go_term'),
       'protein_gene': ('protein','gene'), 'domain_go': ('domain','go_term'),
       'gene_disease': ('gene','disease'), 'interaction': ('protein','protein')}

def write(path, rows):
    if not rows: return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)

def clone(cur, name, signature, kind):
    cur.execute('SELECT pg_get_functiondef(to_regprocedure(%s))', (f'"Data".{name}({signature})',))
    ddl=cur.fetchone()[0]
    if not ddl: raise ValueError('Missing function: '+name+' '+signature)
    # All references to the nearest-neighbor overload family are redirected.
    ddl,n=re.subn(r'"Data"\.'+name+r'\s*\(', 'pg_temp.bench_'+name+'(',ddl)
    if not n: raise ValueError('Unexpected function header')
    ddl,n=re.subn(r'(?im)^\s*DECLARE\s*$', '\nDECLARE\n    bench_expanded bigint := 0;\n    bench_edges bigint := 0;',ddl,count=1)
    if not n: raise ValueError('Cannot locate declarations')
    marker = 'next_hops:=current_node.hop_count+1;' if kind=='nearest' else 'IF c.depth>=p_max_hops THEN CONTINUE; END IF;'
    if ddl.count(marker)!=1: raise ValueError('Search loop differs from expected source')
    ddl=ddl.replace(marker,marker+'\n        bench_expanded := bench_expanded+1;',1)
    # Count rows actually delivered to the edge loop (after SQL filtering).
    ddl,n=re.subn(r'(FOR edge IN[\s\S]*?\n\s*LOOP\b)',r'\1\n            bench_edges := bench_edges+1;',ddl,count=1)
    if not n: raise ValueError('Cannot locate edge loop')
    ddl,n=re.subn(r'(?im)^END;\s*$', "    RAISE NOTICE 'BENCH_COUNTS %, %', bench_expanded, bench_edges;\nEND;",ddl,count=1)
    if not n: raise ValueError('Cannot locate function end')
    cur.execute(ddl)

def counts(cur, case, notices):
    alg=case['algorithm']; args=case['args']; sql=case['sql']
    if alg=='nearest' or alg=='connecting':
        cur.execute('CREATE TEMP TABLE IF NOT EXISTS bench_init(x integer) ON COMMIT DROP')
        name='find_nearest_neighbors' if alg=='nearest' else 'find_connecting_paths'
        if alg=='nearest':
            # Eight-argument overload delegates unadjusted searches to seven.
            clone(cur,name,'text,text,integer,text,integer,text,text','nearest')
            clone(cur,name,'text,text,integer,text,integer,text,text,text','nearest')
        else: clone(cur,name,'text,text,text,text,integer,integer,text,text,text','connecting')
        notices.clear()
        cur.execute(sql.replace('"Data".'+name,'pg_temp.bench_'+name),args)
        rows=cur.fetchall()
        matches=[re.search(r'BENCH_COUNTS (\d+), (\d+)',n) for n in notices]
        matches=[m for m in matches if m]
        if len(matches)!=1: raise ValueError('Expected one search-counter notice')
        m=matches[0]
        result={'expanded':int(m[1]),'edge_loop_rows':int(m[2]),'instrumented_results':len(rows),
                'metric_definition':'expanded states' if alg=='nearest' else 'expanded partial paths'}
        if alg=='connecting':
            cur.execute('SELECT count(*) FROM pg_temp.connecting_distance')
            result['reverse_bfs_visited']=cur.fetchone()[0]
        return result
    if alg=='bfs':
        cur.execute(sql,args); rows=cur.fetchall()
        cur.execute('SELECT depth,count(*) FROM pg_temp.bfs_seen GROUP BY depth ORDER BY depth')
        levels=dict(cur.fetchall())
        cur.execute('''SELECT count(*) FROM pg_temp.bfs_seen f JOIN "Data".graph_edges_materialized e
                    ON e.source_type=f.node_type AND e.source_id=f.node_id WHERE f.depth < %s''',(args[2],))
        return {'visited':sum(levels.values()),'expanded':sum(v for k,v in levels.items() if k<args[2]),
                'logical_adjacency_rows':cur.fetchone()[0],'frontier_sizes':json.dumps(levels),
                'instrumented_results':len(rows),'metric_definition':'visited includes seed; logical adjacency rows before visited filtering'}
    # Reproduce exact endpoint sets of each relationship stage, without path JSON.
    start,st,patterns,combine,_,revisit=args
    patterns=json.loads(patterns); details=[]; total=0; distinct=0
    for pattern in patterns:
        ids=[start]; typ=st
        for rel in pattern:
            a,b=REL[rel]; nxt=b if typ==a else a
            cur.execute('''SELECT count(*),array_agg(DISTINCT target_id) FROM "Data".graph_edges_materialized
                       WHERE source_type=%s AND source_id=ANY(%s::text[]) AND target_type=%s AND relationship_type=%s
                       AND (%s OR target_type<>%s OR target_id<>%s)''',(typ,ids,nxt,rel,revisit,st,start))
            n,ids=cur.fetchone(); ids=ids or []; total+=n; distinct+=len(ids)
            details.append({'relationship':rel,'candidate_rows':n,'distinct_endpoints':len(ids)}); typ=nxt
    return {'logical_stage_rows':total,'distinct_stage_endpoints':distinct,'stage_details':json.dumps(details),
            'metric_definition':'logical join rows after start exclusion, before per-stage deduplication'}

def main():
    p=argparse.ArgumentParser(); p.add_argument('--repeats',type=int,default=3); p.add_argument('--timeout',type=int,default=60)
    p.add_argument('--no-counts',action='store_true'); p.add_argument('--quick',action='store_true'); p.add_argument('--out',type=Path,default=ROOT/'evaluation_results'); a=p.parse_args()
    if a.repeats<1 or a.timeout<1: p.error('positive repeats and timeout required')
    import psycopg
    from dotenv import load_dotenv
    load_dotenv(ROOT/'.env'); url=os.getenv('DATABASE_URL')
    if not url: raise SystemExit('DATABASE_URL missing from backend/.env')
    a.out.mkdir(parents=True,exist_ok=True)
    for file in ('runtime_trials.csv','errors.csv','summary.csv','configuration_ranking.csv','plans.json','cases.json','adjacency_comparison.csv'):
        (a.out/file).unlink(missing_ok=True)
    trials=[]; summary=[]; errors=[]; plans=[]; notices=[]; cases=[]
    def add(alg,label,sql,args,**meta): cases.append(dict(algorithm=alg,case=label,sql=sql,args=args,**meta))
    def setup(cur):
        cur.execute("SELECT set_config('statement_timeout',%s,true)",(str(a.timeout*1000),))
    with psycopg.connect(url) as conn:
        conn.add_notice_handler(lambda d:notices.append(d.message_primary or ''))
        with conn.cursor() as cur:
            setup(cur)
            cur.execute('SELECT ready,edge_count FROM "Data".graph_weight_status WHERE singleton')
            if cur.fetchone() != (True,765996):
                cur.execute('SELECT ready,edge_count FROM "Data".graph_weight_status WHERE singleton'); status=cur.fetchone()
                if not status or not status[0]: raise SystemExit('Graph B is stale. Refresh before benchmarking.')
                print('Dataset edge count differs from report:',status[1])
            # Single A/B test, with exact result parity checked before timing.
            adj='SELECT target_type,target_id,relationship_type,weight FROM "Data".{} WHERE source_type=%s AND source_id=%s'
            aa=adj.format('graph_edges_live'); bb=adj.format('graph_edges_materialized'); args=('protein','P31946')
            cur.execute(aa,args); ar=sorted(cur.fetchall()); cur.execute(bb,args); br=sorted(cur.fetchall())
            if ar!=br: raise SystemExit('A/B adjacency mismatch; aborting')
            print('A/B adjacency parity:',len(ar),'edges')
            for gm,s in [('A',aa),('B',bb)]: add('adjacency','P31946',s,args,graph=gm)
            # Verify known endpoints using actual edges rather than invented IDs.
            cur.execute('''SELECT target_id FROM "Data".graph_edges_materialized WHERE source_type='protein' AND source_id='P31946' AND target_type='gene' ORDER BY target_id LIMIT 1''')
            gene=cur.fetchone()
            cur.execute('''SELECT target_id FROM "Data".graph_edges_materialized WHERE source_type='protein' AND source_id='P31946' AND target_type='domain' ORDER BY target_id LIMIT 1''')
            domain=cur.fetchone()
            if not gene or not domain: raise SystemExit('Expected P31946 annotations missing')
            cur.execute('''SELECT target_id FROM "Data".graph_edges_materialized WHERE source_type='gene' AND source_id=%s AND target_type='disease' ORDER BY weight DESC,target_id LIMIT 1''',(gene[0],))
            disease=cur.fetchone()
            endpoints=[('P27348','protein'),(domain[0],'domain')]
            if disease: endpoints.append((disease[0],'disease'))
        conn.rollback()
        nn='SELECT * FROM "Data".find_nearest_neighbors(%s,%s,%s,%s,%s,%s,%s,%s)'
        cp='SELECT * FROM "Data".find_connecting_paths(%s,%s,%s,%s,%s,%s,%s,%s,%s)'
        bfs='SELECT * FROM "Data".find_reachable_entities(%s,%s,%s,%s,%s)'
        rp='SELECT * FROM "Data".find_relationship_paths(%s,%s,%s::jsonb,%s,%s,%s)'
        for w in WEIGHTS:
            for adjmode in ADJUSTMENTS:
                for target in (('protein',) if a.quick else ('protein','domain','disease')):
                    add('nearest',target,nn,('P31946','protein',10,target,3,'B',w,adjmode),graph='B',weight=w,adjustment=adjmode,hops=3,n=10)
                for end,typ in (endpoints[:1] if a.quick else endpoints):
                    add('connecting',typ+':'+end,cp,('P31946','protein',end,typ,5,3,'B',w,adjmode),graph='B',weight=w,adjustment=adjmode,hops=3,n=5)
        for h in (2,3) if a.quick else (1,2,3,4):
            add('bfs','protein',bfs,('P31946','protein',h,'protein','B'),graph='B',hops=h)
        for label,patterns,combine in [('shared_domain',[['protein_domain','protein_domain']],'all'),('shared_go',[['protein_go','protein_go']],'all'),('domain_AND_GO',[['protein_domain','protein_domain'],['protein_go','protein_go']],'all'),('domain_OR_GO',[['protein_domain','protein_domain'],['protein_go','protein_go']],'any'),('shared_domain_gene',[['protein_domain','protein_domain','protein_gene']],'all')]:
            add('relationship',label,rp,('P31946','protein',json.dumps(patterns),combine,'B',False),graph='B',combine=combine)
        # A/B first, alternating order by round; remaining cases randomized per round.
        rng=random.Random(341)
        for rep in range(a.repeats+1):
            order=cases[:2] if rep%2==0 else cases[:2][::-1]; rest=cases[2:]; rng.shuffle(rest)
            for case in order+rest:
                meta={k:v for k,v in case.items() if k not in ('sql','args')}; cid=cases.index(case)
                try:
                    with conn.cursor() as cur:
                        setup(cur); t=time.perf_counter(); cur.execute('EXPLAIN (ANALYZE, BUFFERS, FORMAT JSON) '+case['sql'],case['args']); doc=cur.fetchone()[0][0]; wall=(time.perf_counter()-t)*1000
                    conn.rollback()
                    if rep:
                        row=dict(case_id=cid,repeat=rep,**meta,execution_ms=doc['Execution Time'],planning_ms=doc['Planning Time'],wall_ms=wall,rows=doc['Plan']['Actual Rows'],shared_hits=doc['Plan'].get('Shared Hit Blocks',0),shared_reads=doc['Plan'].get('Shared Read Blocks',0),temp_reads=doc['Plan'].get('Temp Read Blocks',0),temp_writes=doc['Plan'].get('Temp Written Blocks',0)); trials.append(row); plans.append({'case_id':cid,'repeat':rep,'plan':doc})
                        print(f'{rep}/{a.repeats} {cid+1}/{len(cases)} {meta}: {row["execution_ms"]:.3f} ms',flush=True)
                except Exception as exc:
                    conn.rollback(); errors.append(dict(case_id=cid,phase='warmup' if not rep else 'timing',repeat=rep,error=str(exc))); print('ERROR',cid,str(exc),flush=True)
                write(a.out/'runtime_trials.csv',trials); write(a.out/'errors.csv',errors)
            # Save progress after each round.
            (a.out/'plans.json').write_text(json.dumps(plans,indent=2))
        for cid,case in enumerate(cases):
            rows=[r for r in trials if r['case_id']==cid]; meta={k:v for k,v in case.items() if k not in ('sql','args')}
            result=dict(case_id=cid,**meta,successful_repeats=len(rows),requested_repeats=a.repeats)
            if rows:
                for col in ('execution_ms','planning_ms','wall_ms','rows','shared_hits','shared_reads','temp_reads','temp_writes'): result['median_'+col]=statistics.median(r[col] for r in rows)
                result['min_execution_ms']=min(r['execution_ms'] for r in rows); result['max_execution_ms']=max(r['execution_ms'] for r in rows)
            if rows and not a.no_counts and case['algorithm']!='adjacency':
                try:
                    with conn.cursor() as cur: setup(cur); result.update(counts(cur,case,notices))
                except Exception as exc: errors.append(dict(case_id=cid,phase='counts',error=str(exc))); print('COUNTER ERROR',cid,str(exc),flush=True)
                finally: conn.rollback()
            summary.append(result); write(a.out/'summary.csv',summary); write(a.out/'errors.csv',errors)
        aa,bb=summary[:2]
        if aa['successful_repeats']==bb['successful_repeats']==a.repeats and bb['median_execution_ms']>0:
            comparison=dict(A_median_ms=aa['median_execution_ms'],B_median_ms=bb['median_execution_ms'],speedup_A_over_B=aa['median_execution_ms']/bb['median_execution_ms'],A_median_planning_ms=aa['median_planning_ms'],B_median_planning_ms=bb['median_planning_ms'],A_median_shared_hits=aa['median_shared_hits'],B_median_shared_hits=bb['median_shared_hits'],adjacency_result_parity=True)
            write(a.out/'adjacency_comparison.csv',[comparison]); print('A/B comparison:',comparison)
        # Equal case weighting; only rank configurations with complete timed coverage.
        ranking=[]
        for alg in ('nearest','connecting'):
            group=[r for r in summary if r['algorithm']==alg]; expected=len({r['case'] for r in group})
            for w in WEIGHTS:
                for adjmode in ADJUSTMENTS:
                    rs=[r for r in group if r['weight']==w and r['adjustment']==adjmode and r['successful_repeats']==a.repeats]
                    if len(rs)!=expected: continue
                    row=dict(algorithm=alg,weight=w,adjustment=adjmode,cases=len(rs),mean_case_median_ms=statistics.mean(r['median_execution_ms'] for r in rs))
                    if all('expanded' in r for r in rs): row['mean_expanded']=statistics.mean(r['expanded'] for r in rs)
                    ranking.append(row)
        ranking.sort(key=lambda r:(r['algorithm'],r['mean_case_median_ms'])); write(a.out/'configuration_ranking.csv',ranking)
        (a.out/'cases.json').write_text(json.dumps(cases,indent=2)); print('Results:',a.out)
        for alg in ('nearest','connecting'):
            best=next((r for r in ranking if r['algorithm']==alg),None); print('Fastest complete configuration:',best)
        print('Timing ranks reflect speed, not biological validity. See errors.csv for incomplete tests.')

if __name__=='__main__': main()
