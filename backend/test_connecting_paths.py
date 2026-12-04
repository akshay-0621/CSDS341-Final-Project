"""Independent exhaustive bounded-path reference and live A/B validation."""
import argparse,csv,heapq,json,math,os,time
from collections import Counter,defaultdict,deque
from pathlib import Path
from statistics import median
from app.graph_connecting_paths import QUERY,validate,WEIGHT_MODES,ADJUSTMENT_MODES
ROOT=Path(__file__).resolve().parent
REL=[('Protein_Gene','protein','gene','protein_id','ensembl_gene_id','1.0',.025),('Protein_Domain','protein','domain','protein_id','domain_id','1.0',.1),('Protein_GO','protein','go_term','protein_id','go_id','1.0',.125),('Domain_GO','domain','go_term','domain_id','go_id','1.0',.1),('Gene_Disease','gene','disease','ensembl_gene_id','disease_id','association_score::double precision',0),('Interaction','protein','protein','protein1','protein2','combined_score::double precision/1000.0',0)]
TYPES=['protein','gene','disease','domain','go_term']
D=[[0,1,2,1,1],[1,0,1,2,2],[2,1,0,3,3],[1,2,3,0,1],[1,2,3,1,0]]

def distances(adj,end,h):
    d={end:0};q=deque([end])
    while q:
        u=q.popleft()
        if d[u]>=h:continue
        for v,*_ in adj.get(u,()):
            if v not in d:d[v]=d[u]+1;q.append(v)
    return d

def adjustment(adj,u,v,target,mode):
    if mode=='none':return 0.,0.,None
    t=TYPES.index(target[0]);du=D[TYPES.index(u[0])][t];dv=D[TYPES.index(v[0])][t];s=.3*(du-dv);a=s;forward=None
    if mode=='neighborhood' and s>=0 and v[0]!=target[0]:
        forward=any(D[TYPES.index(w[0])][t]<dv for w,*_ in adj.get(v,()))
        a=.3 if forward else -.3 if s>0 else 0.
    return s,a,forward

def edge_detail(adj,u,v,r,w,b,target,am):
    s,a,f=adjustment(adj,u,v,target,am);e=b+a*(1-b) if a>=0 else b*(1+a)
    return dict(source_type=u[0],source_id=u[1],target_type=v[0],target_id=v[1],relationship_type=r,source_evidence=w,base_weight=b,schema_adjustment=s,has_forward_neighbor=f,adjustment=a,weight=e)

def key(path):return tuple(x for e in path for x in (e['relationship_type'],e['target_type'],e['target_id']))
def order(r):return (-r['score'],r['hops'],key(r['path']))

def reference(adj,start,end,n,h,wm,am):
    # Exhaustively visit feasible simple paths; retain only best n in memory.
    d=distances(adj,end,h);best=[]
    def walk(u,seen,path,score):
        if u==end:
            best.append(dict(score=score,hops=len(path),path=path));best.sort(key=order)
            if len(best)>n:best.pop()
            return
        if len(path)>=h:return
        for v,r,w,inv,norm in adj.get(u,()):
            if v in seen or d.get(v,h+1)>h-len(path)-1:continue
            b={'original':w,'inverse-degree':inv,'normalized':norm}[wm];e=edge_detail(adj,u,v,r,w,b,end,am)
            walk(v,seen|{v},path+[e],score*e['weight'])
    if start in d:walk(start,{start},[],1.)
    return [dict(rank=i,**r) for i,r in enumerate(best,1)]

def best_first(adj,start,end,n,h,wm,am):
    # Mirrors the SQL search strategy, independently compared to enumeration.
    q=[(-1.,0,(),start,(start,),[])];out=[];d=distances(adj,end,h)
    while q and len(out)<n:
        neg,depth,k,u,seen,p=heapq.heappop(q)
        if u==end:out.append(dict(rank=len(out)+1,score=-neg,hops=depth,path=p));continue
        if depth>=h:continue
        for v,r,w,inv,norm in adj.get(u,()):
            if v in seen or d.get(v,h+1)>h-depth-1:continue
            b={'original':w,'inverse-degree':inv,'normalized':norm}[wm];e=edge_detail(adj,u,v,r,w,b,end,am)
            heapq.heappush(q,(neg*e['weight'],depth+1,k+(r,*v),v,seen+(v,),p+[e]))
    return out

def self_test():
    adj=defaultdict(list);a,b,c,d=[('protein',x) for x in 'ABCD'];g=('gene','G');z=('disease','Z');x=('domain','A')
    for u,v,r,w in [(a,b,'interaction',.5),(a,c,'interaction',.9),(c,b,'interaction',.9),(a,d,'interaction',0),(d,b,'interaction',1),(b,g,'protein_gene',1),(g,z,'gene_disease',.8),(a,x,'protein_domain',1),(x,b,'protein_domain',1)]:
        adj[u].append((v,r,w,w,w));adj[v].append((u,r,w,w,w))
    for end in [b,z,x,('protein','missing')]:
        for h in range(1,6):
            for n in [1,3,20]:
                for wm in WEIGHT_MODES:
                    for am in ADJUSTMENT_MODES:
                        assert best_first(adj,a,end,n,h,wm,am)==reference(adj,a,end,n,h,wm,am)
    assert reference(adj,a,b,1,2,'original','none')[0]['score']==1
    assert any(r['score']==0 for r in reference(adj,a,b,20,2,'original','none'))
    for args in [('A','protein','A','protein',1,3,'B','original','none'),('A','protein','B','protein',0,3,'B','original','none'),('A','protein','B','protein',1,9,'B','original','none')]:
        try:validate(*args)
        except ValueError:pass
        else:raise AssertionError('invalid parameters accepted')
    print('Synthetic exhaustive reference vs priority search: PASS (cycles, ties, zero weights, typed IDs, bounds, all modes)')

def load(cur):
    adj=defaultdict(list)
    for table,st,et,sk,ek,expr,alpha in REL:
        cur.execute(f'SELECT "{sk}"::text AS a,"{ek}"::text AS b,{expr}::double precision AS w FROM "Data"."{table}"')
        rows=cur.fetchall();da=Counter(r['a'] for r in rows);db=Counter(r['b'] for r in rows)
        def raw(r):return r['w']*math.exp(-alpha*(math.log(da[r['a']])+math.log(db[r['b']]))) if alpha else r['w']
        def k(r):return -da[r['a']]*db[r['b']] if alpha else r['w']
        freq=Counter(k(r) for r in rows);mid={};c=0
        for value,num in sorted(freq.items()):c+=num;mid[value]=c-(num-1)/2
        lo=min(mid.values(),default=0);hi=max(mid.values(),default=0)
        for r in rows:
            u=(st,r['a']);v=(et,r['b']);w=r['w'];inv=raw(r);norm=inv if table=='Protein_Gene' or hi==lo else .05+.95*(mid[k(r)]-lo)/(hi-lo)
            adj[u].append((v,table.lower(),w,inv,norm));adj[v].append((u,table.lower(),w,inv,norm))
        print(f'Loaded {table}: {len(rows):,}',flush=True)
    return adj

def verify(rows,expected,adj,start,end,h,wm,am):
    # Independent floating point implementations may order near-equal scores
    # differently. Verify score/hop optimality with tolerance, plus every edge.
    assert len(rows)==len(expected),(len(rows),len(expected));seen=set();prior=None
    for i,(r,e) in enumerate(zip(rows,expected),1):
        assert r['rank']==i and r['hops']==len(r['path'])<=h
        assert math.isclose(r['score'],e['score'],rel_tol=1e-12,abs_tol=1e-14),(r,e)
        # Only demand identical reference paths for original unadjusted scores,
        # which have the same arithmetic. For weighted modes verify each witness.
        if wm=='original' and am=='none':assert key(r['path'])==key(e['path'])
        k=key(r['path']);assert k not in seen;seen.add(k)
        if prior is not None:assert order(prior)<=order(r)
        prior=r;u=start;visited={u};score=1.
        for edge in r['path']:
            assert (edge['source_type'],edge['source_id'])==u
            v=(edge['target_type'],edge['target_id']);assert v not in visited;visited.add(v)
            match=next((x for x in adj[u] if x[0]==v and x[1]==edge['relationship_type']),None);assert match is not None
            _,rel,w,inv,norm=match;b={'original':w,'inverse-degree':inv,'normalized':norm}[wm];detail=edge_detail(adj,u,v,rel,w,b,end,am)
            for field,value in detail.items():
                if isinstance(value,float):assert math.isclose(edge[field],value,rel_tol=1e-12,abs_tol=1e-14),(field,edge[field],value)
                else:assert edge[field]==value
            score*=edge['weight'];u=v
        assert u==end and math.isclose(score,r['score'],rel_tol=1e-12,abs_tol=1e-14)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true');p.add_argument('--repeats',type=int,default=1);args=p.parse_args();self_test()
    if args.self_test:return
    if args.repeats<1:p.error('Positive repeats required')
    import psycopg
    from psycopg.rows import dict_row
    from dotenv import load_dotenv
    load_dotenv(ROOT/'.env');url=os.getenv('DATABASE_URL')
    if not url:raise SystemExit('DATABASE_URL missing from backend/.env')
    metrics=[];ranked=[]
    with psycopg.connect(url,row_factory=dict_row) as conn,conn.cursor() as cur:
        cur.execute("SET LOCAL statement_timeout = '15min'");cur.execute('SELECT pg_advisory_xact_lock_shared(341,3)');cur.execute('LOCK TABLE "Data"."Protein_Gene", "Data"."Protein_Domain", "Data"."Protein_GO", "Data"."Domain_GO", "Data"."Gene_Disease", "Data"."Interaction" IN SHARE MODE')
        adj=load(cur);start=('protein','P31946')
        domain=sorted(v for v,r,*_ in adj[start] if r=='protein_domain')[0]
        other=sorted(v for v,r,*_ in adj[domain] if v!=start and r=='protein_domain')[0]
        # Use actual linked disease pair, plus representative cross-type query.
        gene=next(u for u in sorted(adj) if u[0]=='gene' and any(v[0]=='disease' for v,*_ in adj[u]));disease=sorted(v for v,*_ in adj[gene] if v[0]=='disease')[0]
        queries=[(start,domain,1),(start,other,2),(start,other,3),(gene,disease,3),(start,('disease','MONDO_0979350'),3)]
        for qi,(s,t,h) in enumerate(queries,1):
            for wm in WEIGHT_MODES:
                for am in ADJUSTMENT_MODES:
                    n=5;expected=reference(adj,s,t,n,h,wm,am);prior=None
                    for gm in ('A','B'):
                        times=[]
                        for _ in range(args.repeats):
                            now=time.perf_counter();cur.execute(QUERY,(s[1],s[0],t[1],t[0],n,h,gm,wm,am));rows=cur.fetchall();times.append((time.perf_counter()-now)*1000);verify(rows,expected,adj,s,t,h,wm,am)
                            if prior is None:prior=rows
                            else:assert rows==prior,'A/B or repeated execution mismatch'
                        meta=dict(query=qi,start_type=s[0],start_id=s[1],end_type=t[0],end_id=t[1],max_hops=h,n=n,weight_mode=wm,adjustment_mode=am,graph_method=gm)
                        metrics.append(dict(**meta,results=len(rows),median_client_ms=median(times),repeats=args.repeats,reference='PASS'))
                        ranked.extend(dict(**meta,rank=r['rank'],score=r['score'],hops=r['hops'],path_json=json.dumps(r['path'])) for r in rows)
                        print(f'Q{qi} {wm} {am} {gm}: {len(rows)} paths, {median(times):.2f} ms PASS',flush=True)
    out=ROOT/'analysis/results/connecting_paths';out.mkdir(parents=True,exist_ok=True)
    for name,data in [('query_metrics.csv',metrics),('ranked_results.csv',ranked)]:
        if data:
            with (out/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print(f'{len(metrics)//2} A/B comparisons passed; {out}')
if __name__=='__main__':main()
