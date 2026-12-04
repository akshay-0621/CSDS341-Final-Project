"""Step 4: schema-distance bounded linear adjustment. Run in backend/analysis.
Uses benchmark_weight_models.py and weight_statistics.py. Read-only database.
"""
import argparse
import csv
import heapq
import itertools
import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import benchmark_weight_models as bm

TYPES = bm.TYPES
BASES = ['original', 'inverse-degree', 'normalized']
BASE_MODELS = [('original','none'), ('symmetric_mild','none'), ('symmetric_mild','percentile_except_pg')]
TRANSITIONS = [('Protein','Gene'),('Gene','Disease'),('Protein','Domain'),('Protein','GO_Term'),('Domain','GO_Term'),('Protein','Protein')]
OUT = Path(__file__).resolve().parent / 'results' / 'schema_adjustment'


def distances():
    d = np.full((len(TYPES),len(TYPES)), 99, dtype=int)
    np.fill_diagonal(d,0)
    for a,b in TRANSITIONS:
        i,j = TYPES.index(a), TYPES.index(b)
        if i != j: d[i,j] = d[j,i] = 1
    for k in range(len(TYPES)):
        d = np.minimum(d, d[:,k,None]+d[None,k,:])
    return d

D = distances()


def adjust(w,a):
    return w+a*(1-w) if a>=0 else w*(1+a)


def coefficients(target,boost,penalty):
    d = D[:,TYPES.index(target)]
    delta = d[:,None]-d[None,:]
    return np.where(delta>0,boost,np.where(delta<0,-penalty,0.))


def search(g,start,target,k,max_hops,model,boost,penalty):
    """Same hop-bounded search and tie ordering as Step 3C; no new pruning."""
    target_idx = TYPES.index(target)
    a = coefficients(target,boost,penalty)
    w = g.weights[:,model]
    heap=[(-1.,0,start,(),())]; best={(start,0):1.}; returned=set(); results=[]
    pops=expanded=examined=lookups=0
    while heap:
        neg,h,u,path,es=heapq.heappop(heap); score=-neg; pops+=1
        if score!=best.get((u,h)): continue
        if any(best.get((u,j),-1.)>=score for j in range(h)): continue
        if u!=start and g.types[u]==target_idx and u not in returned:
            returned.add(u); results.append((u,score,h,path,es))
            if len(results)==k: break
        if h==max_hops: continue
        expanded+=1; nh=h+1; ut=int(g.types[u])
        for vv,ee in g.neighbors(u):
            v,e=int(vv),int(ee); examined+=1; vt=int(g.types[v])
            if nh==max_hops and vt!=target_idx: continue
            lookups+=1
            ns=score*adjust(float(w[e]),float(a[ut,vt]))
            if any(best.get((v,j),-1.)>=ns for j in range(nh+1)): continue
            best[v,nh]=ns
            heapq.heappush(heap,(-ns,nh,v,path+(v,),es+(e,)))
    return results,dict(states_popped=pops,states_expanded=expanded,adjacency_entries_examined=examined,weight_evaluations=lookups,states_discovered=len(best))


def write(name,rows):
    if not rows: return
    with (OUT/name).open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)


def mean(x): return float(np.mean(x)) if len(x) else None


def summarize(rows,keys):
    groups=defaultdict(list)
    for r in rows: groups[tuple(r[k] for k in keys)].append(r)
    fields=['results','elapsed_ms','states_expanded','states_popped','adjacency_entries_examined','weight_evaluations','states_discovered','mean_hops','tie_fraction','direct_coverage','strong_direct_retention','mean_internal_degree','interaction_edge_fraction','away_edge_fraction','toward_edge_fraction','jaccard_vs_control','prefix_overlap_vs_control','mean_base_score_of_returned_paths','mean_effective_score']
    out=[]
    for key,rs in groups.items():
        item=dict(zip(keys,key)); item['queries']=len(rs)
        for f in fields: item[f]=mean([r[f] for r in rs if r[f] is not None])
        out.append(item)
    return out


def self_test():
    assert D[TYPES.index('Domain'),TYPES.index('Disease')]==3
    for t in TYPES:
        a=coefficients(t,.25,.4)
        for x,y in TRANSITIONS:
            i,j=TYPES.index(x),TYPES.index(y)
            assert abs(D[i,TYPES.index(t)]-D[j,TYPES.index(t)])<=1
            assert a[i,j] in (-.4,0,.25)
    for w in np.linspace(0,1,101):
        assert 0<=adjust(w,-.4)<=w<=adjust(w,.25)<=1
    nodes=[('Protein','A'),('Protein','B'),('Gene','G'),('Disease','D'),('Domain','X')]
    u=[0,0,1,2,0]; v=[1,2,2,3,4]; w=np.array([.95,.4,.9,.8,1.])
    g=bm.Graph(nodes,u,v,[0]*5,[1]*5,[1]*5,w,w[:,None],['test'])
    for t in TYPES:
        for h in (1,2,3,4):
            old,_=bm.search(g,0,t,10,h,0); new,_=search(g,0,t,10,h,0,0,0)
            assert old==new
            for boost,penalty in ((.25,.25),(.4,0),(0,.4)):
                a=coefficients(t,boost,penalty); expected={}
                def walk(u,h0,s):
                    if u!=0 and g.nodes[u][0]==t:
                        candidate=(s,-h0)
                        if candidate>expected.get(u,(-1,0)): expected[u]=candidate
                    if h0==h:return
                    for v,e in g.neighbors(u):
                        v,e=int(v),int(e); walk(v,h0+1,s*adjust(w[e],a[g.types[u],g.types[v]]))
                walk(0,0,1.)
                res,_=search(g,0,t,10,h,0,boost,penalty)
                assert [(x[0],x[1],-x[2]) for x in res]==[(u,s,h0) for u,(s,h0) in sorted(expected.items(),key=lambda x:(-x[1][0],-x[1][1],x[0]))]
    print('Schema distances, bounded adjustment, baseline parity and exhaustive tiny-graph tests passed.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true');p.add_argument('--quick',action='store_true')
    p.add_argument('--starts-per-type',type=int,default=3);p.add_argument('--max-hops',type=int,default=3)
    p.add_argument('--k',type=int,default=10);p.add_argument('--seed',type=int,default=341);p.add_argument('--repeats',type=int,default=1)
    p.add_argument('--strengths',type=float,nargs='+',default=[0,.15,.30,.45],help='Cartesian grid of boost and penalty fractions; include zero')
    args=p.parse_args()
    if args.self_test:self_test();return
    if min(args.starts_per_type,args.max_hops,args.k,args.repeats)<1 or 0 not in args.strengths or any(not 0<=x<1 for x in args.strengths):p.error('Positive counts and strengths in [0,1), including zero, required')
    strengths=sorted(set(args.strengths)); configs=list(itertools.product(strengths,repeat=2))
    if args.quick: configs=[(0.,0.),(.30,0.),(0.,.30),(.30,.30)]
    # Restrict Step 3C loader to the selected models; do not edit its file.
    previous=bm.MODELS;bm.MODELS=BASE_MODELS
    try:g,pop,counts=bm.load_graph(.05)
    finally:bm.MODELS=previous
    starts=bm.choose_starts(g,1 if args.quick else args.starts_per_type,args.seed)
    OUT.mkdir(parents=True,exist_ok=True)
    for f in ('schema_distances.csv','adjustment_matrix.csv','starting_entities.csv','query_metrics.csv','ranked_results.csv','model_summary.csv','target_summary.csv','type_pair_summary.csv','path_usage.csv','experiment_config.json'):(OUT/f).unlink(missing_ok=True)
    write('schema_distances.csv',[dict(source_type=t,**{s:int(D[i,j]) for j,s in enumerate(TYPES)}) for i,t in enumerate(TYPES)])
    write('adjustment_matrix.csv',[dict(target_type=t,source_type=x,neighbor_type=y,boost=b,penalty=p,adjustment=float(coefficients(t,b,p)[TYPES.index(x),TYPES.index(y)])) for b,p in configs for t in TYPES for x,y in sorted(set(TRANSITIONS+[(b,a) for a,b in TRANSITIONS]))])
    write('starting_entities.csv',[dict(start_type=g.nodes[u][0],start_id=g.nodes[u][1],stratum=tag,total_degree=int(g.degree[u])) for u,tag in starts])
    jobs=[(u,tag,t) for u,tag in starts for t in TYPES]; rng=random.Random(args.seed)
    manifest=dict(args=vars(args),configs=configs,base_modes=BASES,entity_counts=pop,edge_counts=counts,query_count=len(jobs),completed_queries=0,notes='Schema distance change only; no new pruning. No biological relevance labels. Timings in-memory only.')
    def save_manifest(): (OUT/'experiment_config.json').write_text(json.dumps(manifest,indent=2))
    save_manifest(); rows=[]; ranks=[]; usage=[]
    for qi,(u,tag,t) in enumerate(jobs,1):
        common=dict(query_id=f'Q{qi:03}',start_type=g.nodes[u][0],start_id=g.nodes[u][1],target_type=t,stratum=tag,max_hops=args.max_hops,k=args.k)
        direct={int(v) for v,e in g.neighbors(u) if g.nodes[int(v)][0]==t and int(v)!=u}
        evidence={}
        for v,e in g.neighbors(u):
            v,e=int(v),int(e)
            if v in direct and g.rel_names[int(g.rel[e])] in ('Interaction','Gene_Disease'):evidence[v]=max(evidence.get(v,0),float(g.evidence[e]))
        ref=set()
        if evidence:
            cutoff=sorted(evidence.values(),reverse=True)[min(args.k,len(evidence))-1];ref={v for v,s in evidence.items() if s>=cutoff}
        computed={}; order=list(itertools.product(range(3),configs));rng.shuffle(order)
        for m,(b,pn) in order:
            times=[]
            for _ in range(args.repeats):
                now=time.perf_counter();res,stats=search(g,u,t,args.k,args.max_hops,m,b,pn);times.append((time.perf_counter()-now)*1000)
            computed[m,b,pn]=(res,stats,float(np.median(times)))
        for m in range(3):
            control=[x[0] for x in computed[m,0,0][0]]
            for b,pn in configs:
                res,stats,ms=computed[m,b,pn];ids=[x[0] for x in res]
                if len(ids)!=len(control):raise AssertionError('Positive adjustments changed result count')
                a=coefficients(t,b,pn); meta=dict(**common,base_mode=BASES[m],boost=b,penalty=pn)
                hops=[];scores=[];rawscores=[];internal=[];edge_count=Counter();patterns=Counter();changes=Counter()
                for rank,(v,s,h,path,es) in enumerate(res,1):
                    hops.append(h);scores.append(s);internal.extend(int(g.degree[x]) for x in path[:-1]); detail=[];rawscore=1.;nodes=(u,)+path
                    pattern=' -> '.join(g.nodes[x][0] for x in nodes);patterns[pattern]+=1
                    for x,y,e in zip(nodes,nodes[1:],es):
                        xt,yt=int(g.types[x]),int(g.types[y]);delta=int(D[xt,TYPES.index(t)]-D[yt,TYPES.index(t)]);coef=float(a[xt,yt]);w=float(g.weights[e,m]);rawscore*=w;rel=g.rel_names[int(g.rel[e])];edge_count[rel]+=1;changes[delta]+=1
                        detail.append(dict(source_type=g.nodes[x][0],source_id=g.nodes[x][1],target_type=g.nodes[y][0],target_id=g.nodes[y][1],relationship=rel,source_evidence=float(g.evidence[e]),base_weight=w,adjustment=coef,weight=adjust(w,coef),schema_delta=delta))
                    rawscores.append(rawscore);ranks.append(dict(**meta,rank=rank,entity_id=g.nodes[v][1],score=s,base_path_score=rawscore,hops=h,pattern=pattern,path_json=json.dumps(detail,separators=(',',':'))))
                n=len(res);total=sum(edge_count.values())
                rows.append(dict(**meta,results=n,elapsed_ms=ms,mean_hops=mean(hops),tie_fraction=1-len(set(scores))/n if n else None,direct_coverage=len(set(ids)&direct)/len(direct) if direct else None,strong_direct_retention=len(set(ids)&ref)/min(args.k,len(ref)) if ref else None,mean_internal_degree=mean(internal),interaction_edge_fraction=edge_count['Interaction']/total if total else None,away_edge_fraction=changes[-1]/total if total else None,toward_edge_fraction=changes[1]/total if total else None,jaccard_vs_control=bm.overlap(ids,control),prefix_overlap_vs_control=bm.prefix_overlap(ids,control,args.k),mean_base_score_of_returned_paths=mean(rawscores),mean_effective_score=mean(scores),**stats))
                for kind,counter in [('relationship',edge_count),('pattern',patterns)]:
                    for label,c in counter.items():usage.append(dict(**meta,kind=kind,label=label,count=c))
        print(f'{qi}/{len(jobs)} {common["start_type"]}:{common["start_id"]} -> {t}: {len(order)} searches complete',flush=True)
        # Checkpoint every five queries, and on final query.
        if qi%5==0 or qi==len(jobs):
            write('query_metrics.csv',rows);write('ranked_results.csv',ranks);write('path_usage.csv',usage)
            keys=['base_mode','boost','penalty'];write('model_summary.csv',summarize(rows,keys));write('target_summary.csv',summarize(rows,keys+['target_type']));write('type_pair_summary.csv',summarize(rows,keys+['start_type','target_type']))
            manifest['completed_queries']=qi;save_manifest()
    print(f'Complete: {OUT}')

if __name__=='__main__':main()
