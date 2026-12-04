"""Step 5A-C: read-only neighborhood adjustment benchmark. Place in backend/analysis.
Requires existing benchmark_schema_adjustment.py, benchmark_weight_models.py,
weight_statistics.py and their dependencies. No new database objects.
"""
import argparse, csv, heapq, json, random, time
from pathlib import Path
from collections import Counter
import numpy as np
import benchmark_schema_adjustment as sa
import benchmark_weight_models as bm

OUT=Path(__file__).resolve().parent/'results'/'neighborhood_adjustment'
MODES=['none','schema-aware','binary','binary-conservative','saturating','fraction','logarithmic']

def degrees(g):
    # Count incident edges by neighbor type. In this schema each type pair has
    # exactly one relation; Interaction contributes both endpoints.
    n=len(g.nodes); t=len(sa.TYPES)
    d=np.zeros((n,t),dtype=np.int32)
    np.add.at(d,(g.u,g.types[g.v]),1)
    np.add.at(d,(g.v,g.types[g.u]),1)
    assert np.array_equal(d.sum(axis=1),g.degree)
    return d

def relevance(g,d,target,mode,k):
    a=sa.coefficients(target,.3,.3)
    forward=(a[g.types]>0)
    count=(d*forward).sum(axis=1)
    if mode.startswith('binary'): q=(count>0).astype(float)
    elif mode=='saturating': q=count/(count+k)
    elif mode=='fraction': q=np.divide(count,g.degree,out=np.zeros(len(count),float),where=g.degree>0)
    elif mode=='logarithmic': q=np.minimum(1,np.log1p(count)/np.log1p(k))
    else: q=np.zeros(len(count))
    q[g.types==sa.TYPES.index(target)]=1
    return count,q

def coefficient(s,q,mode,at_target=False):
    if mode=='none': return 0.
    if mode=='schema-aware' or at_target or s<0: return s
    if s>0:
        return .3*q if mode=='binary-conservative' else .3*(2*q-1)
    return .3*q

def search(g,start,target,k,hmax,m,mode,q):
    ti=sa.TYPES.index(target); a=sa.coefficients(target,.3,.3); w=g.weights[:,m]
    heap=[(-1.,0,start,(),())]; best={(start,0):1.}; returned=set(); results=[]
    pops=expanded=examined=lookups=0
    while heap:
        neg,h,u,path,es=heapq.heappop(heap); score=-neg; pops+=1
        if score!=best.get((u,h)) or any(best.get((u,j),-1.)>=score for j in range(h)):continue
        if u!=start and g.types[u]==ti and u not in returned:
            returned.add(u);results.append((u,score,h,path,es))
            if len(results)==k:break
        if h==hmax:continue
        expanded+=1;nh=h+1;ut=int(g.types[u])
        for vv,ee in g.neighbors(u):
            v,e=int(vv),int(ee);vt=int(g.types[v]);examined+=1
            if nh==hmax and vt!=ti:continue
            lookups+=1
            c=coefficient(float(a[ut,vt]),float(q[v]),mode,vt==ti)
            ns=score*sa.adjust(float(w[e]),c)
            if any(best.get((v,j),-1.)>=ns for j in range(nh+1)):continue
            best[v,nh]=ns;heapq.heappush(heap,(-ns,nh,v,path+(v,),es+(e,)))
    return results,dict(states_popped=pops,states_expanded=expanded,adjacency_entries_examined=examined,weight_evaluations=lookups,states_discovered=len(best))

def self_test():
    nodes=[('Protein','A'),('Protein','B'),('Gene','G'),('Disease','D'),('Gene','X'),('Domain','Y')]
    u=[0,0,0,1,2,0];v=[1,2,4,2,3,5];w=np.array([.95,.8,.8,.9,.8,1.]);g=bm.Graph(nodes,u,v,[0]*6,[1]*6,[1]*6,w,w[:,None],['test'])
    d=degrees(g); c,q=relevance(g,d,'Disease','binary',5)
    assert c[2]==1 and c[4]==0 and q[3]==1
    assert coefficient(.3,0,'binary')==-.3 and coefficient(.3,0,'binary-conservative')==0
    assert coefficient(0,1,'binary')==.3 and coefficient(-.3,1,'binary')==-.3
    for t in sa.TYPES:
        a=sa.coefficients(t,.3,.3);ti=sa.TYPES.index(t)
        for mode in MODES:
            _,q=relevance(g,d,t,mode,5)
            for h in (1,2,3,4):
                res,_=search(g,0,t,10,h,0,mode,q)
                if mode in ('none','schema-aware'):
                    b=.3 if mode=='schema-aware' else 0
                    assert res==sa.search(g,0,t,10,h,0,b,b)[0]
                expected={}
                def walk(x,j,s):
                    if x!=0 and g.types[x]==ti:expected[x]=max(expected.get(x,(-1,0)),(s,-j))
                    if j==h:return
                    for y,e in g.neighbors(x):
                        y,e=int(y),int(e);z=coefficient(float(a[g.types[x],g.types[y]]),float(q[y]),mode,g.types[y]==ti)
                        assert -.3<=z<=.3
                        walk(y,j+1,s*sa.adjust(w[e],z))
                walk(0,0,1.)
                assert [(x[0],x[1],-x[2]) for x in res]==[(x,s,j) for x,(s,j) in sorted(expected.items(),key=lambda r:(-r[1][0],-r[1][1],r[0]))]
    print('Degree counts, adjustment bounds, control parity and exhaustive tiny-graph tests passed.')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true');p.add_argument('--quick',action='store_true');p.add_argument('--starts-per-type',type=int,default=3);p.add_argument('--max-hops',type=int,default=3);p.add_argument('--k',type=int,default=10);p.add_argument('--seed',type=int,default=341);p.add_argument('--repeats',type=int,default=1);p.add_argument('--reference-degree',type=float,default=5);args=p.parse_args()
    if args.self_test:self_test();return
    if min(args.starts_per_type,args.max_hops,args.k,args.repeats,args.reference_degree)<=0:p.error('Positive parameters required')
    old=bm.MODELS;bm.MODELS=sa.BASE_MODELS
    try:g,pop,counts=bm.load_graph(.05)
    finally:bm.MODELS=old
    OUT.mkdir(parents=True,exist_ok=True);sa.OUT=OUT
    modes=MODES if not args.quick else MODES[:4]
    d=degrees(g); qs={}; stats=[]
    for t in sa.TYPES:
        for mode in modes:
            c,q=relevance(g,d,t,mode,args.reference_degree);qs[t,mode]=q
            for i,typ in enumerate(sa.TYPES):
                mask=g.types==i; x=c[mask]; z=q[mask]
                stats.append(dict(target_type=t,entity_type=typ,mode=mode,entities=len(x),forward_connected=int((x>0).sum()),forward_fraction=sa.mean(x>0),degree_mean=sa.mean(x),degree_median=float(np.median(x)) if len(x) else None,relevance_mean=sa.mean(z)))
    sa.write('neighborhood_statistics.csv',stats)
    gene=g.types==sa.TYPES.index('Gene'); linked=gene&(d[:,sa.TYPES.index('Protein')]>0); disease=d[:,sa.TYPES.index('Disease')]>0
    sa.write('gateway_statistics.csv',[dict(protein_linked_genes=int(linked.sum()),protein_linked_genes_with_disease=int((linked&disease).sum()),fraction=sa.mean(disease[linked]))])
    starts=bm.choose_starts(g,1 if args.quick else args.starts_per_type,args.seed)
    sa.write('starting_entities.csv',[dict(start_type=g.nodes[u][0],start_id=g.nodes[u][1],stratum=tag,total_degree=int(g.degree[u])) for u,tag in starts])
    jobs=[(u,tag,t) for u,tag in starts for t in sa.TYPES];rng=random.Random(args.seed);rows=[];ranks=[];usage=[]
    manifest=dict(args=vars(args),modes=modes,base_modes=sa.BASES,entity_counts=pop,edge_counts=counts,query_count=len(jobs),completed_queries=0,notes='Relevance precomputed in memory; no biological labels; timing excludes preprocessing and SQL lookups.')
    def save():
        sa.write('query_metrics.csv',rows);sa.write('ranked_results.csv',ranks);sa.write('path_usage.csv',usage)
        keys=['base_mode','adjustment_mode'];sa.write('model_summary.csv',sa.summarize(rows,keys));sa.write('target_summary.csv',sa.summarize(rows,keys+['target_type']));sa.write('type_pair_summary.csv',sa.summarize(rows,keys+['start_type','target_type']));(OUT/'experiment_config.json').write_text(json.dumps(manifest,indent=2))
    (OUT/'experiment_config.json').write_text(json.dumps(manifest,indent=2))
    for qi,(u,tag,t) in enumerate(jobs,1):
        common=dict(query_id=f'Q{qi:03}',start_type=g.nodes[u][0],start_id=g.nodes[u][1],target_type=t,stratum=tag,max_hops=args.max_hops,k=args.k)
        direct={int(v) for v,e in g.neighbors(u) if g.nodes[int(v)][0]==t and int(v)!=u}; evidence={}
        for v,e in g.neighbors(u):
            v,e=int(v),int(e)
            if v in direct and g.rel_names[int(g.rel[e])] in ('Interaction','Gene_Disease'):evidence[v]=max(evidence.get(v,0),float(g.evidence[e]))
        ref=set()
        if evidence:
            cutoff=sorted(evidence.values(),reverse=True)[min(args.k,len(evidence))-1];ref={v for v,s in evidence.items() if s>=cutoff}
        order=[(m,z) for m in range(3) for z in modes];rng.shuffle(order);computed={}
        for m,z in order:
            times=[]
            for _ in range(args.repeats):
                now=time.perf_counter();res,st=search(g,u,t,args.k,args.max_hops,m,z,qs[t,z]);times.append((time.perf_counter()-now)*1000)
            computed[m,z]=(res,st,float(np.median(times)))
        a=sa.coefficients(t,.3,.3);ti=sa.TYPES.index(t)
        for m in range(3):
            control=[x[0] for x in computed[m,'none'][0]]
            for z in modes:
                res,st,ms=computed[m,z];ids=[x[0] for x in res];assert len(ids)==len(control)
                meta=dict(**common,base_mode=sa.BASES[m],adjustment_mode=z);hops=[];scores=[];rawscores=[];internal=[];ec=Counter();patterns=Counter();changes=Counter();q=qs[t,z]
                for rank,(v,s,h,path,es) in enumerate(res,1):
                    hops.append(h);scores.append(s);internal.extend(int(g.degree[x]) for x in path[:-1]);detail=[];raw=1.;nodes=(u,)+path;pattern=' -> '.join(g.nodes[x][0] for x in nodes);patterns[pattern]+=1
                    for x,y,e in zip(nodes,nodes[1:],es):
                        xt,yt=int(g.types[x]),int(g.types[y]);delta=int(sa.D[xt,ti]-sa.D[yt,ti]);coef=coefficient(float(a[xt,yt]),float(q[y]),z,yt==ti);w=float(g.weights[e,m]);raw*=w;rel=g.rel_names[int(g.rel[e])];ec[rel]+=1;changes[delta]+=1
                        detail.append(dict(source_type=g.nodes[x][0],source_id=g.nodes[x][1],target_type=g.nodes[y][0],target_id=g.nodes[y][1],relationship=rel,source_evidence=float(g.evidence[e]),base_weight=w,adjustment=coef,weight=sa.adjust(w,coef),schema_delta=delta,neighbor_relevance=float(q[y])))
                    rawscores.append(raw);ranks.append(dict(**meta,rank=rank,entity_id=g.nodes[v][1],score=s,base_path_score=raw,hops=h,pattern=pattern,path_json=json.dumps(detail,separators=(',',':'))))
                n=len(res);total=sum(ec.values());rows.append(dict(**meta,results=n,elapsed_ms=ms,mean_hops=sa.mean(hops),tie_fraction=1-len(set(scores))/n if n else None,direct_coverage=len(set(ids)&direct)/len(direct) if direct else None,strong_direct_retention=len(set(ids)&ref)/min(args.k,len(ref)) if ref else None,mean_internal_degree=sa.mean(internal),interaction_edge_fraction=ec['Interaction']/total if total else None,away_edge_fraction=changes[-1]/total if total else None,toward_edge_fraction=changes[1]/total if total else None,jaccard_vs_control=bm.overlap(ids,control),prefix_overlap_vs_control=bm.prefix_overlap(ids,control,args.k),mean_base_score_of_returned_paths=sa.mean(rawscores),mean_effective_score=sa.mean(scores),**st))
                for kind,counter in [('relationship',ec),('pattern',patterns)]:
                    for label,cnt in counter.items():usage.append(dict(**meta,kind=kind,label=label,count=cnt))
        print(f'{qi}/{len(jobs)}: {common["start_id"]} -> {t}: {len(order)} searches',flush=True)
        if qi%5==0 or qi==len(jobs):manifest['completed_queries']=qi;save()
    print(f'Complete: {OUT}')

if __name__=='__main__':main()
