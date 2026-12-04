"""Step 3C: exact hop-bounded ranking experiments, run in backend/analysis.
Read-only database snapshot. Requires existing weight_statistics.py and numpy.
No normalization other than bounded percentile. Outputs local CSV/JSON.
"""
import argparse
import csv
import heapq
import itertools
import json
import math
import os
import random
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

RAW = ['original','symmetric_mild','symmetric_moderate','symmetric_strong',
       'asymmetric_mild','asymmetric_moderate','asymmetric_strong',
       'logarithmic_mild','logarithmic_moderate','logarithmic_strong','information_content']
# Keep PG at its raw base weight, so models whose non-PG ordering is identical
# can still differ on PG. These variants explicitly test that exception.
PCT = ['original','symmetric_mild','symmetric_moderate','symmetric_strong',
       'asymmetric_mild','asymmetric_moderate','asymmetric_strong',
       'logarithmic_mild','logarithmic_moderate','logarithmic_strong','information_content']
MODELS = [(m,'none') for m in RAW] + [(m,'percentile_except_pg') for m in PCT]
TYPES = ['Disease','Domain','Gene','GO_Term','Protein']
OUTPUT = Path(__file__).resolve().parent/'results'/'ranking_benchmark'


def percentile(x, floor):
    """Rescaled average ranks, matching Step 3B; preserve constants."""
    x=np.asarray(x)
    if not x.size or x.min()==x.max(): return np.asarray(x,dtype=float).copy()
    _, inv, cnt=np.unique(x,return_inverse=True,return_counts=True)
    ranks=np.cumsum(cnt)-(cnt-1)/2
    return floor+(1-floor)*((ranks-ranks[0])/(ranks[-1]-ranks[0]))[inv]


def normalized(base, model, relation, da, db, alphas, floor):
    if relation=='Protein_Gene' or not len(base) or base.min()==base.max(): return base.copy()
    if relation in ('Interaction','Gene_Disease'): return percentile(base,floor)
    if model.startswith(('symmetric','logarithmic')):
        key=-(da.astype(np.int64)*db.astype(np.int64))
    elif model.startswith('asymmetric'):
        _,a,b=alphas
        # Fixed ratio of endpoint exponents; scaling both does not change ranks.
        # Round only the log-ordering key to merge numerical near-ties.
        key=np.round(-a*np.log(da)-b*np.log(db),12)
    elif model=='information_content': key=-db.astype(np.int64)
    else: key=base
    return percentile(key,floor)


class Graph:
    def __init__(self,nodes,u,v,rel,da,db,evidence,weights,rel_names):
        self.nodes=nodes; self.lookup={n:i for i,n in enumerate(nodes)}
        self.u=np.asarray(u,dtype=np.int32); self.v=np.asarray(v,dtype=np.int32)
        self.rel=np.asarray(rel,dtype=np.int8);self.da=np.asarray(da);self.db=np.asarray(db)
        self.evidence=np.asarray(evidence);self.weights=np.asarray(weights);self.rel_names=rel_names
        self.types=np.array([TYPES.index(t) for t,_ in nodes],dtype=np.int8)
        src=np.concatenate((self.u,self.v)); dst=np.concatenate((self.v,self.u))
        eid=np.tile(np.arange(len(self.u),dtype=np.int32),2)
        order=np.lexsort((eid,dst,src)); self.dst=dst[order];self.eid=eid[order]
        self.degree=np.bincount(src,minlength=len(nodes));self.ptr=np.r_[0,np.cumsum(self.degree)]
        self.hub_cutoff={t:float(np.percentile(self.degree[(self.types==i)&(self.degree>0)],95)) if np.any((self.types==i)&(self.degree>0)) else None for i,t in enumerate(TYPES)}
    def neighbors(self,u):
        return zip(self.dst[self.ptr[u]:self.ptr[u+1]],self.eid[self.ptr[u]:self.ptr[u+1]])


def load_graph(floor):
    import weight_statistics as ws
    ws.load_dotenv(ws.BACKEND/'.env');url=os.getenv('DATABASE_URL')
    if not url: raise RuntimeError('DATABASE_URL missing')
    chunks=[]; nodes=[];counts={};pop={};rel_names=[]
    with ws.psycopg.connect(url) as conn:
        conn.execute('SET TRANSACTION ISOLATION LEVEL REPEATABLE READ, READ ONLY')
        for t in TYPES:
            rows=conn.execute(ws.sql.SQL('SELECT {}::text FROM {} ORDER BY 1').format(ws.sql.Identifier(ws.KEYS[t]),ws.sql.Identifier('Data',t))).fetchall()
            pop[t]=len(rows);nodes.extend((t,x[0]) for x in rows)
        # Match the SQL graph type ordering (lower-case type names).
        nodes.sort(key=lambda x:(x[0].lower(),x[1]));lookup={n:i for i,n in enumerate(nodes)}
        for r,a,b,ac,bc,s,aa,ab in ws.RELATIONS:
            count=conn.execute(ws.sql.SQL('SELECT count(*) FROM {}').format(ws.sql.Identifier('Data',r))).fetchone()[0]
            if r=='Interaction' and conn.execute('SELECT count(*) FROM "Data"."Interaction" WHERE protein1 >= protein2').fetchone()[0]: raise ValueError('Noncanonical Interaction rows')
            rows=conn.execute(ws.edge_query(r,a,b,ac,bc)).fetchall()
            if len(rows)!=count: raise ValueError(f'{r}: orphaned or duplicate joined edges')
            u=np.array([lookup[a,x[0]] for x in rows],dtype=np.int32);v=np.array([lookup[b,x[1]] for x in rows],dtype=np.int32)
            da=np.array([x[2] for x in rows],dtype=np.int32);db=np.array([x[3] for x in rows],dtype=np.int32);ev=np.array([x[4] for x in rows],dtype=float)
            base=ws.weights(da.astype(float),db.astype(float),ev,pop[a],(s,aa,ab),r in ('Gene_Disease','Interaction'))
            cols=[]
            for m,norm in MODELS:
                x=base[:,ws.MODELS.index(m)]
                cols.append(x if norm=='none' else normalized(x,m,r,da,db,(s,aa,ab),floor))
            mat=np.column_stack(cols)
            if not np.all(np.isfinite(mat)) or np.any((mat<0)|(mat>1)): raise ValueError('Invalid weights')
            chunks.append((u,v,np.full(count,len(rel_names),dtype=np.int8),da,db,ev,mat));rel_names.append(r);counts[r]=count
            print(f'Loaded {r}: {count:,} edges',flush=True)
            del rows,base,cols,mat
    g=Graph(nodes,*(np.concatenate([c[i] for c in chunks],axis=0) for i in range(7)),rel_names)
    return g,pop,counts


def search(g,start,target,k,max_hops,model):
    """Exact best-product top-k. State=(node,hops); dominance by score and hops.
    Returns a single deterministic representative path per entity. No target
    heuristic, beam truncation, or arbitrary score cutoff. Final-hop target filter
    matches the production search optimization. Zero scores remain reachable.
    """
    target=TYPES.index(target); w=g.weights[:,model]; heap=[(-1.,0,start,(),())]
    best={(start,0):1.};returned=set();results=[];pops=expanded=examined=0
    while heap:
        neg,h,u,path,es=heapq.heappop(heap);score=-neg;pops+=1
        if score!=best.get((u,h)): continue
        if any(best.get((u,j),-1.)>=score for j in range(h)): continue
        if u!=start and g.types[u]==target and u not in returned:
            returned.add(u);results.append((u,score,h,path,es))
            if len(results)==k:break
        if h==max_hops:continue
        expanded+=1;nh=h+1
        for vv,ee in g.neighbors(u):
            v=int(vv);e=int(ee);examined+=1
            if nh==max_hops and g.types[v]!=target:continue
            ns=score*float(w[e])
            if any(best.get((v,j),-1.)>=ns for j in range(nh+1)):continue
            best[v,nh]=ns
            heapq.heappush(heap,(-ns,nh,v,path+(v,),es+(e,)))
    return results,dict(states_popped=pops,states_expanded=expanded,adjacency_entries_examined=examined,states_discovered=len(best))


def choose_starts(g,per_type,seed):
    rng=random.Random(seed);out=[]
    for i,t in enumerate(TYPES):
        ids=np.flatnonzero((g.types==i)&(g.degree>0));ids=sorted(map(int,ids),key=lambda u:(g.degree[u],g.nodes[u][1]))
        # Equal-sized rank strata, random reproducible selection within each.
        for j,group in enumerate(np.array_split(ids,per_type)):
            if len(group):out.append((int(rng.choice(group)),f'stratum_{j+1}_of_{per_type}'))
    for n in [('Protein','P31946'),('Gene','ENSG00000166913'),('Domain','IPR000308')]:
        u=g.lookup.get(n)
        if u is not None and all(x!=u for x,_ in out):out.append((u,'demo'))
    return out


def write(name,rows):
    if not rows:return
    with (OUTPUT/name).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def mean(x):return float(np.mean(x)) if len(x) else None

def overlap(a,b):
    return len(set(a)&set(b))/len(set(a)|set(b)) if a or b else 1.


def prefix_overlap(a,b,k):
    # Average Jaccard of rank prefixes, not a relevance metric.
    return mean([overlap(a[:i],b[:i]) for i in range(1,k+1)])


def model_name(i):return '__'.join(MODELS[i])


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true');p.add_argument('--quick',action='store_true');p.add_argument('--starts-per-type',type=int,default=3);p.add_argument('--max-hops',type=int,default=3);p.add_argument('--k',type=int,default=10);p.add_argument('--floor',type=float,default=.05);p.add_argument('--seed',type=int,default=341);p.add_argument('--repeats',type=int,default=1)
    args=p.parse_args()
    if args.self_test:self_test();return
    if min(args.starts_per_type,args.max_hops,args.k,args.repeats)<1 or not 0<args.floor<1:p.error('Invalid arguments')
    OUTPUT.mkdir(parents=True,exist_ok=True)
    g,pop,counts=load_graph(args.floor)
    starts=choose_starts(g,1 if args.quick else args.starts_per_type,args.seed)
    # Reuse bit-identical global weights, but report aliases separately.
    representatives=[];aliases={}
    for i in range(len(MODELS)):
        same=next((j for j in representatives if np.array_equal(g.weights[:,i],g.weights[:,j])),None)
        aliases[i]=i if same is None else same
        if same is None:representatives.append(i)
    jobs=[(u,tag,t) for u,tag in starts for t in TYPES]; rows=[];ranks=[];pairs=[];patterns=[];start_rows=[]
    for u,tag in starts:start_rows.append(dict(start_type=g.nodes[u][0],start_id=g.nodes[u][1],stratum=tag,total_degree=int(g.degree[u])))
    rng=random.Random(args.seed)
    # Save manifest before the expensive benchmark, then checkpoint after each query.
    manifest=dict(args=vars(args),entity_counts=pop,edge_counts=counts,models=[dict(name=model_name(i),alias_of=model_name(aliases[i])) for i in range(len(MODELS))],query_count=len(jobs),hub_cutoff=g.hub_cutoff,notes='Raw and percentile families; PG exempt with model-specific raw weights. Exact search, fixed hop budget; no ground-truth relevance labels. Alias runtimes are reused, not independent measurements.')
    (OUTPUT/'experiment_config.json').write_text(json.dumps(manifest,indent=2))
    for qi,(u,tag,target) in enumerate(jobs,1):
        order=representatives.copy();rng.shuffle(order);computed={}
        for i in order:
            times=[]
            for _ in range(args.repeats):
                t0=time.perf_counter();result,stats=search(g,u,target,args.k,args.max_hops,i);times.append((time.perf_counter()-t0)*1000)
            computed[i]=(result,stats,float(np.median(times)))
        ids={i:[r[0] for r in computed[aliases[i]][0]] for i in range(len(MODELS))}
        direct={int(v) for v,e in g.neighbors(u) if g.nodes[int(v)][0]==target and int(v)!=u}
        qid=f'Q{qi:03}';common=dict(query_id=qid,start_type=g.nodes[u][0],start_id=g.nodes[u][1],target_type=target,stratum=tag,max_hops=args.max_hops,k=args.k)
        for i,(base,norm) in enumerate(MODELS):
            result,stats,ms=computed[aliases[i]];hops=[];scores=[];internal=[];hub=[];edge_counts=Counter();pattern_counts=Counter();direct_found=0;onehop=0
            for rank,(v,s,h,path,es) in enumerate(result,1):
                hops.append(h);scores.append(s);direct_found+=v in direct;onehop+=h==1
                for x in path[:-1]:
                    d=int(g.degree[x]);internal.append(d);cut=g.hub_cutoff[g.nodes[x][0]];hub.append(cut is not None and d>=cut)
                nodes=(u,)+path;pattern=' -> '.join(g.nodes[x][0] for x in nodes);pattern_counts[pattern]+=1
                detail=[]
                for a,b,e in zip(nodes,nodes[1:],es):
                    rel=g.rel_names[int(g.rel[e])];edge_counts[rel]+=1
                    detail.append(dict(source_type=g.nodes[a][0],source_id=g.nodes[a][1],target_type=g.nodes[b][0],target_id=g.nodes[b][1],relationship=rel,weight=float(g.weights[e,i]),source_evidence=float(g.evidence[e]),source_relation_degree=int(g.da[e] if a==g.u[e] else g.db[e]),target_relation_degree=int(g.db[e] if a==g.u[e] else g.da[e])))
                ranks.append(dict(**common,model=model_name(i),family=norm,rank=rank,entity_id=g.nodes[v][1],score=s,hops=h,direct_neighbor=v in direct,pattern=pattern,path_json=json.dumps(detail,separators=(',',':'))))
            total_edges=sum(edge_counts.values());n=len(result)
            rows.append(dict(**common,model=model_name(i),base_model=base,family=norm,alias_of=model_name(aliases[i]),results=n,distinct_scores=len(set(scores)),tie_fraction=1-len(set(scores))/n if n else None,mean_score=mean(scores),mean_hops=mean(hops),one_hop_fraction=onehop/n if n else None,direct_neighbor_fraction=direct_found/n if n else None,direct_neighbor_count=len(direct),direct_coverage=direct_found/len(direct) if direct else None,mean_internal_degree=mean(internal),mean_log_internal_degree=mean([math.log1p(d) for d in internal]),hub_fraction=mean(hub),interaction_edge_fraction=edge_counts['Interaction']/total_edges if total_edges else None,jaccard_vs_original=overlap(ids[i],ids[0]),prefix_overlap_vs_original=prefix_overlap(ids[i],ids[0],args.k),elapsed_ms=ms,**stats))
            for pattern,c in pattern_counts.items():patterns.append(dict(**common,model=model_name(i),kind='path_pattern',label=pattern,count=c))
            for rel,c in edge_counts.items():patterns.append(dict(**common,model=model_name(i),kind='relationship',label=rel,count=c))
        for a,b in itertools.combinations(range(len(MODELS)),2):
            pairs.append(dict(query_id=qid,start_type=common['start_type'],target_type=target,model_a=model_name(a),model_b=model_name(b),jaccard=overlap(ids[a],ids[b]),prefix_overlap=prefix_overlap(ids[a],ids[b],args.k)))
        print(f'{qid} {common["start_type"]}:{common["start_id"]} -> {target}: {len(representatives)} distinct models complete',flush=True)
        # Partial outputs remain available if interrupted.
        write('query_metrics.csv',rows);write('ranked_results.csv',ranks);write('path_usage.csv',patterns);write('pairwise_overlap.csv',pairs)
    write('starting_entities.csv',start_rows)
    fields=['results','distinct_scores','tie_fraction','mean_hops','one_hop_fraction','direct_neighbor_fraction','direct_coverage','mean_internal_degree','mean_log_internal_degree','hub_fraction','interaction_edge_fraction','jaccard_vs_original','prefix_overlap_vs_original','elapsed_ms','states_expanded','adjacency_entries_examined']
    aggregate=[]
    for i in range(len(MODELS)):
        subset=[r for r in rows if r['model']==model_name(i)]
        groups=[('ALL','ALL',subset)] + [(a,b,[r for r in subset if r['start_type']==a and r['target_type']==b]) for a in TYPES for b in TYPES]
        for a,b,group in groups:
            if not group:continue
            aggregate.append(dict(model=model_name(i),family=MODELS[i][1],start_type=a,target_type=b,queries=len(group),**{f:mean([r[f] for r in group if r[f] is not None]) for f in fields}))
    write('model_summary.csv',aggregate)
    pair_groups=defaultdict(list)
    for r in pairs:pair_groups[r['model_a'],r['model_b']].append(r)
    write('pairwise_summary.csv',[dict(model_a=a,model_b=b,queries=len(rs),mean_jaccard=mean([r['jaccard'] for r in rs]),mean_prefix_overlap=mean([r['prefix_overlap'] for r in rs])) for (a,b),rs in pair_groups.items()])
    print(f'Results saved to {OUTPUT}')


def self_test():
    # Tests exactness against exhaustive simple paths including a hop-budget trap,
    # a unit-weight cycle and zero-weight edge. Also validates percentile ties.
    nodes=[('Protein',str(i)) for i in range(6)];u=[0,0,1,2,3,0,4];v=[1,2,3,3,4,3,5];w=[.9,.8,.9,1.,.9,.5,0.]
    g=Graph(nodes,u,v,[0]*len(u),[1]*len(u),[1]*len(u),w,np.array(w)[:,None],['Interaction'])
    for hmax in range(1,5):
        brute={}
        def walk(x,s,h,seen):
            if x!=0 and (x not in brute or (s,-h)>brute[x]):brute[x]=(s,-h)
            if h==hmax:return
            for v,e in g.neighbors(x):
                v=int(v)
                if v not in seen:walk(v,s*w[e],h+1,seen|{v})
        walk(0,1.,0,{0});expected=sorted(brute,key=lambda v:(-brute[v][0],-brute[v][1],v))
        for k in range(1,7):
            got,_=search(g,0,'Protein',k,hmax,0)
            assert [x[0] for x in got]==expected[:k],(hmax,k,got,expected)
            assert all(math.isclose(x[1],brute[x[0]][0]) and x[2]==-brute[x[0]][1] for x in got)
    assert np.allclose(percentile([.9,.92,.92,.99,1],.05),[.05,.40625,.40625,.7625,1])
    assert np.array_equal(percentile([1,1],.05),[1,1])
    da=np.array([2,4,1]);db=np.array([2,1,8]);base=np.array([.6,.6,.4])
    assert np.array_equal(normalized(base,'symmetric_mild','Protein_GO',da,db,(.25,.05,.35),.05),[1,1,.05])
    print('Synthetic exact-search and percentile tests passed.')

if __name__=='__main__':main()
