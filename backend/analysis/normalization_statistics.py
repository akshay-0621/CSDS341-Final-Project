"""Step 3B: compare bounded min-max and bounded midrank percentile normalization.
Place beside weight_statistics.py in backend/analysis. Run from VS Code.
Read-only database access; outputs local CSV, JSON and PNG files.
"""
from pathlib import Path
import argparse
import csv
import json
import os
import random
from collections import defaultdict
import numpy as np
import weight_statistics as ws

BASES = ('original','symmetric_mild','asymmetric_mild','logarithmic_mild',
         'logarithmic_moderate','information_content')
VARIANTS = ('none','minmax_all','percentile_all','minmax_except_pg','percentile_except_pg')
CONFIGS = [(b,v) for b in BASES for v in VARIANTS]
OUTPUT = ws.BACKEND / 'analysis' / 'results' / 'normalization_statistics'


def normalize(x, method, floor):
    x = np.asarray(x, dtype=np.float64)
    if not 0 < floor < 1:
        raise ValueError('floor must be strictly between 0 and 1')
    if not np.all(np.isfinite(x)) or np.any((x < 0) | (x > 1)):
        raise ValueError('Invalid base weights')
    if method not in ('minmax','percentile'):
        raise ValueError(method)
    if not x.size or x.min() == x.max():
        return x.copy()
    if method == 'minmax':
        z = (x-x.min())/(x.max()-x.min())
    else:
        # Average ranks for tied values; rescale occupied rank range to [0,1].
        _, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
        ranks = np.cumsum(counts) - (counts-1)/2
        z = ((ranks-ranks[0])/(ranks[-1]-ranks[0]))[inverse]
    return np.clip(floor+(1-floor)*z, floor, 1.)


def variants(x, relation, floor):
    mm = normalize(x,'minmax',floor)
    pct = normalize(x,'percentile',floor)
    return (x,mm,pct,x if relation=='Protein_Gene' else mm,
            x if relation=='Protein_Gene' else pct)


def metrics(x):
    s = ws.summary(x)
    if len(x):
        _, counts = np.unique(x, return_counts=True)
        s.update(distinct_weights=len(counts), largest_tie_pct=100*float(counts.max())/len(x),
                 tied_pair_pct=100*float(np.sum(counts.astype(float)*(counts-1)))/(len(x)*(len(x)-1)) if len(x)>1 else 0.)
    else:
        s.update(distinct_weights=0,largest_tie_pct=None,tied_pair_pct=None)
    return s


def write(name, rows):
    if not rows:
        raise ValueError(f'No output rows for {name}')
    with (OUTPUT/name).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def sample_paths(adj, matrices, trials):
    # Same random policy and ordering as Step 3A; seed unchanged.
    rng=random.Random(ws.SEED); by_type=defaultdict(list); groups=defaultdict(list)
    patterns=defaultdict(list); coverage=[]
    for node in adj: by_type[node[0]].append(node)
    for start_type,nodes in sorted(by_type.items()):
        nodes.sort(); counts={2:0,3:0}
        for _ in range(trials):
            node=rng.choice(nodes); seen={node}; scores=np.ones(len(CONFIGS)); types=[start_type]
            for hop in range(1,4):
                choices=[(v,r,i) for v,r,i in adj[node] if v not in seen]
                if not choices: break
                v,r,i=rng.choice(choices); scores=scores*matrices[r][i]
                node=v;seen.add(v);types.append(v[0])
                if hop>=2:
                    groups[start_type,v[0],hop].append(scores.copy())
                    patterns[' -> '.join(types),hop].append(scores.copy());counts[hop]+=1
        for h,c in counts.items(): coverage.append(dict(start_type=start_type,hops=h,attempts=trials,completed=c))
    rows=[]; pattern_rows=[]
    for (start,end,h), values in sorted(groups.items()):
        a=np.asarray(values)
        for i,(b,v) in enumerate(CONFIGS):
            rows.append(dict(start_type=start,target_type=end,hops=h,base_model=b,normalization=v,**metrics(a[:,i])))
    for (pattern,h),values in sorted(patterns.items()):
        a=np.asarray(values)
        for i,(b,v) in enumerate(CONFIGS):
            pattern_rows.append(dict(path_pattern=pattern,hops=h,base_model=b,normalization=v,**metrics(a[:,i])))
    return rows,pattern_rows,coverage


def plots(matrices):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for b in BASES:
        fig,axes=plt.subplots(2,3,figsize=(13,7),sharex=True,sharey=True)
        for ax,(r,m) in zip(axes.flat,matrices.items()):
            for v in VARIANTS[:3]:
                x=np.sort(m[:,CONFIGS.index((b,v))]);
                if len(x):
                    unique,counts=np.unique(x,return_counts=True)
                    ax.step(np.r_[0,unique,1],np.r_[0,np.cumsum(counts)/len(x),1],where='post',label=v)
            ax.set_title(r);ax.set_xlim(0,1.01);ax.set_ylim(0,1.02);ax.grid(alpha=.2)
        axes[0,0].legend(fontsize=8);fig.supxlabel('Edge weight');fig.supylabel('Fraction of edges with weight ≤ x');fig.suptitle(b+' — normalization CDFs');fig.tight_layout();fig.savefig(OUTPUT/f'{b}_normalization_cdf.png',dpi=150);plt.close(fig)
    for b in BASES:
        fig,ax=plt.subplots(figsize=(11,5));rels=list(matrices); x=np.arange(len(rels));width=.25
        for i,v in enumerate(VARIANTS[:3]):
            ax.bar(x+(i-1)*width,[np.median(matrices[r][:,CONFIGS.index((b,v))]) if len(matrices[r]) else np.nan for r in rels],width,label=v)
        ax.set(xticks=x,xticklabels=rels,ylim=(0,1.05),ylabel='Median edge weight',title=b+' — cross-relationship normalization');ax.tick_params(axis='x',rotation=20);ax.legend();fig.tight_layout();fig.savefig(OUTPUT/f'{b}_median_comparison.png',dpi=150);plt.close(fig)


def self_test():
    x=np.array([.9,.92,.92,.99,1.]);floor=.05
    for method in ('minmax','percentile'):
        y=normalize(x,method,floor)
        assert np.isclose(y.min(),floor) and np.isclose(y.max(),1)
        assert y[1]==y[2] and np.all(np.diff(y)>=0)
        assert np.array_equal(normalize(np.ones(4),method,floor),np.ones(4))
        assert len(normalize(np.array([]),method,floor))==0
    assert np.allclose(normalize(x,'percentile',floor),[.05,.40625,.40625,.7625,1])
    assert np.array_equal(variants(x,'Protein_Gene',floor)[3],x)
    assert np.array_equal(variants(x,'Protein_GO',floor)[3],normalize(x,'minmax',floor))
    adj={('Protein','p'):[(('Gene','g'),'r',0)],('Gene','g'):[(('Protein','p'),'r',0),(('Disease','d'),'r',1)],('Disease','d'):[(('Gene','g'),'r',1)]}
    a=np.tile(np.array([[.5],[.8]]),(1,len(CONFIGS)))
    rows,patterns,cov=sample_paths(adj,{'r':a},3)
    assert rows and patterns and all(np.isclose(r['median'],.4) for r in rows)
    print('Synthetic normalization and path-sampling checks passed.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--floor',type=float,default=.05)
    parser.add_argument('--trials',type=int,default=ws.PATH_TRIALS_PER_TYPE)
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test: self_test();return
    if not 0<args.floor<1 or args.trials<1: parser.error('floor must be in (0,1) and trials positive')
    ws.load_dotenv(ws.BACKEND/'.env');url=os.getenv('DATABASE_URL')
    if not url: raise RuntimeError('DATABASE_URL missing from environment or backend/.env')
    OUTPUT.mkdir(parents=True,exist_ok=True)
    matrices={};adj=defaultdict(list);rows=[];examples=[];parameters=[];counts={};populations={}
    with ws.psycopg.connect(url) as conn:
        conn.execute('SET TRANSACTION ISOLATION LEVEL REPEATABLE READ, READ ONLY')
        for t in ws.KEYS:
            populations[t]=conn.execute(ws.sql.SQL('SELECT count(*) FROM {}').format(ws.sql.Identifier('Data',t))).fetchone()[0]
        for r,a,b,ac,bc,s,aa,ab in ws.RELATIONS:
            count=conn.execute(ws.sql.SQL('SELECT count(*) FROM {}').format(ws.sql.Identifier('Data',r))).fetchone()[0]
            if r=='Interaction' and conn.execute('SELECT count(*) FROM "Data"."Interaction" WHERE protein1 >= protein2').fetchone()[0]:
                raise ValueError('Noncanonical Interaction rows found')
            records=conn.execute(ws.edge_query(r,a,b,ac,bc)).fetchall()
            if len(records)!=count: raise ValueError(f'{r}: expected {count}, joined {len(records)}; check referential integrity')
            da=np.array([x[2] for x in records],float);db=np.array([x[3] for x in records],float);ev=np.array([x[4] for x in records],float)
            base=ws.weights(da,db,ev,populations[a],(s,aa,ab),r in ('Gene_Disease','Interaction'))
            columns=[]
            for model in BASES:
                x=base[:,ws.MODELS.index(model)]
                columns.extend(variants(x,r,args.floor))
                if count:
                    _,freq=np.unique(x,return_counts=True)
                    parameters.append(dict(relationship=r,base_model=model,base_min=float(x.min()),base_max=float(x.max()),min_midrank=(1+int(freq[0]))/2,max_midrank=count-(int(freq[-1])-1)/2,constant=bool(x.min()==x.max()),floor=args.floor))
            mat=np.column_stack(columns);matrices[r]=mat;counts[r]=count
            if not np.all(np.isfinite(mat)) or np.any((mat<0)|(mat>1)): raise ValueError('Invalid normalized weights')
            for i,(model,v) in enumerate(CONFIGS): rows.append(dict(relationship=r,base_model=model,normalization=v,**metrics(mat[:,i])))
            for i,(u,v,*_) in enumerate(records):
                u=(a,u);v=(b,v);adj[u].append((v,r,i));adj[v].append((u,r,i))
            if count:
                order=np.argsort(db,kind='stable')
                for tag,i in [('low',order[0]),('median',order[count//2]),('high',order[-1])]:
                    u,v,d1,d2,e=records[i]
                    for j,(model,norm) in enumerate(CONFIGS):
                        examples.append(dict(relationship=r,example=tag,endpoint_a=u,endpoint_b=v,degree_a=d1,degree_b=d2,source_evidence=e,base_model=model,normalization=norm,weight=float(mat[i,j])))
            print(f'{r:16} edges={count:,} configurations={len(CONFIGS)}',flush=True)
            del records,base,columns
    write('normalization_summary.csv',rows);write('normalization_examples.csv',examples);write('normalization_parameters.csv',parameters)
    path_rows,pattern_rows,coverage=sample_paths(adj,matrices,args.trials)
    write('path_score_summary.csv',path_rows);write('path_pattern_summary.csv',pattern_rows);write('path_sample_coverage.csv',coverage)
    (OUTPUT/'experiment_config.json').write_text(json.dumps(dict(base_models=BASES,variants=VARIANTS,configurations=CONFIGS,floor=args.floor,seed=ws.SEED,trials_per_connected_start_type=args.trials,entity_counts=populations,edge_counts=counts,relations=ws.RELATIONS,levels=ws.LEVELS,percentile='rescaled average ranks, ties preserved',constant_policy='preserve original constant',path_sampling='same policy as Step 3A: uniform connected start per type and uniform unvisited neighbor, simple paths'),indent=2))
    plots(matrices)
    print(f'Results: {OUTPUT}')

if __name__=='__main__': main()
