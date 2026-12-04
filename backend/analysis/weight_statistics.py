"""Step 3A: read-only edge-weight and sampled two/three-hop path analysis.
Place in backend/analysis/weight_statistics.py. Run python analysis/weight_statistics.py.
Requires psycopg, python-dotenv, numpy, matplotlib.
"""
from pathlib import Path
import csv
import json
import os
import random
from collections import defaultdict

import numpy as np
import psycopg
from psycopg import sql
from dotenv import load_dotenv

BACKEND = Path(__file__).resolve().parents[1]
OUTPUT = BACKEND / 'analysis' / 'results' / 'weight_statistics'
# relation, entity A, entity B, endpoint columns, symmetric/log alpha, endpoint alphas
RELATIONS = [
    ('Protein_Gene','Protein','Gene','protein_id','ensembl_gene_id',.05,.05,.05),
    ('Protein_Domain','Protein','Domain','protein_id','domain_id',.20,.05,.25),
    ('Protein_GO','Protein','GO_Term','protein_id','go_id',.25,.05,.35),
    ('Domain_GO','Domain','GO_Term','domain_id','go_id',.20,.05,.30),
    ('Gene_Disease','Gene','Disease','ensembl_gene_id','disease_id',0,0,0),
    ('Interaction','Protein','Protein','protein1','protein2',0,0,0),
]
KEYS = {'Protein':'protein_id','Gene':'ensembl_gene_id','Domain':'domain_id','GO_Term':'go_id','Disease':'disease_id'}
LEVELS = {'mild':.5,'moderate':1.,'strong':2.}
MODELS = ['original'] + [f'{m}_{level}' for m in ('symmetric','asymmetric','logarithmic') for level in LEVELS] + ['information_content']
SEED = 341
PATH_TRIALS_PER_TYPE = 1000


def edge_query(relation, a, b, ac, bc):
    # Counts computed on actual relationship records, never on independent marginal distributions.
    ids = dict(rel=sql.Identifier('Data',relation), ac=sql.Identifier(ac), bc=sql.Identifier(bc),
               at=sql.Identifier('Data',a), bt=sql.Identifier('Data',b), ak=sql.Identifier(KEYS[a]), bk=sql.Identifier(KEYS[b]))
    evidence = {'Interaction':sql.SQL('e.combined_score::double precision / 1000.0'),
                'Gene_Disease':sql.SQL('e.association_score::double precision')}.get(relation,sql.SQL('1.0::double precision'))
    if relation == 'Interaction':
        degrees = sql.SQL('''da AS (SELECT id, count(*) AS degree FROM (
          SELECT {ac} AS id FROM {rel} UNION ALL SELECT {bc} AS id FROM {rel}
        ) x GROUP BY id), db AS (SELECT * FROM da)''').format(**ids)
    else:
        degrees = sql.SQL('''da AS (SELECT {ac} AS id,count(*) AS degree FROM {rel} GROUP BY {ac}),
        db AS (SELECT {bc} AS id,count(*) AS degree FROM {rel} GROUP BY {bc})''').format(**ids)
    return sql.SQL('''WITH {degrees}
       SELECT e.{ac}::text,e.{bc}::text,da.degree,db.degree,{evidence}
       FROM {rel} e JOIN da ON da.id=e.{ac} JOIN db ON db.id=e.{bc}
       JOIN {at} a ON a.{ak}=e.{ac} JOIN {bt} b ON b.{bk}=e.{bc}
       ORDER BY e.{ac},e.{bc}''').format(degrees=degrees,evidence=evidence,**ids)


def weights(da, db, evidence, n, alphas, scored):
    if np.any(da < 1) or np.any(db < 1):
        raise ValueError('Existing edges must have positive endpoint degrees')
    if not np.all(np.isfinite(evidence)) or np.any((evidence<0)|(evidence>1)):
        raise ValueError('Source evidence must be finite and in [0,1]')
    if scored:
        return np.repeat(evidence[:,None],len(MODELS),axis=1)
    if np.any(db > n):
        raise ValueError('Endpoint B degree exceeds population A; check duplicate edges')
    s, aa, ab = alphas
    ld, rd = np.log(da), np.log(db)
    columns = [evidence]
    for model in ('symmetric','asymmetric','logarithmic'):
        for k in LEVELS.values():
            if model == 'symmetric': v = np.exp(-k*s*(ld+rd))
            elif model == 'asymmetric': v = np.exp(-k*(aa*ld+ab*rd))
            else: v = 1/(1+k*s*(ld+rd))
            columns.append(evidence*v)
    ic = np.log(n/db)/np.log(n) if n>1 else np.ones_like(evidence)
    columns.append(evidence*ic)
    result = np.column_stack(columns)
    if not np.all(np.isfinite(result)) or np.any((result<0)|(result>1)):
        raise ValueError('Invalid model weights')
    return result


def summary(values):
    v = np.asarray(values)
    out = {'count':len(v)}
    keys = ['min','p01','p05','p25','median','p75','p95','p99','max']
    out.update(dict.fromkeys(keys+['mean','zero_pct','one_pct','below_001_pct','below_01_pct','below_05_pct'],None))
    if len(v):
        out.update(zip(keys,map(float,np.percentile(v,[0,1,5,25,50,75,95,99,100]))))
        out.update(mean=float(v.mean()),zero_pct=float(100*np.mean(v==0)),one_pct=float(100*np.mean(v==1)),
                   below_001_pct=float(100*np.mean(v<.01)),below_01_pct=float(100*np.mean(v<.1)),below_05_pct=float(100*np.mean(v<.5)))
    return out


def write_csv(name, rows, fields=None):
    with (OUTPUT/name).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields or list(rows[0]))
        writer.writeheader();writer.writerows(rows)


def plots(matrices):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    selected=['original','symmetric_moderate','asymmetric_moderate','logarithmic_moderate','information_content']
    for rel, matrix in matrices.items():
        if not len(matrix): continue
        fig, ax=plt.subplots(figsize=(9,5))
        for model in (['original'] if rel in ('Gene_Disease','Interaction') else selected):
            x=np.sort(matrix[:,MODELS.index(model)])
            ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',label=model)
        ax.set(xlim=(-.01,1.01),ylim=(0,1.02),xlabel='Edge weight',ylabel='Fraction of edges with weight ≤ x',title=f'{rel}: edge-weight CDF')
        ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUTPUT/f'{rel}_weight_cdf.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5))
    rels=list(matrices); x=np.arange(len(rels)); width=.15
    for i,m in enumerate(selected):
        ax.bar(x+(i-2)*width,[np.median(matrices[r][:,MODELS.index(m)]) if len(matrices[r]) else np.nan for r in rels],width,label=m)
    ax.set(xticks=x,xticklabels=rels,ylabel='Median edge weight',ylim=(0,1.05),title='Cross-relationship weight scale');ax.tick_params(axis='x',rotation=20);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUTPUT/'median_weight_comparison.png',dpi=160);plt.close(fig)


def sample_paths(adjacency, matrices):
    """Same sampled simple paths for all models; uniform neighbor-edge sampling, not model-guided search."""
    rng=random.Random(SEED)
    by_type=defaultdict(list)
    for node in adjacency: by_type[node[0]].append(node)
    groups=defaultdict(list); coverage=[]
    for start_type,nodes in sorted(by_type.items()):
        nodes.sort(); counts={2:0,3:0}
        for _ in range(PATH_TRIALS_PER_TYPE):
            node=rng.choice(nodes); seen={node}; types=[start_type]; scores=np.ones(len(MODELS))
            for hop in range(1,4):
                choices=[(v,r,i) for v,r,i in adjacency[node] if v not in seen]
                if not choices: break
                v,r,i=rng.choice(choices); scores=scores*matrices[r][i]; node=v; seen.add(v); types.append(v[0])
                if hop>=2:
                    groups[(start_type,v[0],hop)].append(scores.copy()); counts[hop]+=1
        for h,c in counts.items(): coverage.append({'start_type':start_type,'hops':h,'attempts':PATH_TRIALS_PER_TYPE,'completed':c})
    rows=[]
    for (start,end,h),values in sorted(groups.items()):
        matrix=np.asarray(values)
        for i,m in enumerate(MODELS): rows.append({'start_type':start,'target_type':end,'hops':h,'model':m,**summary(matrix[:,i])})
    return rows,coverage


def main():
    load_dotenv(BACKEND/'.env'); url=os.getenv('DATABASE_URL')
    if not url: raise RuntimeError('DATABASE_URL missing from environment or backend/.env')
    OUTPUT.mkdir(parents=True,exist_ok=True)
    matrices={}; adjacency=defaultdict(list); rows=[]; examples=[]; counts={}; populations={}
    with psycopg.connect(url) as conn:
        conn.execute('SET TRANSACTION ISOLATION LEVEL REPEATABLE READ, READ ONLY')
        for t in KEYS:
            populations[t]=conn.execute(sql.SQL('SELECT count(*) FROM {}').format(sql.Identifier('Data',t))).fetchone()[0]
        for r,a,b,ac,bc,s,aa,ab in RELATIONS:
            count=conn.execute(sql.SQL('SELECT count(*) FROM {}').format(sql.Identifier('Data',r))).fetchone()[0]
            if r=='Interaction' and conn.execute('SELECT count(*) FROM "Data"."Interaction" WHERE protein1 >= protein2').fetchone()[0]:
                raise ValueError('Noncanonical Interaction rows found')
            records=conn.execute(edge_query(r,a,b,ac,bc)).fetchall()
            if len(records)!=count: raise ValueError(f'{r}: expected {count} edges, joined {len(records)}; check referential integrity')
            da=np.array([x[2] for x in records],dtype=float);db=np.array([x[3] for x in records],dtype=float);ev=np.array([x[4] for x in records],dtype=float)
            mat=weights(da,db,ev,populations[a],(s,aa,ab),r in ('Gene_Disease','Interaction'));matrices[r]=mat;counts[r]=count
            for i,m in enumerate(MODELS): rows.append({'relationship':r,'model':m,**summary(mat[:,i])})
            for i,(u,v,*_) in enumerate(records):
                u=(a,u);v=(b,v);adjacency[u].append((v,r,i));adjacency[v].append((u,r,i))
            # Representative real edges: low, middle and high endpoint-B degree.
            if count:
                order=np.argsort(db,kind='stable')
                for tag,i in [('low',order[0]),('median',order[count//2]),('high',order[-1])]:
                    u,v,d1,d2,e=records[i]
                    examples.append({'relationship':r,'example':tag,'endpoint_a':u,'endpoint_b':v,'degree_a':d1,'degree_b':d2,**dict(zip(MODELS,map(float,mat[i])))})
            print(f'{r:16} edges={count:,} median weights: original={np.median(ev) if count else float("nan"):.4f}, asymmetric={np.median(mat[:,MODELS.index("asymmetric_moderate")]) if count else float("nan"):.4f}',flush=True)
    write_csv('weight_summary.csv',rows);write_csv('example_edge_weights.csv',examples, ['relationship','example','endpoint_a','endpoint_b','degree_a','degree_b']+MODELS)
    path_rows,coverage=sample_paths(adjacency,matrices)
    write_csv('path_score_summary.csv',path_rows,['start_type','target_type','hops','model']+list(summary([])))
    write_csv('path_sample_coverage.csv',coverage,['start_type','hops','attempts','completed'])
    (OUTPUT/'experiment_config.json').write_text(json.dumps({'relations':RELATIONS,'levels':LEVELS,'models':MODELS,'seed':SEED,'trials_per_connected_start_type':PATH_TRIALS_PER_TYPE,'entity_counts':populations,'edge_counts':counts,'information_content':'log(population_A / degree_B) / log(population_A); neutral when population_A=1','path_sampling':'uniform start among connected nodes of each type; uniform unvisited neighbor edge; no repeated vertices; same paths for all models'},indent=2))
    plots(matrices)
    print(f'\nResults: {OUTPUT}')


if __name__=='__main__': main()
