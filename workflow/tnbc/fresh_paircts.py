# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/fresh_paircts.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Fixed-network FRESH sensitivity on kinase pairs and seven inhibitors."""
from pathlib import Path
from itertools import permutations
import sys
import hashlib
import json
import pandas as pd
import numpy as np


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def compare(frame):
    x, y = frame.baseline, frame.fresh
    frame['delta'] = y-x
    frame['baseline_rank'] = x.rank(ascending=False)
    frame['fresh_rank'] = y.rank(ascending=False)
    out = dict(n=len(x), rho=x.rank().corr(y.rank()), mean_abs_change=(y-x).abs().mean(),
               max_abs_change=(y-x).abs().max(), changed=int(((y-x).abs()>1e-12).sum()))
    for k in [1,3,5,10,20]:
        a = set(x.nlargest(k,keep='all').index)
        b = set(y.nlargest(k,keep='all').index)
        out[str(k)] = [len(a&b),len(a),len(b)]
    return out


def benchmark(df, col):
    names = sorted(set(df.drug_a)|set(df.drug_b))
    edges = [(names.index(i),names.index(j)) for i,j in zip(df.drug_a,df.drug_b)]
    x,y,z = df[[col,'TNBC_mean','n_targets_union']].rank().values.T
    design = np.column_stack([np.ones(len(z)),z])
    def residual(v):
        return v-design@np.linalg.lstsq(design,v,rcond=None)[0]
    lookup = {tuple(sorted(e)):v for e,v in zip(edges,y)}
    w = x-x.mean()
    scores = [w @ np.array([lookup[tuple(sorted((p[i],p[j])))] for i,j in edges])
              for p in permutations(range(len(names)))]
    extreme = int(sum(abs(s)>=abs(w@y)-1e-10 for s in scores))
    return dict(rho=np.corrcoef(x,y)[0,1], partial=np.corrcoef(residual(x),residual(y))[0,1],
                extreme=extreme, total=len(scores), p=extreme/len(scores))


def run(genes,pairs,targets,source,table,drugs,report):
    g = pd.read_table(genes,index_col='kinase_id')
    k = pd.read_csv(pairs).rename(columns={'PairCTS':'baseline'})
    t = {r.drug:set(r.genes.split(',')) for r in pd.read_table(targets).itertuples()}
    d = pd.read_csv(source).rename(columns={'PairCTS':'baseline'})
    check(len(g)==90 and len(k)==4005 and len(t)==7 and len(d)==21,'Panel mismatch')
    check((k.abs_error<=1e-12).all(),'Baseline error')
    diff = g.fresh-g.baseline
    k['fresh'] = k.calculated+.35*(k.kinase_i.map(diff)+k.kinase_j.map(diff))
    check(np.isfinite(k.fresh).all(),'Unmapped gene')
    out = {'kinases':compare(k)}
    for col in ['baseline','fresh']:
        pc = {(r.kinase_i,r.kinase_j):getattr(r,col) for r in k.itertuples()}
        for idx,r in d.iterrows():
            a,b = t[r.drug_a],t[r.drug_b]
            candidates = {(i,j):pc[tuple(sorted((i,j)))] for i in a for j in b if i!=j}
            best = max(candidates.values())
            leaders = ';'.join(sorted(i+'/'+j for (i,j),v in candidates.items() if abs(v-best)<1e-12))
            if col=='baseline':
                check(abs(best-r.baseline)<1e-12 and leaders==r.best_target_assignments,'Assignment mismatch')
            else:
                d.loc[idx,'fresh'] = best
                d.loc[idx,'fresh_assignments'] = leaders
        out[col] = benchmark(d,col)
        out[col+'_six'] = benchmark(d[(d.drug_a!='Gefitinib')&(d.drug_b!='Gefitinib')],col)
    out['inhibitors'] = compare(d)
    out['assignment_changes'] = int((d.best_target_assignments!=d.fresh_assignments).sum())
    out['sha256'] = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                     for p in [Path(__file__),genes,pairs,targets,source]}
    table.parent.mkdir(exist_ok=True,parents=True)
    for data,path in [(k,table),(d,drugs)]:
        data.sort_values('fresh_rank').to_csv(path,sep='\t',index=False)
    report.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
