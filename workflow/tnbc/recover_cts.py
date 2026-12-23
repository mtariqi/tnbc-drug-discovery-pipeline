# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/recover_cts.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Independent reconstruction from component inputs. Requires pandas and NumPy."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

TOL = 1e-10
TERMS = ['centrality', 'essentiality', 'survival', 'druggability']
RAW = ['betweenness', 'pagerank', 'degree']
EXCLUDE = {'antineoplastic agent', 'anesthetic agent', 'btk inhibitor',
           'c-met inhibitor', 'anthracycline antineoplastic antibiotic',
           'anthraquinone analogue', 'antisense oligonucleotides'}


def verify(ok, message):
    if not ok:
        raise ValueError(message)


def same(x, y, name):
    verify(np.allclose(x, y, equal_nan=True, atol=TOL, rtol=0), name)


def scale(x):
    lo, hi = x.min(), x.max()
    if hi == lo:
        return x * 0 + .5
    return (x - lo) / (hi - lo)


def score(frame, counts, original):
    c = frame[RAW].apply(scale).mean(axis=1).mask(frame.degree.fillna(0).eq(0), .5)
    e = (1 - scale(frame.depmap_score)).fillna(.5)
    s = scale(np.sign(frame.cox_hr - 1) * -np.log10(frame.logrank_p.clip(lower=1e-300))).fillna(.5)
    d = scale(counts if original else counts.where(counts.gt(0)))
    if original:
        same(frame.chembl_count, counts, 'Count mismatch')
        same(frame.trial_stage, 0, 'Trial-stage mismatch')
        d = (2 * d + .5) / 3
    d = d.mask(counts.eq(0), 0)
    terms = pd.concat([c, e, s, d], axis=1)
    terms.columns = TERMS
    for name in TERMS:
        same(terms[name], frame[name + '_norm'], name)
    for name, flag in zip(TERMS, [frame.degree.eq(0), frame.depmap_score.isna(),
                                  frame[['cox_hr', 'logrank_p']].isna().any(axis=1), counts.eq(0)]):
        verify(flag.equals(frame[name + '_missing']), name + ' flag mismatch')
    total = terms @ [.30, .25, .25, .20]
    same(total, frame.CTS, 'Stored CTS mismatch')
    return terms, total


def main(paths):
    raw, fresh, network, effects, drugs, baseline, table, report = paths
    ref = pd.read_csv(baseline, index_col='kinase_id').CTS
    verify(len(ref) == 90 and ref.index.is_unique and np.isfinite(ref).all(), 'Baseline')
    def read(path):
        frame = pd.read_table(path, index_col='kinase_id')
        verify(len(frame) == 90 and set(frame.index) == set(ref.index), str(path))
        return frame.loc[ref.index]
    a, b = read(raw), read(fresh)
    same(a[RAW], read(network)[RAW], 'Network metrics')
    same(a.depmap_score, read(effects).mean_depmap_score, 'Gene effects')
    shared = RAW + ['depmap_score', 'cox_hr', 'logrank_p']
    same(a[shared], b[shared], 'Shared inputs')
    db = pd.read_table(drugs)
    group = db.groupby('kinase_id')
    n = group.size().reindex(ref.index, fill_value=0)
    same(n, group.drug_concept_id.nunique().reindex(ref.index, fill_value=0), 'Concept counts')
    clean = db[~db.drug.str.lower().str.strip().isin(EXCLUDE)]
    m = clean.groupby('kinase_id').drug.nunique().reindex(ref.index, fill_value=0)
    same(n, a.dgidb_score, 'Original DGIdb counts')
    same(m, b.dgidb_score.fillna(0), 'FRESH names')
    out, x = score(a, n, True)
    alt, y = score(b, m, False)
    same(x, ref, 'Original vs baseline')
    same(y-x, .2*(alt.druggability-out.druggability), 'Attribution')
    out = out.assign(records=n, filtered_names=m, baseline=ref, reconstructed=x,
                     abs_error=(x-ref).abs(), fresh_druggability=alt.druggability,
                     fresh=y, delta=y-ref, baseline_rank=ref.rank(ascending=False),
                     fresh_rank=y.rank(ascending=False))
    stats = dict(status='PASS', tolerance=TOL, max_error=out.abs_error.max(),
                 matches=int((out.abs_error<=TOL).sum()), no_records=int((n==0).sum()),
                 fresh_matches=int((out.delta.abs()<=TOL).sum()),
                 mean_absolute_change=out.delta.abs().mean(), max_change=out.delta.abs().max(),
                 largest_shift=out.delta.abs().idxmax(), rho=ref.rank().corr(y.rank()),
                 top_overlap={k:len(set(ref.nlargest(k).index)&set(y.nlargest(k).index))
                              for k in [3,10,20]}, sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                                          for p in [Path(__file__),*paths[:-2]]})
    table.parent.mkdir(parents=True, exist_ok=True)
    out.sort_values('baseline_rank').to_csv(table, sep='\t')
    report.write_text(json.dumps(stats, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main(list(map(Path, sys.argv[1:])))
