# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/qc/audit.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Run with python audit.py INPUT_DIRECTORY OUTPUT_DIRECTORY."""

from pathlib import Path
import sys, json, hashlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, false_discovery_control, t
import rdata
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test

root, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True, parents=True)


def file(name):
    return root / name


A = rdata.read_rds(file("aligned_data.rds"))
Q = rdata.read_rds(file("qc_passed_data.rds"))
a = A["expr_all"].astype(float)
rtk = list(A["expr_rtk"].columns)
q = Q["sample_qc"]
m = pd.read_csv(file("real_gdc_manifest_via_tcgabiolinks.csv"))
j = q.merge(m, left_on="Sample", right_on="file_id", validate="one_to_one")
assert len(j) == len(q) == 1224 and set(a.index) == set(j.submitter_id)
j["type"] = j.cases.str[13:15]
ok = j.QC_Status == "PASS"
assert set(Q["expr_mat"].coords["dim_1"].values) == set(j.Sample[ok])
assert ((j.Mito_Pct > 40) | (j.Median_Corr < 0.8)).equals(~ok) or np.array_equal(
    (j.Mito_Pct > 40) | (j.Median_Corr < 0.8), ~ok
)
primary = j.type == "01"
eligible = set(j.submitter_id[ok & primary])
single = set(j.submitter_id[ok & primary & ~j.submitter_id.duplicated(keep=False)])
s = pd.read_csv(file("expression_tpm.csv"), index_col=0)
assert set(a.index) == set(s.index)
match = (np.log2(s[a.columns] + 1) - a).abs().max(axis=1) < 1e-5
kept = set(Q["expr_mat"].coords["dim_0"].values)
pd.DataFrame(
    {
        "gene": a.columns,
        "RTK": [g in rtk for g in a],
        "retained_after_CV": [g in kept for g in a],
    }
).to_csv(out / "panel.csv", index=False)
pd.crosstab(j.type, j.QC_Status).to_csv(out / "samples.csv")
print(
    "Overlap flags",
    sum(j.Flag_Mito & j.Flag_Corr),
    "below stated depth",
    sum(j.Library_Size < 1e6),
    "recorded",
    sum(j.Flag_LibSize),
    "matched profiles",
    sum(match),
    "strict subset",
    len(single),
    "strict matches",
    sum(match.loc[sorted(single)]),
    flush=True,
)
p = pd.read_csv(file("cptac_protein_correlations_paper2.csv"))
v = pd.read_csv(file("all_276_correlations_verified.csv"))
key = lambda x, y: tuple(sorted((x, y)))
ref = {key(r.gene1, r.gene2): r.pearson_r for r in v.itertuples()}
print(
    "CPTAC difference",
    max(abs(ref[key(r.Gene1, r.Gene2)] - r.Correlation) for r in p.itertuples()),
    flush=True,
)
c = pd.read_csv(file("clinical.csv"), index_col="bcr_patient_barcode")
c["event"] = c.vital_status.str.lower().eq("dead").astype(int)
c["time"] = c.days_to_death.where(c.event.eq(1), c.days_to_last_follow_up) / 30.4375
c["stage"] = c.ajcc_pathologic_stage.str.extract("(IV|III|II|I)", expand=False).map(
    {"I": 1, "II": 2, "III": 3, "IV": 4}
)
c["age"] = c.age_at_index
b = pd.read_table(file("CTS_all_90_kinases.tsv"), index_col=0)
scores = pd.DataFrame({"archived": b.CTS})
rankings = []
summary = []
for name, ids in [
    ("aligned", set(a.index)),
    ("passing_primary_available", eligible),
    ("single_passing_primary", single),
]:
    x = a.loc[sorted(ids)]
    R = x[rtk].corr().abs()
    vals = R.values[np.triu_indices(len(rtk), 1)]
    bh = false_discovery_control(
        2 * t.sf(vals * np.sqrt((len(x) - 2) / (1 - vals**2)), len(x) - 2)
    )
    assert (bh[vals > 0.3] < 0.05).all()
    z = ((R.sum() - 1) / 22 * ((R > 0.3).sum() - 1)).sort_values(ascending=False)
    rankings.append(z.rename(name))
    y = x.corr()
    p[name] = [y.loc[i, k] for i, k in zip(p.Gene1, p.Gene2)]
    rho = spearmanr(p[name], p.Correlation).statistic
    d = c.dropna(subset=["time"]).join(s.loc[sorted(ids)], how="inner")
    stats = []
    for gene in b.index:
        w = d[["time", "event", gene, "age", "stage"]].dropna(subset=[gene])
        hi = w[gene] > w[gene].median()
        u, l = w[hi], w[~hi]
        pv = logrank_test(u.time, l.time, u.event, l.event).p_value
        fit = CoxPHFitter().fit(w.dropna(), "time", "event")
        stats.append((gene, pv, fit.hazard_ratios_[gene]))
    f = pd.DataFrame(stats, columns=["gene", "logrank_p", "HR"]).set_index("gene")
    r = np.sign(f.HR - 1) * -np.log10(f.logrank_p.clip(lower=1e-300))
    scores[name] = (
        0.3 * b.centrality_norm
        + 0.25 * b.essentiality_norm
        + 0.2 * b.druggability_norm
        + 0.25 * (r - r.min()) / (r.max() - r.min())
    )
    if name == "aligned":
        assert np.allclose(scores[name], b.CTS, atol=1e-10, rtol=0)
    f.to_csv(out / (name + "_survival.csv"))
    row = [
        name,
        len(x),
        len(d),
        len(w.dropna()),
        rho,
        z.index[0],
        z.EGFR,
        spearmanr(scores[name], b.CTS).statistic,
        len(set(scores[name].nlargest(10).index) & set(b.CTS.nlargest(10).index)),
    ]
    print(row, flush=True)
    summary.append(row)
pd.DataFrame(
    summary,
    columns="subset n logrank_n cox_n RNA_protein_rho leading_RTK EGFR_score CTS_rho CTS_top10_shared".split(),
).to_csv(out / "summary.csv", index=False)
pd.concat(rankings, axis=1).to_csv(out / "rtk_scores.csv")
scores.to_csv(out / "cts.csv")
p["manuscript_r"] = [ref[key(i, k)] for i, k in zip(p.Gene1, p.Gene2)]
p["abs_difference"] = (p.manuscript_r - p.Correlation).abs()
p.to_csv(out / "matched_pairs.csv", index=False)
summary = pd.read_csv(out / "summary.csv").rename(
    columns={"RNA_protein_rho": "RNA_protein_paper2_rho"}
)
summary["RNA_protein_manuscript_rho"] = [
    spearmanr(p[name], p.manuscript_r).statistic for name in summary.subset
]
summary.to_csv(out / "summary.csv", index=False)
from scipy.stats import pearsonr

X = pd.read_csv(file("expression_standardized.csv"), index_col=0)
X.index = [i.split("|")[-2] for i in X.index]
assert X.shape == (24, 151) and X.index.is_unique and not X.isna().any().any()
r, pval = np.array([pearsonr(X.loc[i], X.loc[k]) for i, k in zip(v.gene1, v.gene2)]).T
adj = false_discovery_control(pval)
assert len(ref) == 276 and np.allclose(r, v.pearson_r, rtol=0, atol=1e-12)
assert np.allclose(adj, v.bh_fdr, rtol=0, atol=1e-12) and sum(adj < 0.05) == 107
v.assign(recomputed_r=r, recomputed_p=pval, recomputed_bh=adj).to_csv(
    out / "protein_check.csv", index=False
)
assert np.array_equal(p.N_samples.eq(151), p.abs_difference.le(1e-8))
checks = dict(
    max_abs_r_error=float(max(abs(r - v.pearson_r))),
    max_abs_bh_error=float(max(abs(adj - v.bh_fdr))),
    complete_pairs=int(sum(p.N_samples == 151)),
    different_pairs=int(sum(p.abs_difference > 1e-8)),
    flagged_mito=int(sum(j.Flag_Mito)),
    flagged_corr=int(sum(j.Flag_Corr)),
    both=int(sum(j.Flag_Mito & j.Flag_Corr)),
    depth_rule_disagrees=int(sum((j.Library_Size < 1e6) != j.Flag_LibSize)),
    cv_retained=len(set(a.columns) & kept),
    matched_expression=int(match.sum()),
    unmatched_expression=int((~match).sum()),
)
(out / "checks.json").write_text(json.dumps(checks, indent=2))
