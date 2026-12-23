# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/qc/coexpression.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Usage: python coexpression.py INPUT_DIRECTORY OUTPUT_CSV"""
import sys
from pathlib import Path
from itertools import combinations
import rdata
import pandas as pd
from scipy.stats import t, false_discovery_control

root = Path(sys.argv[1])
data = rdata.read_rds(root / "aligned_data.rds")
x = data["expr_all"].astype(float)
R = set(data["expr_rtk"].columns)
N = set(data["expr_nrtk"].columns)
assert (len(R), len(N)) == (23, 20) and R | N == set(x) and not R & N
assert x.index.is_unique and x.shape == (1095, 43) and not x.isna().any().any()
qc = rdata.read_rds(root / "qc_passed_data.rds")["sample_qc"]
m = pd.read_csv(root / "real_gdc_manifest_via_tcgabiolinks.csv")
j = qc.merge(m, left_on="Sample", right_on="file_id", validate="one_to_one")
assert len(j) == 1224 and set(x.index) == set(j.submitter_id)
keep = j.QC_Status.eq("PASS") & j.cases.str[13:15].eq("01")
single = keep & ~j.submitter_id.duplicated(keep=False)
pairs = list(combinations(sorted(R) + sorted(N), 2))
d = pd.DataFrame(pairs, columns=["gene1", "gene2"])
d["family"] = ["RTK-RTK" if b in R else "NRTK-NRTK" if a in N else "RTK-NRTK" for a,b in pairs]
for key, ids in [("aligned", x.index), ("primary", set(j.submitter_id[keep])),
                 ("single", set(j.submitter_id[single]))]:
    c = x.loc[sorted(ids)].corr()
    r = d[key+"_r"] = pd.Series([c.loc[a,b] for a,b in pairs])
    p = d[key+"_p"] = 2*t.sf(abs(r)*((len(ids)-2)/(1-r*r))**0.5, len(ids)-2)
    q = d[key+"_BH903"] = false_discovery_control(p)
    d[key+"_edge"] = (r.abs() > 0.30) & (q < 0.05)
    print(key, len(ids), d.loc[d.family=="RTK-NRTK", key+"_edge"].sum())
d["subsets_meeting_criteria"] = d.filter(regex="_edge$").sum(axis=1)
d.to_csv(sys.argv[2], index=False)
