"""Regenerate every benchmark table and statistic consistently with the corrected
drug-label permutation test. Writes CSVs into out/."""
import re, itertools, json, os
import numpy as np, pandas as pd, networkx as nx
from scipy.stats import spearmanr, rankdata

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
U = Path(os.environ.get("TNBC_BENCHMARK_DIR", ROOT / "data/raw/benchmark")).expanduser()
R = ROOT / "results/tables/robustness_ablation_null"


def source(filename):
    original = U / filename
    return original if original.is_file() else U / filename.split("-", 1)[1]


dgidb = source("393904ea-dgidb_interactions_3.txt")
names = source("e91d663b-ComboCompoundNames_all_name.txt")
growth = source("657994b4-ComboDrugGrowth_Nov2017_only_breast_cancer.csv")
missing = [str(f) for f in (dgidb, names, growth, R / "baseline_cts.csv",
                             R / "baseline_paircts.csv") if not f.is_file()]
if missing:
    raise SystemExit("Missing benchmark inputs (set TNBC_BENCHMARK_DIR for external files):\n"
                     + "\n".join(missing))
os.makedirs("out", exist_ok=True)
TN = ["MDA-MB-231/ATCC", "MDA-MB-468", "BT-549", "HS 578T"]
NON = ["MCF7", "T-47D"]

cts = pd.read_csv(R / "baseline_cts.csv").set_index("kinase_id")["CTS"]
pc = pd.read_csv(R / "baseline_paircts.csv")
PAIR = {frozenset((a, b)): s for a, b, s in pc[["kinase_i", "kinase_j", "PairCTS"]].itertuples(index=False)}

# STRING kinase network + Louvain communities, reconstructed from the archived PairCTS values
pc2 = pc.copy()
pc2["res"] = pc2.PairCTS - 0.35 * (pc2.kinase_i.map(cts) + pc2.kinase_j.map(cts))
pc2["comp"] = (pc2.res > 0.15).astype(int)
pc2["w"] = (pc2.res - 0.2 * pc2.comp) / 0.1
E = pc2[pc2.w > 1e-6]
G = nx.Graph(); G.add_nodes_from(cts.index)
G.add_weighted_edges_from(E[["kinase_i", "kinase_j", "w"]].itertuples(index=False))
D = dict(nx.all_pairs_shortest_path_length(G))
H = nx.Graph(); H.add_nodes_from(cts.index)
H.add_edges_from(pc2[pc2.comp == 0][["kinase_i", "kinase_j"]].itertuples(index=False))
COMM = {k: i + 1 for i, c in enumerate(sorted(nx.connected_components(H), key=len, reverse=True)) for k in sorted(c)}

SALTS = (r'\b(HYDROCHLORIDE|DIHYDROCHLORIDE|MESYLATE|DIMESYLATE|TOSYLATE|DITOSYLATE|MALEATE|DIMALEATE|SULFATE|'
         r'CITRATE|PHOSPHATE|ACETATE|SODIUM|POTASSIUM|CALCIUM|BESYLATE|FREE BASE|MONOHYDRATE|HYDRATE|ANHYDROUS|'
         r'L-MALATE|MALATE|FUMARATE|TARTRATE|BROMIDE|CHLORIDE|LACTATE|SUCCINATE|DISODIUM)\b')
norm = lambda s: re.sub(r'\s+', ' ', re.sub(SALTS, '', re.sub(r'[\(\)]', ' ', str(s).upper()))).strip()
dg = pd.read_csv(dgidb, sep='\t'); dg["dn"] = dg.drug.map(norm)
n = pd.read_csv(names, sep='\t', header=None, names=['NSC', 'name'], dtype=str)
n['NSC'] = pd.to_numeric(n.NSC.str.strip(), errors='coerce'); n = n.dropna(); n['NSC'] = n.NSC.astype(int)
nm = n.groupby('NSC')['name'].first().str.strip()
nd = nm.reset_index(); nd["dn"] = nd.name.map(norm)
T = nd.merge(dg[["dn", "kinase_id"]].drop_duplicates(), on="dn").groupby("name").kinase_id.apply(
    lambda s: sorted(set(s) & set(cts.index)))
T = {k: v for k, v in T.items() if v}

# label-based primary targets (sensitivity analysis)
LABEL = {"Gefitinib": ["EGFR"], "Lapatinib ditosylate": ["EGFR", "ERBB2"],
         "Imatinib mesylate": ["ABL1", "ABL2", "KIT", "PDGFRA", "PDGFRB", "DDR1", "CSF1R"],
         "Dasatinib": ["ABL1", "ABL2", "SRC", "LCK", "YES1", "FYN", "KIT", "PDGFRB", "EPHA2", "DDR1"],
         "Nilotinib": ["ABL1", "ABL2", "KIT", "PDGFRA", "PDGFRB", "DDR1"],
         "Sorafenib tosylate": ["FLT1", "KDR", "FLT4", "PDGFRB", "KIT", "FLT3", "RET"],
         "Sunitinib (free base)": ["PDGFRA", "PDGFRB", "FLT1", "KDR", "FLT4", "KIT", "FLT3", "CSF1R", "RET"]}
LABEL = {k: [g for g in v if g in cts.index] for k, v in LABEL.items()}

d = pd.read_csv(growth, low_memory=False)
d = d[(d.VALID == "Y") & d.NSC2.notna()].copy()
d["d1"] = d.NSC1.map(nm); d["d2"] = d.NSC2.astype(int).map(nm)
cs = d.groupby(["CELLNAME", "d1", "d2"]).SCORE.sum().reset_index()
cs["pair"] = [" + ".join(sorted(x)) for x in zip(cs.d1, cs.d2)]
M = cs.groupby(["pair", "CELLNAME"]).SCORE.mean().unstack()
Y = M[TN].mean(axis=1)
YN = M[NON].mean(axis=1)


def best(a, b, TT):
    v = [PAIR.get(frozenset((x, y))) for x in TT[a] for y in TT[b] if x != y]
    v = [q for q in v if q is not None]
    return max(v) if v else np.nan


def nearest(a, S):
    v = [D[a][b] for b in S if b != a and b in D[a]]
    return min(v) if v else None


def dself(A):
    if len(A) == 1:
        return 0.0
    v = [nearest(a, A) for a in A]; v = [q for q in v if q is not None]
    return float(np.mean(v)) if v else np.nan


def dbet(A, B):
    v = []
    for a in A:
        q = [D[a][b] for b in B if b in D[a]]
        if q: v.append(min(q))
    for b in B:
        q = [D[b][a] for a in A if a in D[b]]
        if q: v.append(min(q))
    return float(np.mean(v)) if v else np.nan


def sep(a, b, TT):
    A, B = set(TT[a]), set(TT[b])
    return dbet(A, B) - (dself(A) + dself(B)) / 2


def build(drugs, TT, with_sep=True):
    rows = []
    for a, b in itertools.combinations(sorted(drugs), 2):
        p = " + ".join(sorted((a, b)))
        if p not in Y.index or np.isnan(Y[p]):
            continue
        t1, t2 = set(TT[a]), set(TT[b])
        r = {"drug_1": a, "drug_2": b, "pair": p,
             "targets_1": ", ".join(TT[a]), "targets_2": ", ".join(TT[b]),
             "PairCTS": best(a, b, TT), "n_targets_union": len(t1 | t2),
             "mean_target_CTS": float(np.mean([cts[k] for k in t1 | t2])),
             "ComboScore_TNBC_mean": Y[p], "ComboScore_nonTNBC_mean": YN.get(p, np.nan)}
        if with_sep:
            r["separation_sAB"] = sep(a, b, TT)
        for c in TN:
            r[c] = M.loc[p, c] if p in M.index else np.nan
        rows.append(r)
    out = pd.DataFrame(rows)
    # a pair with no distinct cross-drug kinase assignment has no defined PairCTS
    return out.dropna(subset=["PairCTS"]).reset_index(drop=True)


def exact_P(r, drugs, col):
    """Exact two-sided drug-label permutation test."""
    obs = spearmanr(r[col], r.ComboScore_TNBC_mean, nan_policy="omit").statistic
    key = {frozenset((x.drug_1, x.drug_2)): x.ComboScore_TNBC_mean for _, x in r.iterrows()}
    cnt = tot = 0
    for perm in itertools.permutations(sorted(drugs)):
        mp = dict(zip(sorted(drugs), perm))
        ys = [key.get(frozenset((mp[x.drug_1], mp[x.drug_2]))) for _, x in r.iterrows()]
        if any(v is None for v in ys):
            continue
        tot += 1
        if abs(spearmanr(r[col], ys, nan_policy="omit").statistic) >= abs(obs) - 1e-12:
            cnt += 1
    return round(float(obs), 3), round(cnt / tot, 3), cnt, tot


def partial(a, b, c):
    m = ~(np.isnan(a) | np.isnan(b) | np.isnan(c))
    a, b, c = rankdata(a[m]), rankdata(b[m]), rankdata(c[m])
    ra = a - np.polyval(np.polyfit(c, a, 1), c)
    rb = b - np.polyval(np.polyfit(c, b, 1), c)
    return round(float(np.corrcoef(ra, rb)[0, 1]), 3)


stats = []
KI = [x for x in ["Dasatinib", "Imatinib mesylate", "Lapatinib ditosylate", "Nilotinib",
                  "Sorafenib tosylate", "Sunitinib (free base)"] if x in T]

# --- A: kinase inhibitors, DGIdb mapping (main analysis) ---
A = build(KI, T)
A.round(4).to_csv("out/S3b_kinase_inhibitors_DGIdb.csv", index=False)
for col, lab in [("PairCTS", "PairCTS"), ("separation_sAB", "Network separation s_AB (Cheng et al.)"),
                 ("n_targets_union", "Panel kinases targeted (baseline)"),
                 ("mean_target_CTS", "Mean target CTS (baseline)")]:
    rho, P, c, t = exact_P(A, KI, col)
    stats.append({"analysis": "A: 6 kinase inhibitors, DGIdb targets", "score": lab, "n_pairs": len(A),
                  "spearman_rho": rho, "permutations_ge_observed": c, "permutations_total": t,
                  "P_two_sided_exact": P})
stats.append({"analysis": "A: 6 kinase inhibitors, DGIdb targets", "score": "PairCTS, partial given target count",
              "n_pairs": len(A), "spearman_rho": partial(A.PairCTS.values, A.ComboScore_TNBC_mean.values,
                                                         A.n_targets_union.values.astype(float))})
stats.append({"analysis": "A: 6 kinase inhibitors, DGIdb targets", "score": "s_AB, partial given target count",
              "n_pairs": len(A), "spearman_rho": partial(A.separation_sAB.values, A.ComboScore_TNBC_mean.values,
                                                         A.n_targets_union.values.astype(float))})

# --- B: all DGIdb-mapped ALMANAC drugs (no exact test possible) ---
B = build(sorted(T), T, with_sep=False)
B.round(4).to_csv("out/S3c_all_DGIdb_mapped_pairs.csv", index=False)
nB = B.drug_1.nunique() + 0
for col, lab in [("PairCTS", "PairCTS"), ("n_targets_union", "Panel kinases targeted (baseline)"),
                 ("mean_target_CTS", "Mean target CTS (baseline)")]:
    stats.append({"analysis": "B: all DGIdb-mapped drugs", "score": lab, "n_pairs": len(B),
                  "spearman_rho": round(float(spearmanr(B[col], B.ComboScore_TNBC_mean, nan_policy="omit").statistic), 3),
                  "P_two_sided_exact": "not applicable (incomplete pair matrix)"})
Bs = B.copy()
Bs["separation_sAB"] = [sep(a, b, T) for a, b in zip(Bs.drug_1, Bs.drug_2)]
Bs.round(4).to_csv("out/S3e_network_separation.csv", index=False)
v = Bs.dropna(subset=["separation_sAB", "ComboScore_TNBC_mean"])
stats.append({"analysis": "B: all DGIdb-mapped drugs", "score": "Network separation s_AB (Cheng et al.)",
              "n_pairs": len(v),
              "spearman_rho": round(float(spearmanr(v.separation_sAB, v.ComboScore_TNBC_mean).statistic), 3),
              "P_two_sided_exact": "not applicable (incomplete pair matrix)"})

# --- C: label-based primary targets (sensitivity) ---
KIL = [k for k in LABEL if k in nm.values]
C = build([k for k in LABEL], LABEL)
C.round(4).to_csv("out/S3d_label_based_targets.csv", index=False)
drugsC = sorted(set(C.drug_1) | set(C.drug_2))
for col, lab in [("PairCTS", "PairCTS"), ("n_targets_union", "Panel kinases targeted (baseline)")]:
    rho, P, c, t = exact_P(C, drugsC, col)
    stats.append({"analysis": "C: label-based primary targets", "score": lab, "n_pairs": len(C),
                  "spearman_rho": rho, "permutations_ge_observed": c, "permutations_total": t,
                  "P_two_sided_exact": P})

pd.DataFrame(stats).to_csv("out/S3a_statistics.csv", index=False)
# network files for the supplement
E[["kinase_i", "kinase_j", "w"]].rename(columns={"w": "STRING_weight"}).round(4).to_csv("out/network_edges.csv", index=False)
pd.DataFrame({"kinase_id": list(COMM), "louvain_community": [COMM[k] for k in COMM]}).sort_values("kinase_id").to_csv(
    "out/network_communities.csv", index=False)
print(pd.DataFrame(stats).to_string(index=False))
print("\nA pairs:", len(A), " B pairs:", len(B), " B with separation:", len(v), " C pairs:", len(C))
