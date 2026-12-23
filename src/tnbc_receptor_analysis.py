"""Receptor-defined TNBC (ER-/PR-/HER2-) sensitivity analysis for the TCGA-BRCA cohort.

Inputs (data/processed/tnbc_inputs/):
      nationwidechildrens.org_clinical_patient_brca.txt (GDC BCR Biotab)
   molecular_subtype.csv (PAM50 calls; 1,087 participants)
      patient_panel_mutations.csv (extract_panel_mutations.py output)
     dgidb_interactions.tsv (archived DGIdb export)

HER2-negative rule (ASCO/CAP-style): IHC Negative (0/1+); or IHC Equivocal / not
evaluated with ISH (FISH) Negative. IHC Positive or FISH Positive = HER2-positive.
Anything else (missing/indeterminate) = unknown and excluded.
"""
import sys, json
from pathlib import Path
from collections import Counter
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REPO = str(ROOT) + "/"
INPUT = ROOT / "data/processed/tnbc_inputs"
Path("out").mkdir(exist_ok=True)
sys.path.insert(0, REPO + "src/regimen")
from mdcoe import GENE_DRUGS, GENE_PATHWAYS, resolve_tp53_drugs, DrugGraph, SynergyNet, HCOS, MDCOE

ELIGIBLE = {"Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
            "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site"}
PROTEIN_ALTERING_MDCOE = ELIGIBLE | {"Splice_Region"}  # as in run_cohort_hcos.py
out = {}

# ---------- receptor status ----------
c = pd.read_csv(INPUT / "nationwidechildrens.org_clinical_patient_brca.txt", sep="\t", low_memory=False).iloc[2:]  # drop 2 header-description rows
c = c[["bcr_patient_barcode", "er_status_by_ihc", "pr_status_by_ihc", "her2_status_by_ihc", "her2_fish_status"]]
c.columns = ["patient", "ER", "PR", "HER2_IHC", "HER2_FISH"]


def her2(r):
    if r.HER2_IHC == "Positive" or r.HER2_FISH == "Positive":
        return "Positive"
    if r.HER2_IHC == "Negative":
        return "Negative"
    if r.HER2_FISH == "Negative":
        return "Negative"
    return "Unknown"


c["HER2"] = c.apply(her2, axis=1)
c["TNBC"] = (c.ER == "Negative") & (c.PR == "Negative") & (c.HER2 == "Negative")
c["status_known"] = c.ER.isin(["Positive", "Negative"]) & c.PR.isin(["Positive", "Negative"]) & c.HER2.isin(["Positive", "Negative"])
s = pd.read_csv(INPUT / "molecular_subtype.csv")[["patient", "BRCA_Subtype_PAM50"]]
df = s.merge(c, on="patient", how="left")
basal = set(df.loc[df.BRCA_Subtype_PAM50 == "Basal", "patient"])
tnbc = set(df.loc[df.TNBC == True, "patient"])
out["n_pam50"] = len(df)
out["n_receptor_known"] = int(df.status_known.sum())
out["n_tnbc_receptor"] = len(tnbc)
out["n_basal"] = len(basal)
out["n_tnbc_and_basal"] = len(tnbc & basal)
out["tnbc_pam50_breakdown"] = df[df.TNBC == True].BRCA_Subtype_PAM50.value_counts().to_dict()
out["basal_receptor_breakdown"] = df[df.patient.isin(basal)].apply(
    lambda r: "TNBC" if r.TNBC is True else ("unknown" if not r.status_known else
              "+".join([k for k, v in [("ER+", r.ER == "Positive"), ("PR+", r.PR == "Positive"), ("HER2+", r.HER2 == "Positive")] if v]) or "other"), axis=1).value_counts().to_dict()

# ---------- DGIdb-based cohort funnel ----------
panel = set(open(REPO + "data/raw/kinases/kinase_90_list.txt").read().split())
dg = pd.read_csv(INPUT / "dgidb_interactions.tsv", sep="\t")
mapped = set(dg.kinase_id) & panel
m = pd.read_csv(INPUT / "patient_panel_mutations.csv")[["patient_barcode", "gene", "alteration_type"]]
mp = m[m.gene.isin(panel) & m.alteration_type.isin(ELIGIBLE)].drop_duplicates(["patient_barcode", "gene"])


def funnel(group):
    g = mp[mp.patient_barcode.isin(group)]
    n_any = g.patient_barcode.nunique()
    n_map2 = (g[g.gene.isin(mapped)].groupby("patient_barcode").gene.nunique() >= 2).sum()
    return int(n_any), int(n_map2), sorted(g[g.gene.isin(mapped)].groupby("patient_barcode").gene.nunique().pipe(lambda x: x[x >= 2]).index)


for name, grp in [("basal", basal), ("tnbc", tnbc), ("tnbc_and_basal", tnbc & basal)]:
    a, b, ids = funnel(grp)
    out[f"{name}_with_panel_mutation"] = a
    out[f"{name}_ge2_dgidb_mapped"] = b
    out[f"{name}_ge2_ids"] = ids

# ---------- MDCOE/HCOS for each patient (same logic as run_cohort_hcos.py) ----------
mm = m[m.alteration_type.isin(PROTEIN_ALTERING_MDCOE)]


def run(group):
    pga = {}
    for r in mm[mm.patient_barcode.isin(group)].itertuples(index=False):
        pga.setdefault(r.patient_barcode, {}).setdefault(r.gene, r.alteration_type)
    net, rows = SynergyNet(), []
    for p, genes in sorted(pga.items()):
        if len([g for g in genes if g == "TP53" or GENE_DRUGS.get(g)]) < 2:
            continue
        drugs = set()
        for g, a in genes.items():
            drugs.update(resolve_tp53_drugs(a) if g == "TP53" else GENE_DRUGS.get(g, []))
        ranked = MDCOE(DrugGraph(sorted(drugs)), net, HCOS, beam_width=50, max_depth=5, top_k=10)
        if not ranked:
            continue
        top = ranked[0][1]
        tied = [r for r, sc in ranked if abs(sc - top) < 1e-9]
        rows.append({"patient": p, "genes": ",".join(sorted(genes)), "top_regimen": " + ".join(sorted(tied[0])),
                     "top_hcos": round(top, 6), "TP53": "TP53" in genes})
    return pd.DataFrame(rows)


def summarize(r):
    if r.empty:
        return {}
    return {"n_eligible": len(r), "distinct_top_regimens": int(r.top_regimen.nunique()),
            "tp53_altered": int(r.TP53.sum()),
            "adavosertib_in_top": int(r.top_regimen.str.contains("adavosertib").sum()),
            "alpelisib_in_top": int(r.top_regimen.str.contains("alpelisib").sum()),
            "olaparib_in_top": int(r.top_regimen.str.contains("olaparib").sum()),
            "negative_top_hcos": int((r.top_hcos < -1e-9).sum()),
            "top_regimens": Counter(r.top_regimen).most_common(5)}


rb, rt = run(basal), run(tnbc)
ref = pd.read_csv(REPO + "results/tables/cohort_hcos_results.csv")
chk = rb.merge(ref[["patient", "top_regimen", "top_hcos"]], on="patient", suffixes=("", "_ref"))
out["basal_reproduces_published_59"] = bool(len(rb) == len(ref) == len(chk) and (chk.top_regimen == chk.top_regimen_ref).all()
                                            and (abs(chk.top_hcos - chk.top_hcos_ref) < 1e-6).all())
out["hcos_basal"] = summarize(rb)
out["hcos_tnbc"] = summarize(rt)
both = set(rb.patient) & set(rt.patient)
out["hcos_overlap_patients"] = len(both)
out["focal_TCGA-AO-A128_receptor"] = df[df.patient == "TCGA-AO-A128"][["ER", "PR", "HER2_IHC", "HER2_FISH", "HER2", "TNBC"]].to_dict("records")
rt.to_csv("out/tnbc_receptor_hcos_results.csv", index=False)
df.to_csv("out/receptor_status_by_patient.csv", index=False)
json.dump(out, open("out/tnbc_receptor_summary.json", "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in out.items() if not k.endswith("_ids")}, indent=1, default=str))
