# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/receptor.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Portable adaptation of tnbc_receptor_analysis.py with aggregate outputs."""
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

model, clinical, subtypes, mutations, drugs, panel, baseline, report, table = map(Path, sys.argv[1:])
sys.path.insert(0, str(model.resolve().parent))
import mdcoe as m


def read(path, sep=","):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter=sep))


def unique(rows, field):
    data = {row[field]: row for row in rows}
    if len(data) != len(rows) or "" in data:
        raise ValueError("Invalid or duplicate identifier in " + field)
    return data


clin = unique(read(clinical, "\t")[2:], "bcr_patient_barcode")
pam = unique(read(subtypes), "patient")
basal = {p for p in pam if pam[p]["BRCA_Subtype_PAM50"] == "Basal"}
known, tnbc = set(), set()
for p in pam:
    row = clin.get(p, {})
    er, pr = row.get("er_status_by_ihc"), row.get("pr_status_by_ihc")
    tests = (row.get("her2_status_by_ihc"), row.get("her2_fish_status"))
    her = next((s for s in ("Positive", "Negative") if s in tests), None)
    if {er, pr, her} <= {"Negative", "Positive"}:
        known.add(p)
        if er == pr == her == "Negative":
            tnbc.add(p)

eligible = {"Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Frame_Shift_Del",
            "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site"}
kinases = set(unique(read(panel), "kinase_id"))
mapped = {r["kinase_id"] for r in read(drugs, "\t")} & kinases
altered, variants = defaultdict(set), defaultdict(dict)
for row in read(mutations):
    p, g, a = (row[k] for k in ("patient_barcode", "gene", "alteration_type"))
    if a in eligible and g in kinases:
        altered[p].add(g)
    if a in eligible or a == "Splice_Region":
        variants[p].setdefault(g, a)

net = m.SynergyNet()
scores = {}
for p in sorted(basal | tnbc):
    genes = variants[p]
    if sum(1 for g in genes if g == "TP53" or m.GENE_DRUGS.get(g)) < 2:
        continue
    pool = set()
    for g, a in genes.items():
        pool.update(m.resolve_tp53_drugs(a) if g == "TP53" else m.GENE_DRUGS.get(g, []))
    ranked = m.MDCOE(m.DrugGraph(sorted(pool)), net, m.HCOS, beam_width=50, max_depth=5, top_k=10)
    if ranked:
        regimen, score = ranked[0]
        scores[p] = (" + ".join(sorted(regimen)), score)

ref = unique(read(baseline), "patient")
if set(ref) != basal.intersection(scores) or any(
        scores[p][0] != r["top_regimen"] or not abs(scores[p][1]-float(r["top_hcos"])) < 1e-6
        for p, r in ref.items()):
    raise ValueError("Basal HCOS reference mismatch")

groups = {"basal": basal, "receptor_tnbc": tnbc, "both": basal & tnbc}
counts = {}
for name, group in groups.items():
    counts[name] = dict(total=len(group), receptor_known=len(group & known),
                        panel_mutation=sum(bool(altered[p]) for p in group),
                        dgidb_ge2=sum(len(altered[p] & mapped) >= 2 for p in group),
                        hcos=len(group.intersection(scores)))
observed = (len(kinases), len(pam), len(known), len(basal), len(tnbc), len(basal & tnbc),
            counts["basal"]["dgidb_ge2"], counts["receptor_tnbc"]["dgidb_ge2"],
            len(ref), counts["receptor_tnbc"]["hcos"], counts["both"]["hcos"])
if observed != (90, 1087, 940, 192, 158, 131, 18, 13, 59, 50, 38):
    raise ValueError(f"Cohort counts differ from reference: {observed}")
out = dict(status="PASS", subtype_records=len(pam), receptor_known=len(known),
           receptor_unknown=len(pam)-len(known), cohorts=counts, basal_hcos_matches=len(ref),
           tnbc_subtypes=Counter(pam[p]["BRCA_Subtype_PAM50"] for p in tnbc),
           sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                   for f in map(Path, sys.argv[:-2])})
report.parent.mkdir(parents=True, exist_ok=True)
with table.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, ["cohort", *counts["basal"]], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for name, row in counts.items():
        writer.writerow(dict(cohort=name, **row))
report.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
