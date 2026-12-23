# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/almanac.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Reanalysis of the seven inhibitors with added drug-label sensitivity tests."""
import csv
import hashlib
import itertools
import json
import statistics as st
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

candidates, archive, names, summary, pairs, omissions = map(Path, sys.argv[1:])
hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
          for p in [Path(__file__), candidates, archive, names]}
if (hashes[archive.name] != "69367a8b654908ebf70a752548c8d240fda2b751336eff0241a5986628696100"
        or hashes[names.name] != "a8716065613a37ca8b71d2b9c8a0be2f2cecab0217309f63d9ca086a47b0fb07"):
    raise ValueError("NCI source checksum mismatch")

lines = ["MDA-MB-231/ATCC", "MDA-MB-468", "BT-549", "HS 578T", "MCF7", "T-47D"]
with candidates.open() as f:
    rows = list(csv.DictReader(f))
drugs = sorted({r[k] for r in rows for k in ("drug_a", "drug_b")})
ids = {n: d for n, d in csv.reader(names.open(), delimiter="\t") if d in drugs}
if len(drugs) != 7 or sorted(ids.values()) != drugs:
    raise ValueError("Expected one NSC per inhibitor")
totals = defaultdict(int)
with zipfile.ZipFile(archive) as z, z.open("ComboDrugGrowth_Nov2017.csv") as f:
    header = next(f).decode().strip().split(",")
    if [header[i] for i in (8, 14, 25, 26, 28)] != ["NSC1", "NSC2", "SCORE", "VALID", "CELLNAME"]:
        raise ValueError("Unexpected file layout")
    for raw in f:
        if b"Breast Cancer" not in raw:
            continue
        row = next(csv.reader([raw.decode().rstrip()]))
        a, b, cell = ids.get(row[8]), ids.get(row[14]), row[28]
        if a and b and cell in lines and row[26] == "Y":
            totals[a, b, cell] += int(row[25])

data = {}
for r in rows:
    a, b = r["drug_a"], r["drug_b"]
    for cell in lines:
        values = [totals[k] for k in [(a,b,cell), (b,a,cell)] if k in totals]
        r[cell] = st.mean(values) if values else None
    for tag, group in [("TNBC", lines[:4]), ("nonTNBC", lines[4:])]:
        values = [r[c] for c in group if r[c] is not None]
        r[tag+"_n"] = len(values)
        r[tag+"_mean"] = st.mean(values)
    data[frozenset((a,b))] = r
if len(data) != 21 or len(rows) != 21:
    raise ValueError("Expected complete seven-drug network")


def ranks(x):
    return [sum(y < v for y in x) + (x.count(v)+1)/2 for v in x]


def residual(x, z):
    slope, intercept = st.linear_regression(z, x)
    return [v - slope*w - intercept for v,w in zip(x,z)]


def analyze(group, test=False):
    edges = list(itertools.combinations(group, 2))
    sub = [data[frozenset(e)] for e in edges]
    x, z, m, y = [ranks([float(r[k]) for r in sub])
                  for k in ("PairCTS", "n_targets_union", "mean_target_CTS", "TNBC_mean")]
    out = dict(n=len(sub), PairCTS=st.correlation(x,y), target_count=st.correlation(z,y),
               mean_target_CTS=st.correlation(m,y),
               partial=st.correlation(residual(x,z), residual(y,z)))
    if test:
        lookup = dict(zip(map(frozenset, edges), y))
        null = []
        for order in itertools.permutations(group):
            perm = [lookup[frozenset(e)] for e in itertools.combinations(order, 2)]
            null.append(st.correlation(x, perm))
        out["label_permutations"] = len(null)
        out["PairCTS_two_sided_p"] = sum(abs(v) >= abs(out["PairCTS"])-1e-12 for v in null)/len(null)
    return out


def save(path, records):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, list(records[0]))
        w.writeheader()
        w.writerows(records)


out = dict(sha256=hashes, NSC=ids, scope="public NCI reanalysis")
checks = []
for tag, group in [("seven", drugs), ("figure_six", [d for d in drugs if d != "Gefitinib"])]:
    out[tag] = analyze(group, True)
    for drug in group:
        checks.append(dict(group=tag, omitted=drug, **analyze([d for d in group if d != drug])))
summary.parent.mkdir(parents=True, exist_ok=True)
save(pairs, rows)
save(omissions, checks)
summary.write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
