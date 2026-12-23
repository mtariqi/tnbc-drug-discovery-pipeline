# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/audit.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""CTS consistency and DGIdb mapping. Mapping convention adapted from
Md Assaduzamman's benchmark_dgidb.py. No experimental responses are imputed.
"""
import csv
import hashlib
import itertools
import json
import math
import platform
import re
import sys
from importlib.metadata import version
from pathlib import Path
from statistics import mean

SALTS = r'\b(HYDROCHLORIDE|DIHYDROCHLORIDE|MESYLATE|DIMESYLATE|TOSYLATE|DITOSYLATE|MALEATE|DIMALEATE|SULFATE|CITRATE|PHOSPHATE|ACETATE|SODIUM|POTASSIUM|CALCIUM|BESYLATE|FREE BASE|MONOHYDRATE|HYDRATE|ANHYDROUS|L-MALATE|MALATE|FUMARATE|TARTRATE|BROMIDE|CHLORIDE|LACTATE|SUCCINATE|DISODIUM)\b'
KI = ["Gefitinib", "Lapatinib ditosylate", "Imatinib mesylate", "Dasatinib", "Nilotinib", "Sorafenib tosylate", "Sunitinib (free base)"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, sep=","):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def write(path, header, records, sep=","):
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter=sep, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def key(a, b):
    return tuple(sorted((a, b)))


def scores(path):
    data = rows(path)
    result = {r["kinase_id"]: float(r["CTS"]) for r in data}
    require(len(data) == len(result) == 90 and all(math.isfinite(v) for v in result.values()), "Invalid CTS panel")
    return result


def pairs(cts, reference, edges, groups, output):
    t = scores(cts)
    data = rows(groups, "\t")
    c = {r["kinase_id"]: r["louvain_community"] for r in data}
    require(len(data) == 90 and set(t) == set(c) and len(set(c.values())) == 9 and all(c.values()), "Invalid partition")
    weights = {}
    with open(edges) as stream:
        for a, b, w in csv.reader(stream, delimiter="\t"):
            require(a in t and b in t and a != b and key(a,b) not in weights, "Invalid or duplicate edge")
            require(0.4-1e-12 <= float(w) <= 1+1e-12, "Invalid edge weight")
            weights[key(a,b)] = float(w)
    require(len(weights) == 464, "Expected 464 edges")
    data = rows(reference)
    ref = {key(r["kinase_i"],r["kinase_j"]): float(r["PairCTS"]) for r in data}
    require(len(data) == len(ref) == 4005, "Incomplete reference")
    result = []
    for a,b in itertools.combinations(sorted(t),2):
        score = .35*(t[a]+t[b]) + .2*(c[a] != c[b]) + .1*weights.get((a,b),0)
        error = abs(score-ref[a,b])
        require(error <= 1e-12, f"Mismatch for {a} and {b}: {error}")
        result.append((a,b,score,ref[a,b],error))
    write(output, "kinase_i kinase_j calculated PairCTS abs_error", result)


def normalize(s):
    return " ".join(re.sub(SALTS, "", re.sub(r"[()]", " ", s.upper())).split())


def drugs(pair_file, cts, dg, target_file, output):
    t = scores(cts)
    pc = {(r["kinase_i"],r["kinase_j"]):float(r["PairCTS"]) for r in rows(pair_file)}
    data = rows(dg,"\t")
    targets = {d: {r["kinase_id"] for r in data if r["kinase_id"] in t and
                    normalize(r["drug"]) == normalize(d)} for d in KI}
    require(all(targets.values()), "Unmapped inhibitor: check DGIdb input")
    write(target_file, "drug n_targets genes", [(d,len(g),",".join(sorted(g))) for d,g in targets.items()], "\t")
    result = []
    for a,b in itertools.combinations(KI,2):
        u,v = targets[a],targets[b]
        candidates = {(i,j):pc[key(i,j)] for i in u for j in v if i != j}
        best = max(candidates.values())
        leaders = ";".join(sorted(i+"/"+j for (i,j),value in candidates.items() if value == best))
        result.append((a,b,best,len(u|v),mean(t[k] for k in u|v),leaders))
    write(output,"drug_a drug_b PairCTS n_targets_union mean_target_CTS best_target_assignments",result)


def report(output,*files):
    data = rows(next(f for f in files if f.endswith("/paircts.csv")))
    summary = dict(python=platform.python_version(),snakemake=version("snakemake"),
                   pairs=len(data),max_error=max(float(r["abs_error"]) for r in data),
                   candidate_pairs=len(rows(files[-1])),experimental_outcomes_used=False,
                   sha256={f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in files})
    Path(output).write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    {"pairs":pairs,"drugs":drugs,"report":report}[sys.argv[1]](*sys.argv[2:])
