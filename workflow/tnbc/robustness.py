# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/robustness.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Validate and summarize the eight archived TNBC robustness tables."""
import csv
import hashlib
import json
import sys
from pathlib import Path
from statistics import mean, quantiles

summary, ablation, *files = map(Path, sys.argv[1:])
report = {"scope": "Archived trials and component omissions. No new draws.",
          "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                     for p in files + [Path(__file__)]}}
output = []


def check(valid, reason):
    if not valid:
        raise ValueError(reason)


def load_table(filename):
    path, = [p for p in files if p.name == filename]
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def measure(rows, key):
    vals = [float(r[key]) for r in rows]
    low = -1 if key == "spearman_rho" else 0
    check(all(low <= x <= 1 for x in vals), key + " outside allowed range")
    if key.startswith("top"):
        k = 10 if key == "top10_overlap" else 20
        check(all(abs(x*k-round(x*k)) < 1e-8 for x in vals), "Invalid overlap fraction")
    return vals


for name in ("cts", "paircts"):
    prefix = name + "_"
    single = name == "cts"
    trials = load_table(prefix + "weight_perturbation_random1000.csv")
    scenario = load_table(prefix + "weight_perturbation_scenarioA.csv")
    drops = load_table(prefix + "ablation_results.csv")
    freq = load_table(prefix + ("kinase" if single else "pair") + "_top20_stability.csv")
    check(len(trials) == 1000 and {int(r["trial"]) for r in trials} == set(range(1000)), "Trial IDs")
    components = {"centrality","essentiality","survival","druggability"}
    variants = components if single else {"alpha","beta","gamma","delta"}
    omitted = components if single else {"target_cts_i","target_cts_j","complementarity","crosstalk"}
    check(len(scenario) == 8 and {(r["perturbed_component"],float(r["fraction"])) for r in scenario}
          == {(k,v) for k in variants for v in (-.25,.25)}, "Incomplete perturbations")
    check(len(drops) == 4 and {r["ablated_component"] for r in drops} == omitted, "Ablations")
    stats = report[name] = {"trials":len(trials)}
    if single:
        weights = {"w_"+k: measure(trials,"w_"+k) for k in sorted(components)}
        check(all(abs(sum(row)-1)<1e-10 for row in zip(*weights.values())), "Weight sum")
        stats["mean_weights"] = {k:mean(v) for k,v in weights.items()}
    for key in ("spearman_rho","top10_overlap","top20_overlap"):
        vals = measure(trials,key)
        stats[key] = dict(mean=mean(vals), minimum=min(vals), maximum=max(vals),
                          p05=quantiles(vals,n=100,method="inclusive")[4],
                          scenario_minimum=min(measure(scenario,key)))
        measure(drops,key)
    for r in drops:
        output.append([name,r["ablated_component"],r["spearman_rho"],r["top10_overlap"],r["top20_overlap"]])
    counts = {}
    for r in freq:
        item = r["kinase_id"] if single else "/".join(sorted((r["kinase_i"],r["kinase_j"])))
        n = int(r["n_trials_in_top20_of_1000"])
        check(item not in counts and 0 <= n <= 1000, "Invalid stability record")
        counts[item] = n
    check(sum(counts.values()) == 20000, "Top-20 frequencies must total 20,000")
    stats["always_top20"] = sorted(k for k,n in counts.items() if n == 1000)
    print(name, "mean rho", stats["spearman_rho"]["mean"], "mean top-20", stats["top20_overlap"]["mean"])
with ablation.open("w",newline="") as stream:
    writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
    writer.writerow("score omitted spearman_rho top10_overlap top20_overlap".split())
    writer.writerows(output)
summary.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
