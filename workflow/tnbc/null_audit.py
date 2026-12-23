# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/null_audit.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Audit the archived primary null distributions. No new permutations."""
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def main(table, summary, archive, a, b, c, pairs):
    records = read(archive)
    refs = {r["null_model"].split(":")[0]: r for r in records}
    check(len(records) == 3 and set(refs) == set("ABC"), "Expected three archived nulls")
    peak = max(float(r["PairCTS"]) for r in read(pairs))
    results = []
    for tag, path in zip("ABC", (a,b,c)):
        row = refs[tag]
        obs = float(row["observed"])
        if tag != "C":
            check(abs(obs-peak) <= 1e-12, f"{tag}: baseline maximum mismatch")
        xs = [float(r["null_score"]) for r in read(path)]
        n = len(xs)
        check(n == 1000 and all(map(math.isfinite,xs)), f"{tag}: invalid trials")
        mu, sd = statistics.mean(xs), statistics.pstdev(xs)
        check(sd > 0, f"{tag}: constant scores")
        k = sum(x >= obs for x in xs)
        stats = dict(null_mean=mu, null_sd=sd, Z=(obs-mu)/statistics.stdev(xs), empirical_p=(k+1)/(n+1))
        for name, value in stats.items():
            check(abs(value-float(row[name])) <= 1e-12, f"{tag}: mismatch in {name}")
        results.append(dict(model=row["null_model"], observed=obs, n=n, at_least=k,
                            ties=xs.count(obs), **stats))
    report = dict(status="PASS", scope="Archived summaries only. Model C observed value supplied by archive.",
                  models=results, sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                          for p in (archive,a,b,c,pairs,Path(__file__))})
    with table.open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(results[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    summary.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
