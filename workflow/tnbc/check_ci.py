# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/check_ci.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Regression checks for aggregate TNBC outputs. Run at repository root."""
import csv
import json
import math
import sys
from pathlib import Path

root = Path("results/dec18_reproduction")


def check(condition, label):
    if not condition:
        raise ValueError(f"Regression in {label}")


def load(name):
    return json.loads((root / name / "summary.json").read_text())


if sys.argv[1:] == ["repository"]:
    for name in ("receptor", "cptac"):
        check(load(name)["status"] == "PASS", name)
    h = load("hcos")
    check(h["baseline_matches"] == 59 and h["all_targets"]["same_set"] == 54, "HCOS")
    check(h["permutation_cutoff_truncations"] == 44, "tie cutoff")
elif sys.argv[1:] == ["almanac"]:
    results = load("almanac")
    for key, n, rho, partial, count, total in (
        ("figure_six", 15, 0.5094676617985286, 0.13292599514366002, 159, 720),
        ("seven", 21, 0.5016827994654651, 0.07608704178820033, 578, 5040),
    ):
        r = results[key]
        check(r["n"] == n and r["label_permutations"] == total, key)
        for field, expected in (("PairCTS", rho), ("partial", partial),
                                ("PairCTS_two_sided_p", count / total)):
            check(math.isclose(r[field], expected, abs_tol=1e-10), key + " " + field)
    with (root / "almanac/pairs.csv").open() as f:
        rows = list(csv.DictReader(f))
    check(len(rows) == 21 and all(r["TNBC_n"] == "4" for r in rows), "TNBC coverage")
    with (root / "almanac/omissions.csv").open() as f:
        check(len(list(csv.DictReader(f))) == 13, "omission count")
else:
    raise SystemExit("Specify repository or almanac")
print("Aggregate checks passed for", sys.argv[1])
