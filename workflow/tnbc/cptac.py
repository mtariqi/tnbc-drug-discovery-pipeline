# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/cptac.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Check the archived CPTAC pair statistics against reconstructed STRING edges."""
import csv
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def key(row):
    return tuple(sorted((row["gene1"], row["gene2"])))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def main(source, significant, summary, network, report, table):
    rows = sorted(read(source), key=lambda r: float(r["p_value"]))
    genes = sorted({g for row in rows for g in key(row)})
    check(len(genes) == 24 and len(rows) == 276 and
          set(map(key, rows)) == set(itertools.combinations(genes, 2)), "Pair coverage")
    edges = {tuple(sorted(line.split()[:2])) for line in network.read_text().splitlines()}
    check(len(edges) == 464, "Network size")
    hits, unmatched = [], []
    q = 1.0
    for i in range(len(rows), 0, -1):
        row = rows[i - 1]
        p, r = float(row["p_value"]), float(row["pearson_r"])
        check(0 <= p <= 1 and abs(r) <= 1 and row["n_samples"] == "151", key(row))
        check(math.isclose(abs(r), float(row["abs_r"])), key(row))
        q = min(q, p * len(rows) / i)
        edge = key(row) in edges
        check(math.isclose(q, float(row["bh_fdr"]), rel_tol=1e-9), key(row))
        check(str(edge) == row["string_edge"] and
              str(q < 0.05) == row["significant"], key(row))
        if q < 0.05:
            hits.append(row)
            if not edge:
                unmatched.append(row)
    check(sorted(hits, key=key) == sorted(read(significant), key=key), "Significant subset")
    unmatched.sort(key=lambda x: (-abs(float(x["pearson_r"])), key(x)))
    rank = list(map(key, unmatched)).index(("ABL1", "ERBB3")) + 1
    focal = unmatched[rank - 1]
    stats = dict(samples=151, kinases=len(genes), tested_pairs=len(rows),
                 significant_bh_fdr_005=len(hits), string_supported=len(hits)-len(unmatched),
                 not_in_string=len(unmatched), erbb3_abl1_r=float(focal["pearson_r"]),
                 erbb3_abl1_p=float(focal["p_value"]), erbb3_abl1_bh_fdr=float(focal["bh_fdr"]),
                 erbb3_abl1_rank_among_unmatched_absr=rank)
    expected, = read(summary)
    for name, value in stats.items():
        check(math.isclose(value, float(expected[name]), rel_tol=1e-9), name)
    stats.update(status="PASS", scope="archived pair statistics", sha256={
        f.name: hashlib.sha256(f.read_bytes()).hexdigest()
        for f in (Path(__file__), source, significant, summary, network)})
    report.parent.mkdir(parents=True, exist_ok=True)
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, ["rank", *focal], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for i, row in enumerate(unmatched, 1):
            writer.writerow(dict(rank=i, **row))
    report.write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
