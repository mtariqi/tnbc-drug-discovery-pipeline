# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/separation.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Panel separation using the recovered cheng_benchmark.py distance conventions."""

import csv
import hashlib
import itertools
import json
import statistics as st
import sys
from pathlib import Path

edges, genes, targets, pairs, table, report = map(Path, sys.argv[1:])
with genes.open() as f:
    graph = {r["kinase_id"]: set() for r in csv.DictReader(f)}
with edges.open() as f:
    for i, j, weight in csv.reader(f, delimiter="\t"):
        graph[i].add(j)
        graph[j].add(i)
with targets.open() as f:
    sets = {
        r["drug"]: set(r["genes"].split(",")) for r in csv.DictReader(f, delimiter="\t")
    }
with pairs.open() as f:
    rows = list(csv.DictReader(f))
if (
    len(graph) != 90
    or sum(map(len, graph.values())) != 928
    or len(sets) != 7
    or len(rows) != 21
):
    raise ValueError("Unexpected panel size")

dist = {}
for node in graph:
    d = {node: 0}
    queue = [node]
    for v in queue:
        for w in graph[v]:
            if w not in d:
                d[w] = d[v] + 1
                queue.append(w)
    dist[node] = d


def nearest(a, b):
    return [min(dist[x][y] for y in b if y in dist[x]) for x in a if b & dist[x].keys()]


def within(a):
    return 0 if len(a) == 1 else st.mean(z for x in a for z in nearest({x}, a - {x}))


outcome = {}
for row in rows:
    u, v = row["drug_a"], row["drug_b"]
    a, b = sets[u], sets[v]
    if len(a | b) != int(row["n_targets_union"]) or int(row["TNBC_n"]) != 4:
        raise ValueError("Coverage mismatch")
    values = nearest(a, b) + nearest(b, a)
    between = st.mean(values)
    row.update(
        d_AA=within(a),
        d_BB=within(b),
        d_AB=between,
        omitted_between=len(a) + len(b) - len(values),
        separation=between - (within(a) + within(b)) / 2,
    )
    outcome[frozenset((u, v))] = float(row["TNBC_mean"])


def ranks(x):
    s = sorted(x)
    return [(s.index(i) + (s.count(i) - 1) / 2) for i in x]


labels = sorted(sets)
perms = [dict(zip(labels, p)) for p in itertools.permutations(labels)]
null = [
    ranks([outcome[frozenset((p[r["drug_a"]], p[r["drug_b"]]))] for r in rows])
    for p in perms
]
result = {
    "nonnegative": sum(r["separation"] >= 0 for r in rows),
    "permutations": len(null),
}
for field in ("PairCTS", "separation", "n_targets_union"):
    x = ranks([float(r[field]) for r in rows])
    rho = st.correlation(x, null[0])
    count = sum(abs(st.correlation(x, y)) >= abs(rho) - 1e-12 for y in null)
    result[field] = dict(rho=rho, extreme=count, p=count / len(null))
if result["PairCTS"]["extreme"] != 578:
    raise ValueError("PairCTS reference test failed")
print(result)
result["sha256"] = {
    p.name: hashlib.sha256(p.read_bytes()).hexdigest()
    for p in (edges, genes, targets, pairs, Path(__file__))
}
table.parent.mkdir(exist_ok=True, parents=True)
with table.open("w") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
report.write_text(json.dumps(result, indent=2) + "\n")
