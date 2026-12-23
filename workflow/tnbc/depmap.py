# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/depmap.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Recheck the December TNBC gene-effect audit using local DepMap data."""
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
from statistics import mean

SHA = "e610a4cefb13a82b5b256b47eb08b63ff14843f8dbd0fb164bc0a32688e5b89e"
ABSENT = set("ACH-000196 ACH-000536 ACH-000643 ACH-000691 ACH-000857 ACH-002322 ACH-002324 ACH-002950 ACH-002951".split())
TOL = 1e-10


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def number(raw):
    if raw.strip().lower() in {"", "nan", "na", "null"}:
        return None
    x = float(raw)
    check(math.isfinite(x), "Nonfinite gene effect")
    return x


def read_matrix(path, ids, genes):
    observed = {g: [] for g in genes}
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        header = next(rows)
        cols = {}
        for j, label in enumerate(header[1:], 1):
            g = label.split(" (")[0].strip()
            if g in genes:
                check(g not in cols, f"Ambiguous column for {g}")
                cols[g] = j
        check(cols.keys() == genes, f"Missing gene columns: {genes - cols.keys()}")
        for row in rows:
            check(len(row) == len(header), "Matrix row length mismatch")
            model = row[0].strip()
            check(model and model not in seen, "Blank or duplicate model ID")
            seen.add(model)
            if model in ids:
                for g, j in cols.items():
                    x = number(row[j])
                    if x is not None:
                        observed[g].append(x)
    return observed, seen, len(header)-1


def audit(matrix, ids_file, stored, panel, table, summary):
    hashes = {p.name: digest(p) for p in (matrix, ids_file, stored, panel, Path(__file__))}
    check(hashes[matrix.name] == SHA, "Gene-effect SHA-256 differs from Appendix B. Check the original file.")
    ids = set(ids_file.read_text(encoding="utf-8-sig").split())
    check(len(ids) == 34, "Expected 34 unique TNBC identifiers")
    with panel.open(encoding="utf-8-sig") as f:
        symbols = [r["kinase_id"] for r in csv.DictReader(f)]
    genes = set(symbols)
    with stored.open(encoding="utf-8-sig") as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    ref = {r["kinase_id"]: number(r["mean_depmap_score"]) for r in records}
    check(len(records) == len(symbols) == len(genes) == 90 and ref.keys() == genes,
          "Expected one matching record per kinase")
    values, models, width = read_matrix(matrix, ids, genes)
    check((len(models), width) == (1208, 18531), "Unexpected matrix dimensions")
    check(ids-models == ABSENT and len(ids & models) == 25, "TNBC cohort changed")
    for g in genes:
        check(len(values[g]) == (0 if g == "RYK" else 25), f"Unexpected coverage for {g}")
        check((ref[g] is None) == (g == "RYK"), f"Unexpected stored missingness for {g}")
    means = {g: mean(v) for g,v in values.items() if v}
    errors = {g: abs(ref[g]-m) for g,m in means.items()}
    check(max(errors.values()) <= TOL, f"Mean mismatch at {max(errors,key=errors.get)}")
    low, high = min(means.values()), max(means.values())
    check(high > low, "Constant gene effects")
    with table.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("kinase_id available_models stored_mean recomputed_mean abs_difference normalized_essentiality weighted_component imputed".split())
        for g in sorted(genes):
            score = (high-means[g])/(high-low) if g in means else 0.5
            w.writerow([g,len(values[g]),ref[g],means.get(g),errors.get(g),score,0.25*score,g not in means])
    summary.write_text(json.dumps(dict(status="PASS", python=platform.python_version(),
        matrix_shape=[len(models),width], requested=len(ids), matched=len(ids & models),
        unmatched=sorted(ids-models), numeric_matches=len(means), missing=sorted(genes-means.keys()),
        max_abs_difference=max(errors.values()), absolute_tolerance=TOL, minimum=low, maximum=high,
        release="DepMap Public 26Q1", sha256=hashes, table_sha256=digest(table)), indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
