# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : scripts/validation/check_manuscript_package.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Check manuscript cohort counts or an extracted S1–S21 or S1–S22 package."""
import argparse
import csv
import hashlib
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t" if path.suffix == ".tsv" else ",")


def cohort(path):
    records = list(rows(path))
    scores = [float(row["top_hcos"]) for row in records]
    counts = (len(records), len({row["patient"] for row in records}),
              sum("TP53" in row["genes"].split(",") for row in records),
              sum(x < 0 for x in scores), sum(x == 0 for x in scores))
    require(counts == (59, 59, 57, 20, 1), f"Unexpected cohort counts {counts}")
    print("PASS 59 unique cases, 57 TP53, 20 negative scores, 1 zero")


def supplement(root):
    checked = set()
    for line in (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        require(name == Path(name).name and name not in checked, name)
        require(hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name)
        checked.add(name)
    require("Table_index.tsv" in checked, "Missing table index checksum")
    index = list(rows(root / "Table_index.tsv"))
    count = 22 if "S22_depth_pooling.tsv" in checked or "reproduce_S22.py" in checked else 21
    if count == 22:
        require("reproduce_S22.py" in checked, "Missing depth script checksum")
        require(len(index) == 22 and index[-1]["File"] == "S22_depth_pooling.tsv"
                and index[-1]["Rows"] == "59", "Expected S22 with 59 cases")
    require([r["Table"] for r in index] == [f"S{i}" for i in range(1, count + 1)], "Table numbering")
    require(len({r["File"] for r in index}) == count, "Repeated table file")
    for row in index:
        name = row["File"]
        require(name in checked, name)
        require(sum(1 for _ in rows(root / name)) == int(row["Rows"]), name)
    for i in range(1, 7):
        require(f"Figure{i}.pdf" in checked, f"Figure {i}")
    print(f"PASS {count} tables, 6 figures, {len(checked)} checksums")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", type=Path)
    parser.add_argument("--supplement", type=Path)
    args = parser.parse_args()
    if not (args.cohort or args.supplement):
        parser.error("Specify --cohort or --supplement")
    if args.cohort:
        cohort(args.cohort)
    if args.supplement:
        supplement(args.supplement)
