# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : phase12/chemistry.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Phase 12.5. Run from the project root after benchmark.py and compare.py."""

import json
import sys
import time
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np
import pandas as pd
from compare import metrics, prepare, splits
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

ROOT = Path("results/phase12")
OUT = ROOT / "chemistry"


def lookup(name):
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        + quote(name, safe="")
        + "/property/SMILES,InChIKey/JSON"
    )
    time.sleep(0.35)
    try:
        with urlopen(url, timeout=15) as response:
            rows = json.load(response)["PropertyTable"]["Properties"]
        if len(rows) != 1:
            return {"status": "ambiguous"}
        r = rows[0]
        return {
            "status": "candidate",
            "cid": r["CID"],
            "smiles": r.get("SMILES") or r["IsomericSMILES"],
            "key": r["InChIKey"],
        }
    except (OSError, KeyError, ValueError) as exc:
        return {"status": str(exc)}


def candidates(folder):
    d = pd.read_csv(folder / "oof.csv")
    ids = sorted(set(d.a) | set(d.b))
    names = pd.read_csv(folder / "mapping.csv").set_index("NSC").loc[ids]
    if not names.index.is_unique:
        raise ValueError("Resolve multiple names per NSC")
    rows = []
    for i, name in names.name.items():
        rows.append(dict(NSC=i, name=name, decision="pending", **lookup(name)))
    return pd.DataFrame(rows).reindex(
        columns=["NSC", "name", "decision", "status", "cid", "smiles", "key"]
    )


def structures(table, ids):
    if (
        set(table.NSC) != ids
        or table.NSC.duplicated().any()
        or not table.decision.isin(["include", "exclude"]).all()
    ):
        raise ValueError("Review every NSC once and set decision to include or exclude")
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    seen = {}
    features = {}
    for r in table.query("decision=='include'").itertuples():
        mol = Chem.MolFromSmiles(str(r.smiles))
        if (
            mol is None
            or not mol.GetNumAtoms()
            or not r.cid > 0
            or Chem.MolToInchiKey(mol) != r.key
        ):
            raise ValueError(f"Check CID, SMILES and key for {r.NSC}")
        parent = rdMolStandardize.ChargeParent(mol)
        key = Chem.MolToInchiKey(parent).split("-")[0]
        if not key or key in seen:
            raise ValueError(f"Check parent collision {seen.get(key)} and {r.NSC}")
        seen[key] = r.NSC
        features[r.NSC] = (
            fp.GetFingerprint(parent),
            np.array(
                [
                    f(parent)
                    for f in (
                        Descriptors.MolWt,
                        Descriptors.MolLogP,
                        Descriptors.TPSA,
                        Descriptors.NumHDonors,
                        Descriptors.NumHAcceptors,
                        Descriptors.NumRotatableBonds,
                        Descriptors.RingCount,
                    )
                ]
            ),
        )
    return features


def run(d, genes, features):
    d = d.copy()
    d["pid"] = d.groupby(["a", "b"]).ngroup()
    keep = d.a.isin(features) & d.b.isin(features)
    if keep.sum() == 0:
        raise ValueError("No eligible pairs")
    rows = []
    for a, b in d.loc[keep, ["a", "b"]].values:
        (f, u), (g, v) = features[a], features[b]
        rows.append(
            np.r_[
                u + v,
                abs(u - v),
                DataStructs.TanimotoSimilarity(f, g),
                np.asarray(f) + np.asarray(g),
            ]
        )
    chem = np.asarray(rows)
    cells = pd.get_dummies(d.loc[keep, "CELLNAME"], dtype=int).values
    targets = d.loc[keep, genes].values
    y = d.SCORE[keep].values
    parts = []
    for task, fold, tr, te in splits(d):
        train, test = tr[keep].values, te[keep].values
        if not test.any():
            continue
        if not train.any():
            raise ValueError("No training examples in holdout")
        x = chem.copy()
        x[:, :15] = StandardScaler().fit(x[train, :15]).transform(x[:, :15])
        z = d.loc[te & keep, ["a", "b", "CELLNAME", "SCORE", "PairCTS"]].copy()
        z["task"], z["fold"], z["mean"] = task, fold, y[train].mean()
        for label, m in [
            ("targets", targets),
            ("chemical", x),
            ("combined", np.c_[targets, x]),
        ]:
            m = np.c_[m, cells]
            z[label] = (
                Ridge(alpha=10, solver="lsqr", tol=1e-7)
                .fit(m[train], y[train])
                .predict(m[test])
            )
        parts.append(z)
    p = pd.concat(parts)
    stats = []
    for task, q in p.groupby("task"):
        assert len(q) == keep.sum() and q.index.is_unique
        models = ["PairCTS", "mean", "targets", "chemical", "combined"]
        scores = metrics(q[["SCORE"] + models].values)
        for name, (rho, mae, rmse) in zip(models, scores):
            stats.append(
                [
                    task,
                    name,
                    len(q),
                    len(q[["a", "b"]].drop_duplicates()),
                    rho if name != "mean" else None,
                    mae if name != "PairCTS" else None,
                    rmse if name != "PairCTS" else None,
                ]
            )
    return p, pd.DataFrame(
        stats, columns=["task", "model", "n", "pairs", "rho", "mae", "rmse"]
    )


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1:] == ["fetch"]:
        dest = OUT / "review.csv"
        if dest.exists():
            raise FileExistsError(dest)
        candidates(ROOT / "matched").to_csv(dest, index=False, mode="x")
    elif sys.argv[1:] == ["fit"]:
        d, genes = prepare(
            Path("."),
            ROOT / "predictions.csv",
            Path("data/raw/almanac/ComboCompoundNames_small.txt"),
            OUT,
        )
        features = structures(pd.read_csv(OUT / "review.csv"), set(d.a) | set(d.b))
        p, s = run(d, genes, features)
        p.to_csv(OUT / "oof.csv", index=False)
        s.to_csv(OUT / "summary.csv", index=False)
        print(s.to_string(index=False))
    else:
        raise SystemExit("Use fetch or fit")
