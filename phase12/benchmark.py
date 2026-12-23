# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : phase12/benchmark.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Experimental NCI-ALMANAC baseline. Run from repository root."""
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

LINES = ["MDA-MB-231/ATCC", "MDA-MB-468", "BT-549", "HS 578T"]
SHA = "69367a8b654908ebf70a752548c8d240fda2b751336eff0241a5986628696100"


def extract(path):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA:
            raise ValueError("Unexpected ALMANAC archive")
    cols = ["NSC1", "NSC2", "SCORE", "VALID", "CELLNAME"]
    parts = []
    for block in pd.read_csv(path, usecols=cols, chunksize=200000):
        parts.append(block.loc[block.CELLNAME.isin(LINES) & block.VALID.eq("Y")
                               & block.NSC2.notna()])
    rows = pd.concat(parts).copy()
    rows["lo"] = rows[["NSC1","NSC2"]].min(axis=1)
    rows["hi"] = rows[["NSC1","NSC2"]].max(axis=1)
    bad = rows.SCORE.isna().groupby([rows.lo, rows.hi, rows.CELLNAME]).transform("any")
    print("Missing scores", rows.SCORE.isna().sum(), "excluded observations", rows.loc[bad, ["lo","hi","CELLNAME"]].drop_duplicates().shape[0])
    rows = rows.loc[~bad].copy()
    if rows[cols].isna().any().any():
        raise ValueError("Incomplete valid dose rows")
    for col in cols[:2]:
        rows[col] = rows[col].astype(int)
    direct = rows.groupby(["NSC1", "NSC2", "CELLNAME"]).SCORE.sum().reset_index()
    direct[["a", "b"]] = np.sort(direct[["NSC1", "NSC2"]], axis=1)
    df = direct.groupby(["a", "b", "CELLNAME"]).SCORE.mean().reset_index()
    if set(df.CELLNAME) != set(LINES) or (df.a == df.b).any():
        raise ValueError("Check lines or self-pairs")
    return df


def evaluate(df, out):
    drugs = sorted(set(df.a) | set(df.b))
    drug = pd.get_dummies(df.a, dtype=float).reindex(columns=drugs, fill_value=0)
    drug += pd.get_dummies(df.b, dtype=float).reindex(columns=drugs, fill_value=0)
    cell = pd.get_dummies(df.CELLNAME, dtype=float)
    x = np.column_stack([drug, cell])
    y = df.SCORE.to_numpy()
    groups = pd.factorize(pd.MultiIndex.from_frame(df[["a","b"]]))[0]
    folds = np.random.default_rng(42).permutation(groups.max()+1)[groups] % 5
    records, metrics = [], []
    for task, splits in [
        ("pair", [(k, folds == k) for k in range(5)]),
        ("drug", [(k, drug[k].values > 0) for k in drugs]),
        ("cell", [(k, cell[k].values > 0) for k in LINES]),
    ]:
        for key, test in splits:
            train = ~test
            if not test.any() or not train.any():
                raise ValueError("Empty split")
            if task == "pair":
                assert set(groups[test]).isdisjoint(groups[train])
            if task == "drug":
                assert not drug.loc[train, key].any()
            if task == "cell":
                assert not cell.loc[train, key].any()
            mu, avg = x[train].mean(0), y[train].mean()
            z = x[train] - mu
            beta = np.linalg.solve(z.T @ z + np.eye(x.shape[1]), z.T @ (y[train]-avg))
            pred = avg + (x[test]-mu) @ beta
            records.append(df.loc[test].assign(task=task, fold=key, ridge=pred, mean=avg))
            metrics.append(dict(task=task, fold=key, n=test.sum(),
                                rho=spearmanr(y[test], pred).statistic,
                                mae=np.abs(pred-y[test]).mean(),
                                mean_mae=np.abs(avg-y[test]).mean()))
    oof = pd.concat(records)
    assert oof.groupby("task").size().to_dict() == dict(pair=len(df), cell=len(df), drug=2*len(df))
    out.mkdir(parents=True, exist_ok=True)
    oof.to_csv(out/"predictions.csv", index=False)
    m = pd.DataFrame(metrics)
    m.to_csv(out/"folds.csv", index=False)
    summary = m.groupby("task").agg(folds=("n","size"), scored=("rho","count"),
                                    mean_rho=("rho","mean"), mae=("mae","mean"),
                                    mean_mae=("mean_mae","mean"))
    summary.to_csv(out/"summary.csv")
    print(len(drugs), len(set(groups)), len(df), summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evaluate(extract(args.archive), args.output)
