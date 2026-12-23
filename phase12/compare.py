# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : phase12/compare.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Matched internal comparison on annotated NCI-ALMANAC drugs."""

import re
import sys
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.model_selection import KFold
from xgboost import XGBRegressor

# Salt normalization from workflow/tnbc/audit.py
SALTS = r"\b(HYDROCHLORIDE|DIHYDROCHLORIDE|MESYLATE|DIMESYLATE|TOSYLATE|DITOSYLATE|MALEATE|DIMALEATE|SULFATE|CITRATE|PHOSPHATE|ACETATE|SODIUM|POTASSIUM|CALCIUM|BESYLATE|FREE BASE|MONOHYDRATE|HYDRATE|ANHYDROUS|L-MALATE|MALATE|FUMARATE|TARTRATE|BROMIDE|CHLORIDE|LACTATE|SUCCINATE|DISODIUM)\b"


def normalize(s):
    return " ".join(re.sub(SALTS, "", re.sub(r"[()]", " ", s.upper())).split())


def prepare(root, source, names, out):
    d = (
        pd.read_csv(source)
        .query("task == 'pair'")[["a", "b", "CELLNAME", "SCORE"]]
        .copy()
    )
    assert (d.a < d.b).all() and not d.duplicated(["a", "b", "CELLNAME"]).any()
    assert np.isfinite(d.SCORE).all()
    pc = pd.read_csv(
        root / "results/tables/robustness_ablation_null/baseline_paircts.csv"
    )
    scores = {
        tuple(sorted((a, b))): v for a, b, v in pc.itertuples(index=False, name=None)
    }
    genes = sorted(set(pc.kinase_i) | set(pc.kinase_j))
    dg = pd.read_csv(
        root / "data/processed/tnbc_inputs/dgidb_interactions.tsv", sep="\t"
    )
    dg = dg[dg.kinase_id.isin(genes)].dropna(subset=["drug"])
    mapping = dg.groupby(dg.drug.map(normalize)).kinase_id.agg(set).to_dict()
    ids = pd.read_csv(names, sep="\t", header=None, index_col=0)[1].loc[
        sorted(set(d.a) | set(d.b))
    ]
    norm = ids.map(normalize)
    targets = {
        i: mapping.get(k, set()) for i, k in norm[~norm.duplicated(False)].items() if k
    }
    pd.DataFrame(
        {
            "name": ids,
            "normalized": norm,
            "duplicate": norm.duplicated(False),
            "targets": ["|".join(sorted(targets.get(i, []))) for i in ids.index],
        }
    ).to_csv(out / "mapping.csv", index_label="NSC")
    rows = []
    for a, b in d[["a", "b"]].drop_duplicates().values:
        u, v = targets.get(a, set()), targets.get(b, set())
        vals = [scores[tuple(sorted((x, y)))] for x in u for y in v if x != y]
        if vals:
            rows.append(
                [a, b, max(vals), len(u | v)]
                + [int(g in u) + int(g in v) for g in genes]
            )
    features = pd.DataFrame(rows, columns=["a", "b", "PairCTS", "union"] + genes)
    data = d.merge(features, on=["a", "b"], validate="m:1")
    print(len(data), len(features), len(set(data.a) | set(data.b)), flush=True)
    return data, genes


def splits(d):
    ids = sorted(set(d.a) | set(d.b))
    blocks = {
        i: j % 5 for j, i in enumerate(np.random.default_rng(42).permutation(ids))
    }
    a, b = d.a.map(blocks), d.b.map(blocks)
    for i, j in combinations_with_replacement(range(5), 2):
        test = ((a == i) & (b == j)) | ((b == i) & (a == j))
        train = ~a.isin([i, j]) & ~b.isin([i, j])
        if test.any():
            assert not (set(d.a[train]) | set(d.b[train])) & (
                set(d.a[test]) | set(d.b[test])
            )
            yield "drug", f"{i}-{j}", train, test
    for c in sorted(d.CELLNAME.unique()):
        yield "cell", c, d.CELLNAME != c, d.CELLNAME == c
    for i, (_, idx) in enumerate(
        KFold(5, shuffle=True, random_state=42).split(range(d.pid.nunique()))
    ):
        test = d.pid.isin(idx)
        yield "pair", str(i), ~test, test


def evaluate(d, genes):
    x = pd.concat([d[genes], pd.get_dummies(d.CELLNAME, dtype=int)], axis=1).values
    y = d.SCORE.values
    parts = []
    for task, fold, tr, te in splits(d):
        z = d.loc[te, ["a", "b", "CELLNAME", "pid", "SCORE", "PairCTS"]].copy()
        z["task"], z["fold"], z["mean"] = task, fold, y[tr].mean()
        for name, model, m in [
            ("coverage", LinearRegression(), d[["union"]].values),
            ("calibrated", LinearRegression(), d[["PairCTS"]].values),
            ("ridge", Ridge(alpha=10), x),
            (
                "RF",
                RandomForestRegressor(
                    n_estimators=100, min_samples_leaf=5, random_state=42, n_jobs=1
                ),
                x,
            ),
            (
                "XGB",
                XGBRegressor(
                    n_estimators=100,
                    max_depth=3,
                    learning_rate=0.05,
                    random_state=42,
                    n_jobs=1,
                ),
                x,
            ),
        ]:
            z[name] = model.fit(m[tr], y[tr]).predict(m[te])
        parts.append(z)
    return pd.concat(parts)


def metrics(m):
    r = rankdata(m, axis=0)
    r -= r.mean(axis=0)
    scale = np.linalg.norm(r, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (r[:, 0] @ r[:, 1:]) / (scale[0] * scale[1:])
    err = m[:, 1:] - m[:, [0]]
    return np.column_stack([rho, abs(err).mean(0), np.sqrt((err**2).mean(0))])


def summarize(p, n):
    models = ["PairCTS", "mean", "coverage", "calibrated", "ridge", "RF", "XGB"]
    for task, d in p.groupby("task"):
        assert len(d) == n and d.index.is_unique
        groups = list(d.groupby("pid").indices.values())
        rng = np.random.default_rng(42)
        m = d[["SCORE"] + models].values
        ci = np.percentile(
            [
                metrics(
                    m[
                        np.concatenate(
                            [
                                groups[i]
                                for i in rng.integers(len(groups), size=len(groups))
                            ]
                        )
                    ]
                )
                for _ in range(500)
            ],
            [2.5, 97.5],
            axis=0,
        )
        for i, (name, row) in enumerate(zip(models, metrics(m))):
            result = {"task": task, "model": name, "n": n, "pairs": len(groups)}
            for j, key in enumerate(["rho", "mae", "rmse"]):
                if (i == 0 and j > 0) or (i == 1 and j == 0):
                    continue
                result.update(
                    {key: row[j], key + "_lo": ci[0, i, j], key + "_hi": ci[1, i, j]}
                )
            yield result


if __name__ == "__main__":
    repo, source, names, out = map(Path, sys.argv[1:])
    out.mkdir(exist_ok=True, parents=True)
    data, genes = prepare(repo, source, names, out)
    data["pid"] = data.groupby(["a", "b"]).ngroup()
    predictions = evaluate(data, genes)
    predictions.to_csv(out / "oof.csv", index=False)
    pd.DataFrame(summarize(predictions, len(data))).to_csv(
        out / "comparison.csv", index=False, float_format="%.6f"
    )
