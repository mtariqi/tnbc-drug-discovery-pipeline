# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : phase12/external.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""External rank evaluation for independently curated study scores."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def validate(train, external):
    if external.empty or external.isna().any().any():
        raise ValueError("Empty or incomplete external file")
    if external.study.nunique() != 1 or external.endpoint.nunique() != 1:
        raise ValueError("Provide one independent study and endpoint")
    if external.study.str.contains("almanac|nci.?60", case=False).any():
        raise ValueError("Source overlaps training")
    if not np.isfinite(external.response).all():
        raise ValueError("Nonfinite response")
    ext = external.copy()
    ext[["a","b"]] = np.sort(ext[["a","b"]], axis=1)
    keys = ["a","b","CELLNAME"]
    if (ext.a == ext.b).any() or ext.duplicated(keys).any():
        raise ValueError("Self-pair or duplicate observation")
    drugs = sorted(set(train.a) | set(train.b))
    cells = sorted(set(train.CELLNAME))
    if not set(ext.a).union(ext.b).issubset(drugs):
        raise ValueError("Identity model requires mapped training drugs")
    if set(ext.CELLNAME) - set(cells):
        raise ValueError("Use matched cell lines only")
    data = pd.concat([train[keys], ext[keys]], ignore_index=True)
    drug = pd.get_dummies(data.a, dtype=float).add(pd.get_dummies(data.b, dtype=float), fill_value=0)
    x = np.column_stack([drug, pd.get_dummies(data.CELLNAME, dtype=float)])
    x, test = x[:len(train)], x[len(train):]
    y = train.SCORE.to_numpy()
    z = x - x.mean(0)
    beta = np.linalg.solve(z.T @ z + np.eye(x.shape[1]), z.T @ (y-y.mean()))
    ext["pred"] = y.mean() + (test-x.mean(0)) @ beta
    overlap = set(zip(train.a,train.b))
    ext["pair_seen"] = [(a,b) in overlap for a,b in zip(ext.a,ext.b)]
    ext["measurement_key_seen"] = pd.MultiIndex.from_frame(ext[keys]).isin(pd.MultiIndex.from_frame(train[keys]))
    for label, frame in [("all",ext), ("new pair", ext[~ext.pair_seen]),
                         ("new key", ext[~ext.measurement_key_seen])]:
        print(label, len(frame), "rho", spearmanr(frame.response, frame.pred).statistic
              if len(frame)>=3 and min(frame.response.nunique(),frame.pred.nunique())>1 else "undefined")
    return ext


if __name__ == "__main__":
    from benchmark import extract
    validate(extract(Path(sys.argv[1])), pd.read_csv(sys.argv[2])).to_csv(sys.argv[3],index=False)
