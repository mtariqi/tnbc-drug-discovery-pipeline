# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/drug_panel.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Reconstruct archived 60-drug rankings and run fixed and reselected sensitivity tests."""

import itertools
import json
import hashlib
import sys
import re
from pathlib import Path
import pandas as pd
import numpy as np

SALT_SUFFIXES = [
    "hydrochloride",
    "dihydrochloride",
    "sodium",
    "mesylate",
    "dimesylate",
    "tartrate",
    "sulfate",
    "sulphate",
    "phosphate",
    "citrate",
    "maleate",
    "dimaleate",
    "hydrobromide",
    "besylate",
    "succinate",
    "fumarate",
    "acetate",
    "bromide",
    "chloride",
    "monohydrate",
    "dihydrate",
    "s-malate",
    "anhydrous",
]


def normalize(name):
    n = name.lower().strip()
    for suffix in SALT_SUFFIXES:
        n = re.sub(rf"\s*\({suffix}\)$|\s+{suffix}$", "", n)
    return n.strip()


def require(test, msg):
    if not test:
        raise ValueError(msg)


def key(i, j):
    return tuple(sorted((i, j)))


def score(a, u, drugs, t, c, s, f, rx, skip=False):
    a = a.to_dict()
    rows = []
    for i, j in itertools.combinations(sorted(drugs), 2):
        pairs = {key(k, l) for k in t[i] for l in t[j] if not skip or k != l}
        base, win = max(
            [
                (
                    0.35 * a[k]
                    + 0.35 * a[l]
                    + 0.2 * (c[k] != c[l])
                    + 0.1 * (u * s.get((k, l), 0) + (1 - u) * f.get((k, l), 0)),
                    (k, l),
                )
                for k, l in pairs
            ],
            default=(0, None),
        )
        overlap = len(rx[i] & rx[j]) / max(1, len(rx[i] | rx[j]))
        rows.append((i, j, base, win, overlap))
    h = pd.DataFrame(rows, columns=["drug_1", "drug_2", "base", "win", "j"]).set_index(
        ["drug_1", "drug_2"]
    )
    h["freq"] = h.win.map(h.win.value_counts()).fillna(1)
    h["score"] = h.base - 0.3 * h.j
    h["pen"] = (h.base - 0.15 * (h.freq - 1)).clip(lower=0) - 0.3 * h.j

    h["profiles"] = [int(bool(rx[i])) + int(bool(rx[j])) for i, j in h.index]
    h["score_rank"] = h.score.rank(ascending=False)
    h["pen_rank"] = h.pen.rank(ascending=False)
    return h


def compare(x, y):
    y = y.reindex(x.index)
    require(y.notna().all(), "Different panels")
    a, b = x.rank(), y.rank()
    out = dict(
        rho=a.corr(b),
        median_shift=(a - b).abs().median(),
        pct_over50=100 * ((a - b).abs() > 50).mean(),
        changed=int(((x - y).abs() > 1e-12).sum()),
    )
    for k in (1, 10, 20):
        l, r = [set(v.nlargest(k, keep="all").index) for v in (x, y)]
        out[str(k)] = [len(l & r), len(l), len(r)]
    return out


def run(root, table, coverage, report):
    P = root / "processed"
    A = pd.read_table(P / "CTS_all_90_kinases.tsv", index_col=0).CTS
    F = pd.read_table(P / "CTS_all_90_kinases_FRESH.tsv", index_col=0).CTS
    d = pd.read_table(P / "dgidb/dgidb_interactions.tsv")
    t = d.groupby(d.drug.map(normalize)).kinase_id.agg(set).to_dict()
    v = list(
        map(normalize, (root / "raw/drugs/drug_list.txt").read_text().splitlines())
    )
    require(len(set(v)) == len(v) == 116 and set(v) <= set(t), "Invalid drug list")

    def select(a):
        return sorted(v, key=lambda n: max(a[i] for i in t[n]), reverse=True)[:60]

    panel, selected = select(A), select(F)
    require(set(panel) == set(selected), "Reselected panel changed")
    c = pd.read_table(P / "string/community_map.tsv", index_col=0).community.to_dict()
    s = {
        key(i, j): w for i, j, w in pd.read_table(P / "string/string_edges.tsv").values
    }
    f = {
        key(i, j): w
        for i, j, w in pd.read_table(
            root / "raw/funmap/funmap_90kinase_scored.tsv"
        ).values
    }
    require(
        (len(s), len(f), len(s.keys() & f.keys())) == (464, 3081, 394),
        "Network mismatch",
    )
    require(
        len(s) == 464
        and len(A) == len(F) == 90
        and set(A.index) == set(F.index) == set(c),
        "Panel",
    )
    files = {p.name[:-10]: p for p in (P / "faers").glob("*_faers.tsv")}
    alias = {normalize(n): n for n in sorted(files)}
    require(len(files) == 112, "Unexpected FAERS count")
    reactions = {
        n: set(pd.read_table(p).reaction.str.lower()) for n, p in files.items()
    }
    rx = {n: reactions.get(n, set()) for n in v}
    alt = {n: rx[n] or reactions.get(alias.get(n), set()) for n in v}
    table.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        [
            (
                n,
                max(A[k] for k in t[n]),
                max(F[k] for k in t[n]),
                n in panel,
                n in selected,
                len(rx[n]),
                len(alt[n]),
                ";".join(sorted(t[n])),
            )
            for n in v
        ],
        columns="drug original_max fresh_max original_panel fresh_panel exact_terms alias_terms targets".split(),
    ).to_csv(coverage, sep="\t", index=False)
    output = []
    stats = {}
    frames = {}
    for name, u in [
        ("model1_string_baseline", 1),
        ("model2_funmap_only", 0),
        ("model3_combined", 0.5),
    ]:

        def calc(a, group, profiles, skip=False):
            return score(a, u, group, t, c, s, f, profiles, skip)

        h = calc(A, panel, rx)
        frames[name] = h

        def read(suffix):
            frame = pd.read_table(
                P / ("pair_ranking_" + name + suffix + ".tsv"), index_col=[0, 1]
            )
            require(
                len(frame) == 1770 and set(frame.index) == set(h.index), "Pair mismatch"
            )
            return frame.loc[h.index]

        x, y = read("_unpenalized"), read("_topN_penalized")
        require(read("").equals(y), "Archive copy differs")
        errors = [
            float((h[k] - ref.DrugPairScore).abs().max())
            for k, ref in [("score", x), ("pen", y)]
        ]
        require(
            max(errors) < 1e-10
            and y.DrugPairScore.notna().all()
            and x.DrugPairScore.notna().all(),
            "Score mismatch",
        )
        require(
            (h.win.astype(str) == y.winning_kinase_pair).all()
            and (h.freq == y.winning_pair_frequency).all(),
            "Winner mismatch",
        )
        if u == 1:
            old = pd.read_table(
                P / "pair_ranking_redundancy_penalized.tsv", index_col=[0, 1]
            )
            require(old.loc[h.index].equals(y), "STRING archive mismatch")
        stats[name] = dict(errors=errors)
        for label, m in [
            ("original", h),
            ("fresh", calc(F, panel, rx)),
            ("alias", calc(A, panel, alt)),
            ("distinct", calc(A, panel, rx, True)),
        ]:
            stats[name][label] = {k: compare(h[k], m[k]) for k in ["score", "pen"]}
            stats[name][label]["winner_changes"] = int((h.win != m.win).sum())
            stats[name][label]["complete"] = int((m.profiles == 2).sum())
            output.append(m.assign(network=name, scenario=label))
        pd.testing.assert_frame_equal(calc(F, selected, rx), calc(F, panel, rx))
    for i, j in itertools.combinations(frames, 2):
        stats[i + " vs " + j] = {
            k: compare(frames[i][k], frames[j][k]) for k in ["score", "pen"]
        }
    pd.concat(output).reset_index().to_csv(table, sep="\t", index=False)
    require(
        sum(bool(rx[n]) for n in panel) == 47
        and sum(bool(alt[n]) for n in panel) == 50,
        "FAERS coverage",
    )
    for name, switches, shared in [
        ("model1_string_baseline", 286, 6),
        ("model2_funmap_only", 154, 7),
        ("model3_combined", 234, 5),
    ]:
        require(
            stats[name]["fresh"]["winner_changes"] == switches
            and stats[name]["fresh"]["pen"]["10"] == [shared, 10, 10],
            "FRESH regression",
        )
    stats["status"] = "PASS"
    stats["hashes"] = {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(
            [
                *files.values(),
                *P.glob("pair_ranking_model*.tsv"),
                P / "pair_ranking_redundancy_penalized.tsv",
                P / "CTS_all_90_kinases.tsv",
                P / "CTS_all_90_kinases_FRESH.tsv",
                P / "string/string_edges.tsv",
                P / "string/community_map.tsv",
                P / "dgidb/dgidb_interactions.tsv",
                root / "raw/drugs/drug_list.txt",
                root / "raw/funmap/funmap_90kinase_scored.tsv",
            ]
        )
    }
    report.write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
