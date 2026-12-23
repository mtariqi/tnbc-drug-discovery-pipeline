#!/usr/bin/env bash
# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : phase12/start_chemistry.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

set -euo pipefail
cd "$(dirname "$0")/.."
py=${TNBC_PYTHON:-}
if [[ -z "$py" ]]; then
    if [[ ${CONDA_DEFAULT_ENV:-} == tnbc-synergy && -x "${CONDA_PREFIX:-}/bin/python" ]]; then
        py="$CONDA_PREFIX/bin/python"
    elif [[ -x "$HOME/miniforge3/envs/tnbc-synergy/bin/python" ]]; then
        py="$HOME/miniforge3/envs/tnbc-synergy/bin/python"
    else
        py=$(command -v python || command -v python3 || true)
    fi
fi
if [[ -z "$py" ]] || ! "$py" -c 'import sys; print("Interpreter",sys.executable); import numpy,pandas,scipy,sklearn,xgboost,rdkit'; then
    echo 'Activate tnbc-synergy or set TNBC_PYTHON to its Python executable.' >&2
    exit 1
fi
src=${1:-"$HOME/tnbc-reproducibility/data/raw/almanac"}
raw=data/raw/almanac
out=results/phase12
mkdir -p "$raw"
for f in ComboCompoundNames_small.txt ComboDrugGrowth_Nov2017.zip; do
    if [[ ! -e "$raw/$f" && -f "$src/$f" ]]; then
        (set -C; cat "$src/$f" > "$raw/$f")
    fi
done
bash workflow/tnbc/get_almanac.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" phase12/benchmark.py "$raw/ComboDrugGrowth_Nov2017.zip" "$out"
"$py" phase12/compare.py . "$out/predictions.csv" "$raw/ComboCompoundNames_small.txt" "$out/matched"
"$py" - <<'PY'
import pandas as pd
def read(path):
    return pd.read_csv(path).set_index(["task", "model"]).sort_index()
pd.testing.assert_frame_equal(read("phase12/comparison.csv"),
    read("results/phase12/matched/comparison.csv"), atol=1e-5, rtol=0)
print("Matched internal benchmark reproduced")
PY
if [[ ! -e "$out/chemistry/review.csv" ]]; then
    "$py" phase12/chemistry.py fetch
fi
"$py" - <<'PY'
import pandas as pd
d=pd.read_csv("results/phase12/chemistry/review.csv")
print("Drugs", len(d), "SMILES available", d.smiles.notna().sum())
print(d.loc[d.smiles.isna(), ["NSC", "name", "status"]])
print(d.status.value_counts(dropna=False))
print("Review each candidate in results/phase12/chemistry/review.csv before fitting.")
PY
