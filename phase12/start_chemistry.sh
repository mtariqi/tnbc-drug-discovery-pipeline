#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
src=${1:-"$HOME/tnbc-reproducibility/data/raw/almanac"}
raw=data/raw/almanac
out=results/phase12
mkdir -p "$raw"
for f in ComboCompoundNames_small.txt ComboDrugGrowth_Nov2017.zip; do
    if [[ ! -e "$raw/$f" && -f "$src/$f" ]]; then
        cp -n "$src/$f" "$raw/$f"
    fi
done
bash workflow/tnbc/get_almanac.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python phase12/benchmark.py "$raw/ComboDrugGrowth_Nov2017.zip" "$out"
python phase12/compare.py . "$out/predictions.csv" "$raw/ComboCompoundNames_small.txt" "$out/matched"
python - <<'PY'
import pandas as pd
def read(path):
    return pd.read_csv(path).set_index(["task", "model"]).sort_index()
pd.testing.assert_frame_equal(read("phase12/comparison.csv"),
    read("results/phase12/matched/comparison.csv"), atol=1e-5, rtol=0)
print("Matched internal benchmark reproduced")
PY
if [[ ! -e "$out/chemistry/review.csv" ]]; then
    python phase12/chemistry.py fetch
fi
python - <<'PY'
import pandas as pd
d=pd.read_csv("results/phase12/chemistry/review.csv")
print(d.status.value_counts(dropna=False))
print("Review each candidate in results/phase12/chemistry/review.csv before fitting.")
PY
