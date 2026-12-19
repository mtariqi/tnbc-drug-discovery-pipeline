# Phase 12 | Predicting NCI-ALMANAC combination scores

This exploratory benchmark predicts a continuous experimental score. It cannot establish treatment efficacy or a molecular mechanism. It uses no synthetic labels. The older multi-output synergy training code supports drug and context splits, and the DrugComb and TDC loaders expose multiple endpoints. These experiments bypass them to keep label provenance and the validation split explicit. No historical GNN performance is assumed.

## Reproduce from the repository root
Use Python 3.12 in an isolated environment.
```bash
python -m pip install -r phase12/requirements.txt
bash workflow/tnbc/get_almanac.sh
OPENBLAS_NUM_THREADS=1 python phase12/benchmark.py data/raw/almanac/ComboDrugGrowth_Nov2017.zip results/phase12
```
Alternatively install Snakemake 9.27.2 and run `snakemake -s phase12/Snakefile --cores 2` after download. Only the direct Python run was tested here. Keep generated predictions local.

The script verifies the November 2017 ZIP digest. It selects four breast lines used in manuscript S5, requires VALID=Y and a second NSC, and excludes 12 unordered pair–line groups with 180 missing scores. Following the repository convention, sum available valid dose scores per direction and average directions if both occur. This endpoint depends on dose coverage and repeated measurements. Do not pool it with ZIP, Loewe or Bliss scores. All 84 scores in the earlier 21-pair four-line benchmark matched during development.

## Internal evaluation
105 NSC identifiers, 5,230 unordered pairs, 20,558 pair–line observations. Ridge regression uses two unordered drug indicators and one cell indicator with an unpenalized intercept and fixed penalty 1. Unknown indicators contribute zero. No tuning. All feature means and target means come from training rows. Distinct identifiers may represent related compounds. No scaffold generalization is claimed.

| Holdout | Folds | Mean Spearman rho | Ridge MAE | Training mean MAE |
|---|---:|---:|---:|---:|
| Unordered pair | 5 | 0.341 | 40.48 | 42.36 |
| One drug | 105 | 0.268 | 42.48 | 43.61 |
| One cell line | 4 | 0.302 | 41.48 | 42.57 |

Metrics are unweighted fold means. Pair folds use seed 42 and hold all cell lines together. Leave-one-drug-out removes every incident pair, so each row is tested twice against different models. Cell holdout permits the same pairs in other lines. Folds overlap in training and are not independent. Identity effects alone give modest gains. No interaction features, PairCTS or genomic features enter this baseline.

## External validation awaits independent measurements
Freeze the baseline before accessing external outcomes. Verify original study and assay identifiers manually and exclude ALMANAC re-exports, including those in pooled resources. Record the raw file hash, source, dose protocol, mapping exclusions, replicate aggregation and endpoint orientation. The source-name guard cannot detect disguised copies. Curate a CSV with columns study,endpoint,a,b,CELLNAME,response. Use integer NSC identifiers after chemical identity review, exact cell labels and one finite response per unordered pair and line, higher meaning more synergy. Use one endpoint per run. Match the training drug and cell vocabulary. Document coverage before filtering.

```bash
python phase12/external.py data/raw/almanac/ComboDrugGrowth_Nov2017.zip independent.csv results/phase12/external.csv
```

The full-data fit reports descriptive rank agreement and flags shared pairs and measurement keys. Cross-study repeats assess transfer of known combinations. Only the unseen-pair stratum assesses new combinations. A different endpoint measures cross-metric concordance only. No independent score has been computed.
