# Phase 12 | Can target annotations predict held-out scores?

Internal exploratory benchmark only. NCI-ALMANAC outcomes were already examined during manuscript development. No external validation or therapeutic inference follows from this comparison.

## Reproduce
Follow the [baseline instructions](README.md) through prediction generation, then run from the repository root on Linux with Python 3.12.

```bash
python -m pip install scikit-learn==1.8.0 xgboost-cpu==3.4.1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python phase12/compare.py . results/phase12/predictions.csv data/raw/almanac/ComboCompoundNames_small.txt results/phase12/matched
```

Keep mapping.csv and oof.csv locally for inspection. Compare comparison.csv with the [reference](comparison.csv). Only the identifiers, cell labels and observed SCORE from the pair task enter this run. Previous predictions and fold assignments are discarded.

## Coverage and models

Of 20,558 observations across 5,230 unordered pairs and four lines, 7,527 across 1,907 pairs and 64 drugs were eligible. Normalize salts as in the manuscript workflow and exclude duplicated normalized names, including both vemurafenib identifiers. Require DGIdb annotations for both drugs and at least one distinct kinase combination on the 90-kinase panel. Name matching cannot guarantee chemical uniqueness. Review structures and aliases before confirmatory work. Sparse coverage limits generalization.

PairCTS takes the maximum over distinct cross-drug target assignments. All 21 historical S5 PairCTS values matched in development. Report raw rank correlation and separately fit a linear calibration within training folds for score errors. Coverage regresses SCORE on target union size. Ridge, random forest and XGBoost use per-kinase counts of annotated drugs in the pair plus cell indicators. These encode no molecular cell state. The mean baseline predicts the training mean. Hyperparameters are fixed in compare.py.

## Evaluation

Each eligible observation receives one out-of-fold prediction per task. Five shuffled pair folds keep all cell measurements together. Four cell folds each omit one line and allow known pairs. For strict drug holdout, randomly assign drugs to five blocks and test each unordered block combination, including within-block pairs. Exclude all drugs in the test blocks from training. Training sizes therefore vary. Seed 42 controls randomization.

Metrics pool held-out predictions and can reflect differences between folds. Raw PairCTS has no SCORE units and is invariant across tasks. Mean prediction ranks are omitted. Intervals use 500 percentile bootstrap draws of entire pairs with fixed predictions. They omit refitting uncertainty and dependence across pairs sharing drugs. Avoid interpreting them as tests of model superiority.

Ridge had the highest pair-holdout correlation and random forest the highest cell-holdout correlation. All fitted models had higher drug-holdout MAE than the training mean. No evidence here supports reliable transfer to new drugs.

## Independent study design

Before accessing test labels, freeze the model, aliases, inclusion rules and endpoint. Select an independent original screen, checking DrugComb study provenance for ALMANAC copies. Reconcile chemical identities, cell aliases, doses and replicate IDs. Exclude repeated experiments and all training pairs in either order across every line for the primary analysis. Report both-drugs-new and unseen-cell subsets separately with denominators. Use absolute errors only on a common scale. Different synergy definitions permit exploratory rank comparisons only. No eligible independent study has been evaluated here.
