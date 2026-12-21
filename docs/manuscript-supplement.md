# Manuscript figures and supplementary tables

**A composite target score for kinase and drug combination prioritization in triple-negative breast cancer**

The manuscript uses [software v1.1.0](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/tree/v1.1.0) ([Zenodo](https://doi.org/10.5281/zenodo.25406059)). The table names below refer to the accompanying supplement. S1 corresponds to Supplementary Table 1 throughout. The software checkout and the supplementary data serve different purposes.

## Figures

| Figure | Question | Supporting tables or inputs |
|---|---|---|
| 1 | How do panel ranking and tumor-specific search differ? | Study design and S7 |
| 2 | Which rankings survive changes in weights or network terms? | S1–S3, two weight files and three null distributions |
| 3 | Which protein correlations coincide with STRING edges? | S4, with the missingness comparison in S20 |
| 4 | Does the score track combination activity after accounting for target count? | S5–S6, with sensitivity results in S12 and S15 |
| 5 | How much do the two cohort definitions overlap? | S7 |
| 6 | How does gene order affect first selections and ties? | S8 and the focal case counts in the plotting script |

## Table index

| Table | Contents | File | Data rows |
|---|---|---|---:|
| S1 | Kinase-pair reconstruction | `S1_paircts.csv` | 4005 |
| S2 | Component ablations | `S2_ablation.tsv` | 8 |
| S3 | Null models | `S3_checks.tsv` | 3 |
| S4 | Standardized protein correlations | `S4_all_276_correlations_verified.csv` | 276 |
| S5 | Inhibitor-pair measurements | `S5_pairs.csv` | 21 |
| S6 | Drug omission sensitivity | `S6_omissions.csv` | 13 |
| S7 | Cohort counts | `S7_cohorts.tsv` | 3 |
| S8 | Gene-order comparisons | `S8_orders.tsv` | 201 |
| S9 | CTS components and ranks | `S9_CTS_comparison.tsv` | 90 |
| S10 | Survival diagnostics | `S10_survival.tsv` | 90 |
| S11 | FRESH kinase pairs | `S11_kinase_pairs.tsv` | 4005 |
| S12 | FRESH inhibitor pairs | `S12_inhibitors.tsv` | 21 |
| S13 | Drug pairs across networks | `S13_drug_pairs.tsv` | 21240 |
| S14 | Drug panel coverage | `S14_coverage.tsv` | 116 |
| S15 | Network separation | `S15.csv` | 21 |
| S16 | Specimen QC | `S16_samples.csv` | 2 |
| S17 | Kinase retention | `S17_panel.csv` | 43 |
| S18 | Receptor co-expression | `S18_rtk_scores.csv` | 23 |
| S19 | Cohort sensitivity | `S19_summary.csv` | 3 |
| S20 | Matched RNA and protein pairs | `S20_matched_pairs.csv` | 253 |
| S21 | RNA co-expression | `S21_coexpression.csv` | 903 |
| S22 | Search-depth pooling sensitivity | `S22_depth_pooling.tsv` | 59 |

## Reading the analyses

- S5 and S15 cover 21 pairs of seven inhibitors. The sensitivity set excludes gefitinib. S13 covers a separate panel of 60 drugs. Rows repeat across networks and scenarios.
- S7 distinguishes 192 basal-like and 158 receptor-defined cases, including 131 in both. Only 59 and 50 qualified for the regimen search, with 38 shared. S8 includes 200 gene orders and one all-target comparison. A tied first selection does not imply a difference in predicted benefit.
- S4 reports 276 correlations from standardized protein profiles. The original imputation mask remains unresolved. S20 uses available observations for 253 shared pairs. Its protein significance flag combines adjusted P < 0.05 and absolute r > 0.30.
- Read S16 specimen codes as text to preserve 01 (primary tumor) and 11 (normal tissue). S19 and S21 compare overlapping sets of 1,095, 1,065 and 952 participants. In S21, an edge requires absolute r > 0.30 and a Benjamini–Hochberg adjusted P < 0.05 within 903 tests per set. Stored zero P values reflect numerical precision.

## Verification and figure reproduction

Run `sha256sum -c SHA256SUMS.txt` inside the extracted Supplement directory. The tab-separated index reports data rows without headers. To redraw Figures 1–6, copy the directory first, then run `MPLBACKEND=Agg python plot_figures.py` inside the copy with Python, NumPy, pandas and Matplotlib installed. The script overwrites PDFs and generates PNGs. It specifies some labels and counts directly, so redrawing figures does not independently reproduce the upstream analysis.

For upstream checks, see the [archived workflow](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/tree/v1.1.0/workflow/tnbc). The QC analysis needs nine external files listed in [inputs.sha256](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/blob/v1.1.0/workflow/tnbc/qc/inputs.sha256). The DepMap provenance record covers the gene-effect matrix only. No individual treatment benefit was evaluated.

## Reproduce Table S22

Use the revised supplement’s `reproduce_S22.py` with Python 3.10 or newer. The script is distributed separately from v1.1.0. It checks four release files against their SHA-256 digests and verifies the pooled first selections and scores against the archived cohort. The deepest-level comparator reconstructs the alternative rule using the same inputs, beam width (50) and maximum depth (5).

Run these commands from a current repository checkout with the v1.1.0 tag available. Set `supp` to the absolute path of the extracted Supplement folder. The temporary directory keeps the original table intact.

```bash
set -e
supp=/absolute/path/to/Supplement
python3 scripts/validation/check_manuscript_package.py --supplement "$supp"
work=$(mktemp -d)
git worktree add --detach "$work/release" v1.1.0
(cd "$work" && python3 "$supp/reproduce_S22.py" "$work/release")
cmp "$work/S22_depth_pooling.tsv" "$supp/S22_depth_pooling.tsv"
git worktree remove "$work/release"
```

A successful `cmp` produces no output. Each row represents one tumor. The score difference is pooled minus deepest. The two binary flags indicate whether the first selection changed and whether any tied leader was shared. The earlier S1–S21 package supports the original checks only.
