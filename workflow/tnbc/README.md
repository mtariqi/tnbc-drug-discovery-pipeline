# TNBC reproducibility audit

For the manuscript analysis, use [v1.1.0](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/tree/v1.1.0). See the [supplement guide](../../docs/manuscript-supplement.md) for the table index and figure numbering. The current checkout includes a standalone check for the archived cohort and a separate check for extracted supplementary data.

From the repository root, run the following commands with Python 3.10 or later.

```bash
python3 scripts/validation/check_manuscript_package.py --cohort results/tables/cohort_hcos_results.csv
python3 scripts/validation/check_manuscript_package.py --supplement /path/to/Supplement
```

The first command checks the archived cohort counts. The second checks either the original S1–S21 package or the revised S1–S22 package. To regenerate the depth comparison, follow the [Table S22 instructions](../../docs/manuscript-supplement.md#reproduce-table-s22). Neither command downloads data or runs Snakemake.

Run from the repository root using Python 3.12. Tested with Python 3.12.16 and Snakemake 9.27.2. Only Snakemake itself is pinned. A dedicated environment keeps this separate from older project dependencies.

    python3.12 -m venv ~/.venvs/tnbc-audit
    source ~/.venvs/tnbc-audit/bin/activate
    python -m pip install -r workflow/tnbc/requirements.txt
    snakemake -s Snakefile --cores 2 --dry-run
    snakemake -s Snakefile --cores 2

The workflow reads the two baseline tables in results/tables/robustness_ablation_null and `data/processed/tnbc_inputs/dgidb_interactions.tsv` (data originally added in commit da2f309). The supplied STRING reconstruction and community assignments are stored alongside the script. Input paths for the three repository files can be overridden using --config cts=... reference=... dgidb=... . Review audit.json hashes when using other inputs.

## Results under results/dec18_reproduction

- paircts.csv compares the archived scores for all 4,005 unordered pairs with 0.35 times the sum of the two CTS values plus 0.20 for different communities plus 0.10 times edge weight (zero for absent edges). Errors above 1e-12 stop the run. The reconstructed graph makes this an internal consistency check.
- targets.tsv lists annotations among the 90 panel kinases after salt normalization. All interaction types are included, matching benchmark_dgidb.py.
- candidate_pairs.csv uses the maximum archived score over distinct kinase assignments for each of 21 possible inhibitor pairs after the audit passes. This preserves the baseline numeric precision. Target assignments follow the drug column order. No toxicity penalty is applied.
- audit.json records input and result hashes, versions and counts.

This workflow starts from existing CTS values. It does not rerun DepMap, HCOS, patient-level analyses or NCI-ALMANAC. No patient records are read. The 21 combinations are candidates, not 21 measured outcomes. Do not use them as Table S3b without matching experimental data.

## Phase 3 — local DepMap audit

Run `snakemake --cores 2 reproduce_local` to include the original workflow and
the DepMap check. Use `snakemake --cores 2 depmap_audit` for only the new rule.
The default data root is ~/rtk_nrtk_tnbc/data. Override it by appending
`--config depmap_root=/absolute/path/to/data`. Keep all three inputs local:

- raw/depmap/CRISPRGeneEffect.csv
- raw/depmap/tnbc_model_ids.txt
- processed/depmap/depmap_tnbc_essentiality.tsv

The audit streams the matrix, verifies its recorded SHA-256 and dimensions,
checks the 34 requested IDs and nine known exclusions, and compares the 89
observed means with a tolerance of 1e-10. RYK must have zero measurements.
Only RYK receives the normalized midpoint 0.5. No missing raw values are filled.
Select DepMap Public 26Q1 at https://depmap.org/portal/data_page/?tab=allData and download CRISPRGeneEffect.csv. The authors matched the original file and the portal download on 18 December 2026. The audit reports the release after verifying SHA-256. This check covers only the gene-effect matrix and does not rerun the dependency prediction model.
The observed maximum difference may vary slightly with CSV parsing and averaging.

See results/dec18_reproduction/depmap/summary.json and essentiality.tsv.
A failed rerun invalidates previous outputs. Use `--forcerun depmap_audit`
to recheck the file contents even if input timestamps have not changed.

## Phase 4 — archived robustness checks

Run `snakemake --cores 2 robustness` for this module alone, or
`snakemake --cores 2 reproduce_phase4` to include the local DepMap audit
and the baseline checks. No new dependencies are required.

The rule reads eight archived CSVs under results/tables/robustness_ablation_null.
It checks trial IDs, metric bounds, top-k fractions, perturbation coverage,
omission labels, CTS weight sums, and 20,000 top-20 memberships per model.
Outputs under results/dec18_reproduction/robustness include summary.json with
input hashes and descriptive fifth percentiles (linear interpolation) and
ablation.tsv with all eight component omissions. The fifth percentiles are
quantiles of perturbation results, not confidence bounds.

The original src/scoring/analysis1_weight_perturbation.py at commit 7ec80ae
uses symmetric Dirichlet(5,5,5,5) draws for both models, centered on equal
weights. PairCTS perturbations hold baseline kinase scores fixed. Only the CTS
trial CSV stores the sampled weights. This module summarizes existing results.
It does not regenerate the trial rankings, omissions or permutation nulls.

## Phase 5 — archived primary null distributions

Use `snakemake --cores 2 null_audit` for the null checks with the PairCTS
prerequisite or `snakemake --cores 2 reproduce_phase5` for all local checks.
Read results/dec18_reproduction/null_models/checks.tsv and summary.json.

For each of A (CTS shuffle), B (STRING randomization) and C (drug mapping),
check 1,000 finite values, population standard deviation, mean, Z score (using sample SD)
and the upper-tail probability (1 + count of scores >= observed) / 1001.
Ties are included using the stored decimal precision. Compare against
null_model_summary.csv at absolute tolerance 1e-12. A and B also check
the observed maximum against baseline PairCTS. C uses the observed value
from the archive for the sampled drug pairs. This audit does not regenerate
randomizations or recover the sampled pairs. FunMap and corrected v2 analyses
are separate and excluded here. See src/scoring/analysis3_null_models.py.

## Phase 6 — HCOS selection and co-leader stability

Use `snakemake --cores 2 hcos_sensitivity` for this module or
`snakemake --cores 2 reproduce_phase6` for the combined local workflow.
The summary.json, orders.tsv and patient_orders.tsv files are under
results/dec18_reproduction/hcos. Keep patient-level output local.

The rule rebuilds the PAM50 basal-like cohort, retaining the first eligible
alteration per patient and gene. It checks all 59 baseline scores (six decimals),
available drug counts, selected names and top-ten co-leader sets. Seed 20261216
sets 200 common annotation orders. Searches are reused only for identical
candidate lists and gene assignments. The all-targets variant uses maximum
pathway overlap, any qualifying RTK/intracellular pair, and one redundancy
penalty per drug pair sharing a target. The same module implements both scores.

For comparability, exact matches refer to alphabetically selected leaders
within the first ten results. Set-based comparisons use every candidate
generated by the beam search (width 50, depth 5), with score differences below
1e-9 treated as ties. This is not an exhaustive search of all possible regimens.
same_set requires identical sets. any_shared requires at least one common
leader. baseline_retained allows additional leaders. truncated flags a tie
extending beyond the tenth result. Rho compares maximum scores across patients.
These are computational sensitivity results, not evidence of treatment efficacy.

## Phase 7 — CPTAC protein correlations and STRING

Run `snakemake --cores 2 cptac_audit` for the standalone audit or
`snakemake --cores 2 reproduce_phase7` for all checks including local DepMap.
The script checks all unordered pairs, recomputes Benjamini–Hochberg adjusted
values from archived p-values, checks the significant subset and summary,
and compares STRING membership with the reconstructed network.
It writes summary.json and unmatched.tsv under results/dec18_reproduction/cptac.
Ranks use descending absolute correlation with gene names breaking ties.
This checks archived breast cancer results. It does not recalculate correlations
from protein abundances or retrieve an independent STRING release.
A missing edge in this network does not establish a novel physical interaction.

## Phase 8 — Receptor-defined TNBC sensitivity

Run `snakemake --cores 2 receptor_audit` alone or `snakemake --cores 2 reproduce_phase8`
with the local DepMap inputs. Aggregate results appear in
results/dec18_reproduction/receptor/{summary.json,cohorts.tsv}.

Use the 1,087 subtype records as the denominator. Skip two clinical metadata
rows and join by participant barcode. Require explicit ER and PR IHC calls.
For HER2, a positive IHC or FISH result takes precedence, followed by either
negative result. Otherwise HER2 is unknown. Require three resolved negative
calls for TNBC. This operational definition leaves 147 unresolved records.
Of 192 basal-like cases, 131 meet TNBC criteria, 37 have complete calls with
at least one positive receptor and 24 have incomplete calls.

Use the 90 baseline CTS genes for the panel. Count distinct altered panel
genes with any archived DGIdb mapping. HCOS eligibility is assessed separately
using the MDCOE knowledge base, including Splice_Region variants and retaining
the first eligible alteration per gene in file order. Compare the first
returned regimen and score against all 59 archived basal cases (absolute
difference below 1e-6). Tied alternatives are addressed in Phase 6.
The two cohorts overlap, so this is a sensitivity analysis within TCGA-BRCA.
No participant identifiers are written to these outputs.

## Phase 9 — NCI-ALMANAC inhibitor reanalysis

Run `bash workflow/tnbc/get_almanac.sh` then `snakemake --cores 2 almanac_audit`.
Use `reproduce_phase9` for the aggregate target including local DepMap.
Source: https://wiki.nci.nih.gov/spaces/NCIDTPdata/pages/338237347/NCI-ALMANAC
The two original prepared CSVs were unavailable. The script streams the November
2017 archive, matches the seven Phase 2 names exactly, sums valid SCORE values
per ordered pair per line and averages orientations if both exist. TNBC means
use MDA-MB-231/ATCC, MDA-MB-468, BT-549 and HS 578T. MCF7 and T-47D provide
descriptive comparators. Missing observations are omitted from means and counts
are included. All 21 pairs have four TNBC observations. T-47D lacks the
sorafenib–sunitinib observation.

Report both the complete seven-inhibitor panel and the six inferred from
Figure 4 (excluding gefitinib). The reason for exclusion is unknown.
Scores use the Phase 2 maximum over distinct cross-drug targets. The partial
correlation uses residuals after regressing each rank on target union size rank.
The new two-sided test enumerates permutations of drug identities on the
outcome matrix, retaining shared-drug structure, under label exchangeability.
It tests unadjusted PairCTS only. Omission ranges measure sensitivity, not
confidence intervals. No broader all-drug analysis is implied.

## Phase 10 — Continuous integration

The TNBC reproducibility workflow runs on pushes to main and the December
revision branch, and pull requests targeting main. The repository job runs
the public checks through Phase 8 except the local DepMap audit. The ALMANAC
job downloads the two checksum-pinned NCI files and tests the inhibitor panel.
A download failure can therefore be distinguished from a repository failure.
Neither job publishes patient-level outputs. Run reproduce_phase9 locally
with DepMap inputs for the full workflow. These regression tests check
consistency with archived or reconstructed results, not clinical validity.

### Reconstruct all 90 kinase scores

Use Python 3.12 with Snakemake 9.27.2 and pandas 2.2.3. Install the optional
dependency with python -m pip install pandas==2.2.3 in the workflow environment.
Run snakemake --cores 2 cts_recovery from the repository root. The default
directory is ~/rtk_nrtk_tnbc/data/processed. Override with --config cts_root=PATH
pointing at the supplementary cts_inputs directory containing both CTS matrices,
string/centrality.tsv and depmap/depmap_tnbc_essentiality.tsv.
The rule uses the repository DGIdb export and baseline. It writes comparison.tsv
and summary.json under results/dec18_reproduction/cts_recovery. It checks all
four normalized terms and missing flags for both variants, reconstructs both
scores and requires agreement of the original with the baseline within 1e-10.
The two equal drug counts represent one signal. FRESH changes the count
definition and the normalization. Survival estimates are inputs, not refitted.

### Audit the historical TCGA-BRCA survival models

Apply after cts_recovery. Use Python 3.12 with Snakemake 9.27.2.
Install with python -m pip install -r workflow/tnbc/survival-requirements.txt.
Run snakemake --cores 2 survival_audit from the repository root.
Override the processed directory with --config survival_root=/path/to/data/processed
if the inputs are outside ~/rtk_nrtk_tnbc/data/processed. The rule requires
CTS_all_90_kinases.tsv and the three files clinical.csv, expression_tpm.csv
and survival_stats.tsv under tcga_brca/. Keep participant-level data local.
Outputs are results/dec18_reproduction/survival/{diagnostics.tsv,summary.json}.
PASS means the stored estimates and flags were reproduced. It does not
certify model assumptions. The historical fits retain nonpositive times.
The strat variant stratifies by stage, positive restricts time to >0,
and both applies both changes. The adjusted CTS uses BH log-rank values.
The Cox model uses continuous TPM, age at index and ordinal pathologic
stage. Stratification removes the common stage coefficient. The overall
survival curves use the full eligible cohort and separate median splits.

### FRESH PairCTS sensitivity

After the CTS and survival updates, run snakemake --cores 2 fresh_paircts.
This target requires the CTS recovery inputs and the two NCI files from
bash workflow/tnbc/get_almanac.sh. Override cts_root as for cts_recovery.
The rule holds STRING weights, communities and the seven inhibitor target
sets fixed. It changes only the two CTS contributions and maximizes again
over distinct kinase assignments. It excludes FAERS and the 60-drug panel.
Output under results/dec18_reproduction/fresh includes two TSV tables and
summary.json. Rank ties receive average ranks. For each cutoff k the summary
gives [shared, baseline size, FRESH size] including all tied boundary items.
Drug-label permutation p-values test the raw association in each specification.

### Drug panel reconstruction

Apply after fresh_paircts. Install pandas 2.2.3 and NumPy 2.2.6 in the
Snakemake environment. From the repository root run
snakemake --cores 2 drug_panel_audit
The default data directory is ~/rtk_nrtk_tnbc/data, independent of cts_root.
Override it with --config drug_root=/path/to/data for the extracted study archive.
Use the original 112 FAERS files and archived drug list, DGIdb, STRING,
FunMap, both CTS tables and archived ranking files without renaming.
This optional rule writes pairs.tsv, coverage.tsv and summary.json under
results/dec18_reproduction/drug_panel. PASS checks numerical agreement
with the archive and regression expectations. It does not validate safety.
Original, fresh, alias and distinct are separate one-at-a-time scenarios.
The rule reselects 60 drugs and requires the FRESH fixed and reselected
results to agree. Top-k sets include all boundary ties. Overlap arrays
are [shared, reference size, comparison size].
