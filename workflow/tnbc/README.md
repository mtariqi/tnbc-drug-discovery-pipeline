# TNBC reproducibility audit

Run from the repository root using Python 3.12. Tested with Python 3.12.16 and Snakemake 9.27.2. Only Snakemake itself is pinned. A dedicated environment keeps this separate from older project dependencies.

    python3.12 -m venv ~/.venvs/tnbc-audit
    source ~/.venvs/tnbc-audit/bin/activate
    python -m pip install -r workflow/tnbc/requirements.txt
    snakemake -s Snakefile --cores 2 --dry-run
    snakemake -s Snakefile --cores 2

The workflow reads the two baseline tables in results/tables/robustness_ablation_null and data/processed/professor_sayem/dgidb_interactions.tsv from commit da2f309. The supplied STRING reconstruction and community assignments are stored alongside the script. Input paths for the three repository files can be overridden using --config cts=... reference=... dgidb=... . Review audit.json hashes when using other inputs.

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
The audit does not identify the release or rerun the dependency prediction model.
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
