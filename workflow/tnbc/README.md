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
