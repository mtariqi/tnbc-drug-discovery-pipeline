# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : Snakefile
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Run from repository root. Input paths can be overridden with --config."""
W = "workflow/tnbc"
O = "results/dec18_reproduction"
B = "results/tables/robustness_ablation_null"

rule all:
    input:
        O + "/paircts.csv", O + "/candidate_pairs.csv", O + "/targets.tsv", O + "/audit.json"

rule paircts:
    input:
        code=W + "/audit.py",
        cts=config.get("cts", B + "/baseline_cts.csv"),
        reference=config.get("reference", B + "/baseline_paircts.csv"),
        edges=W + "/string_reconstructed.tsv",
        groups=W + "/communities.tsv"
    output:
        O + "/paircts.csv"
    shell:
        "python {input.code:q} pairs {input.cts:q} {input.reference:q} {input.edges:q} {input.groups:q} {output:q}"

rule drug_mapping:
    input:
        code=W + "/audit.py",
        pairs=O + "/paircts.csv",
        cts=config.get("cts", B + "/baseline_cts.csv"),
        dg=config.get("dgidb", "data/processed/tnbc_inputs/dgidb_interactions.tsv")
    output:
        O + "/targets.tsv", O + "/candidate_pairs.csv"
    shell:
        "python {input.code:q} drugs {input.pairs:q} {input.cts:q} {input.dg:q} {output:q}"

rule provenance:
    input:
        "Snakefile", rules.paircts.input, rules.drug_mapping.input, rules.drug_mapping.output
    output:
        O + "/audit.json"
    shell:
        "python workflow/tnbc/audit.py report {output:q} {input:q}"


# Local DepMap verification is optional so a checkout can run without raw data.
from pathlib import Path
DEP = str(Path(config.get("depmap_root", "~/rtk_nrtk_tnbc/data")).expanduser())

rule depmap_audit:
    input:
        code=W + "/depmap.py",
        matrix=DEP + "/raw/depmap/CRISPRGeneEffect.csv",
        ids=DEP + "/raw/depmap/tnbc_model_ids.txt",
        stored=DEP + "/processed/depmap/depmap_tnbc_essentiality.tsv",
        panel=config.get("cts", B + "/baseline_cts.csv")
    output:
        table=O + "/depmap/essentiality.tsv",
        summary=O + "/depmap/summary.json"
    shell:
        "python {input.code:q} {input.matrix:q} {input.ids:q} {input.stored:q} "
        "{input.panel:q} {output.table:q} {output.summary:q}"

rule reproduce_local:
    input:
        rules.all.input, rules.depmap_audit.output


# Summarise the archived perturbation experiments without new random draws.
rule robustness:
    input:
        code=W + "/robustness.py",
        tables=expand(B + "/{model}_{kind}.csv",
                      model=["cts", "paircts"],
                      kind=["weight_perturbation_random1000", "weight_perturbation_scenarioA", "ablation_results"]) + [
            B + "/cts_kinase_top20_stability.csv", B + "/paircts_pair_top20_stability.csv"]
    output:
        O + "/robustness/summary.json", O + "/robustness/ablation.tsv"
    shell:
        "python {input.code:q} {output:q} {input.tables:q}"

rule reproduce_phase4:
    input:
        rules.reproduce_local.input, rules.robustness.output


rule null_audit:
    input:
        code=W + "/null_audit.py",
        summary=B + "/null_model_summary.csv",
        a=B + "/null_model_A_cts_shuffle.csv",
        b=B + "/null_model_B_network_shuffle.csv",
        c=B + "/null_model_C_drugmap_shuffle.csv",
        pairs=rules.paircts.output[0]
    output:
        O + "/null_models/checks.tsv", O + "/null_models/summary.json"
    shell:
        "python {input.code:q} {output:q} {input.summary:q} {input.a:q} {input.b:q} {input.c:q} {input.pairs:q}"

rule reproduce_phase5:
    input:
        rules.reproduce_phase4.input, rules.null_audit.output


rule hcos_sensitivity:
    input:
        code=W + "/hcos.py",
        model="src/regimen/mdcoe.py",
        mutations="data/processed/tnbc_inputs/patient_panel_mutations.csv",
        subtypes="data/processed/tnbc_inputs/molecular_subtype.csv",
        baseline="results/tables/cohort_hcos_results.csv"
    output:
        O + "/hcos/summary.json", O + "/hcos/orders.tsv", O + "/hcos/patient_orders.tsv"
    shell:
        "python {input.code:q} {input.model:q} {input.mutations:q} {input.subtypes:q} "
        "{input.baseline:q} {output:q}"

rule reproduce_phase6:
    input:
        rules.reproduce_phase5.input, rules.hcos_sensitivity.output


rule cptac_audit:
    input:
        code=W + "/cptac.py",
        pairs="results/figure5_verified/all_276_correlations_verified.csv",
        sig="results/figure5_verified/significant_107_correlations_verified.csv",
        summary="results/figure5_verified/summary_verified.csv",
        edges=W + "/string_reconstructed.tsv"
    output:
        O + "/cptac/summary.json", O + "/cptac/unmatched.tsv"
    shell:
        "python {input:q} {output:q}"

rule reproduce_phase7:
    input:
        rules.reproduce_phase6.input, rules.cptac_audit.output


rule receptor_audit:
    input:
        code=W + "/receptor.py",
        model="src/regimen/mdcoe.py",
        clinical="data/processed/tnbc_inputs/nationwidechildrens.org_clinical_patient_brca.txt",
        subtypes="data/processed/tnbc_inputs/molecular_subtype.csv",
        mutations="data/processed/tnbc_inputs/patient_panel_mutations.csv",
        drugs="data/processed/tnbc_inputs/dgidb_interactions.tsv",
        panel="results/tables/robustness_ablation_null/baseline_cts.csv",
        baseline="results/tables/cohort_hcos_results.csv"
    output:
        O + "/receptor/summary.json", O + "/receptor/cohorts.tsv"
    shell:
        "python {input:q} {output:q}"

rule reproduce_phase8:
    input:
        rules.reproduce_phase7.input, rules.receptor_audit.output


rule almanac_audit:
    input:
        code=W + "/almanac.py",
        candidates=rules.drug_mapping.output[1],
        archive="data/raw/almanac/ComboDrugGrowth_Nov2017.zip",
        names="data/raw/almanac/ComboCompoundNames_small.txt"
    output:
        O + "/almanac/summary.json", O + "/almanac/pairs.csv", O + "/almanac/omissions.csv"
    shell:
        "python {input:q} {output:q}"

rule reproduce_phase9:
    input:
        rules.reproduce_phase8.input, rules.almanac_audit.output

# Local component audit, independent of the default public workflow
CROOT = str(Path(config.get("cts_root", DEP + "/processed")).expanduser())

rule cts_recovery:
    input:
        code=W + "/recover_cts.py",
        raw=CROOT + "/CTS_all_90_kinases.tsv",
        fresh=CROOT + "/CTS_all_90_kinases_FRESH.tsv",
        central=CROOT + "/string/centrality.tsv",
        dep=CROOT + "/depmap/depmap_tnbc_essentiality.tsv",
        drugs="data/processed/tnbc_inputs/dgidb_interactions.tsv",
        baseline=B + "/baseline_cts.csv"
    output:
        O + "/cts_recovery/comparison.tsv", O + "/cts_recovery/summary.json"
    shell:
        "python {input:q} {output:q}"

SURV = str(Path(config.get("survival_root", DEP + "/processed")).expanduser())

rule survival_audit:
    input:
        code=W + "/survival_audit.py",
        clinical=SURV + "/tcga_brca/clinical.csv",
        expression=SURV + "/tcga_brca/expression_tpm.csv",
        archived=SURV + "/tcga_brca/survival_stats.tsv",
        matrix=SURV + "/CTS_all_90_kinases.tsv"
    output:
        O + "/survival/diagnostics.tsv", O + "/survival/summary.json"
    shell:
        "OPENBLAS_NUM_THREADS=1 python {input:q} {output:q}"

rule fresh_paircts:
    input:
        code=W + "/fresh_paircts.py",
        genes=rules.cts_recovery.output[0],
        pairs=rules.paircts.output[0],
        targets=rules.drug_mapping.output[0],
        benchmark=rules.almanac_audit.output[1]
    output:
        O + "/fresh/kinases.tsv", O + "/fresh/inhibitors.tsv", O + "/fresh/summary.json"
    shell:
        "python {input:q} {output:q}"

DP = Path(config.get("drug_root", DEP)).expanduser()
DPP = DP / "processed"

rule drug_panel_audit:
    input:
        code=W + "/drug_panel.py",
        data=[str(p) for p in [
            DP / "raw/drugs/drug_list.txt", DP / "raw/funmap/funmap_90kinase_scored.tsv",
            DPP / "string/community_map.tsv", DPP / "string/string_edges.tsv",
            DPP / "dgidb/dgidb_interactions.tsv", DPP / "CTS_all_90_kinases.tsv",
            DPP / "CTS_all_90_kinases_FRESH.tsv", DPP / "pair_ranking_redundancy_penalized.tsv",
            *sorted(DPP.glob("pair_ranking_model*.tsv")), *sorted((DPP / "faers").glob("*_faers.tsv"))]]
    params:
        root=str(DP)
    output:
        O + "/drug_panel/pairs.tsv", O + "/drug_panel/coverage.tsv", O + "/drug_panel/summary.json"
    shell:
        "python {input.code:q} {params.root:q} {output:q}"

rule separation_audit:
    input:
        W + "/separation.py", W + "/string_reconstructed.tsv",
        B + "/baseline_cts.csv", O + "/targets.tsv", O + "/almanac/pairs.csv"
    output:
        O + "/separation/S15.csv", O + "/separation/summary.json"
    shell:
        "python {input:q} {output:q}"
