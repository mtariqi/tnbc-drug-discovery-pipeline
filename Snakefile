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
        dg=config.get("dgidb", "data/processed/professor_sayem/dgidb_interactions.tsv")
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
