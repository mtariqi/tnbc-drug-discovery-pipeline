![banner](docs/banner-v2.png)

# A composite target score for kinase and drug combination prioritization in triple-negative breast cancer

[![TNBC reproducibility](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/actions/workflows/tnbc-reproducibility.yml/badge.svg?branch=main)](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/actions/workflows/tnbc-reproducibility.yml)
[![Pylint](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/actions/workflows/pylint.yml/badge.svg?branch=main)](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/actions/workflows/pylint.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Zenodo v1.2.0](docs/zenodo.svg)](https://doi.org/10.5281/zenodo.25494017)

**Zenodo archive** · [10.5281/zenodo.25494017](https://doi.org/10.5281/zenodo.25494017)

How stable are the candidates a laboratory would select for testing? Across 1,000 weight draws per score, the top 20 retained **84.7% of individual kinases** but only **54.0% of kinase pairs** on average. Overall rank correlations with baseline were 0.943 and 0.912, respectively.

In four triple-negative breast cancer (TNBC) cell lines, the correlation between pair score and combination activity fell from 0.502 to 0.076 after adjustment for target count. The unadjusted two-sided permutation test gave *P* = 0.115 across 21 drug pairs. These rankings generate experimental hypotheses. They do not establish synergy or clinical benefit.

**Manuscript resources** · [Tables S1–S22 and figure guide](docs/manuscript-supplement.md) · [Archived analysis v1.1.0](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/tree/v1.1.0) · [Phase 12 exploratory benchmark](phase12/)

The manuscript uses the archived v1.1.0 analysis. The [search-depth comparison in Table S22](docs/manuscript-supplement.md#reproduce-table-s22) uses a separate script supplied with the revised supplement. Later work on `main`, including the Phase 12 benchmark, is separate.

[Run the audit](#run-the-audit) · [Cohorts](#cohort-definitions) · [Scoring](#scoring-and-missing-data) · [Results](#results) · [Figures](#manuscript-and-figures) · [Subprojects](#subprojects-in-this-repository) · [Architecture](#repository-layout)

<img width="756" height="378" alt="image" src="https://github.com/user-attachments/assets/88708464-c17a-4d23-8c15-2bdd78153aaa" />

## Run the audit

Use Bash, Git and Python 3.12. The [Snakemake workflow](Snakefile) was tested with Python 3.12.16 and Snakemake 9.27.2. The [audit requirements](workflow/tnbc/requirements.txt) pin Snakemake only. The broader research applications have separate dependencies.

```bash
git clone https://github.com/mtariqi/tnbc-drug-discovery-pipeline.git
cd tnbc-drug-discovery-pipeline
python3.12 -m venv ~/.venvs/tnbc-audit
source ~/.venvs/tnbc-audit/bin/activate
python -m pip install -r workflow/tnbc/requirements.txt
snakemake --cores 2 --dry-run all
snakemake --cores 2 all
```

The default target checks 4,005 kinase pairs against the archived baseline and maps seven inhibitors to 21 candidate pairs. Inspect `results/dec18_reproduction/audit.json` for input hashes and reconstruction error. The candidate table contains model scores. Experimental outcomes enter only in the ALMANAC step.

### Run the repository checks

From the repository root, use the same activated environment. These checks use tracked inputs and do not require a local DepMap matrix.

```bash
snakemake --cores 2 all robustness null_audit hcos_sensitivity cptac_audit receptor_audit
python workflow/tnbc/check_ci.py repository
```

### Add the public NCI benchmark

The [download script](workflow/tnbc/get_almanac.sh) uses curl and sha256sum to fetch and verify the [NCI-ALMANAC November 2017 archive and compound names](https://wiki.nci.nih.gov/spaces/NCIDTPdata/pages/338237347/NCI-ALMANAC).

```bash
bash workflow/tnbc/get_almanac.sh
snakemake --cores 2 almanac_audit
python workflow/tnbc/check_ci.py almanac
```

### Include local DepMap data

The default data root is `~/rtk_nrtk_tnbc/data`. Supply these paths relative to that root and keep the raw files local.

- `raw/depmap/CRISPRGeneEffect.csv`
- `raw/depmap/tnbc_model_ids.txt`
- `processed/depmap/depmap_tnbc_essentiality.tsv`

After downloading the NCI files, run all audit targets together. Adjust the root if your data are elsewhere.

```bash
snakemake --cores 2 reproduce_phase9 --config depmap_root="$HOME/rtk_nrtk_tnbc/data"
```

See the [workflow guide](workflow/tnbc/README.md) for individual targets and overrides. The [reproducibility workflow](.github/workflows/tnbc-reproducibility.yml) runs the repository and ALMANAC checks separately on GitHub. DepMap runs locally. The [Pylint workflow](.github/workflows/pylint.yml) checks Python 3.11–3.13. It reports style and optional import diagnostics separately from blocking errors.

### Find the outputs

All paths below are relative to `results/dec18_reproduction/`. Keep patient-level outputs local.

| Question | Output |
|---|---|
| Do the reconstructed kinase scores match the baseline? | `paircts.csv`, `audit.json` |
| Which targets contribute to each candidate pair? | `targets.tsv`, `candidate_pairs.csv` |
| Which models and kinases have measurements? | `depmap/summary.json`, `depmap/essentiality.tsv` |
| How much do weights and null models matter? | `robustness/summary.json`, `null_models/checks.tsv` |
| How often do regimen rankings change? | `hcos/summary.json`, `hcos/orders.tsv` |
| Which significant pairs lack a network edge? | `cptac/unmatched.tsv` |
| How do cohort definitions affect eligibility? | `receptor/cohorts.tsv` |
| How sensitive is the benchmark to individual drugs? | `almanac/summary.json`, `almanac/pairs.csv`, `almanac/omissions.csv` |

## TCGA-BRCA quality control and co-expression

The [QC workflow](workflow/tnbc/qc/Snakefile) reconstructs supplementary analyses S16–S21 using local processed inputs. Run from the repository root in a separate Python 3.12 environment with Snakemake 9.27.2 and GNU coreutils.

```bash
python -m pip install -r workflow/tnbc/qc/requirements.txt
snakemake -s workflow/tnbc/qc/Snakefile --cores 2 qc_sensitivity coexpression --config inputs=/path/to/qc_inputs
```

Supply the nine files in [inputs.sha256](workflow/tnbc/qc/inputs.sha256) in one directory. The qc_sensitivity rule verifies their checksums and writes QC, survival, ranking and RNA–protein comparisons under results/qc/. To run coexpression alone, supply aligned_data.rds, qc_passed_data.rds and real_gdc_manifest_via_tcgabiolinks.csv and omit qc_sensitivity from the command. This rule compares the regenerated CSV byte for byte with [Table S21](workflow/tnbc/qc/S21_coexpression.csv). Keep participant-level inputs local.

| Participant selection | Participants | RTK–NRTK pairs meeting both criteria |
|---|---:|---:|
| Aligned | 1,095 | 90 |
| At least one passing primary tumor | 1,065 | 89 |
| One recorded specimen, a passing primary tumor | 952 | 97 |

Within each group, we adjusted two-sided Pearson tests across all 903 pairs using Benjamini–Hochberg. Of 460 cross-class pairs, 85 met both |r| > 0.30 and adjusted p < 0.05 in all three groups (82 positive, 3 negative). These overlapping groups retain the same aligned expression profiles. The analysis assesses sensitivity to participant selection and cannot establish functional redundancy or TNBC-specific effects.

## Cohort definitions

Among 1,087 TCGA-BRCA participants with subtype records, 940 had complete receptor calls and 147 had unresolved status. The [receptor analysis](workflow/tnbc/receptor.py) requires negative ER, PR and HER2 calls for TNBC. For HER2, a positive IHC or FISH result takes precedence. Otherwise, either negative result establishes a negative call. Unresolved cases remain outside the receptor-defined TNBC group.

| TCGA-BRCA group | Participants | Complete receptor calls | Eligible panel mutation | ≥2 DGIdb-mapped altered genes | HCOS eligible |
|---|---:|---:|---:|---:|---:|
| PAM50 basal-like | 192 | 168 | 68 | 18 | 59 |
| Receptor-defined TNBC | 158 | 158 | 52 | 13 | 50 |
| Intersection | 131 | 131 | 39 | 10 | 38 |

Of the 192 basal-like participants, 131 met the receptor definition, 37 had complete calls with at least one positive receptor and 24 had incomplete calls. The two cohorts overlap, so this comparison tests sensitivity within TCGA-BRCA.

**Why 18 and 59 differ.** DGIdb eligibility counts distinct mutated genes in the 90-kinase panel with archived drug mappings. HCOS uses the curated MDCOE drug rules, including TP53 handling and splice-region variants. These are separate selection rules. The columns do not form a sequential screening funnel.

## Scoring and missing data

The **Composite Target Score (CTS)** combines four normalized features.

```text
CTS = 0.30 × network centrality + 0.25 × essentiality
    + 0.25 × survival association + 0.20 × druggability

PairCTS(i,j) = 0.35 × (CTS_i + CTS_j)
             + 0.20 × I[different communities] + 0.10 × edge weight
```

The archived CTS ranking includes ERBB2 (0.690), EGFR (0.613) and PTK2/FAK (0.532). The [pair audit](workflow/tnbc/audit.py) starts from archived CTS values, 464 reconstructed STRING edges and nine communities. Missing edges contribute zero. All 4,005 unordered pairs matched within the 10⁻¹² tolerance. This checks internal consistency because the graph was reconstructed from scores. A drug pair takes the maximum PairCTS over distinct kinase assignments, which can favor drugs with more annotated targets.

The [DepMap audit](workflow/tnbc/depmap.py) matched 25 of 34
requested TNBC model IDs. Nine IDs were absent. For 89 kinases,
`mean_depmap_score` is the arithmetic mean of CRISPR gene-effect
scores across all 25 matched models. All 89 means matched the
stored values within 10⁻¹⁰. More negative values indicate
stronger dependency in these models.

The audit scales each observed mean as
`(maximum − mean) / (maximum − minimum)` across the 89 measured
kinases. **RYK** had no measurements in the matched models.
Its raw mean remains missing. The normalized midpoint of 0.5
contributes 0.125 to CTS.

**Gene-effect provenance.** The original `CRISPRGeneEffect.csv`
matched a fresh DepMap Public 26Q1 download by SHA-256 on
18 December 2026. The local Snakemake audit verifies the digest
before recording the release. This identification covers only
the gene-effect matrix.

## Results

### Regimen sensitivity

The [HCOS audit](workflow/tnbc/hcos.py) reproduced the 59 basal-like baseline selections and scores. There were 25 distinct first-listed regimens. Of these 59 participants, 57 carried a TP53 alteration, 20 had a negative maximum score and one had a maximum of zero. These counts use the [archived cohort](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/blob/v1.1.0/results/tables/cohort_hcos_results.csv) with one row per participant.

| Comparison | Result |
|---|---|
| 200 randomized gene orders, seed 20261216 | Median 4 of 59 selections changed per run, range 0–7 |
| First-listed regimen unchanged across every run | 51 of 59 participants |
| Spearman correlation of maximum scores across participants | Median 0.975, minimum 0.923 |
| All-target assignment vs baseline | Identical top sets for 54 of 59, at least one shared leader for 56 of 59, ρ = 0.979 |

For **TCGA-AO-A128**, afatinib + alpelisib + trastuzumab and afatinib + capivasertib + trastuzumab tied at HCOS 0.450. Across permutations, the alpelisib triplet appeared first 98 times, afatinib + lapatinib 71 times and the capivasertib triplet 31 times. Both original triplets remained tied for first in 70 runs. The first-listed result therefore depends partly on tie handling. The beam search evaluates a limited candidate set.

### Search depth and regimen selection

The [MDCOE function](src/regimen/mdcoe.py) uses beam search to rank combinations by the Holistic Combination Objective Score (HCOS). It retains up to 50 candidates for expansion at each depth and pools generated regimens of two to five drugs before ranking them.

[Table S22](docs/manuscript-supplement.md#reproduce-table-s22) asks what happens if only the last nonempty search level is eligible. In **all 59 basal-like tumors**, the first-listed regimen changed and the two sets of tied leaders had no overlap. The median difference in maximum HCOS was **1.000** (pooled minus deepest). For TCGA-AO-A128, the best triplets scored 0.450 and the best five-drug regimen scored 0.340.

Pooling includes the deepest candidates, so its maximum cannot be lower. The difference shows how the search rule affects selection. It does not establish that shorter regimens are more effective.

### NCI-ALMANAC inhibitor benchmark

The [public-data reanalysis](workflow/tnbc/almanac.py) compares PairCTS with mean ComboScore across four TNBC cell lines. All 21 pairs had observations for all four lines. The original prepared CSV files were unavailable. The six-drug sensitivity analysis excludes gefitinib to reproduce an earlier comparison. The reason for the original exclusion is undocumented. Figure 4 of the current manuscript shows both panels.

| Panel | Pairs | PairCTS ρ | Target-count ρ | Partial ρ controlling for target count | Two-sided permutation p |
|---|---:|---:|---:|---:|---:|
| Six inhibitors excluding gefitinib | 15 | 0.509 | 0.746 | 0.133 | 0.221 |
| All seven inhibitors | 21 | 0.502 | 0.690 | 0.076 | 0.115 |

The test permutes drug identities while preserving shared-drug structure. It evaluates the unadjusted PairCTS association over all 720 or 5,040 label permutations. Neither panel reached p < 0.05. Adjustment for target count weakened both associations. In the six-drug panel, omitting one drug at a time gave ρ values from 0.152 to 0.720. This range describes sensitivity to panel composition.

### Robustness and null models

Across 1,000 archived weight draws, mean Spearman ρ was 0.943 for CTS and 0.912 for PairCTS. Removing community complementarity reduced PairCTS agreement to ρ = 0.49 with 10% top-ten overlap. Removing crosstalk retained ρ = 0.98 but only 40% top-ten overlap. Global rank agreement can mask changes among leading candidates.

The [null audit](workflow/tnbc/null_audit.py) checks 1,000 archived draws per model. Upper-tail empirical p-values count ties and use the plus-one correction.

| Randomized component | Observed maximum | Unadjusted p |
|---|---:|---:|
| CTS values | 0.656483 | 0.039 |
| Network | 0.656483 | 0.935 |
| Drug–target mapping | 0.634463 | 0.998 |

Only the CTS shuffle yielded a nominal p below 0.05. The drug-mapping test uses a different candidate set. See the [archived tables](results/tables/robustness_ablation_null/) for the original draws, ablations, FunMap comparison and LMTK2/LMTK3 exclusion analysis.

## Manuscript and figures

The [current guide](docs/manuscript-supplement.md) maps Figures 1–6 and Supplementary Tables 1–22. Figure 3 covers CPTAC correlations and Figure 5 shows cohort overlap.

### Historical figures

[CPTAC audit](workflow/tnbc/cptac.py) · [Archived results](results/figure5_verified/)

The two examples below retain the earlier manuscript numbering. The CPTAC audit recalculates Benjamini–Hochberg adjusted values from archived p-values and checks network membership. It does not recompute Pearson correlations from raw abundances.

#### Historical Figure 5 — CPTAC proteomic correlations versus STRING edges

![Figure 5: Verified CPTAC–STRING proteomic correlation analysis](figures/figure5/Figure5_CPTAC_STRING_VERIFIED.png)

*Figure 5.* Across **276** measured kinase pairs, **107** were significant after BH correction (`FDR < 0.05`); **44/107 (41.1%)** coincided with filtered STRING edges and **63/107** did not. **ERBB3–ABL1** was among the strongest unmatched correlations (`r = 0.506292`, `p = 3.311 × 10⁻¹¹`, `FDR = 8.60 × 10⁻¹⁰`; fourth by absolute correlation among unmatched pairs). This is **protein co-expression in a BRCA-wide cohort**, not evidence by itself of direct binding, causality, or TNBC-specific signaling.

[Figure 5 PDF](figures/figure5/Figure5_CPTAC_STRING_VERIFIED.pdf) · [Reproduction script](scripts/validation/reproduce_figure5.py) · [All 276 correlations](results/figure5_verified/all_276_correlations_verified.csv) · [107 FDR-significant pairs](results/figure5_verified/significant_107_correlations_verified.csv) · [Verification summary](results/figure5_verified/summary_verified.csv)

#### Historical Figure 7 — Evidence-driven CTS design decisions

![Figure 7: Evidence-driven CTS design and validation](figures/figure7/Figure7_Evidence_Driven_CTS_REDESIGN.png)

*Figure 7.* Three methodological checks informed the retained CTS architecture. **Subtype clustering** showed weak silhouette separation (`0.070`, `0.058`, `0.025`) and was not added as a fifth CTS layer. **DepMap** gene-identity prediction (`R² = 0.337`) outperformed the per-sample multi-omic model (`R² = −0.029`), supporting a cohort-level essentiality representation. **Network comparison** found **464 STRING** edges and **3,081 FunMap** edges, with **394 shared** out of **3,151 unique** (`Jaccard = 12.50%`), showing that these are not interchangeable sources of network evidence.

## Project scope

| Track | Research question | Scope |
|---|---|---|
| A | Survival and prognosis | BRCA-wide modeling with subtype information |
| B | Treatment response | No suitable response label in this cohort |
| C | Molecular subtyping | Exploratory clustering and subtype comparisons |
| D | Kinase and regimen prioritization | Basal-like cohort with receptor-defined sensitivity analysis |

## Subprojects in this repository

This repository contains several related but independently-developed efforts on TNBC
kinase redundancy and combination therapy. Each addresses a different angle, and nothing
here is cross-validated against the others except where explicitly noted in that
subproject's own docs.

- **`src/` + `data/`** — the CTS/HCOS/DepMap cohort-scale pipeline, the main focus of this
  README.
- **`tnbc-genomics-agent/`** — a self-contained, single-patient VCF-to-narrative pipeline
  (10-kinase curated database, redundancy/bypass-risk scoring, AI-assisted synthesis,
  companion report in `tnbc-genomics-agent/docs/`).
- **`mc-ore-prototype/`** — a proposed extension of `tnbc-genomics-agent` (GNN synergy
  prediction, knowledge graph, multi-agent reasoning), with a runnable Phase-1 scaffold
  notebook. See `mc-ore-prototype/README.md` for a naming note (MC-ORE / Hybrid-CORE /
  CL-MODE are used across its source documents for the same concept).
- **`tnbc_regimen_pipeline/`** — an installable (v3.0.0) Python package: a matured,
  CLI-driven, provenance-stamped version of `src/regimen/` and `src/discovery/`'s scripts.
  A CLI run reproduces the headline afatinib+alpelisib+trastuzumab HCOS = 0.450 result to
  floating-point precision, and handles live-network failures (e.g. a PubMed E-utilities
  outage) by logging and excluding the affected gene rather than crashing. See
  `tnbc_regimen_pipeline/INTEGRATION_NOTES.md`.
- **`cptac-proteomics-validation/`** — real, measured CPTAC BRCA proteomics, cross-checked
  against STRING-predicted kinase crosstalk edges used in `PairCTS`/`TripletCTS`. This
  cohort is BRCA-wide rather than TNBC-restricted (151 samples) since no subtype metadata
  is available for it through the `cptac` package. See `cptac-proteomics-validation/README.md`.
- **`docs/kinase_panel_audit/`** — a cited kinase-panel audit (56 RTK + 32 NRTK = 88, vs.
  our original 54+29 = 83). This audit identified a real discrepancy: the 90-kinase panel
  used throughout this project includes `LMTK2`/`LMTK3`, which the audit recommends
  excluding. **This has since been formally tested** (see Robustness section above):
  excluding both genes changes no ranking at all — see `docs/limitations.md`.
- **`src/predictive_models/`** — GNN-based kinase-response/redundancy and drug-synergy
  prediction. The synergy component fulfills the gap `mc-ore-prototype/README.md` itself
  documents as not yet built (`SynergyModel.predict_pair()`, previously a placeholder
  interface awaiting DrugCombDB/AZ-DREAM-style training data). This module is implemented
  and synthetic-data-verified; real-data training (DrugComb, PRISM Repurposing) is in
  progress. See `src/predictive_models/README.md` for current status and known limitations
  (no biologics support yet, e.g. trastuzumab). Once this is validated on real data, we
  intend to retire `mc-ore-prototype`'s placeholder `SynergyModel` rather than maintain two
  parallel implementations.

`docs/source_repo_readmes/` preserves the original READMEs from the two GitHub repos this
project was consolidated from (`tnbc-kinase-scoring-pipeline`, `TNBC-drug-regimen-discovery`).

## Repository layout

```
tnbc-drug-discovery-pipeline/
├── Snakefile            # Reproducibility targets
├── workflow/tnbc/       # Audit scripts, reference network and run guide
├── tnbc-genomics-agent/      # separate subproject — own README + INTEGRATION_NOTES.md
├── mc-ore-prototype/          # separate subproject — proposed extension of tnbc-genomics-agent
├── tnbc_regimen_pipeline/     # separate subproject — installable package, verified end-to-end
├── src/predictive_models/     # GNN-based kinase-response and drug-synergy prediction
├── data/
│   ├── raw/            # real, externally-sourced data — see data/README.md for download
│   │                   # instructions per source (never hand-edited)
│   └── processed/      # code-generated intermediate files, regenerable from raw/
├── src/
│   ├── data_loaders/   # per-source loaders (TCGA, DepMap, STRING, DGIdb, openFDA, PubMed)
│   ├── scoring/        # CTS / PairCTS / TripletCTS, + robustness/ablation/null-model scripts
│   ├── regimen/        # MDCOE/HCOS beam search, cohort-wide regimen analysis (Track D)
│   ├── survival/       # per-kinase survival test + patient-level risk model (Track A)
│   ├── subtyping/      # TNBC molecular subtyping (Track C)
│   ├── ml/             # DepMap dependency-prediction ML investigation
│   └── discovery/      # agentic literature-mining pipeline
├── tests/              # mirrors src/, synthetic-data-with-known-structure smoke tests
├── notebooks/          # exploratory analysis
├── results/
│   ├── figures/
│   ├── tables/
│   │   └── robustness_ablation_null/  # weight-perturbation, ablation, null-model outputs
│   └── reports/        # findings reports
├── docs/                # methodology, data provenance, limitations
└── scripts/             # CLI entry points wiring loaders through to src/ modules
```

```mermaid
%%{init: {
  'theme': 'base',
  'themeVariables': {
    'primaryColor': '#ffffff',
    'primaryBorderColor': '#2B3A42',
    'lineColor': '#34495E',
    'fontSize': '14px',
    'fontFamily': 'arial, sans-serif'
  }
}}%%

flowchart TD
    %% Styling Classes
    classDef stageBox fill:#FAFAFA,stroke:#B0BEC5,stroke-width:2px;
    classDef inputNode fill:#EBF3FA,stroke:#3B7EA1,stroke-width:2px,color:#1C3D5A;
    classDef scoreNode fill:#FFF4E6,stroke:#E67E22,stroke-width:2px,color:#7E3D00;
    classDef comboNode fill:#EAF2E8,stroke:#2E7D32,stroke-width:2px,color:#1B4332;
    classDef hcosNode fill:#F3E5F5,stroke:#7B1FA2,stroke-width:2px,color:#4A148C;
    classDef validNode fill:#E0F7FA,stroke:#00838F,stroke-width:2px,color:#004D52;

    %% STAGE 1: DATA INTEGRATION & COHORT SCREENING
    subgraph S1 ["<b>STAGE 1: Data Integration & Cohort Screening</b> (§2.1, §2.6)"]
        direction TB
        subgraph S1_Inputs ["Multi-Omic & Bioinformatic Sources"]
            direction LR
            D1["<b>TCGA-BRCA Data</b><br/><i>RNA-seq, Clinical, Somatic Mutations</i>"]:::inputNode
            D2["<b>DepMap Portal</b><br/><i>CRISPR Essentiality (25 TNBC Lines)</i>"]:::inputNode
            D3["<b>STRING REST API</b><br/><i>PPI Network, Centrality, Communities</i>"]:::inputNode
            D4["<b>DGIdb GraphQL API</b><br/><i>4,655 Interaction Records</i>"]:::inputNode
            D5["<b>openFDA FAERS API</b><br/><i>Adverse Event Profiles</i>"]:::inputNode
        end

        CohortFunnel["<b>Basal-like cohort and parallel eligibility rules</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>&#8226; Total TCGA-BRCA Subtyped: n = 1,087<br/>&#8226; PAM50 Basal-like: n = 192<br/>&#8226; Complete receptor calls: n = 168<br/>&#8226; Eligible panel mutation: n = 68<br/>&#8226; Candidate Drug-Mapped (&#8805;2 Genes, DGIdb-restricted): n = 18<br/>&#8226; HCOS-Eligible (&#8805;2 genes, GENE_DRUGS): n = 59"]:::inputNode

        D1 --> CohortFunnel
    end

    %% STAGE 2: COMPOSITE TARGET SCORE ENGINE
    subgraph S2 ["<b>STAGE 2: Composite Target Score Engine</b> (§2.2)"]
        direction TB
        Panel["<b>90-Gene Kinase Panel</b><br/><i>56 RTKs + 34 NRTKs (LMTK2/LMTK3 exclusion confirmed inert)</i>"]:::scoreNode

        CTS_Calc["<b>Composite Target Score (CTS)</b><br/>CTS(k) = 0.30&#183;Centrality + 0.25&#183;Essentiality<br/>+ 0.25&#183;Survival + 0.20&#183;Druggability"]:::scoreNode

        TopKinases["<b>Cohort Kinase Prioritization</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>1. <b>ERBB2</b> (0.690)<br/>2. <b>EGFR</b> (0.613)<br/>3. <b>PTK2 / FAK</b> (0.532)"]:::scoreNode

        Panel --> CTS_Calc
        S1_Inputs --> CTS_Calc
        CTS_Calc --> TopKinases
    end

    %% STAGE 3: HIGHER-ORDER COMBINATION FRAMEWORK
    subgraph S3 ["<b>STAGE 3: Higher-Order Combination Framework</b> (§2.3&#8211;2.4)"]
        direction TB
        PairCTS["<b>PairCTS (Two-Drug Scoring)</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>&#8226; Target CTS (0.35 + 0.35)<br/>&#8226; Louvain Community Complementarity (0.20)<br/>&#8226; Edge Crosstalk (0.10)<br/><i>Dominated by complementarity, not crosstalk (&#961;=0.49 vs. 0.98 on ablation)</i>"]:::comboNode

        TripletCTS["<b>TripletCTS (Three-Drug Scoring)</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>&#8226; Module Coverage (0.30)<br/>&#8226; Escape-Route Closure (0.30)<br/>&#8226; Non-Redundancy (0.25)<br/>&#8226; Combined Toxicity (-0.15)"]:::comboNode

        TopKinases --> PairCTS
        PairCTS --> TripletCTS
    end

    %% STAGE 4: PATIENT-SPECIFIC PRIORITIZATION
    subgraph S4 ["<b>STAGE 4: Patient-Specific Prioritization</b> (§2.5, §4.3, §4.10)"]
        direction TB
        FocalPatient["<b>Focal Patient Selection</b><br/><i>TCGA-AO-A128 (PAM50 Basal-Like)</i><br/>Altered: EGFR, PTEN, FLT1, TP53, ERBB2, TYK2"]:::hcosNode

        HCOS_Engine["<b>MDCOE / HCOS Beam Search</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>HCOS = Synergy + Evidence + SizeBonus<br/>&#8722; 0.2&#183;ToxOverlap &#8722; 0.3&#183;DivPenalty"]:::hcosNode

        FocalOutput["<b>Top Patient Regimen (HCOS = 0.450, Tied)</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>1. Afatinib + Alpelisib + Trastuzumab<br/>2. Afatinib + Capivasertib + Trastuzumab"]:::hcosNode

        CohortOutput["<b>Cohort-Wide HCOS (n=59)</b><br/>&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;&#9472;<br/>25 distinct top regimens<br/>58/59 TP53-altered<br/>21/59 negative top score"]:::hcosNode

        CohortFunnel -.-> FocalPatient
        FocalPatient --> HCOS_Engine
        D5 -.->|Toxicity Profiles| HCOS_Engine
        HCOS_Engine --> FocalOutput
        CohortFunnel -.-> CohortOutput
        HCOS_Engine -.-> CohortOutput
    end

    %% STAGE 5: INDEPENDENT VALIDATION & SENSITIVITY ANALYSES
    subgraph S5 ["<b>STAGE 5: Evidence Checks &amp; Sensitivity</b> (&#167;4.5&#8211;4.7, &#167;4.11)"]
        direction TB
        DepMapVal["<b>DepMap Essentiality Assessment</b><br/>Gene-Identity (R&#178; = 0.337) vs.<br/>Per-Sample Model (R&#178; = -0.029)"]:::validNode

        CPTACVal["<b>CPTAC Protein Correlations</b><br/>&#8226; 107/276 Significant Correlations<br/>&#8226; 44/107 Matched STRING Edges<br/>&#8226; ERBB3 and ABL1 co-abundance, r = 0.506"]:::validNode

        FunMapVal["<b>FunMap vs. STRING Evaluation</b><br/>&#8226; 13% Edge Overlap (394/3,151)<br/>&#8226; Median Rank Shift: 117 Positions<br/>&#8226; Elevates YES1, SYK, &amp; PKC Axis"]:::validNode

        ReproTest["<b>Reproducibility Audit</b><br/>59 baseline HCOS scores reproduced<br/>51 first selections stable in all 200 runs"]:::validNode

        RobustTest["<b>Robustness/Ablation/Null Suite</b><br/>&#8226; 1,000-draw weight perturbation<br/>&#8226; Leave-one-out ablation<br/>&#8226; 3 archived null models audited<br/>&#8226; LMTK2/3 exclusion confirmed inert"]:::validNode
    end

    %% CROSS-STAGE VALIDATION CONNECTORS
    CTS_Calc -.->|Compare predictors| DepMapVal
    D3 -.->|Compare with correlations| CPTACVal
    PairCTS -.->|Compare networks| FunMapVal
    FocalOutput -.->|Confirms reproducibility| ReproTest
    CohortOutput -.->|Cohort-scale reproducibility| ReproTest
    CTS_Calc -.->|Weight/ablation/null testing| RobustTest
    PairCTS -.->|Weight/ablation/null testing| RobustTest

    %% Apply Stage Subgraph Classes
    class S1,S2,S3,S4,S5 stageBox;
```

**Legend:** &#128309; data sources &#183; &#128992; CTS engine &#183; &#128994; combination scoring &#183; &#128995; patient-specific (HCOS) &#183; &#128992;&#65039; evidence checks

## Optional survival analysis setup

**Using fish shell?** See `docs/FISH_SHELL_GUIDE.md` first — virtual environment
activation, environment variables (`ANTHROPIC_API_KEY`, `TNBC_MIN_AF`, etc.), and running
each subproject all use different syntax than bash. `scripts/setup_local_data.fish` is a
native fish port of step 1 below.

1. Run `scripts/setup_local_data.sh` (edit the paths at the top first) to copy
   already-downloaded TCGA/DepMap/STRING/DGIdb files into `data/raw/` in the expected
   layout.
2. `pip install -r requirements.txt`
3. Run the Track A smoke tests to confirm the environment is set up correctly:
   `python src/survival/patient_level_survival_model.py`
4. Wire real data into `scripts/run_track_a_survival.py` and run it.

## Citation and attribution

Cite the release you used. If you used both versions, cite each for its role.

| Release | Use | Zenodo DOI | Git commit |
| --- | --- | --- | --- |
| [v1.2.0](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/releases/tag/v1.2.0) | Updated workflow documentation and validation of the S1–S21 and S1–S22 packages | [10.5281/zenodo.25494017](https://doi.org/10.5281/zenodo.25494017) | [`afb5438`](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/commit/afb5438e4792de02ad6aeb8073e60bdf777f26f3) |
| [v1.1.0](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/releases/tag/v1.1.0) | Original manuscript analysis and the checkout required by the separate Table S22 script | [10.5281/zenodo.25406059](https://doi.org/10.5281/zenodo.25406059) | [`f09b56e`](https://github.com/mtariqi/tnbc-drug-discovery-pipeline/commit/f09b56e59380acca3444224d9dd8f7fb106e32a3) |

The [citation file](CITATION.cff) describes v1.2.0. For individual creator credits, use the corresponding Zenodo record. Acknowledge the original data providers and see the [MIT license](LICENSE) for software reuse terms.

For reproducibility, report the exact checkout (`git rev-parse HEAD`), Snakemake version, dataset releases and input checksums. If you ran the [Table S22 comparison](docs/manuscript-supplement.md#reproduce-table-s22), identify the supplementary script as well.

## Research principles

- Real data only. Synthetic data is confined to smoke tests and never contributes to a
  reported finding.
- State gaps plainly (see `docs/limitations.md`) rather than filling them with an invented
  proxy.
- Verify real file structure before trusting an assumed column name.
- Prefer convergent validation across independent methods over a single scoring approach.
- Report negative and mixed results (e.g. null-model outcomes, per-patient negative HCOS
  scores) with the same rigor as positive ones, rather than reporting only favorable
  findings.
