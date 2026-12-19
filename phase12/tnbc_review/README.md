# TNBC drug synergy literature review

This is a PubMed retrieval and human screening workflow for Phase 12. LangGraph coordinates search, fetch and export. LangChain Core stores each abstract and citation metadata in a Document. No paid model, API key or local patient data are required. The workflow does not generate scientific claims or decide eligibility.

## Ubuntu installation
Run inside tnbc_review in a Bash shell with Miniforge.

```bash
source ~/miniforge3/etc/profile.d/conda.sh
conda create -n tnbc-literature python=3.12 pip -y
conda activate tnbc-literature
python -m pip install -r requirements.txt
python review.py --limit 100 --output results_local
python inspect_review.py results_local
python inspect_review.py results_local --find "ALMANAC" "O'Neil" "AstraZeneca"
```

For another refresh choose a fresh folder, e.g. results_20261220. Existing queues are protected. Run inspect_review.py on the same folder after each refresh. Searches are relevance-ranked and capped. They have no publication date cutoff. PubMed indexing and ranking change over time. Counts describe retrieval only. The search log contains exact queries, translations, warnings and PMID lists. A PMID found in multiple tracks has one queue row with all track labels. Multiple publications can still describe the same experiment.

## Screening plan
Open screening_queue.tsv as UTF-8 tab-separated text in LibreOffice. Preserve the original and edit a working copy. Start with source_screens and transfer. Read the abstract in records.jsonl or use the PubMed link. Mark include, exclude or unclear and give a reason. Verify claims against full text and record a figure, table or methods location. Tag experimental screens, methods papers, reviews and repositories separately.

For candidate external screens, extract the original accession, assay or plate IDs, disease, line aliases, compound identifiers, concentrations, exposure, endpoint and availability of raw data. Record these in the original_study, assay_id, cell_lines, endpoint and independence_evidence fields. Check each study against raw ALMANAC, collapsing aliases and pair order. Unknown provenance remains unclear. Distinguish independent repeats of known pairs from genuinely unseen combinations. Require compatible scales for absolute-error comparisons. Separate TNBC-specific evidence from broader cancer methods. Record split type and any training overlap. Keep reviews for background only.

The queue and abstracts are local research files. Avoid committing raw exports. This capped single-database search is exploratory. A systematic review would need a prespecified protocol, broader coverage, full screening and study-level deduplication.

## December 19, 2026 run
The refresh fetched 524 unique records with abstracts from 562 returned track hits, with zero unfetched PMIDs. All decisions are pending. Four tracks reached the 100-record cap. The unchanged search can be repeated with a larger limit in a new directory.

Start with [DrugComb provenance](https://pubmed.ncbi.nlm.nih.gov/31066443/), [community prediction benchmark](https://pubmed.ncbi.nlm.nih.gov/31209238/) and [ALMANAC prediction](https://pubmed.ncbi.nlm.nih.gov/31380352/). Check the [O'Neil screen](https://pubmed.ncbi.nlm.nih.gov/26983881/) separately as a supplementary lead outside the capped queue.
