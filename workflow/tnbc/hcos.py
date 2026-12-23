# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/hcos.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Reproduce first-gene and all-target HCOS sensitivity, retaining ties.
Adapted from Md Tariqul Islam's two Dec 2026 sensitivity scripts and the
repository cohort implementation. Uses the repository scoring code unchanged.
"""
import csv
import hashlib
import itertools
import json
import random
import statistics as st
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

module, mutations, subtypes, archived, summary, trials, detail = map(Path,sys.argv[1:])
sys.path.insert(0,str(module.resolve().parent))
import mdcoe
from mdcoe import (GENE_DRUGS, GENE_PATHWAYS, RTK, INTRA, KNOWN_SYNERGY_BOOST,
                   DrugGraph, SynergyNet, MDCOE, resolve_tp53_drugs,
                   evidence_strength, toxicity_overlap_penalty)
FOCAL = "TCGA-AO-A128"
SEED = 20261216
PROTEIN_ALTERING = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "Splice_Region", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation",
}
G = defaultdict(set)
for gene, ds in GENE_DRUGS.items():
    for d in ds: G[d].add(gene)

def syn_all(a, b):
    ga, gb = G.get(a, set()), G.get(b, set())
    pairs = [(x, y) for x in ga for y in gb if x != y]
    if not pairs: return 0.0
    overlap = max(len(set(GENE_PATHWAYS.get(x, [])) & set(GENE_PATHWAYS.get(y, []))) for x, y in pairs)
    compl = any((x in RTK and y in INTRA) or (y in RTK and x in INTRA) for x, y in pairs)
    boost = KNOWN_SYNERGY_BOOST.get(frozenset([a, b]), 0.0)
    return min(min(overlap * 0.15, 0.4) + (0.25 if compl else 0.1) + boost, 1.0)

def div_all(regimen):
    return sum(1 for a, b in itertools.combinations(regimen, 2) if G.get(a, set()) & G.get(b, set()))



def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def write(path, rows):
    with path.open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check(ok, text):
    if not ok:
        raise ValueError(text)


def eligible():
    basal = {r["patient"] for r in read(subtypes) if r["BRCA_Subtype_PAM50"]=="Basal"}
    check(len(basal)==192, "PAM50 cohort mismatch")
    genes = defaultdict(dict)
    for r in read(mutations):
        p = r["patient_barcode"]
        if p in basal and r["alteration_type"] in PROTEIN_ALTERING:
            genes[p].setdefault(r["gene"],r["alteration_type"])
    cohort = {}
    for p,alts in sorted(genes.items()):
        mapped = [g for g in alts if g=="TP53" or GENE_DRUGS.get(g)]
        if len(mapped)<2:
            continue
        options = set()
        for g in mapped:
            options.update(resolve_tp53_drugs(alts[g]) if g=="TP53" else GENE_DRUGS[g])
        cohort[p] = tuple(sorted(options))
    return cohort


def ranks(v):
    freq = Counter(v)
    start, values = 1, {}
    for score in sorted(freq):
        values[score] = start+(freq[score]-1)/2
        start += freq[score]
    return [values[x] for x in v]


@lru_cache(None)
def search(options, assignment):
    # Scores depend on the candidate drugs and their assignments only.
    if assignment is not None:
        mdcoe.DRUG_TO_GENE = dict(zip(options,assignment))
    ranked = MDCOE(DrugGraph(options),SynergyNet(),mdcoe.HCOS,beam_width=50,max_depth=5,top_k=sys.maxsize)
    peak = ranked[0][1]
    tied = [" + ".join(sorted(r)) for r,s in ranked if abs(s-peak)<1e-9]
    return round(peak,6),min(tied[:10]),frozenset(tied),frozenset(tied[:10])


def run(order):
    m = {}
    if order is not None:
        for g in order:
            for d in GENE_DRUGS[g]:
                m.setdefault(d,g)
    return {p:search(ds,tuple(m.get(d) for d in ds) if order is not None else None)
            for p,ds in cohort.items()}


cohort = eligible()
keys = list(GENE_DRUGS)
base = run(keys)
ref = list(read(archived))
check(len(base)==len(ref)==59 and set(base)=={r["patient"] for r in ref}, "Eligibility mismatch")
for r in ref:
    p = r["patient"]
    score,choice,leaders,first = base[p]
    check(score==float(r["top_hcos"]) and choice==r["top_regimen"] and
          first==set(r["tied_regimens"].split(" | ")) and len(cohort[p])==int(r["n_available_drugs"]),
          "Archived baseline disagreement: "+p)
baseline_ranks = ranks([v[0] for v in base.values()])
records, draws = [], []


def compare(label, result):
    rows = []
    for p,(score,choice,leaders,first) in result.items():
        original = base[p][2]
        rows.append(dict(order=label,patient=p,score=score,selected=choice,
            exact=int(choice==base[p][1]),selected_in_baseline=int(choice in original),
            any_shared=int(bool(leaders & original)),same_set=int(leaders==original),
            baseline_retained=int(original<=leaders),jaccard=len(leaders & original)/len(leaders | original),
            truncated=int(first!=leaders),leaders=" | ".join(sorted(leaders))))
    draws.append(dict(order=label,changed=sum(1-r["exact"] for r in rows),
        same_set=sum(r["same_set"] for r in rows),any_shared=sum(r["any_shared"] for r in rows),
        distinct=len({r["selected"] for r in rows}),negative=sum(r["score"]<0 for r in rows),
        rho=st.correlation(baseline_ranks,ranks([r["score"] for r in rows]))))
    records.extend(rows)


rng = random.Random(SEED)
for i in range(1,201):
    order = keys.copy()
    rng.shuffle(order)
    compare(i,run(order))
mdcoe.pairwise_synergy = syn_all
mdcoe.mechanistic_diversity_penalty = div_all
alt = run(None)
compare("all_targets",alt)
f = [r for r in records if r["patient"]==FOCAL and r["order"]!="all_targets"]
changed = {r["patient"] for r in records if not r["exact"] and r["order"]!="all_targets"}
def stats(k):
    v = [d[k] for d in draws[:-1]]
    return dict(min=min(v),median=st.median(v),max=max(v))
report = dict(seed=SEED,orders=200,baseline_matches=len(base),never_changed=len(base)-len(changed),
    baseline_cutoff_truncations=sum(r[2]!=r[3] for r in base.values()),
    permutation_cutoff_truncations=sum(r["truncated"] for r in records if r["order"]!="all_targets"),
    permutation={k:stats(k) for k in ("changed","rho","same_set","any_shared","distinct")},
    focal_counts=Counter(r["selected"] for r in f),focal_metrics={k:sum(r[k] for r in f)
    for k in ("exact","any_shared","same_set","baseline_retained","selected_in_baseline")},
    focal_baseline=sorted(base[FOCAL][2]),focal_all_targets=sorted(alt[FOCAL][2]),
    all_targets=draws[-1],sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
    for p in (module,mutations,subtypes,archived,Path(__file__))})
write(trials,draws)
write(detail,records)
summary.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
