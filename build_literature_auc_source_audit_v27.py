#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the source-verified, deduplicated literature-AUC candidate subset for v27.

Scope is deliberately limited to the 77 candidate body-text values remaining after
excluding the two previously identified threshold-only papers. It is not an
exhaustive re-extraction of every AUC in each article. Exact values must occur in
author-written narrative or a formal caption; image-only values, inequalities,
range endpoints, and repeated descriptions of the same result are excluded.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "literature_auc_source_audit_v27.json"

# keep: zero-based candidate positions retained after source review.
# value_map follows retained order and gives object=dataset/evaluation/source.
AUDIT = {
    "42597971": {
        "keep": [0, 1],
        "value_map": [
            "Ccr1 single gene=integrated training cohort; apparent; Results/Fig.4F",
            "Il36g single gene=integrated training cohort; apparent; Results/Fig.4F",
        ],
        "max_model_type": "single_gene", "max_evaluation_type": "apparent",
        "evidence": "Ccr1 showed the highest AUC of 0.987; Il36g and Mmp9 had AUC values of 0.891 and 0.883. Only the two original candidates are retained.",
    },
    "42283098": {
        "keep": [0, 1, 2, 4, 5, 6, 7],
        "value_map": [
            "seven-gene DGF risk model=GSE43974 training; apparent; Results 3.3/Fig.4H",
            "seven-gene plus donor-type RF clinical DGF model=GSE43974 training; apparent; Results 3.3/Fig.4M",
            "seven-gene plus donor-type RF clinical DGF model=GSE43974 combined training+testing all set; mixed_pooled; Results 3.3/Fig.4M",
            "six-gene graft-survival model 1-year=GSE21374 training; apparent; Results 3.10/Fig.10E",
            "six-gene graft-survival model 1-year=GSE21374 internal testing; internal_holdout; Results 3.10/Fig.10F",
            "six-gene graft-survival model 1-year=GSE21374 combined all sets; mixed_pooled; Results 3.10/Fig.10G",
            "seven-gene DGF risk model=GSE43974 combined overall set; mixed_pooled; Results 3.3/Fig.4J",
        ],
        "max_model_type": "multi_gene", "max_evaluation_type": "mixed_pooled",
        "evidence": "The all-set AUC of 0.975 was calculated on combined training and testing samples and does not represent external validation. Four repeated candidate occurrences were deduplicated.",
    },
    "42216384": {
        "keep": [0, 1, 4],
        "value_map": [
            "23-common-gene LASSO signature=POD GSE163943; apparent; Results 3.4/Fig.5C",
            "23-common-gene LASSO signature=AD validation GSE63061; external; Results 3.4/Fig.5D",
            "RF model using LASSO-selected features=AD validation GSE63061; external; Results 3.5/Fig.6E",
        ],
        "max_model_type": "multi_gene", "max_evaluation_type": "external",
        "evidence": "GSE63061 was reserved for AD model validation; RF AUC=0.992 in AD. Repeated LASSO values in narrative/captions were counted once per dataset.",
    },
    "41880127": {
        "keep": [0],
        "value_map": ["TFRC single gene=merged GSE108754+GSE39840 integrative training cohort; apparent; Results/Fig.4H"],
        "max_model_type": "single_gene", "max_evaluation_type": "apparent",
        "evidence": "TFRC AUC=0.945 in the integrative cohort. Other exact values discovered during review were outside the original candidate set and were not added.",
    },
    "41585220": {
        "keep": [], "value_map": [],
        "max_model_type": None, "max_evaluation_type": None,
        "evidence": "Narrative reports only Epsa1 AUC>0.8 and Idh2 AUC>0.75; the formal Fig.7 caption contains no exact values. Candidates 0.889 and 0.778 are excluded as image/alt-text-only values.",
    },
    "41401161": {
        "keep": [0, 1],
        "value_map": [
            "four-hub-gene regularized Lasso model=independent GSE37013; external; Results/Fig.9B",
            "Ripk3 single-gene model=evaluation dataset not specified in the relevant sentence; unclear; Results/Fig.9D",
        ],
        "max_model_type": "single_gene", "max_evaluation_type": "unclear",
        "evidence": "AUC=0.796 is explicitly assigned to the single-gene Ripk3 model, but its evaluation dataset is not specified in the sentence.",
    },
    "41347019": {
        "keep": [0],
        "value_map": ["Cxcl10 single gene=6-h external GSE193997; external; Results/Fig.6D"],
        "max_model_type": "single_gene", "max_evaluation_type": "external",
        "evidence": "Cxcl10 had AUC=0.889 in GSE193997. The abstract range endpoint and repeated discussion/caption representations are not additional results.",
    },
    "41234537": {
        "keep": [0],
        "value_map": ["five-gene nomogram=external GSE37013; external; Results 3.6/Fig.8C"],
        "max_model_type": "multi_gene", "max_evaluation_type": "external",
        "evidence": "The GSE37013 validation model achieved AUC=0.806. Discussion and figure repetitions were deduplicated.",
    },
    "41080156": {
        "keep": [0, 1, 2, 3, 4, 5, 6, 7],
        "value_map": [
            "RF diagnostic model=combined microarray training set; apparent; Results/Fig.4A",
            "RF diagnostic model=combined microarray 25% internal test set; internal_holdout; Results/Fig.4B",
            "bagged neural-network diagnostic model=training-set algorithm comparison; apparent; Results/Fig.4A",
            "bagged-tree diagnostic model=training-set algorithm comparison; apparent; Results/Fig.4A",
            "four-gene graft-survival model 1-year=training set; apparent; Results",
            "four-gene graft-survival model 2-year=training set; apparent; Results",
            "four-gene graft-survival model 3-year=training set; apparent; Results",
            "four-gene graft-survival model 1-year=internal test set; internal_holdout; Results",
        ],
        "max_model_type": "multi_gene", "max_evaluation_type": "internal_holdout",
        "evidence": "RF AUC=0.897 came from the 25% internal holdout, not an external cohort. Candidate 0.776 was only the lower endpoint of a single-gene AUC range and was excluded.",
    },
    "41019433": {
        "keep": [2],
        "value_map": ["TNF+CXCL8+IL6 three-gene nomogram=GSE116250 identification/model dataset; apparent; Results/Fig.7E"],
        "max_model_type": "multi_gene", "max_evaluation_type": "apparent",
        "evidence": "The three-gene combination had AUC=0.94 in GSE116250. Two candidate 0.70 values were thresholds (>=0.70 or >0.70), not exact observations.",
    },
    "40703433": {
        "keep": [0, 1, 2],
        "value_map": [
            "PPP1R15A single gene=GSE4386 post-sevoflurane vs pre-sevoflurane; apparent; formal Fig.4E caption",
            "RGS2 single gene=GSE4386 post-propofol vs pre-propofol; apparent; formal Fig.4H caption",
            "PPP1R15A single gene=GSE4386 post-propofol vs pre-propofol; apparent; formal Fig.4I caption",
        ],
        "max_model_type": "single_gene", "max_evaluation_type": "apparent",
        "evidence": "The formal Fig.4 caption explicitly reports AUC=0.98, 0.95 and 0.99. Narrative >0.9 was not used as a substitute.",
    },
    "40491449": {
        "keep": [0],
        "value_map": ["five-gene nomogram=independent GSE37013; external; Results 3.6/Fig.8C"],
        "max_model_type": "multi_gene", "max_evaluation_type": "external",
        "evidence": "The five-gene model yielded AUC=0.857 in GSE37013; the training-set AUC=1 was outside the original candidate set and was not added.",
    },
    "40425614": {
        "keep": [0, 1],
        "value_map": [
            "ADRB2 single gene=GSE151648 main analysis; apparent; Results/Fig.5e",
            "CCL2 single gene=GSE151648 main analysis; apparent; Results/Fig.5f",
        ],
        "max_model_type": "single_gene", "max_evaluation_type": "apparent",
        "evidence": "ADRB2 and CCL2 each had AUC=0.97 in the main analysis; these are distinct genes, not duplicate descriptions.",
    },
    "40091022": {
        "keep": [0],
        "value_map": ["eight-gene LASSO risk model=external GSE137482; external; Results/Fig.2B"],
        "max_model_type": "multi_gene", "max_evaluation_type": "external",
        "evidence": "The eight-gene risk model achieved AUC=0.868 on the external dataset GSE137482.",
    },
    "40034711": {
        "keep": [0],
        "value_map": ["RF and SVM multi-gene models=training GSE151648; apparent; Results/Fig.8A; one candidate numeric value retained without expanding the set"],
        "max_model_type": "multi_gene", "max_evaluation_type": "apparent",
        "evidence": "RF and SVM had the same AUC=0.993 in training dataset GSE151648. The audit retains the original single candidate value and does not add new values.",
    },
    "39583859": {
        "keep": [0, 1, 2, 3, 4],
        "value_map": [
            "LIPT1 single gene=GSE43974 model dataset; apparent; Results/Fig.3F-G",
            "four-gene CMGM=GSE30718 external validation; external; Results/Fig.3H-I",
            "four-gene CMGM=results sentence says GSE13906, other locations GSE139061; external; Results/Fig.3J-K",
            "multi-gene SVM model=GSE43974 modeling data; evaluation scale not explicit as OOF; unclear; Results/Fig.7E",
            "multi-gene predictive/SVM model=GSE30718 external validation; external; Results/Fig.7I",
        ],
        "max_model_type": "multi_gene", "max_evaluation_type": "unclear",
        "evidence": "Maximum candidate AUC=0.909 is a multi-gene SVM result; repeated CV was reported, but explicit final-model OOF evaluation was not. Dataset spelling GSE13906/GSE139061 is preserved as an audit note.",
    },
    "41808326": {
        "keep": list(range(10)),
        "value_map": [f"{gene} single gene=rat DHCA kidney cohort; apparent; Results/Supplementary Fig.S2 referenced" for gene in ["Jun", "Atf3", "Cebpb", "Il-1β", "Nfκbia", "Ptgs2", "Cxcl1", "Nfκbiz", "Zfp36", "Tnfaip3"]],
        "max_model_type": "single_gene", "max_evaluation_type": "apparent",
        "evidence": "ROC analysis showed AUC=1.000 for each of the ten named genes; these are ten distinct single-gene results.",
    },
    "40692585": {
        "keep": [0, 1, 2, 3],
        "value_map": [
            "ATF3 single gene=GSE43974; apparent; Results/Fig.5",
            "DDIT3 single gene=GSE43974; apparent; Results/Fig.5",
            "ATF4 single gene=GSE43974; apparent; Results/Fig.5",
            "ATG3 single gene=GSE43974; apparent; Results/Fig.5",
        ],
        "max_model_type": "single_gene", "max_evaluation_type": "apparent",
        "evidence": "ATF3, DDIT3, ATF4 and ATG3 had AUCs 0.997, 0.958, 0.798 and 0.708, respectively.",
    },
    "40510362": {
        "keep": list(range(8)),
        "value_map": [
            "DAK single gene=GSE6381 training; apparent; Results/Fig.5J",
            "GTF3C5 single gene=GSE6381 training; apparent; Results/Fig.5J",
            "KCNMB1 single gene=GSE6381 training; apparent; Results/Fig.5J",
            "TRAF1 single gene=GSE6381 training; apparent; Results/Fig.5J",
            "ZNF692 single gene=GSE6381 training; apparent; Results/Fig.5J",
            "five-gene panel=GSE6381 80:20 internal split; internal_holdout; Results/Fig.5K",
            "four-gene panel=GSE108940 validation; external; Results/Fig.6D",
            "four-gene panel=GSE160516 validation; external; Results/Fig.6H",
        ],
        "max_model_type": "multi_gene", "max_evaluation_type": "mixed_tie",
        "evidence": "AUC=1.000 ties between an internal-holdout five-gene panel and external four-gene panels; the per-paper maximum evaluation type is therefore mixed_tie.",
    },
    "40160318": {
        "keep": [0],
        "value_map": ["11-gene Lasso+XGBoost model=average over training and three external validation sets; mixed_average; Discussion"],
        "max_model_type": "multi_gene", "max_evaluation_type": "mixed_average",
        "evidence": "The average AUC was 0.955 across the training set and three external validation sets; no per-cohort value was imputed.",
    },
}

RECOVERED_BODY = [
    {"pmid": "41808326", "auc_values": [1.000] * 10},
    {"pmid": "40692585", "auc_values": [0.997, 0.958, 0.798, 0.708]},
    {"pmid": "40510362", "auc_values": [0.938, 0.875, 0.969, 0.875, 0.969, 1.000, 1.000, 1.000]},
    {"pmid": "40160318", "auc_values": [0.955]},
]

ABSTRACT = {
    "pmid": "41205031", "value": 0.930,
    "value_map": "Six-gene Stepglm[both]+Enet[alpha=0.3] model=abstract-only exact AUC; evaluation role unclear; Abstract",
    "max_model_type": "multi_gene", "max_evaluation_type": "unclear",
    "evidence": "Exact AUC=0.930 reported only in the abstract; included only in the extended sensitivity set.",
}


def main():
    survey = json.loads((ROOT / "survey_results_v13.json").read_text(encoding="utf-8"))["papers"]
    candidates = {}
    meta = {}
    for p in survey:
        pmid = str(p["pmid"])
        meta[pmid] = {"pmcid": p["pmcid"], "title": p["title"]}
        if p.get("auc_values") and pmid not in {"42265766", "40918984"}:
            candidates[pmid] = list(map(float, p["auc_values"]))
    for r in RECOVERED_BODY:
        pmid = str(r["pmid"])
        candidates.setdefault(pmid, []).extend(map(float, r["auc_values"]))
    assert set(candidates) == set(AUDIT), (set(candidates) - set(AUDIT), set(AUDIT) - set(candidates))
    assert sum(map(len, candidates.values())) == 77

    records = []
    for pmid, vals in candidates.items():
        a = AUDIT[pmid]
        kept = [vals[i] for i in a["keep"]]
        assert len(kept) == len(a["value_map"]), pmid
        excluded = [v for i, v in enumerate(vals) if i not in a["keep"]]
        records.append({
            "pmid": pmid, **meta[pmid],
            "candidate_values": vals, "verified_values": kept,
            "n_candidate_values": len(vals), "n_verified_values": len(kept),
            "excluded_candidate_values": excluded,
            "value_source_map": a["value_map"], "evidence": a["evidence"],
            "max_auc_in_audited_set": max(kept) if kept else None,
            "max_model_type": a["max_model_type"], "max_evaluation_type": a["max_evaluation_type"],
        })
    records.sort(key=lambda r: r["pmid"])
    primary = [r for r in records if r["verified_values"]]
    extended = primary + [{
        "pmid": ABSTRACT["pmid"], "verified_values": [ABSTRACT["value"]],
        "max_auc_in_audited_set": ABSTRACT["value"],
        "max_model_type": ABSTRACT["max_model_type"],
        "max_evaluation_type": ABSTRACT["max_evaluation_type"],
        "value_source_map": [ABSTRACT["value_map"]], "evidence": ABSTRACT["evidence"],
    }]
    result = {
        "analysis": "Source-verified and deduplicated literature-AUC candidate subset",
        "audit_date": "2026-11-29",
        "scope": "Only the 77 post-exclusion candidate body-text values were audited; this is not an exhaustive re-extraction of every AUC in each article.",
        "inclusion_rule": "Exact numeric AUC stated in author-written narrative or a formal caption. Repeated descriptions of the same gene/model/dataset result are deduplicated. Image-only values, inequalities, thresholds and range endpoints are excluded. Values outside the original candidate set are not added.",
        "previously_excluded_threshold_pmids": ["42265766", "40918984"],
        "additional_fully_excluded_pmids": ["41585220"],
        "records": records,
        "abstract_extension": ABSTRACT,
        "n_primary_values": sum(len(r["verified_values"]) for r in primary),
        "n_primary_papers": len(primary),
        "n_extended_values": sum(len(r["verified_values"]) for r in extended),
        "n_extended_papers": len(extended),
    }
    assert (result["n_primary_values"], result["n_primary_papers"]) == (62, 19)
    assert (result["n_extended_values"], result["n_extended_papers"]) == (63, 20)
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k.startswith("n_")}, indent=2))
    for r in records:
        print(r["pmid"], f"{len(r['candidate_values'])}->{len(r['verified_values'])}", r["max_auc_in_audited_set"], r["max_model_type"], r["max_evaluation_type"])
    print("WROTE", OUT)


if __name__ == "__main__":
    main()
