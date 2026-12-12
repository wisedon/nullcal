#!/usr/bin/env python3
"""Freeze the v13 survey frame without repeating the literature search.

Input is the original frozen survey_results.json (58 records with PMCIDs).
PMID 42768314 is excluded as a published correction of PMID 39794696.
PMID 41512179 is excluded because PMC12889220 is under embargo until
2027-01-09 and provides no accessible PMC full text or PDF. Both exclusions
remain visible in the S1 screening ledger; neither enters the denominator.
"""
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CORRECTION_PMID = "42768314"
ORIGINAL_PMID = "39794696"
EMBARGO_PMID = "41512179"

raw = json.loads((ROOT / "survey_results.json").read_text(encoding="utf-8"))
papers = raw["papers"]
assert len(papers) == 58
correction = next(p for p in papers if p["pmid"] == CORRECTION_PMID)
original = next(p for p in papers if p["pmid"] == ORIGINAL_PMID)
assert correction["title"].startswith("Correction:")
assert correction["n_components"] == 0 and not correction["auc_values"]
research = [p for p in papers if p["pmid"] not in {CORRECTION_PMID, EMBARGO_PMID}]
assert len(research) == 56

years = Counter(p["year"] for p in research)
components = list(research[0]["components"])
freq = {name: sum(bool(p["components"][name]) for p in research) for name in components}
summary = {
    "query": raw["query"],
    "retrieval_date": "2026-10-31",
    "search_window": "2021-2026[dp]",
    "citation_year_range_in_included_records": "2024-2027",
    "screening": {
        "records_identified": 90,
        "excluded_no_open_pmc_full_text_at_screening": 32,
        "excluded_additional_pmc_record_without_accessible_full_text": 1,
        "additional_full_text_exclusion_pmid": EMBARGO_PMID,
        "additional_full_text_exclusion_reason": "PMC12889220 is under embargo until 2027-01-09; only citation/abstract access, no PMC full text or PDF.",
        "excluded_published_correction": 1,
        "research_articles_included": 56,
        "correction_pmid": CORRECTION_PMID,
        "corrected_article_pmid": ORIGINAL_PMID,
        "correction_pubmed_type": "Published Erratum"
    },
    "n_papers": 56,
    "year_counts": dict(sorted(years.items())),
    "automatic_component_counts": freq,
    "automatic_component_percentages": {k: round(100 * v / 56, 1) for k, v in freq.items()},
    "papers": research
}
(ROOT / "survey_results_v13.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

# Preserve every PMC-accessible record in S1, adding an explicit inclusion ledger.
src = ROOT / "supplement_table_s1_survey_records.csv"
out = ROOT / "supplement_table_s1_survey_records_v13.csv"
with src.open(encoding="utf-8-sig", newline="") as f:
    rows = list(csv.DictReader(f))
    fields = list(rows[0].keys())
insert_at = fields.index("n_components")
fields[insert_at:insert_at] = ["record_type", "included_in_survey", "exclusion_reason"]
for row in rows:
    is_correction = row["pmid"] == CORRECTION_PMID
    is_embargo = row["pmid"] == EMBARGO_PMID
    row["record_type"] = "published_correction" if is_correction else "research_article"
    row["included_in_survey"] = "False" if (is_correction or is_embargo) else "True"
    if is_correction:
        row["exclusion_reason"] = (
            f"Published Erratum of PMID {ORIGINAL_PMID}; retained in the screening ledger, "
            "excluded from the 56-research-article denominator."
        )
    elif is_embargo:
        row["exclusion_reason"] = (
            "PMC12889220 is under embargo until 2027-01-09; no accessible PMC full text or PDF. "
            "Retained in the screening ledger and excluded from the full-text denominator."
        )
    else:
        row["exclusion_reason"] = ""
with out.open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

print("research articles:", len(research))
print("year counts:", dict(sorted(years.items())))
print("correction excluded:", CORRECTION_PMID, "corrects", ORIGINAL_PMID)
print("AUC records unchanged:", sum(bool(p["auc_values"]) for p in research),
      "papers /", sum(len(p["auc_values"]) for p in research), "values")
print("written:", ROOT / "survey_results_v13.json")
print("written:", out)
