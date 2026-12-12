#!/usr/bin/env python3
"""Combine the four full-text audit batches and apply the documented QC review."""
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXCLUDED = {"42768314", "41512179"}
COMPONENTS = ["limma", "LASSO", "SVM_RFE", "cross_validation_any", "external_validation_model"]
AUTO_KEYS = {
    "limma": "limma",
    "LASSO": "LASSO",
    "SVM_RFE": "SVM-RFE",
    "cross_validation_any": "交叉验证",
    "external_validation_model": "外部验证",
}
TABLE_NAMES = {
    "limma": "limma",
    "LASSO": "LASSO",
    "SVM_RFE": "SVM-RFE",
    "cross_validation_any": "交叉验证",
    "external_validation_model": "外部验证",
}

rows = []
for i in range(1, 5):
    rows.extend(json.loads((ROOT / f"component_audit_batch{i}.json").read_text(encoding="utf-8")))
rows = [r for r in rows if r["pmid"] not in EXCLUDED]
survey = json.loads((ROOT / "survey_results_v13.json").read_text(encoding="utf-8"))
assert len(rows) == survey["n_papers"] == 56
assert {r["pmid"] for r in rows} == {p["pmid"] for p in survey["papers"]}
by_pmid = {r["pmid"]: r for r in rows}

qc = json.loads((ROOT / "component_audit_qc.json").read_text(encoding="utf-8"))
qc_reviewed_pmids = set(qc["checked_pmids"])
qc_amended_pmids = set()
assert len(qc_reviewed_pmids) == 22
for item in qc["disagreements"]:
    r = by_pmid[item["pmid"]]
    component = item["component"]
    assert r["manual"][component] == item["original_manual"]
    r["manual"][component] = item["qc_manual"]
    r["evidence"][component] = {
        "section": item["section"],
        "quote": item["short_quote"],
        "reason": "QC amendment: " + item["reason"],
    }
    qc_amended_pmids.add(item["pmid"])
for item in qc["final_cv_disagreements"]:
    r = by_pmid[item["pmid"]]
    assert r["cross_validation_final_evaluation"] == item["original_manual"]
    r["cross_validation_final_evaluation"] = item["qc_manual"]
    r["final_cv_qc_evidence"] = {
        "section": item["section"], "quote": item["short_quote"], "reason": item["reason"]
    }
    qc_amended_pmids.add(item["pmid"])
assert len(qc_amended_pmids) == 5

# "expression_only" is mutually exclusive with accepted external model validation.
for r in rows:
    if r["manual"]["external_validation_model"]:
        r["expression_only_validation"] = False

summary = {"n_papers": 56, "codebook_version": "1.1", "components": {}}
for c in COMPONENTS:
    auto_values = []
    for r in rows:
        # Normalize the original survey flag, independent of agent-specific key naming.
        auto = r["automatic"].get(c, r["automatic"].get(AUTO_KEYS[c]))
        assert isinstance(auto, bool), (r["pmid"], c, r["automatic"])
        auto_values.append(auto)
        r["changed_components"] = [
            k for k in COMPONENTS
            if r["automatic"].get(k, r["automatic"].get(AUTO_KEYS[k])) != r["manual"][k]
        ]
        r["qc_reviewed"] = r["pmid"] in qc_reviewed_pmids
        r["qc_amended"] = r["pmid"] in qc_amended_pmids
    manual_values = [r["manual"][c] for r in rows]
    directions = Counter(
        ("false_to_true" if (not a and m) else "true_to_false")
        for a, m in zip(auto_values, manual_values) if a != m
    )
    summary["components"][c] = {
        "automatic_n": sum(auto_values),
        "automatic_percent": round(100 * sum(auto_values) / 56, 1),
        "manual_n": sum(manual_values),
        "manual_percent": round(100 * sum(manual_values) / 56, 1),
        "changes": dict(directions),
        "total_changes": sum(directions.values()),
    }
summary["cross_validation_final_evaluation"] = {
    "true": sum(r["cross_validation_final_evaluation"] is True for r in rows),
    "false_after_cv_used_for_other_stages": sum(r["cross_validation_final_evaluation"] is False for r in rows),
    "not_applicable_no_cv_detected": sum(r["cross_validation_final_evaluation"] is None for r in rows),
}
summary["expression_only_validation_n"] = sum(bool(r["expression_only_validation"]) for r in rows)
summary["records_with_any_component_change"] = sum(bool(r["changed_components"]) for r in rows)
summary["total_component_flag_changes"] = sum(len(r["changed_components"]) for r in rows)
summary["qc"] = {
    "checked_pmids": qc["checked_pmids"],
    "external_validation_amendments": len(qc["disagreements"]),
    "final_cv_amendments": len(qc["final_cv_disagreements"]),
}

(ROOT / "component_audit_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
(ROOT / "component_audit_records_v13.json").write_text(
    json.dumps(rows, ensure_ascii=False, indent=2), encoding="utf-8")

fields = ["pmid", "pmcid", "title"]
for c in COMPONENTS:
    fields += [f"auto_{c}", f"manual_{c}", f"evidence_section_{c}",
               f"evidence_quote_{c}", f"reason_{c}"]
fields += ["cross_validation_final_evaluation", "final_cv_qc_evidence",
           "expression_only_validation", "changed_components", "qc_reviewed", "qc_amended", "auditor"]
with (ROOT / "component_audit_records_v13.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for r in rows:
        out = {k: r[k] for k in ["pmid", "pmcid", "title", "cross_validation_final_evaluation",
                                  "expression_only_validation", "auditor"]}
        out["changed_components"] = ";".join(r["changed_components"])
        out["qc_reviewed"] = r["qc_reviewed"]
        out["qc_amended"] = r["qc_amended"]
        out["final_cv_qc_evidence"] = json.dumps(r.get("final_cv_qc_evidence", ""), ensure_ascii=False)
        for c in COMPONENTS:
            out[f"auto_{c}"] = r["automatic"].get(c, r["automatic"].get(AUTO_KEYS[c]))
            out[f"manual_{c}"] = r["manual"][c]
            ev = r["evidence"][c]
            out[f"evidence_section_{c}"] = ev.get("section", "")
            out[f"evidence_quote_{c}"] = ev.get("quote", "")
            out[f"reason_{c}"] = ev.get("reason", "")
        w.writerow(out)

# Full Table 2 source: five manually audited components plus the other frozen regex flags.
paper_by_pmid = {p["pmid"]: p for p in survey["papers"]}
with (ROOT / "survey_component_frequencies_v13.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["component", "n", "percent", "source"])
    w.writeheader()
    for name in survey["automatic_component_counts"]:
        if name in TABLE_NAMES.values():
            c = next(k for k, v in TABLE_NAMES.items() if v == name)
            n = summary["components"][c]["manual_n"]
            source = "manual_full_text_audit_v1.1_with_QC"
        else:
            n = survey["automatic_component_counts"][name]
            source = "frozen_automatic_regex"
        w.writerow({"component": name, "n": n, "percent": round(100 * n / 56, 1), "source": source})

print(json.dumps(summary, ensure_ascii=False, indent=2))
print("written component_audit_records_v13.csv/.json, component_audit_summary.json, survey_component_frequencies_v13.csv")
