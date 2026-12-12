#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Add a per-paper AUC extraction audit to Supplementary Table S1.

The frozen literature overlay remains the original 56 automatically extracted
body-text values. Manual audit findings are recorded separately and are not
retroactively added to that frozen set.
"""
import csv
import os
import shutil

ROOT = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(ROOT, "supplement_table_s1_survey_records.csv")
BACKUP = os.path.join(ROOT, "supplement_table_s1_survey_records_v8_backup.csv")

# PMID: (status, audit note). Categories are based on PMC full-text checks on
# 2026-11-11. Exact values listed here were not added to the frozen overlay.
AUDIT = {
    "42745923": ("inequality_or_range_only", "Body text reports AUC > 70%; no exact numeric AUC extracted."),
    "42712911": ("inequality_or_range_only", "Body text reports AUC values above 0.7; no exact numeric AUC extracted."),
    "42238567": ("no_exact_numeric_value_found", "ROC/AUC mentioned; no exact numeric AUC found in abstract or body text."),
    "41808326": ("exact_body_value_missed_by_regex", "Body text reports AUC = 1.000 for each gene; original regex did not accept 1.xxx values."),
    "41535570": ("inequality_or_range_only", "Body text reports AUC > 0.9 and ranges; no exact numeric AUC extracted."),
    "41205031": ("abstract_only_exact_value", "Abstract reports AUC = 0.93; no exact numeric AUC found in body text."),
    "40692585": ("exact_body_value_missed_by_regex", "Body text reports 0.997, 0.958, 0.798, and 0.708 in an enumerated gene list missed by the original regex."),
    "40510362": ("exact_body_value_missed_by_regex", "Body text reports five biomarker AUCs (0.938, 0.875, 0.969, 0.875, 0.969), the discovery five-gene panel AUC = 1, and two distinct validation-cohort four-gene panel AUCs = 1 (GSE108940/GSE160516); repeated descriptions deduplicated."),
    "40160318": ("exact_body_value_missed_by_regex", "Body text reports average AUC = 0.955; wording exceeded the original regex proximity window."),
    "39902039": ("inequality_or_range_only", "Body text reports AUC values greater than 0.9; no exact numeric AUC extracted."),
    "39798044": ("inequality_or_range_only", "Body text reports AUC > 0.9 and interpretive ranges; no exact numeric AUC extracted."),
}


def main():
    if not os.path.exists(BACKUP):
        shutil.copy2(PATH, BACKUP)
    with open(PATH, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fields = list(reader.fieldnames or [])
    for name in ("auc_extraction_status", "auc_audit_note"):
        if name not in fields:
            fields.append(name)

    missing = [r for r in rows if "ROC/AUC" in r["components"] and not r["auc_values"].strip()]
    assert len(missing) == 11, len(missing)
    assert {r["pmid"] for r in missing} == set(AUDIT)

    for row in rows:
        pmid = row["pmid"]
        if pmid in AUDIT:
            row["auc_extraction_status"], row["auc_audit_note"] = AUDIT[pmid]
        elif row["auc_values"].strip():
            row["auc_extraction_status"] = "included_frozen_body_text_auto"
            row["auc_audit_note"] = "Exact numeric body-text value(s) in the frozen 56-value automated-extraction set."
        else:
            row["auc_extraction_status"] = "not_applicable_no_roc_auc_detected"
            row["auc_audit_note"] = "No ROC/AUC component detected by the survey extraction."

    with open(PATH, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    counts = {}
    for row in missing:
        status = row["auc_extraction_status"]
        counts[status] = counts.get(status, 0) + 1
    print("audited_missing=", len(missing), counts)
    print("backup=", BACKUP)


if __name__ == "__main__":
    main()
