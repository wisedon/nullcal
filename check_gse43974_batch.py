#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reproduce and correct the GSE43974 donor-type/chip association check.

The legacy donor-level Pearson chi-square result assigned each donor to the
chip of that donor's first sample. This script exposes that rule, reproduces
its sparse contingency table, and replaces asymptotic inference with donor-
label permutation while preserving every donor's complete sample/chip pattern.

Three explicitly defined weightings are reported together:
  sample:       each sample row contributes one unit;
  donor_chip:   each distinct donor-chip record contributes one unit;
  equal_donor:  a donor on k chips contributes 1/k to each, total weight one.

The test statistic is a Pearson-type discrepancy T. Its permutation null,
not a chi-square distribution, is used for inference. All three p-values are
exploratory and unadjusted; preserving donor structure does not itself prove
label exchangeability.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "grid" / "GSE43974"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def parse_sample_metadata(path: Path) -> pd.DataFrame:
    fields: dict[str, list[list[str]]] = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                fields.setdefault(parts[0], []).append(
                    [v.strip('"') for v in parts[1:]]
                )
    required = ["!Sample_title", "!Sample_geo_accession", "!Sample_description"]
    missing = [k for k in required if k not in fields]
    if missing:
        raise ValueError(f"Missing GEO metadata fields: {missing}")
    n = len(fields["!Sample_title"][0])
    if any(len(fields[k][0]) != n for k in required):
        raise ValueError("GEO metadata fields have inconsistent sample counts")
    descriptions = fields["!Sample_description"][0]
    if any(not re.fullmatch(r"(\d+)_([A-Z]+)", x) for x in descriptions):
        raise ValueError("Unexpected Sample_description; expected chipArray format")
    return pd.DataFrame({
        "sample": fields["!Sample_title"][0],
        "gsm_id": fields["!Sample_geo_accession"][0],
        "array_description": descriptions,
        "chip": [x.split("_")[0] for x in descriptions],
        "array_position": [x.split("_")[1] for x in descriptions],
    })


def pearson_statistic(labels: np.ndarray, weights: np.ndarray) -> float:
    """Pearson-type T for weighted living/deceased counts across chips."""
    living = labels @ weights
    chip_total = weights.sum(axis=0)
    total = float(weights.sum())
    living_total = float(living.sum())
    expected_living = chip_total * living_total / total
    expected_deceased = chip_total * (total - living_total) / total
    deceased = chip_total - living
    return float(np.sum(
        (living - expected_living) ** 2 / expected_living
        + (deceased - expected_deceased) ** 2 / expected_deceased
    ))


def legacy_table(rows: pd.DataFrame, warning: str) -> dict:
    table = pd.crosstab(rows["chip"], rows["label"])
    chi2, p, dof, expected = chi2_contingency(table)
    return {
        "n_rows": int(table.to_numpy().sum()),
        "n_chips": int(table.shape[0]),
        "chi2": float(chi2),
        "p_asymptotic": float(p),
        "dof": int(dof),
        "expected_min": float(expected.min()),
        "expected_lt_1": int((expected < 1).sum()),
        "expected_lt_5": int((expected < 5).sum()),
        "expected_cells": int(expected.size),
        "warning": warning,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--permutations", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=20261114)
    args = parser.parse_args()
    if args.permutations < 1000:
        raise ValueError("Use at least 1000 permutations for the archived check")

    matrix_path = DATA / "series_matrix.txt.gz"
    labels_path = DATA / "labels.csv"
    metadata = parse_sample_metadata(matrix_path)
    labels = pd.read_csv(labels_path)
    required = {"sample", "label", "group"}
    if not required.issubset(labels.columns):
        raise ValueError(f"labels.csv must contain {sorted(required)}")
    rows = labels.merge(metadata, on="sample", how="left", validate="one_to_one")
    if rows[["gsm_id", "chip"]].isna().any().any():
        raise ValueError("Unmapped samples remain after joining labels to GEO metadata")
    if set(rows["label"]) != {"living", "deceased"}:
        raise ValueError("Unexpected donor labels")
    if rows.groupby("group")["label"].nunique().max() != 1:
        raise ValueError("A donor has inconsistent labels")

    rows.insert(0, "sample_order", np.arange(1, len(rows) + 1))
    rows["timepoint"] = rows["sample"].str.extract(r"_T(\d+)_", expand=False)
    if rows["timepoint"].isna().any():
        raise ValueError("Could not parse biopsy timepoint from sample title")
    counts = rows.groupby("group").agg(
        n_samples=("sample", "size"), n_chips=("chip", "nunique")
    )
    rows["n_samples_for_donor"] = rows["group"].map(counts["n_samples"])
    rows["n_chips_for_donor"] = rows["group"].map(counts["n_chips"])

    # Frozen structural assertions prevent silent analysis of a different table.
    assert len(rows) == 554
    assert rows["group"].nunique() == 211
    assert rows["chip"].nunique() == 54
    assert rows.drop_duplicates("group")["label"].value_counts().to_dict() == {
        "deceased": 174, "living": 37
    }

    donors = sorted(rows["group"].unique())
    chips = sorted(rows["chip"].unique())
    donor_index = {g: i for i, g in enumerate(donors)}
    chip_index = {c: i for i, c in enumerate(chips)}
    donor_rows = rows.drop_duplicates("group").set_index("group").loc[donors]
    y = (donor_rows["label"].to_numpy() == "living").astype(np.int8)
    pairs = rows.drop_duplicates(["group", "chip"])

    weights = {}
    for mode, source in (("sample", rows), ("donor_chip", pairs), ("equal_donor", pairs)):
        w = np.zeros((len(donors), len(chips)), dtype=float)
        for rec in source.itertuples():
            w[donor_index[rec.group], chip_index[rec.chip]] += 1.0
        if mode == "equal_donor":
            w /= w.sum(axis=1, keepdims=True)
        weights[mode] = w
    assert np.isclose(weights["sample"].sum(), 554)
    assert np.isclose(weights["donor_chip"].sum(), 491)
    assert np.isclose(weights["equal_donor"].sum(), 211)

    observed = {mode: pearson_statistic(y, w) for mode, w in weights.items()}
    rng = np.random.default_rng(args.seed)
    null = {mode: np.empty(args.permutations) for mode in weights}
    for i in range(args.permutations):
        yp = rng.permutation(y)
        for mode, w in weights.items():
            null[mode][i] = pearson_statistic(yp, w)
    permutation = {
        mode: {
            "observed_T": observed[mode],
            "p": float((1 + np.sum(values >= observed[mode] - 1e-12)) / (args.permutations + 1)),
            "n_ge_observed": int(np.sum(values >= observed[mode] - 1e-12)),
            "null_median": float(np.median(values)),
            "null_q95": float(np.quantile(values, 0.95)),
            "null_max": float(values.max()),
            "total_weight": float(weights[mode].sum()),
        }
        for mode, values in null.items()
    }

    legacy_donor_first = legacy_table(
        rows.drop_duplicates("group", keep="first"),
        "Each donor occurs once, but chip assignment depends on file order and discards other chip memberships; the table is extremely sparse. Asymptotic p retained only for audit.",
    )
    legacy_sample = legacy_table(
        rows,
        "Sample rows within donors are dependent and the table is sparse. Asymptotic p retained only for audit.",
    )
    legacy_donor_chip = legacy_table(
        pairs,
        "Distinct donor-chip records within donors are dependent and the table is sparse. Asymptotic p retained only for audit.",
    )
    original_path = ROOT / "grid" / "GSE43974_batch_check.json"
    original = json.loads(original_path.read_text(encoding="utf-8"))
    assert np.isclose(legacy_donor_first["chi2"], original["donor_level_chi2"])
    assert np.isclose(legacy_donor_first["p_asymptotic"], original["donor_level_p"])
    assert np.isclose(legacy_sample["p_asymptotic"], original["sample_level_chi2_p"])

    mapping_columns = [
        "sample_order", "gsm_id", "sample", "group", "label", "timepoint",
        "array_description", "chip", "array_position",
        "n_samples_for_donor", "n_chips_for_donor",
    ]
    rows[mapping_columns].to_csv(
        ROOT / "supplement_table_s5_gse43974_donor_sample_chip.csv", index=False
    )

    chip_rows = []
    for chip in chips:
        r = rows[rows["chip"] == chip]
        p = pairs[pairs["chip"] == chip]
        donor_ids = sorted(p["group"].unique())
        eq = weights["equal_donor"][[donor_index[g] for g in donor_ids], chip_index[chip]]
        eq_labels = y[[donor_index[g] for g in donor_ids]]
        total_equal = float(eq.sum())
        living_equal = float((eq * eq_labels).sum())
        chip_rows.append({
            "chip": chip,
            "n_samples": len(r),
            "n_living_samples": int((r["label"] == "living").sum()),
            "n_deceased_samples": int((r["label"] == "deceased").sum()),
            "n_donor_chip_records": len(p),
            "n_living_donor_chip_records": int((p["label"] == "living").sum()),
            "n_deceased_donor_chip_records": int((p["label"] == "deceased").sum()),
            "equal_donor_total_weight": total_equal,
            "equal_donor_living_weight": living_equal,
            "equal_donor_deceased_weight": total_equal - living_equal,
            "expected_living_equal_donor_weight": total_equal * float(y.sum()) / len(y),
            "expected_deceased_equal_donor_weight": total_equal * float((1 - y).sum()) / len(y),
        })
    pd.DataFrame(chip_rows).to_csv(
        ROOT / "supplement_table_s6_gse43974_chip_counts.csv", index=False
    )

    null_out = pd.DataFrame({"permutation": np.arange(args.permutations)})
    for mode in weights:
        null_out[f"T_{mode}"] = null[mode]
    null_out.to_csv(
        ROOT / "grid" / "GSE43974_batch_permutation_null_v2.csv.gz",
        index=False, compression="gzip"
    )

    out = {
        "dataset": "GSE43974",
        "analysis_version": "batch check v2; supersedes asymptotic inference in v1",
        "inputs": {
            "series_matrix": str(matrix_path.relative_to(ROOT)),
            "series_matrix_sha256": sha256(matrix_path),
            "labels": str(labels_path.relative_to(ROOT)),
            "labels_sha256": sha256(labels_path),
        },
        "structure": {
            "n_samples": len(rows),
            "n_donors": len(donors),
            "n_chips": len(chips),
            "n_donor_chip_records": len(pairs),
            "donors_on_multiple_chips": int((counts["n_chips"] > 1).sum()),
            "chips_per_donor_distribution": {
                str(int(k)): int(v) for k, v in counts["n_chips"].value_counts().sort_index().items()
            },
            "living_donors": int(y.sum()),
            "deceased_donors": int((1 - y).sum()),
        },
        "legacy_reproduction": {
            "donor_first_sample_chip": legacy_donor_first,
            "sample_rows": legacy_sample,
            "distinct_donor_chip_records": legacy_donor_chip,
            "donor_first_rule": "First row in labels.csv sample order for each donor; 178/211 donors actually occur on multiple chips.",
        },
        "replacement_permutation_check": {
            "seed": args.seed,
            "permutations": args.permutations,
            "p_formula": "(1 + #{null >= observed}) / (R + 1)",
            "exchangeability_assumption": "Under the null of no donor-type/chip association, donor labels were assumed exchangeable across donors for this exploratory diagnostic; no random treatment assignment was assumed. No additional stratification was introduced post hoc.",
            "structure_preserved": "Each donor retains its complete samples, chip memberships, and number of chips; only donor labels are permuted. The same permuted labels are used for all three weightings. This preserves multi-chip structure but does not itself establish exchangeability.",
            "statistic": "Pearson-type discrepancy T computed from weighted living/deceased counts by chip, with margins recomputed for every permutation; no chi-square distribution or degrees of freedom are used.",
            "weightings": {
                "equal_donor": "Distinct donor-chip membership weighted 1/k for a donor on k chips; each donor has total weight 1.",
                "donor_chip": "Each distinct donor-chip record has weight 1; donors on more chips contribute more.",
                "sample": "Each sample row has weight 1; donors with more samples contribute more.",
            },
            "results": permutation,
            "interpretation": "All three p-values are exploratory and unadjusted. Equal-donor weighting showed evidence of an association, but the strength of evidence varied across weighting definitions. Chip-associated structure cannot be excluded; the observed GSE43974 contrast cannot be attributed to donor biology independently of chip structure.",
        },
        "outputs": [
            "supplement_table_s5_gse43974_donor_sample_chip.csv",
            "supplement_table_s6_gse43974_chip_counts.csv",
            "grid/GSE43974_batch_permutation_null_v2.csv.gz",
        ],
        "main_calibration_changed": False,
    }
    output_path = ROOT / "grid" / "GSE43974_batch_check_v2.json"
    output_path.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({
        "multi_chip_donors": out["structure"]["donors_on_multiple_chips"],
        "legacy_donor_first": legacy_donor_first,
        "permutation": permutation,
        "output": str(output_path),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
