#!/usr/bin/env python3
"""Create one auditable numerical summary from validated paired-OOF archives."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paired_oof_common_seed_v2"
MAIN = {
    "GSE12720": "null_GSE12720_paired_oof_1000.json",
    "GSE15480": "null_GSE15480_paired_oof_1000.json",
    "Design B": "null_cal_B_iri_paired_oof_1000.json",
    "Design A": "null_cal_A_time_paired_oof_1000.json",
    "GSE43974": "null_GSE43974_paired_oof_1000.json",
}
EXTRA = {
    "GSE43974_donor": "null_GSE43974_donor_auc_paired_oof_1000.json",
    "GSE43974_T3": "null_GSE43974_T3_paired_oof_1000.json",
}


def load(name):
    with open(OUT / name, encoding="utf-8") as f:
        return json.load(f)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def diagnostics(d, prefix=""):
    variants = d[f"null_{prefix}variants"]
    perms = d[f"null_{prefix}permutation_diagnostics"]
    folds = d[f"null_{prefix}fold_diagnostics"]
    return {
        "invalid_configuration_rows": sum(not r["valid"] for r in variants),
        "incomplete_oof_configuration_rows": sum(not r["oof_complete"] for r in variants),
        "invalid_permutations": sum(not r["best_valid"] for r in perms),
        "min_valid_configurations": min(r["n_valid_configs"] for r in perms),
        "single_class_test_folds": sum(
            r["test_n_class0"] == 0 or r["test_n_class1"] == 0 for r in folds),
        "skipped_training_folds": sum(r["status"] != "fitted" for r in folds),
        "monotonicity_violations": sum(
            r["best_raw"] is not None and r["best_flip"] is not None
            and r["best_flip"] + 1e-12 < r["best_raw"] for r in perms),
    }


def main_row(d):
    row = {}
    for direction in ("flip", "raw"):
        row[direction] = {
            "null_best_median": d[f"null_best_median_{direction}"],
            "null_best_q95": d[f"null_best_q95_{direction}"],
            "obs_best_leaky": d[f"obs_best_leaky_{direction}"],
            "b": d[f"b_best_of_variants_{direction}"],
            "n_valid": d[f"n_valid_best_{direction}"],
            "p": d[f"p_best_of_variants_{direction}"],
        }
    if "null_nested_variants" in d:
        row["nested"] = {
            "single_median": d["null_nested_single_median_flip"],
            "best_median": d["null_nested_best_median_flip"],
            "best_q95": d["null_nested_best_q95_flip"],
            "obs_best": d["obs_best_nested_flip"],
            "b": d["b_nested_best_of_variants_flip"],
            "p": d["p_nested_best_of_variants_flip"],
        }
    row["diagnostics"] = diagnostics(d)
    if "null_nested_variants" in d:
        row["nested_diagnostics"] = diagnostics(d, "nested_")
    return row


def main():
    data = {name: load(filename) for name, filename in MAIN.items()}
    extra = {name: load(filename) for name, filename in EXTRA.items()}
    summary = {"protocol_version": "paired-oof-common-seed-v2", "main": {}, "extra": {},
               "table4": {}, "subsampling": {}, "direction_diagnostic": {}}
    for name, d in data.items():
        summary["main"][name] = main_row(d)
    for name, d in extra.items():
        summary["extra"][name] = main_row(d)
    for tag in ("A", "B"):
        d = data[f"Design {tag}"]
        floor = d["null_nested_single_median_flip"]
        search = d["null_nested_best_median_flip"]
        leaky = d["null_best_median_flip"]
        summary["table4"][tag] = {
            "fold_nested_single": floor,
            "fold_nested_grid": search,
            "leaky_grid": leaky,
            "variant_search_delta": search - floor,
            "protocol_contrast_delta": leaky - search,
            "interpretation": "Protocol contrast includes both supervised-selection location and scaling-estimation location",
        }
    for n in (60, 100, 150, 200, 300, 400):
        rows = []
        for tag in [f"sub{n}"] + [f"sub{n}_s{s}" for s in (2, 3, 4, 5)]:
            filename = f"null_GSE43974_{tag}_paired_oof.json"
            d = load(filename)
            rows.append({"tag": tag, "n_samples": d["n_samples"],
                         "null_best_median": d["null_best_median_flip"],
                         "null_best_q95": d["null_best_q95_flip"],
                         "diagnostics": diagnostics(d)})
        summary["subsampling"][str(n)] = rows
    for tag in ("A", "B"):
        d = json.load(open(OUT / f"diag_flip_{tag}_paired_oof.json", encoding="utf-8"))
        raw, flip = d["noflip_values"], d["flip_values"]
        assert len(raw) == len(flip) == 200
        assert all(abs(f - max(r, 1 - r)) <= 1e-12 for r, f in zip(raw, flip))
        assert all(p["oof_coverage"] == 1.0 and p["valid"] for p in d["permutation_diagnostics"])
        summary["direction_diagnostic"][tag] = {
            "fixed_median": d["nested_single_noflip_median"],
            "fixed_mean": d["nested_single_noflip_mean"],
            "fixed_sd": d["nested_single_noflip_sd"],
            "flip_median": d["nested_single_flip_median"],
            "flip_q95": d["nested_single_flip_q95"],
            "median_offset_above_0_5": d["flip_offset_observed"],
            "mean_abs_deviation": d["noflip_abs_dev_mean"],
        }
    all_diag = []
    for section in (summary["main"], summary["extra"]):
        for row in section.values():
            all_diag.append(row["diagnostics"])
            if "nested_diagnostics" in row:
                all_diag.append(row["nested_diagnostics"])
    for rows in summary["subsampling"].values():
        all_diag.extend(r["diagnostics"] for r in rows)
    summary["qc"] = {
        "monotonicity_violations": sum(x["monotonicity_violations"] for x in all_diag),
        "invalid_configuration_rows": sum(x["invalid_configuration_rows"] for x in all_diag),
        "incomplete_oof_configuration_rows": sum(x["incomplete_oof_configuration_rows"] for x in all_diag),
        "invalid_permutations": sum(x["invalid_permutations"] for x in all_diag),
        "single_class_test_folds": sum(x["single_class_test_folds"] for x in all_diag),
        "skipped_training_folds": sum(x["skipped_training_folds"] for x in all_diag),
        "requires_legacy_coverage_sensitivity": any(x["incomplete_oof_configuration_rows"] for x in all_diag),
        "pipeline_hashes": sorted({d["runtime"]["pipeline_sha256"] for d in list(data.values()) + list(extra.values())}),
    }
    summary["files"] = {p.name: sha256(p) for p in sorted(OUT.glob("*.json"))
                        if p.name.startswith("null_") and p.name.endswith(".json")
                        and not p.name.endswith("_validation.json")}
    with open(OUT / "results_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print(json.dumps(summary["qc"], ensure_ascii=False, indent=2))
    print(f"WROTE {OUT / 'results_summary.json'}")


if __name__ == "__main__":
    main()
