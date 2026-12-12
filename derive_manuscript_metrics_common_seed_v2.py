#!/usr/bin/env python3
"""Derive every manuscript-facing numerical summary from common-seed-v2 archives."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paired_oof_common_seed_v2"
MAIN_FILES = {
    "GSE12720": "null_GSE12720_paired_oof_1000.json",
    "GSE15480": "null_GSE15480_paired_oof_1000.json",
    "B": "null_cal_B_iri_paired_oof_1000.json",
    "A": "null_cal_A_time_paired_oof_1000.json",
    "GSE43974": "null_GSE43974_paired_oof_1000.json",
}


def load(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def finite(values):
    return np.asarray([v for v in values if v is not None], dtype=float)


def p_summary(d, prefix=""):
    return {
        "median": d[f"null_{prefix}best_median_flip"],
        "q95": d[f"null_{prefix}best_q95_flip"],
        "observed": d[f"obs_best_{'leaky' if not prefix else 'nested'}_flip"],
        "b": d[f"b_{prefix}best_of_variants_flip"],
        "p": d[f"p_{prefix}best_of_variants_flip"],
    }


def main():
    data = {tag: load(OUT / name) for tag, name in MAIN_FILES.items()}
    donor = load(OUT / "null_GSE43974_donor_auc_paired_oof_1000.json")
    t3 = load(OUT / "null_GSE43974_T3_paired_oof_1000.json")
    result = {
        "protocol_version": "paired-oof-common-seed-v2",
        "main": {},
        "table4": {},
        "direction_single_reference_1000": {},
        "subsampling": {},
        "sensitivity": {"donor": p_summary(donor), "T3": p_summary(t3)},
    }
    for tag, d in data.items():
        variants = d["null_variants"]
        raw = finite(d["null_best_raw_all"])
        flip = finite(d["null_best_flip_all"])
        row = {
            "n_samples": d["n_samples"],
            "full_sample_flip": p_summary(d),
            "full_sample_raw": {
                "median": d["null_best_median_raw"], "q95": d["null_best_q95_raw"],
                "observed": d["obs_best_leaky_raw"], "b": d["b_best_of_variants_raw"],
                "p": d["p_best_of_variants_raw"],
            },
            "full_sample_single_median_flip": d["null_single_median_flip"],
            "full_sample_single_raw_equals_flip_permutations": int(np.sum(np.isclose(
                finite(d["null_single_raw_all"]), finite(d["null_single_flip_all"]), rtol=0, atol=1e-12))),
            "raw_grid_equals_flip_grid_permutations": int(np.sum(np.isclose(raw, flip, rtol=0, atol=1e-12))),
            "raw_auc_below_0_5_variant_evaluations": sum(
                r["valid"] and r["auc_raw"] < 0.5 for r in variants),
            "variant_evaluation_count": len(variants),
            "boundary_grid_max_equals_1": int(np.sum(np.isclose(flip, 1.0, rtol=0, atol=1e-12))),
            "first_200_vs_1000_median_absolute_difference": abs(float(np.median(flip[:200])) - float(np.median(flip))),
        }
        if "null_nested_variants" in d:
            nraw = finite(d["null_nested_best_raw_all"])
            nflip = finite(d["null_nested_best_flip_all"])
            row["nested_flip"] = p_summary(d, "nested_")
            row["nested_raw"] = {
                "median": d["null_nested_best_median_raw"], "q95": d["null_nested_best_q95_raw"],
                "observed": d["obs_best_nested_raw"], "b": d["b_nested_best_of_variants_raw"],
                "p": d["p_nested_best_of_variants_raw"],
            }
            row["nested_flip_minus_raw"] = {
                "median_difference": d["null_nested_best_median_flip"] - d["null_nested_best_median_raw"],
                "changed_permutations": int(np.sum(~np.isclose(nraw, nflip, rtol=0, atol=1e-12))),
                "max_absolute_difference": float(np.max(np.abs(nflip - nraw))),
                "mean_absolute_difference": float(np.mean(np.abs(nflip - nraw))),
            }
            single_raw = finite(d["null_nested_single_raw_all"])
            single_flip = finite(d["null_nested_single_flip_all"])
            result["direction_single_reference_1000"][tag] = {
                "fixed_median": float(np.median(single_raw)),
                "fixed_mean": float(np.mean(single_raw)),
                "fixed_sd": float(np.std(single_raw, ddof=1)),
                "flip_median": float(np.median(single_flip)),
                "flip_q95": float(np.quantile(single_flip, 0.95)),
                "median_offset_above_0_5": float(np.median(single_flip) - 0.5),
            }
        result["main"][tag] = row
    for tag in ("A", "B"):
        d = data[tag]
        floor = d["null_nested_single_median_flip"]
        search = d["null_nested_best_median_flip"]
        leaky_single = d["null_single_median_flip"]
        leaky_grid = d["null_best_median_flip"]
        result["table4"][tag] = {
            "fold_nested_single": floor,
            "fold_nested_grid": search,
            "full_sample_single": leaky_single,
            "full_sample_grid": leaky_grid,
            "D2_variant_search_nested": search - floor,
            "D1_protocol_contrast_grid": leaky_grid - search,
            "protocol_contrast_single": leaky_single - floor,
            "search_effect_full_sample": leaky_grid - leaky_single,
            "interaction": (leaky_grid - leaky_single) - (search - floor),
        }
    per_draw_output = []
    for n in (60, 100, 150, 200, 300, 400):
        rows = []
        for draw, tag in enumerate([f"sub{n}"] + [f"sub{n}_s{s}" for s in (2, 3, 4, 5)]):
            d = load(OUT / f"null_GSE43974_{tag}_paired_oof.json")
            values = finite(d["null_best_flip_all"])
            labels = pd.read_csv(ROOT / "grid" / f"GSE43974_{tag}" / "labels.csv")
            living = labels.loc[labels["label"].astype(str).str.lower() == "living", "group"].nunique()
            rng = np.random.default_rng(20261205 + n + draw)
            boot = np.median(rng.choice(values, size=(2000, len(values)), replace=True), axis=1)
            rows.append({
                "tag": tag, "n_samples": d["n_samples"], "donors": labels["group"].nunique(),
                "living_donors": int(living), "null_median": float(np.median(values)),
                "mc_se_of_median": float(np.std(boot, ddof=1)),
                "single_class_test_folds": sum(
                    r["test_n_class0"] == 0 or r["test_n_class1"] == 0
                    for r in d["null_fold_diagnostics"]),
                "skipped_training_folds": sum(r["status"] != "fitted" for r in d["null_fold_diagnostics"]),
                "valid_configurations_min": min(r["n_valid_configs"] for r in d["null_permutation_diagnostics"]),
            })
            per_draw_output.append({
                "target_stratum": n, "draw_seed": 7 if draw == 0 else draw + 1,
                "source_file": f"paired_oof_common_seed_v2/null_GSE43974_{tag}_paired_oof.json",
                "n_samples": d["n_samples"], "n_donors": int(labels["group"].nunique()),
                "n_positive_samples": int((labels["label"].astype(str).str.lower() == "living").sum()),
                "permutations": d["n_perm"], "observed_grid_max_auc": d["obs_best_leaky_flip"],
                "null_grid_max_median": d["null_best_median_flip"],
                "null_grid_max_q95": d["null_best_q95_flip"],
                "null_grid_max_max": d["null_best_max_flip"],
                "null_single_reference_median": d["null_single_median_flip"],
                "null_single_reference_q95": d["null_single_q95_flip"],
                "p_grid_max": d["p_best_of_variants_flip"],
                "p_single_reference": d["p_single_flip"], "n_living_donors": int(living),
                "mc_se_of_median": float(np.std(boot, ddof=1)),
                "single_class_test_folds": rows[-1]["single_class_test_folds"],
                "skipped_training_folds": rows[-1]["skipped_training_folds"],
                "min_valid_configurations": rows[-1]["valid_configurations_min"],
            })
        meds = [r["null_median"] for r in rows]
        result["subsampling"][str(n)] = {
            "draws": rows,
            "samples_range": [min(r["n_samples"] for r in rows), max(r["n_samples"] for r in rows)],
            "donors_range": [min(r["donors"] for r in rows), max(r["donors"] for r in rows)],
            "living_donors_range": [min(r["living_donors"] for r in rows), max(r["living_donors"] for r in rows)],
            "median_of_medians": float(np.median(meds)),
            "draw_range": [min(meds), max(meds)],
            "across_draw_sd": float(np.std(meds, ddof=1)),
            "mc_se_typical": float(np.median([r["mc_se_of_median"] for r in rows])),
        }
    result["mc_bootstrap"] = {"resamples_per_draw": 2000, "seed_base": 20261205,
                              "seed_rule": "seed_base + stratum_n + zero_based_draw_index",
                              "typical": "median of the five per-draw bootstrap standard errors"}
    pd.DataFrame(per_draw_output).to_csv(OUT / "supplement_table_subsampling_per_draw.csv",
                                         index=False, encoding="utf-8-sig")
    scenario_names = {"A": "Design A: pre/post reperfusion", "B": "Design B: IRI phenotype",
                      "GSE12720": "GSE12720", "GSE15480": "GSE15480", "GSE43974": "GSE43974"}
    pilot_rows = []
    for tag in ("A", "B", "GSE12720", "GSE15480", "GSE43974"):
        d = data[tag]
        for statistic, key in (("grid_maximum", "null_best_flip_all"),
                               ("single_fixed_reference", "null_single_flip_all")):
            values = finite(d[key])
            pilot_median = float(np.median(values[:200]))
            main_median = float(np.median(values))
            difference = abs(pilot_median - main_median)
            pilot_rows.append({
                "scenario": scenario_names[tag], "statistic": statistic,
                "pilot_file": f"paired_oof_common_seed_v2/{MAIN_FILES[tag]} (first 200)",
                "pilot_permutations": 200, "pilot_null_median": pilot_median,
                "main_file": f"paired_oof_common_seed_v2/{MAIN_FILES[tag]}",
                "main_permutations": 1000, "main_null_median": main_median,
                "absolute_difference": difference, "within_0_005": difference <= 0.005,
            })
    pd.DataFrame(pilot_rows).to_csv(OUT / "supplement_pilot_vs_1000_concordance.csv",
                                    index=False, encoding="utf-8-sig")
    destination = OUT / "manuscript_metrics.json"
    with open(destination, "w", encoding="utf-8") as handle:
        json.dump(result, handle, ensure_ascii=False, indent=2)
    print(json.dumps({"table4": result["table4"],
                      "direction": result["direction_single_reference_1000"],
                      "sensitivity": result["sensitivity"]}, ensure_ascii=False, indent=2))
    print(f"WROTE {destination}")


if __name__ == "__main__":
    main()
