#!/usr/bin/env python3
"""Independent cross-version acceptance for paired-oof-common-seed-v2."""
import hashlib
import json
from pathlib import Path

from validate_paired_oof_common_seed_v2 import validate

ROOT = Path(__file__).resolve().parent
OLD = ROOT / "paired_oof"
NEW = ROOT / "paired_oof_common_seed_v2"
EXPECTED_PIPELINE = "595560564b659ab1ebf6fa3e8c7c34cb58084448e78e26c82ceec95180f8d804"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def metric_snapshot(d):
    keys = [
        "obs_best_leaky_flip", "obs_best_nested_flip", "protocol_contrast_obs",
        "null_best_median_flip", "null_best_q95_flip", "p_best_of_variants_flip",
        "null_nested_single_median_flip", "null_nested_single_q95_flip",
        "null_nested_best_median_flip", "null_nested_best_q95_flip",
        "p_nested_best_of_variants_flip", "p_nested_single_flip",
    ]
    return {key: d.get(key) for key in keys if key in d}


def compare_file(path):
    old_path = OLD / path.name
    old = load(old_path)
    new = load(path)
    report = validate(str(path), require_current_code=True)
    assert new["runtime"]["pipeline_sha256"] == EXPECTED_PIPELINE
    assert old["runtime"]["inputs"] == new["runtime"]["inputs"]
    for key in ("obs_variants", "obs_nested_variants", "obs_fold_diagnostics_leaky",
                "obs_fold_diagnostics_nested", "obs_fold_assignment_sha256_leaky",
                "obs_fold_assignment_sha256_nested", "protocol_contrast_obs", "leakage_inflation"):
        assert old[key] == new[key], f"Observed mismatch: {path.name}:{key}"
    for key in ("obs_best_leaky_raw", "obs_best_leaky_flip", "obs_best_nested_raw",
                "obs_best_nested_flip", "obs_single_leaky_raw", "obs_single_leaky_flip",
                "obs_single_nested_raw", "obs_single_nested_flip"):
        assert old[key] == new[key], f"Observed scalar mismatch: {path.name}:{key}"
    label_checks = {}
    for prefix in ("", "nested_"):
        key = f"null_{prefix}permutation_diagnostics"
        if key not in new:
            continue
        old_logs, new_logs = old[key], new[key]
        assert len(old_logs) == len(new_logs) == new["n_perm"]
        assert [r["permutation_label_sha256"] for r in old_logs] == [r["permutation_label_sha256"] for r in new_logs]
        assert all(r["fold_seed"] == new["seed"] == 0 for r in new_logs)
        assert old_logs[0]["fold_assignment_sha256"] == new_logs[0]["fold_assignment_sha256"]
        label_checks[prefix or "leaky"] = {
            "label_sequence_exact": True,
            "all_fold_seeds_zero": True,
            "unique_fold_assignment_hashes": len({r["fold_assignment_sha256"] for r in new_logs}),
        }
    old_metrics, new_metrics = metric_snapshot(old), metric_snapshot(new)
    changes = {key: {"old": old_metrics.get(key), "new": value,
                     "delta": None if old_metrics.get(key) is None or value is None else value - old_metrics[key]}
               for key, value in new_metrics.items()}
    return {
        "file": path.name,
        "old_sha256": sha256(old_path),
        "new_sha256": sha256(path),
        "pipeline_sha256": new["runtime"]["pipeline_sha256"],
        "input_hashes_exact": True,
        "observed_results_exact": True,
        "randomization_checks": label_checks,
        "metrics": changes,
        "numerical_validation": report,
        "status": "PASS",
    }


def validate_direction(tag):
    new_path = NEW / f"diag_flip_{tag}_paired_oof.json"
    old_path = ROOT / f"diag_flip_{tag}_paired_oof.json"
    old, new = load(old_path), load(new_path)
    assert new["protocol_version"] == "paired-oof-common-seed-v2"
    assert new["runtime"]["pipeline_sha256"] == EXPECTED_PIPELINE
    assert new["fold_seed"] == 0
    assert len(new["noflip_values"]) == len(new["flip_values"]) == 200
    assert all(p["fold_seed"] == 0 and p["valid"] and p["oof_coverage"] == 1.0
               for p in new["permutation_diagnostics"])
    assert all(abs(f - max(r, 1 - r)) <= 1e-12
               for r, f in zip(new["noflip_values"], new["flip_values"]))
    main = load(NEW / ("null_cal_A_time_paired_oof_1000.json" if tag == "A"
                       else "null_cal_B_iri_paired_oof_1000.json"))
    assert new["noflip_values"] == main["null_nested_single_raw_all"][:200]
    assert new["flip_values"] == main["null_nested_single_flip_all"][:200]
    return {
        "tag": tag,
        "old_sha256": sha256(old_path),
        "new_sha256": sha256(new_path),
        "fold_seed_zero_for_all": True,
        "raw_flip_pairing_exact": True,
        "matches_first_200_of_new_main_archive": True,
        "old_fixed_median": old["nested_single_noflip_median"],
        "new_fixed_median": new["nested_single_noflip_median"],
        "old_flip_median": old["nested_single_flip_median"],
        "new_flip_median": new["nested_single_flip_median"],
        "status": "PASS",
    }


def main():
    paths = sorted(p for p in NEW.glob("null_*.json")
                   if p.is_file() and not p.name.endswith("_validation.json"))
    assert len(paths) == 37, f"Expected 37 result archives, found {len(paths)}"
    reports = [compare_file(path) for path in paths]
    diagnostics = [validate_direction(tag) for tag in ("A", "B")]
    summary = load(NEW / "results_summary.json")
    old_summary = load(OLD / "results_summary.json")
    table4 = {}
    for tag in ("A", "B"):
        old_row, new_row = old_summary["table4"][tag], summary["table4"][tag]
        table4[tag] = {
            key: {"old": old_row[key], "new": new_row[key], "delta": new_row[key] - old_row[key]}
            for key in ("fold_nested_single", "fold_nested_grid", "leaky_grid",
                        "variant_search_delta", "protocol_contrast_delta")
        }
    output = {
        "protocol_version": "paired-oof-common-seed-v2",
        "pipeline_sha256": EXPECTED_PIPELINE,
        "result_archive_count": len(reports),
        "all_input_hashes_match_v1": True,
        "all_observed_results_match_v1": True,
        "all_label_permutation_sequences_match_v1": True,
        "all_null_fold_seeds_zero": True,
        "archives": reports,
        "direction_diagnostics": diagnostics,
        "table4_changes": table4,
        "summary_sha256": sha256(NEW / "results_summary.json"),
        "status": "PASS",
    }
    destination = NEW / "independent_cross_version_validation.json"
    with open(destination, "w", encoding="utf-8") as handle:
        json.dump(output, handle, ensure_ascii=False, indent=2)
    print(json.dumps({"status": output["status"], "archives": len(reports),
                      "table4_changes": table4}, ensure_ascii=False, indent=2))
    print(f"WROTE {destination}")


if __name__ == "__main__":
    main()
