#!/usr/bin/env python3
"""Independent structural and numerical validation for paired-OOF JSON archives."""
import argparse
import hashlib
import json
import math
from collections import defaultdict

import numpy as np

TOL = 1e-12


def finite(x):
    return x is not None and math.isfinite(float(x))


def close(a, b):
    if not finite(a) or not finite(b):
        return (a is None or not finite(a)) and (b is None or not finite(b))
    return abs(float(a) - float(b)) <= TOL


def best(rows, direction):
    vals = [float(r[f"auc_{direction}"]) for r in rows
            if r["valid"] and finite(r[f"auc_{direction}"])]
    return max(vals) if vals else None


def summary(values):
    vals = np.array([float(v) for v in values if finite(v)], dtype=float)
    if not len(vals):
        return {"median": None, "q95": None, "max": None, "n_valid": 0}
    return {"median": float(np.median(vals)), "q95": float(np.quantile(vals, 0.95)),
            "max": float(np.max(vals)), "n_valid": int(len(vals))}


def empirical(values, observed):
    vals = [float(v) for v in values if finite(v)]
    if not finite(observed) or not vals:
        return {"b": 0, "n_valid": len(vals), "p": None}
    b = sum(v >= float(observed) for v in vals)
    return {"b": b, "n_valid": len(vals), "p": (1 + b) / (len(vals) + 1)}


def check_rows(rows, n_samples):
    for r in rows:
        raw, flip = r.get("auc_raw"), r.get("auc_flip")
        if r["valid"]:
            assert r["oof_complete"] is True
            assert int(r["n_oof"]) == int(n_samples)
            assert abs(float(r["oof_coverage"]) - 1.0) <= TOL
            assert finite(raw) and finite(flip)
            assert close(flip, max(float(raw), 1.0 - float(raw)))
        else:
            assert r.get("invalid_reason")


def check_null(d, prefix, report):
    n_perm = int(d["n_perm"])
    variants = d[f"null_{prefix}variants"]
    perms = d[f"null_{prefix}permutation_diagnostics"]
    folds = d[f"null_{prefix}fold_diagnostics"]
    assert len(perms) == n_perm
    check_rows(variants, d["n_samples"])
    by_perm = defaultdict(list)
    for r in variants:
        by_perm[int(r["perm"])].append(r)
    fold_counts = defaultdict(int)
    for r in folds:
        fold_counts[int(r["perm"])] += 1
    for i, p in enumerate(perms):
        assert int(p["perm"]) == i
        assert int(p["fold_seed"]) == int(d["seed"])
        rows = by_perm[i]
        assert len(rows) == int(d["n_variants"])
        assert int(p["n_valid_configs"]) == sum(bool(r["valid"]) for r in rows)
        assert fold_counts[i] == int(d["n_splits"])
        br, bf = best(rows, "raw"), best(rows, "flip")
        assert close(p["best_raw"], br) and close(p["best_flip"], bf)
        if finite(br) and finite(bf):
            assert float(bf) + TOL >= float(br)
        for direction, bval in (("raw", br), ("flip", bf)):
            arr = d[f"null_{prefix}best_{direction}_all"]
            assert len(arr) == n_perm and close(arr[i], bval)
            sarr = d[f"null_{prefix}single_{direction}_all"]
            assert len(sarr) == n_perm and close(sarr[i], p[f"single_{direction}"])
    for stat in ("best", "single"):
        for direction in ("raw", "flip"):
            arr = d[f"null_{prefix}{stat}_{direction}_all"]
            summ = summary(arr)
            for key in ("median", "q95", "max"):
                assert close(d[f"null_{prefix}{stat}_{key}_{direction}"], summ[key])
            obs = d[f"obs_{'best_leaky' if prefix == '' and stat == 'best' else 'single_leaky' if prefix == '' else 'best_nested' if stat == 'best' else 'single_nested'}_{direction}"]
            emp = empirical(arr, obs)
            bkey = f"b_{prefix}best_of_variants_{direction}" if stat == "best" else f"b_{prefix}single_{direction}"
            pkey = f"p_{prefix}best_of_variants_{direction}" if stat == "best" else f"p_{prefix}single_{direction}"
            assert d[bkey] == emp["b"]
            assert d[f"n_valid_{prefix}{stat}_{direction}"] == emp["n_valid"]
            assert close(d[pkey], emp["p"])
            report[f"{prefix}{stat}_{direction}"] = {**summ, "b": emp["b"], "p": emp["p"]}


def validate(path, require_current_code=False):
    with open(path, encoding="utf-8") as f:
        d = json.load(f)
    assert d["protocol_version"] == "paired-oof-common-seed-v2"
    assert d["fold_seed_rule"] == "common fixed seed for observed and every permutation"
    assert d["require_complete_oof"] is True
    assert d["n_variants"] == 36
    assert d.get("runtime", {}).get("pipeline_sha256")
    if require_current_code:
        import pipeline_null_calibration_common_seed_v2
        with open(pipeline_null_calibration_common_seed_v2.__file__, "rb") as f:
            current = hashlib.sha256(f.read()).hexdigest()
        assert d["runtime"]["pipeline_sha256"] == current
    check_rows(d["obs_variants"], d["n_samples"])
    check_rows(d["obs_nested_variants"], d["n_samples"])
    report = {"file": path, "n_samples": d["n_samples"], "n_perm": d["n_perm"],
              "pipeline_sha256": d["runtime"]["pipeline_sha256"]}
    if "null_variants" in d:
        check_null(d, "", report)
    if "null_nested_variants" in d:
        check_null(d, "nested_", report)
    if "null_permutation_diagnostics" in d and "null_nested_permutation_diagnostics" in d:
        for a, b in zip(d["null_permutation_diagnostics"],
                        d["null_nested_permutation_diagnostics"]):
            assert a["permutation_label_sha256"] == b["permutation_label_sha256"]
            assert a["fold_assignment_sha256"] == b["fold_assignment_sha256"]
        report["shared_protocol_permutations"] = True
    report["status"] = "PASS"
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--require-current-code", action="store_true")
    ap.add_argument("--out")
    args = ap.parse_args()
    reports = [validate(p, args.require_current_code) for p in args.files]
    text = json.dumps(reports, ensure_ascii=False, indent=2)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")


if __name__ == "__main__":
    main()
