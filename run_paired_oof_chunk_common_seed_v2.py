#!/usr/bin/env python3
"""Run one 200-permutation paired-OOF chunk without changing the frozen pipeline."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

import pipeline_null_calibration_common_seed_v2 as p

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paired_oof_common_seed_v2" / "chunks"
SCENARIOS = {
    "A": ("gse151648/expr_logcpm.csv", "gse151648/labels_time_all.csv", "both", False),
    "B": ("gse151648/expr_logcpm.csv", "gse151648/labels_iri_bx2.csv", "both", False),
    "GSE12720": ("grid/GSE12720/expr.csv", "grid/GSE12720/labels.csv", "leaky", False),
    "GSE15480": ("grid/GSE15480/expr.csv", "grid/GSE15480/labels.csv", "leaky", False),
    "GSE43974": ("grid/GSE43974/expr.csv", "grid/GSE43974/labels.csv", "leaky", False),
    "GSE43974_donor": ("grid/GSE43974/expr.csv", "grid/GSE43974/labels.csv", "leaky", True),
    "GSE43974_T3": ("grid/GSE43974_T3_paired_oof/expr.csv",
                    "grid/GSE43974_T3_paired_oof/labels.csv", "leaky", False),
}
REF = {"selector": "ttest", "k": 20, "penalty": "l2", "scaling": "zscore"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def advanced_rng(y, groups, seed, start):
    rng = np.random.default_rng(seed)
    for _ in range(start):
        p.permute_labels(y, groups, rng)
    return rng


def null_chunk(X, y, start, count, leaky, rng, label, groups, auc_donor, fold_seed=0):
    best = {"raw": [], "flip": []}
    single = {"raw": [], "flip": []}
    variant_rows, fold_logs, perm_logs = [], [], []
    for offset in range(count):
        i = start + offset
        yp = p.permute_labels(y, groups, rng)
        d, _ = p.best_of_variants(X, yp, leaky=leaky, seed=fold_seed, groups=groups,
                                  auc_donor=auc_donor, flip=True,
                                  require_complete=True, random_state=0)
        paired = d[["auc_raw", "auc_flip"]].dropna()
        if not np.allclose(paired["auc_flip"],
                           np.maximum(paired["auc_raw"], 1.0 - paired["auc_raw"]),
                           rtol=0, atol=1e-12):
            raise AssertionError(f"{label} permutation {i}: configuration pairing failed")
        for direction in ("raw", "flip"):
            best[direction].append(p._best_valid(d, f"auc_{direction}"))
            single[direction].append(p._pick_ref(d, REF, f"auc_{direction}"))
        if (np.isfinite(best["raw"][-1]) and np.isfinite(best["flip"][-1])
                and best["flip"][-1] + 1e-12 < best["raw"][-1]):
            raise AssertionError(f"{label} permutation {i}: grid monotonicity failed")
        n_valid = int(d["valid"].sum())
        perm_logs.append({
            "perm": i,
            "fold_seed": int(fold_seed),
            "permutation_label_sha256": hashlib.sha256(
                np.ascontiguousarray(yp.astype(np.int64)).tobytes()).hexdigest(),
            "fold_assignment_sha256": d.attrs["fold_assignment_sha256"],
            "n_valid_configs": n_valid, "n_invalid_configs": int(len(d) - n_valid),
            "best_valid": bool(np.isfinite(best["flip"][-1])),
            "single_valid": bool(np.isfinite(single["flip"][-1])),
            "best_raw": best["raw"][-1], "best_flip": best["flip"][-1],
            "single_raw": single["raw"][-1], "single_flip": single["flip"][-1],
        })
        d = d.copy()
        d["perm"] = i
        variant_rows.append(d)
        for log in d.attrs.get("fold_diagnostics", []):
            fold_logs.append({"perm": i, **log})
        if (offset + 1) % 50 == 0:
            print(f"  [{label}] global permutation {i + 1}/1000", flush=True)
    return {
        "best": {k: np.asarray(v, dtype=float) for k, v in best.items()},
        "single": {k: np.asarray(v, dtype=float) for k, v in single.items()},
        "variants": pd.concat(variant_rows, ignore_index=True),
        "fold_diagnostics": fold_logs, "permutation_diagnostics": perm_logs,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True, choices=list(SCENARIOS))
    ap.add_argument("--start", required=True, type=int)
    ap.add_argument("--count", type=int, default=200)
    args = ap.parse_args()
    if args.start < 0 or args.start + args.count > 1000 or args.count < 1:
        raise ValueError("Chunk must lie within global permutations 0..999")
    matrix, labels, mode, donor = SCENARIOS[args.scenario]
    output = OUT / f"{args.scenario}_{args.start:04d}_{args.start + args.count - 1:04d}.json"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    OUT.mkdir(parents=True, exist_ok=True)
    X, y, lab = p.load_inputs(ROOT / matrix, ROOT / labels)
    groups = lab["group"].values if "group" in lab.columns else None
    res = p.analyze(X, y, n_perm=args.count, seed=0, null_modes=(), groups=groups,
                    auc_donor=donor, flip=True, require_complete=True)
    res["perm_start"] = args.start
    res["n_perm_total"] = 1000
    res["chunk_script_sha256"] = sha256(__file__)
    modes = ("leaky", "nested") if mode == "both" else (mode,)
    if "leaky" in modes:
        run = null_chunk(X, y, args.start, args.count, True,
                         advanced_rng(y, groups, 0, args.start), "leaky", groups, donor)
        obs_best = {d: res[f"obs_best_leaky_{d}"] for d in ("raw", "flip")}
        obs_single = {d: res[f"obs_single_leaky_{d}"] for d in ("raw", "flip")}
        p._store_null(res, "", run, obs_best, obs_single, "flip")
    if "nested" in modes:
        run = null_chunk(X, y, args.start, args.count, False,
                         advanced_rng(y, groups, 0, args.start), "nested", groups, donor)
        obs_best = {d: res[f"obs_best_nested_{d}"] for d in ("raw", "flip")}
        obs_single = {d: res[f"obs_single_nested_{d}"] for d in ("raw", "flip")}
        p._store_null(res, "nested_", run, obs_best, obs_single, "flip")
    res["runtime"] = p._runtime_metadata(ROOT / matrix, ROOT / labels, lab)
    with open(output, "w", encoding="utf-8") as f:
        json.dump(p._json_safe(res), f, ensure_ascii=False, indent=2, allow_nan=False)
    print(f"CHUNK_PASS {args.scenario} {args.start}-{args.start + args.count - 1}: {output}")


if __name__ == "__main__":
    main()
