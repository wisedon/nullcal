#!/usr/bin/env python3
"""Merge global-permutation chunks and independently validate the final archive."""
import argparse
import copy
import datetime as dt
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

import pipeline_null_calibration_common_seed_v2 as p
from validate_paired_oof_common_seed_v2 import validate

ROOT = Path(__file__).resolve().parent
CHUNKS = ROOT / "paired_oof_common_seed_v2" / "chunks"
OUT = ROOT / "paired_oof_common_seed_v2"
FINAL = {
    "A": "null_cal_A_time_paired_oof_1000.json",
    "B": "null_cal_B_iri_paired_oof_1000.json",
    "GSE12720": "null_GSE12720_paired_oof_1000.json",
    "GSE15480": "null_GSE15480_paired_oof_1000.json",
    "GSE43974": "null_GSE43974_paired_oof_1000.json",
    "GSE43974_donor": "null_GSE43974_donor_auc_paired_oof_1000.json",
    "GSE43974_T3": "null_GSE43974_T3_paired_oof_1000.json",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True, choices=list(FINAL))
    args = ap.parse_args()
    paths = [CHUNKS / f"{args.scenario}_{start:04d}_{start + 199:04d}.json"
             for start in range(0, 1000, 200)]
    chunks = []
    for path in paths:
        with open(path, encoding="utf-8") as f:
            chunks.append(json.load(f))
    for i, d in enumerate(chunks):
        assert d["perm_start"] == i * 200 and d["n_perm"] == 200
        assert d["n_perm_total"] == 1000
        assert d["runtime"]["pipeline_sha256"] == chunks[0]["runtime"]["pipeline_sha256"]
        assert d["chunk_script_sha256"] == chunks[0]["chunk_script_sha256"]
        assert d["runtime"]["inputs"] == chunks[0]["runtime"]["inputs"]
        assert d["obs_variants"] == chunks[0]["obs_variants"]
        assert d["obs_nested_variants"] == chunks[0]["obs_nested_variants"]
    res = copy.deepcopy(chunks[0])
    res.pop("perm_start", None)
    res.pop("n_perm_total", None)
    res["n_perm"] = 1000
    primary = res["primary_direction"]
    for prefix, leaky_name, single_name in (("", "leaky", "single_leaky"), ("nested_", "nested", "single_nested")):
        variants_key = f"null_{prefix}variants"
        if not all(variants_key in d for d in chunks):
            continue
        run = {"best": {}, "single": {}}
        for stat in ("best", "single"):
            for direction in ("raw", "flip"):
                run[stat][direction] = np.asarray([
                    np.nan if v is None else float(v)
                    for d in chunks for v in d[f"null_{prefix}{stat}_{direction}_all"]
                ], dtype=float)
        run["variants"] = pd.concat([pd.DataFrame(d[variants_key]) for d in chunks],
                                    ignore_index=True)
        run["permutation_diagnostics"] = [r for d in chunks
                                          for r in d[f"null_{prefix}permutation_diagnostics"]]
        run["fold_diagnostics"] = [r for d in chunks
                                   for r in d[f"null_{prefix}fold_diagnostics"]]
        assert [r["perm"] for r in run["permutation_diagnostics"]] == list(range(1000))
        obs_best = {direction: res[f"obs_best_{leaky_name}_{direction}"]
                    for direction in ("raw", "flip")}
        obs_single = {direction: res[f"obs_{single_name}_{direction}"]
                      for direction in ("raw", "flip")}
        p._store_null(res, prefix, run, obs_best, obs_single, primary)
    res["chunk_manifest"] = [{"file": str(path), "sha256": sha256(path)} for path in paths]
    output = OUT / FINAL[args.scenario]
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    with open(output, "w", encoding="utf-8") as f:
        json.dump(p._json_safe(res), f, ensure_ascii=False, indent=2, allow_nan=False)
    report = validate(str(output), require_current_code=True)
    validation = OUT / f"{output.stem}_validation.json"
    with open(validation, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    manifest = {
        "scenario": args.scenario, "finished_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "pipeline_sha256": res["runtime"]["pipeline_sha256"],
        "output": str(output), "output_sha256": sha256(output),
        "validation": str(validation), "chunks": res["chunk_manifest"], "status": "PASS",
    }
    with open(OUT / f"{args.scenario}_run_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)
    print(f"MERGE_PASS {args.scenario}: {output}")


if __name__ == "__main__":
    main()
