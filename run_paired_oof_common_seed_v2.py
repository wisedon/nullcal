#!/usr/bin/env python3
"""Reproducible runner for NULLCAL paired-OOF analyses; never overwrites by default."""
import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paired_oof_common_seed_v2"
PIPELINE = ROOT / "pipeline_null_calibration_common_seed_v2.py"
VALIDATOR = ROOT / "validate_paired_oof_common_seed_v2.py"

SCENARIOS = {
    "A": ("gse151648/expr_logcpm.csv", "gse151648/labels_time_all.csv", 1000, "both", False,
          "null_cal_A_time_paired_oof_1000.json"),
    "B": ("gse151648/expr_logcpm.csv", "gse151648/labels_iri_bx2.csv", 1000, "both", False,
          "null_cal_B_iri_paired_oof_1000.json"),
    "GSE12720": ("grid/GSE12720/expr.csv", "grid/GSE12720/labels.csv", 1000, "leaky", False,
                 "null_GSE12720_paired_oof_1000.json"),
    "GSE15480": ("grid/GSE15480/expr.csv", "grid/GSE15480/labels.csv", 1000, "leaky", False,
                 "null_GSE15480_paired_oof_1000.json"),
    "GSE43974": ("grid/GSE43974/expr.csv", "grid/GSE43974/labels.csv", 1000, "leaky", False,
                 "null_GSE43974_paired_oof_1000.json"),
    "GSE43974_donor": ("grid/GSE43974/expr.csv", "grid/GSE43974/labels.csv", 1000, "leaky", True,
                       "null_GSE43974_donor_auc_paired_oof_1000.json"),
    "GSE43974_T3": ("grid/GSE43974_T3_paired_oof/expr.csv", "grid/GSE43974_T3_paired_oof/labels.csv",
                    1000, "leaky", False, "null_GSE43974_T3_paired_oof_1000.json"),
}
for _n in (60, 100, 150, 200, 300, 400):
    for _tag in [f"sub{_n}"] + [f"sub{_n}_s{s}" for s in (2, 3, 4, 5)]:
        SCENARIOS[_tag] = (f"grid/GSE43974_{_tag}/expr.csv", f"grid/GSE43974_{_tag}/labels.csv",
                           200, "leaky", False, f"null_GSE43974_{_tag}_paired_oof.json")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def execute(command, log_path):
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    with open(log_path, "w", encoding="utf-8") as log:
        process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, encoding="utf-8")
        for line in process.stdout:
            print(line, end="", flush=True)
            log.write(line)
            log.flush()
        code = process.wait()
    if code:
        raise RuntimeError(f"Command failed ({code}): {' '.join(command)}")


def run_one(name, matrix, labels, perm, mode, donor, filename, force=False):
    matrix_path, labels_path, output = ROOT / matrix, ROOT / labels, OUT / filename
    if output.exists() and not force:
        raise FileExistsError(f"Refusing to overwrite: {output}")
    command = [sys.executable, str(PIPELINE), "--matrix", str(matrix_path),
               "--labels", str(labels_path), "--perm", str(perm),
               "--null-mode", mode, "--seed", "0", "--out", str(output)]
    if donor:
        command.append("--donor-auc")
    started = dt.datetime.now(dt.timezone.utc).isoformat()
    execute(command, OUT / "logs" / f"{name}.log")
    validation = OUT / f"{output.stem}_validation.json"
    execute([sys.executable, str(VALIDATOR), str(output), "--require-current-code",
             "--out", str(validation)], OUT / "logs" / f"{name}_validation.log")
    manifest = {
        "scenario": name, "started_utc": started,
        "finished_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "command": command, "python": sys.executable,
        "pipeline_sha256": sha256(PIPELINE),
        "input_sha256": {"matrix": sha256(matrix_path), "labels": sha256(labels_path)},
        "output": str(output), "output_sha256": sha256(output),
        "validation": str(validation), "status": "PASS",
    }
    with open(OUT / f"{name}_run_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)
    print(f"RUN_PASS {name}: {output}", flush=True)


def run_subsample(n, force=False):
    for tag in [f"sub{n}"] + [f"sub{n}_s{s}" for s in (2, 3, 4, 5)]:
        run_one(tag, f"grid/GSE43974_{tag}/expr.csv", f"grid/GSE43974_{tag}/labels.csv",
                200, "leaky", False, f"null_GSE43974_{tag}_paired_oof.json", force)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True,
                    choices=list(SCENARIOS) + [f"sub{n}_all" for n in (60, 100, 150, 200, 300, 400)])
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    if not ROOT.exists():
        raise RuntimeError("Project root missing")
    OUT.mkdir(exist_ok=True)
    (OUT / "logs").mkdir(exist_ok=True)
    if args.scenario.endswith("_all"):
        run_subsample(int(args.scenario[3:-4]), force=args.force)
    else:
        run_one(args.scenario, *SCENARIOS[args.scenario], force=args.force)


if __name__ == "__main__":
    main()
