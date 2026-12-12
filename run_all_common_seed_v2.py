#!/usr/bin/env python3
"""Execute all common-seed-v2 analyses without overwriting v1 archives."""
import concurrent.futures
import datetime as dt
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paired_oof_common_seed_v2"
LOGS = OUT / "logs"
CHUNK_RUNNER = ROOT / "run_paired_oof_chunk_common_seed_v2.py"
MERGER = ROOT / "merge_paired_oof_chunks_common_seed_v2.py"
SUB_RUNNER = ROOT / "run_paired_oof_common_seed_v2.py"
DIAG_RUNNER = ROOT / "gen_diag_flip_common_seed_v2.py"
SUMMARIZER = ROOT / "summarize_paired_oof_common_seed_v2.py"
MAIN = ["A", "B", "GSE43974", "GSE43974_donor", "GSE43974_T3", "GSE12720", "GSE15480"]


def log(message):
    print(f"{dt.datetime.now(dt.timezone.utc).isoformat()} {message}", flush=True)


def run_logged(command, log_path):
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    with open(log_path, "w", encoding="utf-8") as handle:
        process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=handle,
                                   stderr=subprocess.STDOUT, text=True, encoding="utf-8")
        code = process.wait()
    if code:
        raise RuntimeError(f"Command failed ({code}): {' '.join(map(str, command))}; see {log_path}")


def run_main(tag):
    log(f"START main {tag}")
    for start in range(0, 1000, 200):
        command = [sys.executable, str(CHUNK_RUNNER), "--scenario", tag,
                   "--start", str(start), "--count", "200"]
        run_logged(command, LOGS / f"chunk_{tag}_{start:04d}.log")
        log(f"CHUNK_PASS {tag} {start}-{start + 199}")
    run_logged([sys.executable, str(MERGER), "--scenario", tag], LOGS / f"merge_{tag}.log")
    log(f"MAIN_PASS {tag}")


def run_subsample(n):
    log(f"START subsample {n}")
    tags = [f"sub{n}"] + [f"sub{n}_s{s}" for s in (2, 3, 4, 5)]
    for tag in tags:
        output = OUT / f"null_GSE43974_{tag}_paired_oof.json"
        validation = OUT / f"null_GSE43974_{tag}_paired_oof_validation.json"
        if output.is_file() and validation.is_file():
            log(f"SUBSAMPLE_DRAW_SKIP_EXISTING {tag}")
            continue
        run_logged([sys.executable, str(SUB_RUNNER), "--scenario", tag],
                   LOGS / f"{tag}_all.log")
        log(f"SUBSAMPLE_DRAW_PASS {tag}")
    log(f"SUBSAMPLE_PASS {n}")


def run_diagnostic():
    log("START direction diagnostics")
    run_logged([sys.executable, str(DIAG_RUNNER)], LOGS / "direction_diagnostics.log")
    log("DIRECTION_DIAGNOSTICS_PASS")


def main():
    LOGS.mkdir(parents=True, exist_ok=True)
    jobs = [(run_main, tag) for tag in MAIN]
    jobs += [(run_subsample, n) for n in (60, 100, 150, 200, 300, 400)]
    jobs += [(run_diagnostic, None)]
    errors = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = {}
        for function, argument in jobs:
            future = pool.submit(function) if argument is None else pool.submit(function, argument)
            futures[future] = f"{function.__name__}:{argument}"
        for future in concurrent.futures.as_completed(futures):
            try:
                future.result()
            except Exception as exc:
                errors.append(f"{futures[future]}: {exc}")
                log(f"ERROR {errors[-1]}")
    if errors:
        raise RuntimeError("\n".join(errors))
    run_logged([sys.executable, str(SUMMARIZER)], LOGS / "summary.log")
    log("ALL_COMMON_SEED_V2_ANALYSES_PASS")


if __name__ == "__main__":
    main()
