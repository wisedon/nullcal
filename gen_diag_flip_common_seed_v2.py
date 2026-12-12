"""Paired-OOF 方向诊断：fold-nested FS + per-fold scaling + 单一参考配置。

每次置换只拟合一次，fixed/raw 与 direction-maximized AUC 从同一 OOF 预测派生。
输出新文件，不覆盖历史 v5 归档。
"""
import json
from pathlib import Path

from pipeline_null_calibration_common_seed_v2 import (
    _json_safe,
    _runtime_metadata,
    diagnostic_flip,
    load_inputs,
)

N_PERM = 200
ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paired_oof_common_seed_v2"
SCENARIOS = {
    "A": ("gse151648/expr_logcpm.csv", "gse151648/labels_time_all.csv",
          "diag_flip_A_paired_oof.json"),
    "B": ("gse151648/expr_logcpm.csv", "gse151648/labels_iri_bx2.csv",
          "diag_flip_B_paired_oof.json"),
}


def run(tag, matrix, labels, out):
    if out.exists():
        raise FileExistsError(f"Refusing to overwrite {out}")
    X, y, lab = load_inputs(matrix, labels)
    groups = lab["group"].values if "group" in lab.columns else None
    res = diagnostic_flip(X, y, n_perm=N_PERM, seed=0, groups=groups)
    res["runtime"] = _runtime_metadata(matrix, labels, lab)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(_json_safe(res), f, ensure_ascii=False, indent=2,
                  allow_nan=False)
    print(f"[{tag}] flip med={res['nested_single_flip_median']:.3f} | "
          f"fixed med={res['nested_single_noflip_median']:.3f} -> {out}",
          flush=True)


if __name__ == "__main__":
    for tag, (matrix, labels, out) in SCENARIOS.items():
        run(tag, ROOT / matrix, ROOT / labels, OUT / out)
    print("PAIRED_DIAG_COMMON_SEED_V2_DONE")
