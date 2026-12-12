#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pipeline_null_calibration.py

用途
----
对"公共转录组数据集 + 二分类结局"的常规生信流程（差异表达 → Top-K 基因 →
正则化逻辑回归 → 交叉验证 AUC）做**标签置换零校准**，回答一个问题：

    在这套流程下，如果结局与基因表达完全无关，能"做出"多高的 AUC？

输出三个核心量：
  1. 观测 AUC（真实标签）
  2. 零分布（标签置换 R 次）下同一流程的 AUC 分布
  3. 经验 p 值 = 零分布中 ≥ 观测值的比例

以及两个诊断量：
  - 泄漏膨胀量：全样本选特征 vs 折内选特征的 AUC 差
  - 变体选择增益：在 选择器×K×惩罚×标准化 多个变体中取最大值，相对单一预设抬升多少

变体网格的构成依据（pipeline_survey.py，2021–2026 围术期 hub-gene 论文 n=58）：
  - 特征选择器：LASSO 41%、随机森林 29%、SVM-RFE 19%；48% 至少用一种 ML 选择器
  - 差异表达预筛：limma 66%（本脚本用 Welch t 统计量作其代理）
  - hub 基因数通常 3–20 个 → K_GRID = [5, 10, 20]
  - 仅 31% 报告外部验证队列；报告 AUC 的论文中 89% 最大值 ≥0.8

用法
----
  python pipeline_null_calibration.py --matrix expr.csv --labels labels.csv --perm 200

  expr.csv    行=基因 列=样本（或反之，自动识别）；须含列名=样本名
  labels.csv  两列：sample,label（label 取 0/1 或二分类字符串）

  python pipeline_null_calibration.py --selftest      # 合成数据自检
"""

import argparse
import hashlib
import json
import os
import platform
import sys
import warnings

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

# --------------------------------------------------------------------------
# 流程定义
# --------------------------------------------------------------------------

K_GRID = [5, 10, 20]
PENALTIES = ["l1", "l2"]
SCALINGS = ["none", "zscore"]
# 文献中使用频率 ≥19% 的选择器进入默认网格；rf 计算量大，留作可选
SELECTORS = ["ttest", "lasso", "svmrfe"]
ALL_SELECTORS = ["ttest", "lasso", "svmrfe", "rf"]
# 差异表达预筛（limma 的代理：按 |t| 取 top-P）——体裁惯用流程是
# "DEGs 数百个 → ML 选择器"，而非对全基因组直接跑 LASSO/SVM-RFE
PREFILTER_P = 500


def _prefilter(X, y, p):
    """按两组 |t| 取前 p 个基因（limma DEG 预筛的代理）。"""
    t, _ = stats.ttest_ind(X[y == 1], X[y == 0], axis=0, equal_var=False)
    score = np.abs(np.nan_to_num(t, nan=0.0))
    return np.argsort(-score)[: min(p, X.shape[1])]


def _selection_order(X, y, selector, random_state=0):
    """
    返回按"优劣"排序的基因索引（最优在前），供 top-k 切片复用。
    一次拟合服务全部 k，避免逐 k 重跑 RFE/LASSO。
    所有含随机性的求解器均显式固定 random_state。
    """
    n_feat = X.shape[1]
    if selector == "ttest":
        t, _ = stats.ttest_ind(X[y == 1], X[y == 0], axis=0, equal_var=False)
        return np.argsort(-np.abs(np.nan_to_num(t, nan=0.0)))
    if selector == "lasso":
        clf = LogisticRegression(
            penalty="l1", C=0.1, solver="liblinear", max_iter=3000,
            class_weight="balanced", random_state=random_state, tol=1e-4
        )
        clf.fit(X, y)
        score = np.abs(clf.coef_[0])
        if np.count_nonzero(score) < 2:  # L1 全收缩为 0 时退化为 t 检验
            return _selection_order(X, y, "ttest")
        return np.argsort(-score)
    if selector == "svmrfe":
        from sklearn.feature_selection import RFE
        from sklearn.svm import LinearSVC
        est = LinearSVC(
            C=0.1, max_iter=5000, class_weight="balanced",
            random_state=random_state, dual="auto", tol=1e-4
        )
        rfe = RFE(est, n_features_to_select=min(min(K_GRID), n_feat), step=0.15)
        rfe.fit(X, y)
        # ranking_：1=最终保留，数值越大越早被淘汰 → 按升序即最优在前
        return np.argsort(rfe.ranking_)
    if selector == "rf":
        from sklearn.ensemble import RandomForestClassifier
        rf = RandomForestClassifier(
            n_estimators=200, class_weight="balanced", random_state=0, n_jobs=-1
        )
        rf.fit(X, y)
        return np.argsort(-rf.feature_importances_)
    raise ValueError(f"未知选择器: {selector}")


def permute_labels(y, groups, rng):
    """
    保留数据依赖结构的标签置换。

    groups is None        : 自由置换（无配对/无分组时）
    组内标签完全一致       : 组级置换（标签是患者/供体属性，如治疗分组、供体类型）
    每组恰好 2 个样本且标签不同 : 配对内交换（如术前/术后对比），逐组以 0.5 概率交换
    其他混合结构           : 报错——不允许静默退化为破坏结构的置换
    """
    if groups is None:
        return rng.permutation(y)
    y = np.asarray(y)
    groups = np.asarray(groups)
    df = pd.DataFrame({"y": y, "g": groups})
    nun = df.groupby("g")["y"].nunique()
    sizes = df.groupby("g").size()
    if (nun == 1).all():
        glab = df.groupby("g")["y"].first()
        perm = rng.permutation(glab.values)
        mapping = dict(zip(glab.index, perm))
        return df["g"].map(mapping).values
    if ((sizes == 2).all() and (nun == 2).all()):
        yp = y.copy()
        for _, idx in df.groupby("g").groups.items():
            if rng.random() < 0.5:
                idx = list(idx)
                yp[idx[0]], yp[idx[1]] = yp[idx[1]], yp[idx[0]]
        return yp
    raise SystemExit(
        "分组结构混合（部分组内标签一致、部分不一致），无法选择置换模式；"
        "请检查 labels.csv 的 group 列。")


def _make_folds(X, y, groups, n_splits, seed):
    """有分组时用 StratifiedGroupKFold（同一患者/供体不跨折），否则 StratifiedKFold。"""
    if groups is not None:
        cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        return list(cv.split(X, y, groups))
    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    return list(cv.split(X, y))


def _fit_oof(Xtr, ytr, Xte, penalty, random_state=0):
    """训练逻辑回归，返回测试折上的阳性概率；求解设置显式冻结。"""
    solver = "liblinear" if penalty == "l1" else "lbfgs"
    clf = LogisticRegression(
        penalty=penalty, C=0.1, solver=solver, max_iter=2000,
        class_weight="balanced", random_state=random_state, tol=1e-4
    )
    clf.fit(Xtr, ytr)
    return clf.predict_proba(Xte)[:, 1]


def _fold_diagnostics(y, folds, protocol):
    """每次评估只记录一套折日志；折类别数与是否跳过对所有配置共享。"""
    rows = []
    y = np.asarray(y).astype(int)
    for j, (tr, te) in enumerate(folds):
        tr0, tr1 = int(np.sum(y[tr] == 0)), int(np.sum(y[tr] == 1))
        te0, te1 = int(np.sum(y[te] == 0)), int(np.sum(y[te] == 1))
        skipped = len(np.unique(y[tr])) < 2
        rows.append({
            "protocol": protocol, "fold": j,
            "n_train": int(len(tr)), "n_test": int(len(te)),
            "train_n_class0": tr0, "train_n_class1": tr1,
            "test_n_class0": te0, "test_n_class1": te1,
            "status": "skipped_single_class_train" if skipped else "fitted",
            "skip_reason": "single_class_train" if skipped else None,
        })
    return rows


def _oof_auc_pair(y, oof, auc_groups=None, require_complete=True):
    """从同一 OOF 数组派生 fixed/raw 与 direction-maximized AUC。

    主分析要求每个有效配置具有完整 OOF。require_complete=False 仅用于
    预先声明的旧 80% 覆盖口径敏感性分析，不作为默认。
    """
    y = np.asarray(y).astype(int)
    oof = np.asarray(oof, dtype=float)
    mask = np.isfinite(oof)
    n_oof = int(mask.sum())
    coverage = float(n_oof / len(y)) if len(y) else 0.0
    complete = bool(n_oof == len(y) and len(y) > 0)
    min_coverage = 1.0 if require_complete else 0.8
    out = {
        "auc_raw": float("nan"), "auc_flip": float("nan"),
        "n_samples": int(len(y)), "n_oof": n_oof,
        "oof_coverage": coverage, "oof_complete": complete,
        "valid": False, "invalid_reason": None,
    }
    if coverage < min_coverage or (require_complete and not complete):
        out["invalid_reason"] = "incomplete_oof"
        return out
    if len(np.unique(y[mask])) < 2:
        out["invalid_reason"] = "single_class_oof_labels"
        return out
    if auc_groups is not None:
        d = pd.DataFrame({"y": y[mask], "s": oof[mask],
                          "g": np.asarray(auc_groups)[mask]})
        agg = d.groupby("g").agg(y=("y", "first"), s=("s", "mean"))
        if len(np.unique(agg["y"])) < 2:
            out["invalid_reason"] = "single_class_donor_labels"
            return out
        raw = float(roc_auc_score(agg["y"], agg["s"]))
    else:
        raw = float(roc_auc_score(y[mask], oof[mask]))
    out.update({"auc_raw": raw, "auc_flip": float(max(raw, 1.0 - raw)),
                "valid": True})
    return out


def _metric_row(base, y, oofp, auc_groups, flip, require_complete):
    metrics = _oof_auc_pair(y, oofp, auc_groups=auc_groups,
                            require_complete=require_complete)
    row = dict(base)
    row.update(metrics)
    row["auc"] = metrics["auc_flip"] if flip else metrics["auc_raw"]
    return row


def _evaluate(X, y, leaky, n_splits=5, seed=0, selectors=None, flip=True,
              groups=None, auc_donor=False, require_complete=True,
              random_state=0):
    """评估全部变体；每个配置只拟合一次并同时输出 raw/flip AUC。

    AUC 在合并的 OOF 概率上计算。flip 仅选择兼容旧字段 auc 的别名，
    不影响 auc_raw 与 auc_flip 的联合输出。折诊断存于 DataFrame.attrs。
    """
    selectors = selectors or SELECTORS
    y = np.asarray(y).astype(int)
    auc_g = groups if auc_donor else None
    n = len(y)
    rows = []
    columns = ["selector", "k", "penalty", "scaling", "auc", "auc_raw",
               "auc_flip", "leaky", "n_samples", "n_oof", "oof_coverage",
               "oof_complete", "valid", "invalid_reason"]
    if len(np.unique(y)) < 2:
        df = pd.DataFrame(columns=columns)
        df.attrs["fold_diagnostics"] = []
        return df

    folds = _make_folds(X, y, groups, n_splits, seed)
    test_coverage = np.bincount(np.concatenate([te for _, te in folds]),
                                minlength=n)
    if not np.all(test_coverage == 1):
        raise RuntimeError("CV 测试折必须使每个样本恰好出现一次。")
    fold_logs = _fold_diagnostics(y, folds, "leaky" if leaky else "nested")
    fold_ids = np.empty(n, dtype=np.int64)
    for j, (_, te) in enumerate(folds):
        fold_ids[te] = j
    fold_hash = hashlib.sha256(np.ascontiguousarray(fold_ids).tobytes()).hexdigest()

    for sc in SCALINGS:
        if leaky:
            Xs = StandardScaler().fit_transform(X) if sc == "zscore" else X
            pidx = _prefilter(Xs, y, PREFILTER_P)
            Xp = Xs[:, pidx]
            orders = {sel: _selection_order(Xp, y, sel, random_state=random_state)
                      for sel in selectors}
            for sel, order in orders.items():
                for k in K_GRID:
                    idx = pidx[order[:k]]
                    Xk = Xs[:, idx]
                    for pen in PENALTIES:
                        oofp = np.full(n, np.nan)
                        for tr, te in folds:
                            if len(np.unique(y[tr])) < 2:
                                continue
                            oofp[te] = _fit_oof(Xk[tr], y[tr], Xk[te], pen,
                                                random_state=random_state)
                        rows.append(_metric_row(
                            {"selector": sel, "k": k, "penalty": pen,
                             "scaling": sc, "leaky": leaky},
                            y, oofp, auc_g, flip, require_complete))
        else:
            # z-score、预筛和监督选择均只在训练折拟合。
            oof = {(sel, k, pen): np.full(n, np.nan)
                   for sel in selectors for k in K_GRID for pen in PENALTIES}
            for tr, te in folds:
                if len(np.unique(y[tr])) < 2:
                    continue
                if sc == "zscore":
                    scaler = StandardScaler().fit(X[tr])
                    Xs_tr, Xs_te = scaler.transform(X[tr]), scaler.transform(X[te])
                else:
                    Xs_tr, Xs_te = X[tr], X[te]
                pidx = _prefilter(Xs_tr, y[tr], PREFILTER_P)
                Xp = Xs_tr[:, pidx]
                orders = {sel: _selection_order(Xp, y[tr], sel,
                                                random_state=random_state)
                          for sel in selectors}
                for sel, order in orders.items():
                    for k in K_GRID:
                        idx = pidx[order[:k]]
                        for pen in PENALTIES:
                            oof[(sel, k, pen)][te] = _fit_oof(
                                Xs_tr[:, idx], y[tr], Xs_te[:, idx], pen,
                                random_state=random_state)
            for (sel, k, pen), arr in oof.items():
                rows.append(_metric_row(
                    {"selector": sel, "k": k, "penalty": pen,
                     "scaling": sc, "leaky": leaky},
                    y, arr, auc_g, flip, require_complete))

    df = pd.DataFrame(rows, columns=columns)
    df.attrs.update({
        "fold_diagnostics": fold_logs, "seed": int(seed),
        "n_splits": int(n_splits), "require_complete_oof": bool(require_complete),
        "random_state": int(random_state),
        "fold_assignment_sha256": fold_hash,
    })
    return df


def best_of_variants(X, y, leaky=True, seed=0, selectors=None, groups=None,
                     auc_donor=False, flip=True, n_splits=5,
                     require_complete=True, random_state=0):
    """在有效配置中取最大值；raw/flip 均来自同一 OOF 预测。"""
    df = _evaluate(X, y, leaky=leaky, n_splits=n_splits, seed=seed,
                   selectors=selectors, groups=groups, auc_donor=auc_donor,
                   flip=flip, require_complete=require_complete,
                   random_state=random_state)
    return df, float(df["auc"].max(skipna=True))


def diagnostic_flip(X, y, n_perm=200, seed=0, groups=None):
    """分解嵌套单一参考配置的固定方向与方向最大化零分布。

    每次置换只调用一次 _evaluate，从同一 OOF 预测读取 auc_raw 与 auc_flip。
    参考配置为 ttest、k=20、L2、zscore；所有有效配置要求完整 OOF。
    """
    ref = {"selector": "ttest", "k": 20, "penalty": "l2", "scaling": "zscore"}
    rng = np.random.default_rng(seed)
    flips, noflips, fold_logs, perm_logs = [], [], [], []
    for i in range(n_perm):
        yp = permute_labels(y, groups, rng)
        df = _evaluate(X, yp, leaky=False, seed=seed, selectors=["ttest"],
                       flip=True, groups=groups, require_complete=True)
        m = df[(df.selector == ref["selector"]) & (df.k == ref["k"])
               & (df.penalty == ref["penalty"]) & (df.scaling == ref["scaling"])]
        if len(m) != 1:
            raise RuntimeError("方向诊断参考配置缺失或不唯一。")
        r = m.iloc[0]
        flips.append(float(r["auc_flip"]))
        noflips.append(float(r["auc_raw"]))
        perm_logs.append({"perm": i, "fold_seed": int(seed), "valid": bool(r["valid"]),
                          "n_oof": int(r["n_oof"]),
                          "oof_coverage": float(r["oof_coverage"]),
                          "invalid_reason": r["invalid_reason"]})
        for log in df.attrs["fold_diagnostics"]:
            fold_logs.append({"perm": i, **log})
        if (i + 1) % max(1, n_perm // 10) == 0:
            print(f"  诊断置换 {i+1}/{n_perm}", flush=True)

    flips = np.asarray(flips, dtype=float)
    noflips = np.asarray(noflips, dtype=float)
    if not np.all(np.isfinite(flips)) or not np.all(np.isfinite(noflips)):
        raise RuntimeError("方向诊断出现无效参考配置；请检查折日志。")
    if not np.allclose(flips, np.maximum(noflips, 1.0 - noflips),
                       rtol=0, atol=1e-12):
        raise AssertionError("方向诊断 raw/flip 不是同一 OOF 的配对派生。")
    sd_noflip = float(np.std(noflips, ddof=1))
    e_abs = float(np.mean(np.abs(noflips - 0.5)))
    out = {
        "protocol_version": "paired-oof-common-seed-v2", "n_perm": n_perm,
        "fold_seed_rule": "common fixed seed for observed and every permutation",
        "fold_seed": int(seed),
        "require_complete_oof": True, "variant": ref,
        "nested_single_flip_median": float(np.median(flips)),
        "nested_single_flip_q95": float(np.quantile(flips, 0.95)),
        "nested_single_noflip_median": float(np.median(noflips)),
        "nested_single_noflip_mean": float(np.mean(noflips)),
        "nested_single_noflip_sd": sd_noflip,
        "noflip_abs_dev_mean": e_abs,
        "flip_offset_observed": float(np.median(flips) - 0.5),
        "flip_offset_predicted_from_noflip": e_abs,
        "flip_offset_predicted_gaussian": 0.7979 * sd_noflip,
        "noflip_values": noflips.tolist(), "flip_values": flips.tolist(),
        "permutation_diagnostics": perm_logs, "fold_diagnostics": fold_logs,
    }
    print()
    print("== 翻转机制分解（嵌套 + 单一预设变体）")
    print(f"  不翻转零分布：中位 {out['nested_single_noflip_median']:.3f}  "
          f"均值 {out['nested_single_noflip_mean']:.3f}  sd {sd_noflip:.3f}")
    print(f"  翻转零分布  ：中位 {out['nested_single_flip_median']:.3f}  "
          f"95分位 {out['nested_single_flip_q95']:.3f}")
    print(f"  翻转偏移（实测）        : {out['flip_offset_observed']:+.3f}")
    print(f"  翻转偏移（E|A-0.5| 预测）: {e_abs:+.3f}")
    print(f"  翻转偏移（高斯近似预测） : {out['flip_offset_predicted_gaussian']:+.3f}")
    return out


# --------------------------------------------------------------------------
# 数据读取
# --------------------------------------------------------------------------


def load_inputs(matrix_path, labels_path):
    mat = pd.read_csv(matrix_path, index_col=0)
    lab = pd.read_csv(labels_path)

    if not {"sample", "label"}.issubset(lab.columns):
        raise SystemExit("labels.csv 需要两列：sample,label")

    lab["sample"] = lab["sample"].astype(str)
    mat.columns = [str(c) for c in mat.columns]

    common = [s for s in lab["sample"] if s in mat.columns]
    if len(common) < len(lab) * 0.9:
        # 样本可能在行上
        mat = mat.T
        mat.columns = [str(c) for c in mat.columns]
        common = [s for s in lab["sample"] if s in mat.columns]
    if len(common) == 0:
        raise SystemExit("表达矩阵与标签文件的样本名无法匹配，请检查表头。")
    if len(common) < len(lab):
        print(f"[提示] 匹配到 {len(common)}/{len(lab)} 个样本，未匹配者被丢弃。")

    lab = lab[lab["sample"].isin(common)].drop_duplicates("sample")
    mat = mat[common]

    # 只保留数值行，去重基因名
    mat = mat.apply(pd.to_numeric, errors="coerce")
    mat = mat[~mat.index.duplicated(keep="first")]
    mat = mat.dropna(axis=0, how="any")

    # 过滤低表达/零方差基因
    var = mat.var(axis=1)
    mat = mat[var > 0]
    if mat.shape[0] < 50:
        raise SystemExit(f"可用基因仅 {mat.shape[0]} 个，过少。")

    # 判断是否需要 log2
    if mat.values.max() > 50:
        mat = np.log2(mat + 1)

    X = mat.values.T  # (samples, genes)
    ymap = {v: i for i, v in enumerate(sorted(lab["label"].unique()))}
    if len(ymap) != 2:
        raise SystemExit(f"标签须为二分类，当前为：{list(ymap)}")
    y = lab["label"].map(ymap).values
    lab.attrs["label_mapping"] = {str(k): int(v) for k, v in ymap.items()}

    return X, y, lab


# --------------------------------------------------------------------------
# 主分析
# --------------------------------------------------------------------------


def _records(df):
    """DataFrame 转严格 JSON 记录；无效数值写为 null，不做四位小数舍入。"""
    return df.astype(object).where(pd.notna(df), None).to_dict("records")


def _json_values(values):
    return [float(v) if np.isfinite(v) else None for v in values]


def _json_safe(obj):
    """递归转换 numpy 标量并将 NaN/Inf 写为 null，保证严格 JSON。"""
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        return float(obj) if np.isfinite(obj) else None
    return obj


def _file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _runtime_metadata(matrix_path=None, labels_path=None, lab=None):
    meta = {
        "python": platform.python_version(), "platform": platform.platform(),
        "numpy": np.__version__, "pandas": pd.__version__,
        "scipy": scipy.__version__, "scikit_learn": sklearn.__version__,
        "pipeline_sha256": _file_sha256(__file__),
        "thread_environment": {k: os.environ.get(k) for k in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS")},
    }
    if matrix_path is not None and labels_path is not None:
        meta["inputs"] = {
            "matrix": {"path": str(matrix_path), "sha256": _file_sha256(matrix_path)},
            "labels": {"path": str(labels_path), "sha256": _file_sha256(labels_path)},
        }
    if lab is not None:
        meta["label_mapping"] = lab.attrs.get("label_mapping")
    return meta


def _summary(values):
    a = np.asarray(values, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return {"median": float("nan"), "q95": float("nan"),
                "max": float("nan"), "n_valid": 0}
    return {"median": float(np.median(a)),
            "q95": float(np.quantile(a, 0.95)),
            "max": float(np.max(a)), "n_valid": int(len(a))}


def _empirical_p(null_values, observed):
    """只在相应统计量有效的置换上计算；b、R 与 p 同时返回。"""
    a = np.asarray(null_values, dtype=float)
    a = a[np.isfinite(a)]
    if not np.isfinite(observed) or len(a) == 0:
        return {"b": 0, "n_valid": int(len(a)), "p": float("nan")}
    b = int(np.sum(a >= observed))
    return {"b": b, "n_valid": int(len(a)),
            "p": float((1 + b) / (len(a) + 1))}


def _pick_ref(df, ref, column):
    m = df[(df.selector == ref["selector"]) & (df.k == ref["k"])
           & (df.penalty == ref["penalty"]) & (df.scaling == ref["scaling"])]
    if len(m) != 1:
        return float("nan")
    return float(m[column].iloc[0])


def _best_valid(df, column):
    a = pd.to_numeric(df[column], errors="coerce").dropna().values
    return float(np.max(a)) if len(a) else float("nan")


def _null_loop(X, y, n_perm, leaky, ref, rng, label, groups=None,
               auc_donor=False, n_splits=5, require_complete=True,
               random_state=0, fold_seed=0):
    """每次置换只拟合一次；观测与所有置换共用同一 fold seed。"""
    best = {"raw": [], "flip": []}
    single = {"raw": [], "flip": []}
    variant_rows, fold_logs, perm_logs = [], [], []
    for i in range(n_perm):
        yp = permute_labels(y, groups, rng)
        d, _ = best_of_variants(
            X, yp, leaky=leaky, seed=fold_seed, n_splits=n_splits, groups=groups,
            auc_donor=auc_donor, flip=True, require_complete=require_complete,
            random_state=random_state)
        paired = d[["auc_raw", "auc_flip"]].dropna()
        if not np.allclose(paired["auc_flip"],
                           np.maximum(paired["auc_raw"], 1.0 - paired["auc_raw"]),
                           rtol=0, atol=1e-12):
            raise AssertionError(f"{label} 置换 {i} 的配置级 raw/flip 配对失败。")
        for direction in ("raw", "flip"):
            best[direction].append(_best_valid(d, f"auc_{direction}"))
            single[direction].append(_pick_ref(d, ref, f"auc_{direction}"))
        if (np.isfinite(best["raw"][-1]) and np.isfinite(best["flip"][-1])
                and best["flip"][-1] + 1e-12 < best["raw"][-1]):
            raise AssertionError(f"{label} 置换 {i} 违反 grid-max 单调性。")
        n_valid = int(d["valid"].sum())
        perm_logs.append({
            "perm": i,
            "fold_seed": int(fold_seed),
            "permutation_label_sha256": hashlib.sha256(
                np.ascontiguousarray(yp.astype(np.int64)).tobytes()).hexdigest(),
            "fold_assignment_sha256": d.attrs["fold_assignment_sha256"],
            "n_valid_configs": n_valid,
            "n_invalid_configs": int(len(d) - n_valid),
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
        if (i + 1) % max(1, n_perm // 10) == 0:
            med = _summary(best["flip"])["median"]
            print(f"  [{label}] 置换 {i+1}/{n_perm}  当前 flip 零分布中位 "
                  f"{med:.3f}", flush=True)
    return {
        "best": {k: np.asarray(v, dtype=float) for k, v in best.items()},
        "single": {k: np.asarray(v, dtype=float) for k, v in single.items()},
        "variants": pd.concat(variant_rows, ignore_index=True),
        "fold_diagnostics": fold_logs, "permutation_diagnostics": perm_logs,
    }


def _store_null(res, prefix, run, obs_best, obs_single, primary):
    """保存新 paired 字段，同时保留旧字段作为 primary 方向别名。"""
    for stat, observed in (("best", obs_best), ("single", obs_single)):
        for direction in ("raw", "flip"):
            values = run[stat][direction]
            summ = _summary(values)
            emp = _empirical_p(values, observed[direction])
            for key in ("median", "q95", "max"):
                res[f"null_{prefix}{stat}_{key}_{direction}"] = summ[key]
            res[f"null_{prefix}{stat}_{direction}_all"] = _json_values(values)
            res[f"b_{prefix}{stat}_of_variants_{direction}" if stat == "best"
                else f"b_{prefix}single_{direction}"] = emp["b"]
            res[f"n_valid_{prefix}{stat}_{direction}"] = emp["n_valid"]
            res[f"p_{prefix}{stat}_of_variants_{direction}" if stat == "best"
                else f"p_{prefix}single_{direction}"] = emp["p"]
        values = run[stat][primary]
        summ = _summary(values)
        emp = _empirical_p(values, observed[primary])
        for key in ("median", "q95", "max"):
            res[f"null_{prefix}{stat}_{key}"] = summ[key]
        res[f"null_{prefix}{stat}_all"] = _json_values(values)
        if stat == "best":
            res[f"p_{prefix}best_of_variants"] = emp["p"]
            res[f"b_{prefix}best_of_variants"] = emp["b"]
        else:
            res[f"p_{prefix}single"] = emp["p"]
            res[f"b_{prefix}single"] = emp["b"]
        res[f"n_valid_{prefix}{stat}"] = emp["n_valid"]
    res[f"null_{prefix}variants"] = _records(run["variants"])
    res[f"null_{prefix}permutation_diagnostics"] = run["permutation_diagnostics"]
    res[f"null_{prefix}fold_diagnostics"] = run["fold_diagnostics"]


def analyze(X, y, n_perm=200, seed=0, null_modes=("leaky",), groups=None,
            auc_donor=False, flip=True, n_splits=5, require_complete=True,
            random_state=0):
    gmode = "无分组（自由置换 + 普通分层 CV）"
    if groups is not None:
        df_g = pd.DataFrame({"y": y, "g": groups})
        nun = df_g.groupby("g")["y"].nunique()
        sizes = df_g.groupby("g").size()
        if (nun == 1).all():
            gmode = f"组级置换 + 分组 CV（{df_g['g'].nunique()} 组）"
        elif ((sizes == 2).all() and (nun == 2).all()):
            gmode = f"配对内交换 + 分组 CV（{df_g['g'].nunique()} 对）"
        if auc_donor and not (nun == 1).all():
            raise ValueError(
                "供体级 AUC 仅适用于组内标签唯一的数据集；"
                "配对内交换结构下供体均值无分类意义。")
    print(f"数据：{X.shape[0]} 样本 × {X.shape[1]} 基因；阳性 {int(y.sum())} / 阴性 {int((1-y).sum())}")
    print(f"结构：{gmode}")
    print()

    df_obs, obs_best = best_of_variants(
        X, y, leaky=True, seed=seed, n_splits=n_splits, groups=groups,
        auc_donor=auc_donor, flip=flip, require_complete=require_complete,
        random_state=random_state)
    df_nest, nest_best = best_of_variants(
        X, y, leaky=False, seed=seed, n_splits=n_splits, groups=groups,
        auc_donor=auc_donor, flip=flip, require_complete=require_complete,
        random_state=random_state)

    print("== 观测结果（真实标签）")
    print(f"  泄漏模式（全样本选特征）最佳 AUC : {obs_best:.3f}")
    print(f"  嵌套模式（折内选特征）  最佳 AUC : {nest_best:.3f}")
    print(f"  协议差值                       : {obs_best - nest_best:+.3f}")
    print()

    ref = {"selector": "ttest", "k": 20, "penalty": "l2", "scaling": "zscore"}

    primary = "flip" if flip else "raw"
    obs_best_pair = {d: _best_valid(df_obs, f"auc_{d}") for d in ("raw", "flip")}
    nest_best_pair = {d: _best_valid(df_nest, f"auc_{d}") for d in ("raw", "flip")}
    obs_single_pair = {d: _pick_ref(df_obs, ref, f"auc_{d}") for d in ("raw", "flip")}
    obs_single_nested_pair = {d: _pick_ref(df_nest, ref, f"auc_{d}")
                              for d in ("raw", "flip")}
    obs_single = obs_single_pair[primary]
    obs_single_nested = obs_single_nested_pair[primary]
    n_variants = len(df_obs)

    res = {
        "protocol_version": "paired-oof-common-seed-v2",
        "n_samples": int(X.shape[0]), "n_genes": int(X.shape[1]),
        "n_positive": int(y.sum()), "group_structure": gmode,
        "auc_level": "donor" if auc_donor else "sample",
        "direction_maximized": bool(flip), "primary_direction": primary,
        "require_complete_oof": bool(require_complete),
        "incomplete_oof_rule": "invalid_configuration",
        "empirical_p_rule": "(1+b)/(1+R_valid), calculated separately for each statistic",
        "n_splits": int(n_splits), "seed": int(seed),
        "shared_permutation_seed_across_protocols": True,
        "fold_seed_rule": "common fixed seed for observed and every permutation",
        "random_state": int(random_state),
        "solver_settings": {
            "LinearSVC": {"C": 0.1, "max_iter": 5000, "dual": "auto",
                          "tol": 1e-4, "random_state": int(random_state),
                          "class_weight": "balanced"},
            "LogisticRegression": {"C": 0.1, "max_iter": 2000, "tol": 1e-4,
                                   "random_state": int(random_state),
                                   "class_weight": "balanced"},
        },
        "nested_scaling": "per-fold (scaler re-fit on each training fold)",
        "obs_best_leaky": obs_best, "obs_best_nested": nest_best,
        "obs_single_leaky": obs_single, "obs_single_nested": obs_single_nested,
        "obs_best_leaky_raw": obs_best_pair["raw"],
        "obs_best_leaky_flip": obs_best_pair["flip"],
        "obs_best_nested_raw": nest_best_pair["raw"],
        "obs_best_nested_flip": nest_best_pair["flip"],
        "obs_single_leaky_raw": obs_single_pair["raw"],
        "obs_single_leaky_flip": obs_single_pair["flip"],
        "obs_single_nested_raw": obs_single_nested_pair["raw"],
        "obs_single_nested_flip": obs_single_nested_pair["flip"],
        "protocol_contrast_obs": obs_best - nest_best,
        "leakage_inflation": obs_best - nest_best,
        "n_perm": n_perm, "n_variants": n_variants,
        "n_valid_obs_leaky": int(df_obs["valid"].sum()),
        "n_valid_obs_nested": int(df_nest["valid"].sum()),
        "obs_variants": _records(df_obs),
        "obs_nested_variants": _records(df_nest),
        "obs_fold_diagnostics_leaky": df_obs.attrs["fold_diagnostics"],
        "obs_fold_diagnostics_nested": df_nest.attrs["fold_diagnostics"],
        "obs_fold_assignment_sha256_leaky": df_obs.attrs["fold_assignment_sha256"],
        "obs_fold_assignment_sha256_nested": df_nest.attrs["fold_assignment_sha256"],
    }

    if "leaky" in null_modes:
        run = _null_loop(
            X, y, n_perm, True, ref, np.random.default_rng(seed), "泄漏", groups=groups,
            auc_donor=auc_donor, n_splits=n_splits,
            require_complete=require_complete, random_state=random_state,
            fold_seed=seed)
        _store_null(res, "", run, obs_best_pair, obs_single_pair, primary)
        best_med = res["null_best_median"]
        best_q95 = res["null_best_q95"]
        single_q95 = res["null_single_q95"]
        print()
        print("== 零校准（泄漏协议；raw/flip 来自同一 OOF）")
        print(f"  零分布（多版本最大值） 中位 {best_med:.3f}  95分位 {best_q95:.3f}")
        print(f"  零分布（单一预设版本）   95分位 {single_q95:.3f}")
        print(f"  经验 p（多版本取最大, 观测 {obs_best:.3f}）: "
              f"{res['p_best_of_variants']:.4f}")
        print(f"  → 配置搜索：{n_variants} 个配置，单配置 q95 {single_q95:.3f}，"
              f"网格 q95 {best_q95:.3f}")

    if "nested" in null_modes:
        run = _null_loop(
            X, y, n_perm, False, ref, np.random.default_rng(seed), "嵌套", groups=groups,
            auc_donor=auc_donor, n_splits=n_splits,
            require_complete=require_complete, random_state=random_state,
            fold_seed=seed)
        _store_null(res, "nested_", run, nest_best_pair,
                    obs_single_nested_pair, primary)
        print()
        print("== 零校准（折内协议；raw/flip 来自同一 OOF）")
        print(f"  零分布（多版本最大值） 中位 {res['null_nested_best_median']:.3f}  "
              f"95分位 {res['null_nested_best_q95']:.3f}")
        print(f"  零分布（单一预设版本）   95分位 {res['null_nested_single_q95']:.3f}")
        print(f"  经验 p（多版本取最大, 观测 {nest_best:.3f}）: "
              f"{res['p_nested_best_of_variants']:.4f}")

    return res


# --------------------------------------------------------------------------
# 自检
# --------------------------------------------------------------------------


def paired_selftest():
    """快速验证配对派生、完整 OOF、确定性和经验 p 计数。"""
    rng = np.random.default_rng(20261128)
    n, g = 40, 80
    X = rng.normal(size=(n, g))
    y = np.array([0] * (n // 2) + [1] * (n // 2))
    rng.shuffle(y)
    for leaky in (True, False):
        d1 = _evaluate(X, y, leaky=leaky, seed=7, selectors=["svmrfe"],
                       require_complete=True, random_state=19)
        d2 = _evaluate(X, y, leaky=leaky, seed=7, selectors=["svmrfe"],
                       require_complete=True, random_state=19)
        assert len(d1) == 12 and d1["valid"].all() and d1["oof_complete"].all()
        assert np.allclose(d1["auc_raw"], d2["auc_raw"], rtol=0, atol=1e-12)
        assert np.allclose(d1["auc_flip"],
                           np.maximum(d1["auc_raw"], 1.0 - d1["auc_raw"]),
                           rtol=0, atol=1e-12)
        assert _best_valid(d1, "auc_flip") + 1e-12 >= _best_valid(d1, "auc_raw")
        assert len(d1.attrs["fold_diagnostics"]) == 5
    incomplete = np.full(n, 0.5)
    incomplete[0] = np.nan
    bad = _oof_auc_pair(y, incomplete, require_complete=True)
    legacy = _oof_auc_pair(y, incomplete, require_complete=False)
    assert not bad["valid"] and bad["invalid_reason"] == "incomplete_oof"
    assert legacy["valid"] and legacy["auc_raw"] == 0.5  # 旧口径仅作敏感性对照
    emp = _empirical_p(np.array([0.5, 0.6]), 0.55)
    assert emp == {"b": 1, "n_valid": 2, "p": 2 / 3}
    y_group = np.array([0, 0, 1, 1])
    groups = np.array(["a", "a", "b", "b"])
    gp = permute_labels(y_group, groups, np.random.default_rng(1))
    assert sorted(gp) == sorted(y_group)
    y_pair = np.array([0, 1, 0, 1])
    pp = permute_labels(y_pair, groups, np.random.default_rng(1))
    assert np.all(pp.reshape(2, 2).sum(axis=1) == 1)
    print("PAIRED_OOF_SELFTEST_OK")


def selftest():
    rng = np.random.default_rng(42)
    n, g = 120, 2000
    base = rng.normal(0, 1, size=(n, g))

    for tag, signal in (("有真信号", True), ("纯噪声", False)):
        X = base.copy()
        y = np.array([0] * (n // 2) + [1] * (n // 2))
        rng.shuffle(y)
        if signal:
            for j in range(30):  # 30 个基因真的与结局相关
                X[:, j] += y * rng.uniform(0.8, 1.5)
        print("=" * 62)
        print(f"场景：{tag}")
        print("=" * 62)
        res = analyze(X, y, n_perm=40, seed=1)
        print()
        verdict = "可检出真实信号" if res["p_best_of_variants"] < 0.05 else "判定为不可区分于噪声"
        print(f"结论：{verdict}（p={res['p_best_of_variants']:.4f}）")
        print()


def main():
    ap = argparse.ArgumentParser(description="流程零校准：标签置换下常规生信流程的 AUC 分布")
    ap.add_argument("--matrix", help="表达矩阵 csv（行=基因，列=样本）")
    ap.add_argument("--labels", help="标签 csv（sample,label）")
    ap.add_argument("--perm", type=int, default=200, help="置换次数，默认 200")
    ap.add_argument("--seed", type=int, default=0, help="置换与观测折划分种子，默认 0")
    ap.add_argument("--n-splits", type=int, default=5, help="交叉验证折数，默认 5")
    ap.add_argument("--allow-incomplete-oof", action="store_true",
                    help="仅用于旧 80% 覆盖口径敏感性分析；主分析请勿使用")
    ap.add_argument("--null-mode", choices=["leaky", "nested", "both"], default="leaky",
                    help="置换零分布的评估口径：leaky=泄漏流程（默认）；nested=嵌套流程；both=两者都跑")
    ap.add_argument("--out", default="null_calibration_result.json", help="结果输出路径")
    ap.add_argument("--selftest", action="store_true", help="用合成数据自检")
    ap.add_argument("--selftest-paired", action="store_true",
                    help="快速验证 paired-OOF、完整覆盖、单调性与确定性")
    ap.add_argument("--diagnose-flip", action="store_true",
                    help="分解嵌套+单一变体零分布偏移机制（翻转 vs 抽样噪声）")
    ap.add_argument("--donor-auc", action="store_true",
                    help="供体级 AUC（等供体权重）：每位供体的 OOF 概率取均值。"
                         "仅适用于组内标签唯一的数据集（如 GSE43974）")
    ap.add_argument("--no-flip", action="store_true",
                    help="仅将旧兼容字段的主方向设为 fixed/raw；raw 与 flip 仍由同一 OOF 同时输出")
    args = ap.parse_args()

    if args.selftest:
        selftest()
        return
    if args.selftest_paired:
        paired_selftest()
        return
    if not args.matrix or not args.labels:
        ap.print_help()
        sys.exit(1)

    if args.diagnose_flip:
        X, y, lab = load_inputs(args.matrix, args.labels)
        groups = lab["group"].values if "group" in lab.columns else None
        if groups is None:
            print("[提示] labels.csv 无 group 列，按无配对数据处理。")
        res = diagnostic_flip(X, y, n_perm=args.perm, seed=args.seed, groups=groups)
        res["runtime"] = _runtime_metadata(args.matrix, args.labels, lab)
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(_json_safe(res), f, ensure_ascii=False, indent=2,
                      allow_nan=False)
        print(f"\n诊断结果已写入 {args.out}")
        return

    modes = ("leaky", "nested") if args.null_mode == "both" else (args.null_mode,)
    X, y, lab = load_inputs(args.matrix, args.labels)
    groups = lab["group"].values if "group" in lab.columns else None
    if groups is None:
        print("[提示] labels.csv 无 group 列，按无配对数据处理（自由置换 + 普通分层 CV）。")
    res = analyze(X, y, n_perm=args.perm, seed=args.seed, null_modes=modes,
                  groups=groups, auc_donor=args.donor_auc, flip=not args.no_flip,
                  n_splits=args.n_splits,
                  require_complete=not args.allow_incomplete_oof)
    res["runtime"] = _runtime_metadata(args.matrix, args.labels, lab)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(_json_safe(res), f, ensure_ascii=False, indent=2,
                  allow_nan=False)
    print(f"\n结果已写入 {args.out}")


if __name__ == "__main__":
    main()
