#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_subsample_multi.py

GSE43974 供体级子抽样的多种子版本：对每个目标 n，用不同种子独立抽取整供体，
用于估计子抽样 n 梯度的抽样区间（回应"单一路径依赖"批评）。

与 prep_subsample.py 的区别：
- 每个 (n, seed) 独立抽取，不做嵌套前缀（区间估计更干净）；
- 按原始类别比例抽样（living ≈ 13%）。

输出：grid/GSE43974_sub{n}_s{seed}/expr.csv, labels.csv
"""
import os
import sys
import numpy as np
import pandas as pd

BASE = "grid/GSE43974"
TARGETS = [60, 100, 150, 200, 300, 400]
SEEDS = [2, 3, 4, 5]  # seed 7 的单次路径已存在（GSE43974_sub{n}）

lab = pd.read_csv(os.path.join(BASE, "labels.csv"))
expr = pd.read_csv(os.path.join(BASE, "expr.csv"), index_col=0)

gsize = lab.groupby("group").size()
glabel = lab.groupby("group")["label"].first()
living_groups = list(glabel[glabel == "living"].index)
deceased_groups = list(glabel[glabel == "deceased"].index)
p_living = float((glabel == "living").mean())

for seed in SEEDS:
    rng = np.random.default_rng(seed)
    for target in TARGETS:
        lp = list(rng.permutation(living_groups))
        dp = list(rng.permutation(deceased_groups))
        i_l = i_d = 0
        cum = 0
        picked = []
        while cum < target:
            take_living = rng.random() < p_living
            pool, idx = (lp, i_l) if take_living else (dp, i_d)
            if idx >= len(pool):
                pool, idx = (dp, i_d) if take_living else (lp, i_l)
            if idx >= len(pool):
                break
            g = pool[idx]
            if take_living:
                i_l += 1
            else:
                i_d += 1
            picked.append(g)
            cum += gsize[g]
        sub_lab = lab[lab["group"].isin(picked)].copy()
        cols = [c for c in expr.columns if c in set(sub_lab["sample"])]
        sub_expr = expr[cols]
        outdir = f"grid/GSE43974_sub{target}_s{seed}"
        os.makedirs(outdir, exist_ok=True)
        sub_expr.to_csv(os.path.join(outdir, "expr.csv"))
        sub_lab.to_csv(os.path.join(outdir, "labels.csv"), index=False)
        npos = int((sub_lab["label"] == "deceased").sum())
        print(f"{outdir}: {len(sub_lab)} 样本, {sub_lab['group'].nunique()} 供体, "
              f"deceased {npos} / living {len(sub_lab) - npos}")
print("done")
