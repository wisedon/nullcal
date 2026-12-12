#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_subsample_fix_s4.py

修复 GSE43974_sub60_s4：原抽取仅 2 个 living 供体，分组 CV 折内缺类导致 AUC=nan。
用约束重抽（living ≥ 4 个供体），种子 104。
"""
import os
import numpy as np
import pandas as pd

BASE = "grid/GSE43974"
TARGET = 60
MIN_LIVING = 4

lab = pd.read_csv(os.path.join(BASE, "labels.csv"))
expr = pd.read_csv(os.path.join(BASE, "expr.csv"), index_col=0)

gsize = lab.groupby("group").size()
glabel = lab.groupby("group")["label"].first()
living_groups = list(glabel[glabel == "living"].index)
deceased_groups = list(glabel[glabel == "deceased"].index)
p_living = float((glabel == "living").mean())

picked = None
for seed in range(104, 200):
    rng = np.random.default_rng(seed)
    lp = list(rng.permutation(living_groups))
    dp = list(rng.permutation(deceased_groups))
    i_l = i_d = 0
    cum = 0
    cand = []
    while cum < TARGET:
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
        cand.append(g)
        cum += gsize[g]
    n_liv = sum(1 for g in cand if glabel[g] == "living")
    if n_liv >= MIN_LIVING:
        picked = cand
        print(f"seed {seed}: {cum} 样本, {len(cand)} 供体, living {n_liv}")
        break

assert picked is not None, "未找到满足约束的抽取"
sub_lab = lab[lab["group"].isin(picked)].copy()
cols = [c for c in expr.columns if c in set(sub_lab["sample"])]
outdir = f"grid/GSE43974_sub60_s4"
sub_expr = expr[cols]
sub_expr.to_csv(os.path.join(outdir, "expr.csv"))
sub_lab.to_csv(os.path.join(outdir, "labels.csv"), index=False)
npos = int((sub_lab["label"] == "deceased").sum())
print(f"{outdir}: {len(sub_lab)} 样本, {sub_lab['group'].nunique()} 供体, "
      f"deceased {npos} / living {len(sub_lab) - npos}")
