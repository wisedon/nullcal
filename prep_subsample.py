#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_subsample.py

从 GSE43974 按供体（group）整体子抽样，构造同一数据集内的 n 梯度。
供体标签是供体属性（deceased/living），故必须整供体取样，
不能按样本随机抽（否则会拆散同一供体的多时间点样本，且改变置换结构）。

用法：
  python prep_subsample.py
输出：
  grid/GSE43974_sub{n}/expr.csv, labels.csv
"""
import os
import numpy as np
import pandas as pd

BASE = "grid/GSE43974"
TARGETS = [60, 100, 150, 200, 300, 400]
SEED = 7

lab = pd.read_csv(os.path.join(BASE, "labels.csv"))
expr = pd.read_csv(os.path.join(BASE, "expr.csv"), index_col=0)

groups = lab["group"].unique()
rng = np.random.default_rng(SEED)
order = rng.permutation(groups)

# 每个供体的样本数与标签
gsize = lab.groupby("group").size()
glabel = lab.groupby("group")["label"].first()

# 按随机顺序累积供体，直到达到目标样本量；同时保持两类标签大致平衡
# 做法：在随机序列中分别累积两类供体
cum = 0
picked = []
cut_points = {}
living_pool = [g for g in order if glabel[g] == "living"]
deceased_pool = [g for g in order if glabel[g] == "deceased"]

ti = iter(TARGETS)
target = next(ti)
i_l = i_d = 0
while target is not None:
    # 交替从两类中取供体，逼近 71:483 的自然比例不可取（小 n 时不稳定），
    # 改为按原始类别比例抽样：living 约占 13%
    take_living = rng.random() < (glabel == "living").mean()
    pool, idx = (living_pool, i_l) if take_living else (deceased_pool, i_d)
    if idx >= len(pool):
        pool, idx = (deceased_pool, i_d) if take_living else (living_pool, i_l)
    if idx >= len(pool):
        break
    g = pool[idx]
    if take_living:
        i_l += 1
    else:
        i_d += 1
    picked.append(g)
    cum += gsize[g]
    while target is not None and cum >= target:
        cut_points[target] = list(picked)
        target = next(ti, None)

for n, gs in cut_points.items():
    sub_lab = lab[lab["group"].isin(gs)].copy()
    cols = [c for c in expr.columns if c in set(sub_lab["sample"])]
    sub_expr = expr[cols]
    outdir = f"grid/GSE43974_sub{n}"
    os.makedirs(outdir, exist_ok=True)
    sub_expr.to_csv(os.path.join(outdir, "expr.csv"))
    sub_lab.to_csv(os.path.join(outdir, "labels.csv"), index=False)
    npos = int((sub_lab["label"] == "deceased").sum())
    print(f"{outdir}: {len(sub_lab)} 样本, {sub_lab['group'].nunique()} 供体, "
          f"deceased {npos} / living {len(sub_lab) - npos}")
