#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_gse151648.py — GSE151648（人肝移植 IRI，40 供体 × 术前/术后双活检）预处理
输出：
  gse151648/expr_logcpm.csv      基因 × 样本（log2 CPM，过滤低表达后）
  gse151648/labels_time_all.csv  全部 80 样本：Post vs Pre（体裁惯用的非配对处理）
  gse151648/labels_iri_bx2.csv   仅 Bx2 术后 40 样本：IRI+ vs IRI-（供体级表型，无重复测量）
"""
import gzip
import re

import numpy as np
import pandas as pd

# ---------- 1. 从 series matrix 解析样本标签 ----------
def parse_meta(path):
    titles, chars = None, []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([t.strip('"') for t in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    meta = pd.DataFrame({"sample": titles})
    for ch in chars:
        for i, v in enumerate(ch):
            m = re.match(r"([^:]+):\s*(.+)", v)
            if m:
                meta.loc[i, m.group(1).strip().lower()] = m.group(2).strip()
    return meta

meta = parse_meta("gse151648/series_matrix.txt.gz")
print(meta["timepoint"].value_counts().to_dict(), meta["iri"].value_counts().to_dict())

# ---------- 2. counts → 过滤 → logCPM ----------
counts = pd.read_csv("gse151648/counts.txt.gz", sep="\t", index_col=0)
counts = counts[meta["sample"]]  # 按 meta 顺序对齐
lib = counts.sum(axis=0)
cpm = counts.div(lib, axis=1) * 1e6

# 低表达过滤：至少在一半最小组样本数中 CPM>=1
min_group = min((meta["timepoint"] == "Pre-transplant").sum(),
                (meta["timepoint"] == "Post-transplant").sum())
keep = (cpm >= 1).sum(axis=1) >= (min_group // 2)
expr = np.log2(cpm.loc[keep] + 0.5)
expr.index = expr.index.str.replace(r"\.\d+$", "", regex=True)
expr = expr[~expr.index.duplicated(keep="first")]
print(f"基因 {counts.shape[0]} → 过滤后 {expr.shape[0]}；样本 {expr.shape[1]}")
expr.to_csv("gse151648/expr_logcpm.csv")

# ---------- 3. 两套标签 ----------
# A. Post vs Pre（全 80 样本；体裁惯用的非配对做法——配对结构被忽略）
lab_a = pd.DataFrame({
    "sample": meta["sample"],
    "label": meta["timepoint"].map({"Pre-transplant": "Pre", "Post-transplant": "Post"}),
})
lab_a.to_csv("gse151648/labels_time_all.csv", index=False)
print("A 设计（Post vs Pre, n=80）:", lab_a["label"].value_counts().to_dict())

# B. 仅 Bx2（术后），IRI+ vs IRI-（供体级表型，每个供体只出现一次）
m_bx2 = meta["sample"].str.endswith("Bx2")
lab_b = pd.DataFrame({
    "sample": meta.loc[m_bx2, "sample"],
    "label": meta.loc[m_bx2, "iri"].map({"IRI+": "IRIpos", "IRI-": "IRIneg"}),
})
lab_b.to_csv("gse151648/labels_iri_bx2.csv", index=False)
print("B 设计（IRI+ vs IRI-, 仅 Bx2, n=40）:", lab_b["label"].value_counts().to_dict())
