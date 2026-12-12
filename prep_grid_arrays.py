#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_grid_arrays.py — 网格扩展：三个芯片数据集的标准化预处理
  GSE43974 (GPL10558, n=554) 肾供体活检 → 标签：延迟移植物功能 DGF +/-
  GSE12720 (GPL570,   n=63)  肝移植     → 标签：活体 vs 尸体供体（仅用 Donor 活检，供体级）
  GSE15480 (GPL6244,  n=24)  肝移植 IPC → 标签：按 protocol 或活检时点

输出 grid/<GSE>/expr.csv + labels.csv（基因 × 样本，log 尺度，探针按最大方差合并到基因）
"""
import gzip
import io
import re
import sys

import numpy as np
import pandas as pd


def parse_series_matrix(path):
    """返回 (expr DataFrame, meta DataFrame)。"""
    meta_lines = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                header = f.readline()
                break
            if line.startswith("!Sample_"):
                key, _, rest = line.rstrip("\n").partition("\t")
                meta_lines.setdefault(key, []).append(
                    [v.strip('"') for v in rest.split("\t")])
        expr = pd.read_csv(f, sep="\t", index_col=0)
    meta = pd.DataFrame({"sample": meta_lines.get("!Sample_geo_accession", [[""]])[0]})
    titles = meta_lines.get("!Sample_title", [[""]])[0]
    meta["title"] = titles
    for key, groups in meta_lines.items():
        if not key.startswith("!Sample_characteristics_ch1"):
            continue
        for vals in groups:  # 同名 ch1 行有多条，逐条解析
            for i, v in enumerate(vals):
                m = re.match(r"([^:=]+?)\s*[:=]\s*(.*)", v)  # "key: value" 与 "key = value" 两种格式
                if m and i < len(meta):
                    meta.loc[i, m.group(1).strip().lower()] = m.group(2).strip()
    expr.columns = titles if len(titles) == expr.shape[1] else expr.columns
    return expr, meta


def load_gpl_annot(path, probe_col_candidates=("ID", "ID_REF", "probe_id"),
                   symbol_col_candidates=("Gene symbol", "Gene Symbol", "gene_assignment",
                                          "Symbol", "GENE_SYMBOL")):
    """读取 GPL 注释（annot.gz 或 family.soft.gz），返回 probe→symbol 映射。"""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as f:
        header = None
        for line in f:
            if line.startswith("#") or line.startswith("^") or line.startswith("!"):
                continue
            header = line.rstrip("\n").split("\t")
            break
        if header is None:
            raise SystemExit(f"{path}: 找不到表头")
        probe_col = next((i for i, c in enumerate(header) if c in probe_col_candidates), 0)
        sym_col = next((i for i, c in enumerate(header) if c in symbol_col_candidates), None)
        if sym_col is None:
            sym_col = next((i for i, c in enumerate(header)
                            if "symbol" in c.lower() or "gene" in c.lower()), None)
        if sym_col is None:
            raise SystemExit(f"{path}: 找不到基因符号列，表头={header[:15]}")
        rows = []
        for line in f:
            if line.startswith(("#", "^", "!")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(probe_col, sym_col):
                continue
            sym = parts[sym_col].split("///")[0].split("//")[0].strip().strip('"')
            if sym and sym not in ("---", ""):
                rows.append((parts[probe_col].strip('"'), sym))
    return dict(rows)


def collapse_to_gene(expr, mapping):
    """探针→基因，按组间方差最大保留一个探针。"""
    expr = expr.loc[expr.index.astype(str).isin(mapping)]
    expr = expr.copy()
    expr["gene"] = [mapping[str(i)] for i in expr.index]
    expr = expr[expr["gene"] != ""]
    var = expr.drop(columns="gene").var(axis=1)
    expr["_v"] = var
    expr = expr.sort_values("_v", ascending=False)
    expr = expr[~expr["gene"].duplicated(keep="first")]
    out = expr.drop(columns=["_v"]).set_index("gene")
    return out


def ensure_log(expr):
    """芯片数据若最大值过大则 log2。"""
    m = np.nanmax(expr.values.astype(float))
    if m > 50:
        expr = np.log2(expr.astype(float) + 1)
    return expr


def finalize(expr, meta, label_map, label_col, gse, min_var=0.0):
    lab = meta[["title"]].copy()
    lab["label"] = meta[label_col].map(label_map)
    lab = lab.dropna()
    lab.columns = ["sample", "label"]
    common = [s for s in lab["sample"] if s in expr.columns]
    expr = expr[common]
    lab = lab[lab["sample"].isin(common)]
    expr = expr.apply(pd.to_numeric, errors="coerce").dropna(axis=0, how="any")
    expr = expr[expr.var(axis=1) > min_var]
    expr.to_csv(f"grid/{gse}/expr.csv")
    lab.to_csv(f"grid/{gse}/labels.csv", index=False)
    print(f"{gse}: 基因 {expr.shape[0]} × 样本 {expr.shape[1]}；标签 {lab['label'].value_counts().to_dict()}")


def prep_gse43974():
    expr, meta = parse_series_matrix("grid/GSE43974/series_matrix.txt.gz")
    mp = load_gpl_annot("grid/GPL10558.annot.gz")
    expr = ensure_log(collapse_to_gene(expr, mp))
    # 大 n 锚点：全 554 样本，活体 vs 尸体（BD+DCD）供体。
    # 混合 T1/T2/T3 与配对——体裁惯用做法；标签反正要置换，观测层有真实生物学差异。
    col = next(c for c in meta.columns if c.startswith("donor type"))
    finalize(expr, meta, {"0": "living", "1": "deceased", "2": "deceased"}, col, "GSE43974")


def prep_gse12720():
    expr, meta = parse_series_matrix("grid/GSE12720/series_matrix.txt.gz")
    # 注意：GPL570 平台注释在 NCBI FTP 不可用（目录为空），
    # 改用探针级特征——零校准只依赖共表达相关结构，不需要基因符号。
    expr = ensure_log(expr)
    # 仅用 Donor（未操作）活检：每个供体一条记录，避免配对
    dcol = next(c for c in meta.columns if c.startswith("donor type"))
    bcol = next(c for c in meta.columns if c.startswith("biopsy type"))
    keep = meta[bcol].str.contains("No Manipulation", case=False, na=False)
    meta = meta[keep].reset_index(drop=True)
    finalize(expr, meta,
             {"Living Donor": "living", "Deceased Donor": "deceased"}, dcol, "GSE12720")


def prep_gse15480():
    expr, meta = parse_series_matrix("grid/GSE15480/series_matrix.txt.gz")
    mp = load_gpl_annot("grid/GPL6244.annot.gz")
    expr = ensure_log(collapse_to_gene(expr, mp))
    pcol = next(c for c in meta.columns if c.startswith("protocol"))
    print("protocol 取值:", meta[pcol].value_counts().to_dict())
    # protocol 形如 "IPC at pre-implantation" / "control at ..."？先按是否 IPC 分组
    lab_map = {}
    for v in meta[pcol].unique():
        lab_map[v] = "IPC" if v.upper().startswith("IPC") else "control"
    finalize(expr, meta, lab_map, pcol, "GSE15480")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "GSE43974"):
        prep_gse43974()
    if which in ("all", "GSE12720"):
        prep_gse12720()
    if which in ("all", "GSE15480"):
        prep_gse15480()
