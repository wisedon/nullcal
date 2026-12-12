#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pipeline_survey.py — 围术期 hub-gene 论文"标准流程"方法学调查
=============================================================
用途：NULL-CAL 选题的第 1 周任务。从 PubMed/PMC 抓取围术期并发症
（POCD/POD/VILI/IRI/围术期AKI）方向的 hub-gene 生信论文全文，
解析方法学段落，统计"标准流程"各组件的真实使用频率。

输出：
  - survey_results.json : 每篇论文的组件检出矩阵
  - 终端打印汇总频率表

用法：
  python pipeline_survey.py [--n 40] [--out survey_results.json]
"""

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
IDCONV = "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"
UA = {"User-Agent": "pipeline-survey/1.0 (methodology research)"}

QUERY = (
    '(("hub gene"[Title/Abstract] OR "hub genes"[Title/Abstract]) AND '
    '("postoperative cognitive"[Title/Abstract] OR "postoperative delirium"[Title/Abstract] OR '
    '"ventilator-induced lung injury"[Title/Abstract] OR "ischemia-reperfusion"[Title/Abstract] OR '
    '"ischemia/reperfusion"[Title/Abstract] OR '
    '("acute kidney injury"[Title/Abstract] AND (surgery[Title/Abstract] OR surgical[Title/Abstract] '
    'OR perioperative[Title/Abstract] OR postoperative[Title/Abstract]))) AND 2021:2026[dp]) '
    'NOT review[Publication Type]'
)

# 流程组件 → 方法学文本中的检测正则（不区分大小写）
COMPONENTS = {
    "limma": r"\blimma\b",
    "DESeq2": r"\bDESeq2\b",
    "edgeR": r"\bedgeR\b",
    "WGCNA": r"\bWGCNA\b|weighted (?:gene )?co-?expression network",
    "PPI/STRING": r"\bSTRING\b|protein[- ]protein interaction",
    "cytoHubba": r"cytohubba",
    "MCODE": r"\bMCODE\b",
    "LASSO": r"\bLASSO\b|least absolute shrinkage",
    "SVM-RFE": r"SVM[- ]?RFE|recursive feature elimination",
    "随机森林": r"random forest",
    "Boruta": r"\bBoruta\b",
    "XGBoost": r"XGBoost",
    "GO富集": r"Gene Ontology|\bGO\b enrichment|\bGO\b analysis|\bGO\b functional",
    "KEGG富集": r"\bKEGG\b",
    "GSEA": r"\bGSEA\b|gene set enrichment analysis",
    "GSVA": r"\bGSVA\b|gene set variation analysis",
    "CIBERSORT": r"CIBERSORT",
    "ssGSEA": r"ssGSEA|single[- ]sample gene set",
    "ESTIMATE": r"\bESTIMATE\b algorithm|ESTIMATE score",
    "xCell/TIMER/MCP": r"\bxCell\b|\bTIMER\b|MCP[- ]?counter",
    "免疫浸润(任一)": r"immune infiltration|immune cell (?:abundance|infiltration|fraction)|immune microenvironment",
    "ROC/AUC": r"\bROC\b|\bAUC\b|receiver operating characteristic",
    "交叉验证": r"cross[- ]validation|\b\d{1,2}-fold\b",
    "外部验证": r"external valid|validation cohort|validation dataset|validation set|independent(?:ly)? valid",
    "nomogram": r"nomogram",
    "一致性聚类": r"consensus clustering|ConsensusClusterPlus",
    "分子对接": r"molecular docking",
    "孟德尔随机化": r"Mendelian randomi[sz]ation",
    "单细胞": r"single[- ]cell|scRNA|Seurat",
    "ceRNA": r"ceRNA|competing endogenous",
    "药物预测": r"DSigDB|Connectivity Map|\bCMap\b|drug[- ]gene interaction database",
}

DISEASE_PATTERNS = {
    "POCD": r"postoperative cognitive",
    "POD": r"postoperative delirium",
    "VILI": r"ventilator-induced lung injury",
    "IRI(心)": r"myocardial|cardiac",
    "IRI(肾)": r"renal|kidney",
    "IRI(肝)": r"hepatic|liver",
    "IRI(脑)": r"cerebral|brain",
    "IRI(肠/肺/其他)": r"intestinal|lung injury|limb",
    "围术期AKI": r"acute kidney injury",
}


def http_get(url, retries=3):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=45) as r:
                return r.read()
        except Exception:
            if i == retries - 1:
                raise
            time.sleep(1.5)


def esearch(query, retmax=48):
    url = (EUTILS + "esearch.fcgi?db=pubmed&retmode=json&sort=date&retmax="
           + str(retmax) + "&term=" + urllib.parse.quote(query))
    d = json.loads(http_get(url))
    return d["esearchresult"]["idlist"]


def esummary(ids):
    url = EUTILS + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids)
    d = json.loads(http_get(url))["result"]
    out = {}
    for k in d["uids"]:
        r = d[k]
        out[k] = {
            "pmid": k,
            "title": r.get("title", ""),
            "journal": r.get("source", ""),
            "year": (r.get("pubdate", "") or "")[:4],
        }
    return out


def pmid_to_pmcid(ids):
    url = IDCONV + "?format=json&ids=" + ",".join(ids)
    d = json.loads(http_get(url))
    out = {}
    for rec in d.get("records", []):
        if "pmcid" in rec and "pmid" in rec:
            out[str(rec["pmid"])] = rec["pmcid"]
    return out


def strip_doctype(xml_bytes):
    s = xml_bytes.decode("utf-8", errors="replace")
    s = re.sub(r"<!DOCTYPE[^>]*(?:\[[\s\S]*?\]\s*)?>", "", s, count=1)
    return s


def sec_text(sec):
    return " ".join("".join(sec.itertext()).split())


def extract_sections(xml_bytes):
    """返回 (methods_text, abstract_text, full_text_plain)。解析失败时全部退化为纯文本。"""
    s = strip_doctype(xml_bytes)
    try:
        root = ET.fromstring(s)
    except ET.ParseError:
        plain = re.sub(r"<[^>]+>", " ", s)
        plain = " ".join(plain.split())
        return plain, plain, plain

    methods_parts, abstract_parts = [], []
    for sec in root.iter("sec"):
        t = sec.find("title")
        title = "" if t is None else "".join(t.itertext()).strip().lower()
        if re.search(r"method|material|analysis|procedure|data(?:set)? (?:download|collection|source)", title):
            methods_parts.append(sec_text(sec))
    for ab in root.iter("abstract"):
        abstract_parts.append(" ".join("".join(ab.itertext()).split()))

    body = root.find(".//body")
    full = sec_text(body) if body is not None else " ".join("".join(root.itertext()).split())
    methods = " ".join(methods_parts) if methods_parts else full
    abstract = " ".join(abstract_parts)
    return methods, abstract, full


def classify_disease(title, abstract):
    txt = (title + " " + abstract).lower()
    hits = []
    if re.search(r"postoperative cognitive", txt):
        hits.append("POCD")
    if re.search(r"postoperative delirium", txt):
        hits.append("POD")
    if re.search(r"ventilator-induced lung injury", txt):
        hits.append("VILI")
    if re.search(r"acute kidney injury", txt):
        hits.append("围术期AKI")
    if re.search(r"ischemia.?reperfusion|ischemia/reperfusion", txt):
        organ = "其他"
        if re.search(r"myocardial|cardiac", txt):
            organ = "心"
        elif re.search(r"renal|kidney", txt):
            organ = "肾"
        elif re.search(r"hepatic|liver", txt):
            organ = "肝"
        elif re.search(r"cerebral|brain", txt):
            organ = "脑"
        hits.append("IRI(" + organ + ")")
    return hits or ["其他"]


def detect_components(methods_text, abstract_text):
    """组件检测以方法学文本为主；ROC/AUC 与外部验证允许在全文层面出现。"""
    target = methods_text + " " + abstract_text
    res = {}
    for name, pat in COMPONENTS.items():
        res[name] = bool(re.search(pat, target, re.IGNORECASE))
    return res


def extract_auc_values(text):
    vals = []
    for m in re.finditer(r"AUC[^0-9]{0,15}(0?\.\d{2,3})", text):
        v = float(m.group(1))
        if 0.5 < v <= 1.0:
            vals.append(v)
    return vals


def extract_gse(text):
    return sorted(set(re.findall(r"GSE\d{4,6}", text)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40, help="检索的最新论文数")
    ap.add_argument("--out", default="survey_results.json")
    args = ap.parse_args()

    print("[1/4] PubMed 检索 ...")
    pmids = esearch(QUERY, retmax=args.n)
    print("      命中", len(pmids), "篇（按日期取最新）")

    print("[2/4] 获取元数据与 PMCID 映射 ...")
    meta = esummary(pmids)
    idmap = pmid_to_pmcid(pmids)
    print("      有 PMC 全文的:", len(idmap), "/", len(pmids))

    print("[3/4] 逐篇抓取全文并解析方法学 ...")
    papers = []
    for pmid, pmcid in sorted(idmap.items(), key=lambda kv: -int(kv[0])):
        try:
            xml_bytes = http_get(EUTILS + "efetch.fcgi?db=pmc&id=" + pmcid)
        except Exception as e:
            print("      ! 抓取失败", pmid, pmcid, e)
            continue
        methods, abstract, full = extract_sections(xml_bytes)
        m = meta.get(pmid, {})
        comps = detect_components(methods, abstract)
        aucs = extract_auc_values(full)
        gses = extract_gse(full)
        papers.append({
            "pmid": pmid,
            "pmcid": pmcid,
            "title": m.get("title", ""),
            "journal": m.get("journal", ""),
            "year": m.get("year", ""),
            "disease": classify_disease(m.get("title", ""), abstract),
            "methods_chars": len(methods),
            "methods_is_fulltext_fallback": (methods == full),
            "components": comps,
            "n_components": sum(comps.values()),
            "auc_values": aucs,
            "max_auc": max(aucs) if aucs else None,
            "gse_datasets": gses,
            "n_gse": len(gses),
        })
        print("      ✓", pmid, m.get("journal", ""), m.get("year", ""),
              "| 组件", sum(comps.values()), "| AUC", (max(aucs) if aucs else "-"))
        time.sleep(0.4)

    print("[4/4] 汇总 ...")
    n = len(papers)
    freq = {name: sum(1 for p in papers if p["components"][name]) for name in COMPONENTS}
    print("\n=== 组件频率（n =", n, "篇有 PMC 全文）===")
    for name, cnt in sorted(freq.items(), key=lambda kv: -kv[1]):
        bar = "█" * int(30 * cnt / max(n, 1))
        print(f"  {name:<14s} {cnt:>3d}/{n}  {100*cnt/max(n,1):5.1f}%  {bar}")

    auc_papers = [p for p in papers if p["auc_values"]]
    hi = [p for p in auc_papers if p["max_auc"] and p["max_auc"] >= 0.8]
    print(f"\n  报告 AUC 的论文: {len(auc_papers)}/{n}")
    print(f"  其中 max AUC ≥ 0.8: {len(hi)}/{len(auc_papers)}")
    ext = sum(1 for p in papers if p["components"]["外部验证"])
    print(f"  提及外部/独立验证: {ext}/{n}")

    with open(args.out, "w", encoding="utf-8") as f:
        json.dump({"query": QUERY, "n_papers": n, "papers": papers}, f,
                  ensure_ascii=False, indent=2)
    print("\n已写入", args.out)


if __name__ == "__main__":
    main()
