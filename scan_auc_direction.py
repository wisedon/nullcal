#!/usr/bin/env python3
"""
W1 补充扫描：58 篇围术期 hub-gene 论文如何处理 AUC 方向。

背景：诊断实验已证明"翻转"（max(AUC,1-AUC)）把零分布中位从 ~0.49 抬到
~0.57。但"翻转是文献惯例"这一归因需要文献证据。本脚本重新抓取 58 篇
PMC 全文，检测：
  (1) 是否提及任何 AUC 方向处理（显式翻转/1-AUC/direction 等）；
  (2) 使用的 ROC 工具（pROC 的 direction="auto" 默认会自动定向——
      即使论文只字未提，工具默认行为也在翻转）；
  (3) 是否说明 AUC 的符号约定（阳性类定义、预测方向）。
"""
import json
import re
import sys
import time

sys.path.insert(0, ".")
from pipeline_survey import http_get, extract_sections, EUTILS

PATTERNS = {
    "explicit_flip": re.compile(
        r"max\s*\(\s*AUC|1\s*[-−–]\s*AUC|AUC\s*(?:was|were|is)?\s*(?:less|smaller)\s*than\s*0\.5"
        r"|AUC\s*<\s*0\.5|below\s*0\.5|reversed?\s*(?:the)?\s*(?:AUC|direction|ROC)"
        r"|flip(?:ped)?\s*(?:the)?\s*(?:AUC|direction)",
        re.I),
    "direction_word_near_roc": re.compile(
        r"(?:ROC|AUC)[^.\n]{0,80}direction|direction[^.\n]{0,80}(?:ROC|AUC)", re.I),
    "proc_pkg": re.compile(r"\bpROC\b", re.I),
    "proc_auto": re.compile(r"direction\s*=\s*[\"']?auto", re.I),
    "sklearn_roc": re.compile(r"roc_auc_score|scikit-learn|sklearn", re.I),
    "other_roc_pkg": re.compile(r"\bROCR\b|\bplotROC\b|\bpROC\b|\bcaTools\b", re.I),
    "crossval_auc": re.compile(
        r"cross-?valid[^.\n]{0,120}(?:AUC|ROC)|(?:AUC|ROC)[^.\n]{0,120}cross-?valid", re.I),
}


def scan(text):
    return {k: bool(p.search(text)) for k, p in PATTERNS.items()}


def main():
    d = json.load(open("survey_results.json", encoding="utf-8"))
    papers = d["papers"]
    print(f"扫描 {len(papers)} 篇 PMC 全文…")
    rows = []
    for i, p in enumerate(papers):
        try:
            xml = http_get(EUTILS + "efetch.fcgi?db=pmc&id=" + p["pmcid"])
            methods, abstract, full = extract_sections(xml)
            hits = scan(full)
        except Exception as e:
            hits = {k: None for k in PATTERNS}
            print(f"  ! {p['pmid']} 抓取失败: {e}")
        rows.append({"pmid": p["pmid"], "pmcid": p["pmcid"],
                     "journal": p["journal"], "year": p["year"],
                     "max_auc": p["max_auc"], **hits})
        if (i + 1) % 10 == 0:
            print(f"  {i+1}/{len(papers)}", flush=True)
        time.sleep(0.4)

    ok = [r for r in rows if r["explicit_flip"] is not None]
    n = len(ok)
    agg = {k: sum(1 for r in ok if r[k]) for k in PATTERNS}
    # 综合判定：是否"报告了任何方向处理"
    any_dir = sum(1 for r in ok
                  if r["explicit_flip"] or r["direction_word_near_roc"])
    print()
    print("== AUC 方向处理的文献报告情况（n=%d）==" % n)
    for k, v in agg.items():
        print(f"  {k:28s}: {v:3d} ({v/n*100:.0f}%)")
    print(f"  任何方向处理表述（显式翻转或 direction 提及）: {any_dir} ({any_dir/n*100:.0f}%)")
    print()
    print("  工具栈：")
    print(f"    pROC（默认 direction='auto' 自动定向）: {agg['proc_pkg']}")
    print(f"    其中显式写 direction=auto           : {agg['proc_auto']}")
    print(f"    sklearn/roc_auc_score（不翻转）      : {agg['sklearn_roc']}")
    json.dump(rows, open("survey_auc_direction.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    print("\n明细已写入 survey_auc_direction.json")


if __name__ == "__main__":
    main()
