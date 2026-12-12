#!/usr/bin/env python3
"""v27 source stratification of per-paper maxima within the audited AUC set."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "manuscript_figs"
AUDIT = json.loads((ROOT / "literature_auc_source_audit_v27.json").read_text(encoding="utf-8"))
FONT = "Arial,Helvetica,sans-serif"
COLORS = {"single_gene":"#2f6fb2", "multi_gene":"#c0541e", "unclear":"#6f6f6f",
          "apparent":"#7b2d8b", "internal_fold_out":"#008b8b", "internal_holdout":"#008b8b",
          "mixed_or_tied":"#e8890c", "external":"#009B3E"}
LABELS = {"single_gene":"single gene", "multi_gene":"multi gene", "unclear":"unclear",
          "apparent":"apparent", "internal_fold_out":"internal fold-out",
          "internal_holdout":"internal holdout", "external":"external", "mixed_or_tied":"mixed/tied"}


def display_evaluation(value):
    return "mixed_or_tied" if value in {"mixed_average", "mixed_pooled", "mixed_tie"} else value


def grouped(records, field, levels):
    return [(level, [float(r["max_auc_in_audited_set"]) for r in records
                     if (display_evaluation(r[field]) if field == "max_evaluation_type" else r[field]) == level])
            for level in levels]


def panel(groups, x0, y0, width, height, title):
    parts = [f'<text x="{x0}" y="{y0-12}" font-size="11" font-weight="700" fill="#333">{title}</text>']
    n = len(groups)
    cw = width / n
    def y(v): return y0 + (1.02 - v) / 0.57 * height
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        parts.append(f'<line x1="{x0}" y1="{y(v):.1f}" x2="{x0+width}" y2="{y(v):.1f}" stroke="#eee"/>')
        parts.append(f'<text x="{x0-6}" y="{y(v)+3:.1f}" font-size="9" fill="#444" text-anchor="end">{v:.1f}</text>')
    rng = np.random.default_rng(41)
    summary = {}
    for i, (level, values) in enumerate(groups):
        cx = x0 + cw * (i + 0.5)
        summary[level] = {"n": len(values), "median": float(np.median(values)) if values else None}
        for value in values:
            jx = cx + float(rng.uniform(-cw * 0.18, cw * 0.18))
            parts.append(f'<circle cx="{jx:.1f}" cy="{y(value):.1f}" r="3" fill="{COLORS[level]}" fill-opacity="0.48"/>')
        if values:
            med = float(np.median(values))
            parts.append(f'<line x1="{cx-cw*0.24:.1f}" y1="{y(med):.1f}" x2="{cx+cw*0.24:.1f}" y2="{y(med):.1f}" stroke="{COLORS[level]}" stroke-width="2"/>')
            parts.append(f'<text x="{cx:.1f}" y="{y(med)-7:.1f}" font-size="8.5" fill="{COLORS[level]}" text-anchor="middle">{med:.3f}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{y0+height+18}" font-size="8.3" fill="#444" text-anchor="middle">{LABELS[level]}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{y0+height+31}" font-size="9" fill="#666" text-anchor="middle">n={len(values)}</text>')
    return parts, summary


def main():
    primary = [r for r in AUDIT["records"] if r["verified_values"]]
    a = AUDIT["abstract_extension"]
    extended = primary + [{"pmid": a["pmid"], "max_auc_in_audited_set": a["value"],
                           "max_model_type": a["max_model_type"], "max_evaluation_type": a["max_evaluation_type"],
                           "evidence": a["evidence"]}]
    assert len(extended) == 20
    model_groups_all = grouped(extended, "max_model_type", ["single_gene", "multi_gene", "unclear"])
    evaluation_groups_all = grouped(extended, "max_evaluation_type", ["apparent", "internal_fold_out", "internal_holdout", "external", "mixed_or_tied", "unclear"])
    model_groups = [x for x in model_groups_all if x[1]]
    evaluation_groups = [x for x in evaluation_groups_all if x[1]]
    p1, s1 = panel(model_groups, 52, 42, 250, 205, "A  Evaluation object")
    p2, s2 = panel(evaluation_groups, 337, 42, 325, 205, "B  Evaluation type")
    s2["internal_fold_out"] = {"n": 0, "median": None}
    svg = ['<svg viewBox="0 0 680 350" xmlns="http://www.w3.org/2000/svg" style="width:100%;max-width:680px;font-family:' + FONT + '">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<text x="12" y="145" font-size="10" fill="#444" text-anchor="middle" transform="rotate(-90 12 145)">AUC</text>'] + p1 + p2
    svg.append('<text x="340" y="315" font-size="8.8" fill="#555" text-anchor="middle">Maximum within each audited candidate set, plus the abstract-extension paper; horizontal lines show medians.</text>')
    svg.append('<text x="340" y="329" font-size="8.8" fill="#555" text-anchor="middle">Mixed/tied combines mixed averages, pooled train+test evaluations and tied maximum sources.</text>')
    svg.append('<text x="340" y="343" font-size="8.8" fill="#555" text-anchor="middle">No maximum was final-model internal fold-out; unclear denotes insufficient source information.</text>')
    svg.append('</svg>')
    path = OUT / "figS2_literature_auc_stratification.svg"
    path.write_text("".join(svg), encoding="utf-8")
    detail = {"scope": AUDIT["scope"], "counting_rule": AUDIT["inclusion_rule"], "records": extended}
    (ROOT / "literature_auc_evaluation_stratification_v27.json").write_text(json.dumps(detail, ensure_ascii=False, indent=2), encoding="utf-8")
    summary = {"n_records": len(extended),
               "excluded_pmids": ["42265766", "40918984", "41585220"],
               "model_type": s1, "evaluation_type": s2,
               "note": "Per-paper maximum within the source-verified candidate set plus abstract extension; not an exhaustive full-text maximum or per-paper workflow replication."}
    (ROOT / "literature_auc_stratification_summary_v27.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print("WROTE", path)


if __name__ == "__main__":
    main()
