#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate v27 literature-AUC sensitivity summary and Supplementary Figure S1."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
AUDIT = json.loads((ROOT / "literature_auc_source_audit_v27.json").read_text(encoding="utf-8"))
OUT_JSON = ROOT / "literature_auc_sensitivity_v27.json"
OUT_SVG = ROOT / "manuscript_figs" / "supplement_fig_s1_auc_sensitivity.svg"


def summarize(values, maxima):
    values = np.asarray(values, dtype=float)
    maxima = np.asarray(maxima, dtype=float)
    return {
        "n_values": int(len(values)), "n_papers": int(len(maxima)),
        "value_median": float(np.median(values)),
        "value_q25": float(np.quantile(values, 0.25)),
        "value_q75": float(np.quantile(values, 0.75)),
        "per_paper_max_median": float(np.median(maxima)),
        "per_paper_max_q25": float(np.quantile(maxima, 0.25)),
        "per_paper_max_q75": float(np.quantile(maxima, 0.75)),
        "n_paper_max_ge_0_8": int(np.sum(maxima >= 0.8)),
    }


def main():
    survey = json.loads((ROOT / "survey_results_v13.json").read_text(encoding="utf-8"))["papers"]
    frozen_records = [p for p in survey if p.get("auc_values")]
    frozen_values = [float(v) for p in frozen_records for v in p["auc_values"]]
    frozen_maxima = [max(map(float, p["auc_values"])) for p in frozen_records]
    primary_records = [r for r in AUDIT["records"] if r["verified_values"]]
    primary_values = [v for r in primary_records for v in r["verified_values"]]
    primary_maxima = [r["max_auc_in_audited_set"] for r in primary_records]
    extended_values = primary_values + [AUDIT["abstract_extension"]["value"]]
    extended_maxima = primary_maxima + [AUDIT["abstract_extension"]["value"]]
    result = {
        "analysis": "Frozen extraction-error audit versus source-verified deduplicated candidate subset",
        "audit_date": "2026-11-29",
        "primary_set": "source_verified_body_text_candidate_subset",
        "scope": AUDIT["scope"], "counting_rule": AUDIT["inclusion_rule"],
        "sets": {
            "frozen_body_auto": summarize(frozen_values, frozen_maxima),
            "verified_body_text": summarize(primary_values, primary_maxima),
            "extended_with_abstract": summarize(extended_values, extended_maxima),
        },
    }
    assert result["sets"]["verified_body_text"]["n_values"] == 62
    assert result["sets"]["verified_body_text"]["n_papers"] == 19
    assert result["sets"]["extended_with_abstract"]["n_values"] == 63
    assert result["sets"]["extended_with_abstract"]["n_papers"] == 20
    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")

    datasets = [
        ("Frozen auto", "all values", "56 / 18 papers", frozen_values, "#7b2d8b"),
        ("Verified subset", "all values", "62 / 19 papers", primary_values, "#7b2d8b"),
        ("+ abstract", "all values", "63 / 20 papers", extended_values, "#7b2d8b"),
        ("Frozen auto", "candidate-set max", "18 papers", frozen_maxima, "#c0541e"),
        ("Verified subset", "candidate-set max", "19 papers", primary_maxima, "#c0541e"),
        ("+ abstract", "candidate-set max", "20 papers", extended_maxima, "#c0541e"),
    ]
    W0, H0 = 680, 370
    pl, pr, pt, pb = 54, 16, 14, 104
    W, H = W0 - pl - pr, H0 - pt - pb
    y0, y1 = 0.65, 1.02
    cw = W / len(datasets)
    rng = np.random.default_rng(13)
    def y(v): return pt + (y1 - v) / (y1 - y0) * H
    def cx(i): return pl + cw * (i + 0.5)
    p = [f'<svg viewBox="0 0 {W0} {H0}" xmlns="http://www.w3.org/2000/svg" style="width:100%;max-width:{W0}px;font-family:Arial,Helvetica,sans-serif">',
         '<rect width="100%" height="100%" fill="white"/>']
    for v in (0.7, 0.8, 0.9, 1.0):
        p.append(f'<line x1="{pl}" y1="{y(v):.1f}" x2="{pl+W}" y2="{y(v):.1f}" stroke="#eeeeee" stroke-width="0.8"/>')
    p.append(f'<line x1="{pl}" y1="{y(0.8):.1f}" x2="{pl+W}" y2="{y(0.8):.1f}" stroke="#e8890c" stroke-dasharray="4 3" stroke-width="1.2"/>')
    p.append(f'<text x="{pl+W-4}" y="{y(0.8)-5:.1f}" font-size="10" fill="#e8890c" text-anchor="end">AUC 0.8</text>')
    for v in (0.7, 0.8, 0.9, 1.0):
        p.append(f'<line x1="{pl-4}" y1="{y(v):.1f}" x2="{pl}" y2="{y(v):.1f}" stroke="#444"/>')
        p.append(f'<text x="{pl-8}" y="{y(v)+3:.1f}" font-size="10.5" fill="#444" text-anchor="end">{v:.1f}</text>')
    p.append(f'<line x1="{pl}" y1="{pt}" x2="{pl}" y2="{pt+H}" stroke="#444"/>')
    p.append(f'<line x1="{pl}" y1="{pt+H}" x2="{pl+W}" y2="{pt+H}" stroke="#444"/>')
    p.append(f'<text x="15" y="{pt+H/2:.0f}" font-size="11" fill="#333" text-anchor="middle" transform="rotate(-90 15 {pt+H/2:.0f})">AUC</text>')
    p.append(f'<line x1="{cx(2)+cw/2:.1f}" y1="{pt}" x2="{cx(2)+cw/2:.1f}" y2="{pt+H}" stroke="#bbbbbb" stroke-dasharray="2 3"/>')
    for i, (_, _, _, vals, color) in enumerate(datasets):
        vals = np.asarray(vals, dtype=float)
        for v in vals:
            jx = cx(i) + float(rng.uniform(-cw * 0.29, cw * 0.29))
            p.append(f'<circle cx="{jx:.1f}" cy="{y(v):.1f}" r="2.1" fill="{color}" fill-opacity="0.26"/>')
        q = np.quantile(vals, [0.05, 0.25, 0.5, 0.75, 0.95])
        bw = cw * 0.28
        p.append(f'<line x1="{cx(i):.1f}" y1="{y(q[0]):.1f}" x2="{cx(i):.1f}" y2="{y(q[4]):.1f}" stroke="{color}" stroke-width="1.4"/>')
        p.append(f'<rect x="{cx(i)-bw:.1f}" y="{y(q[3]):.1f}" width="{2*bw:.1f}" height="{max(1.5, y(q[1])-y(q[3])):.1f}" fill="{color}" fill-opacity="0.15" stroke="{color}" stroke-width="1.4"/>')
        p.append(f'<line x1="{cx(i)-bw:.1f}" y1="{y(q[2]):.1f}" x2="{cx(i)+bw:.1f}" y2="{y(q[2]):.1f}" stroke="{color}" stroke-width="2.4"/>')
        p.append(f'<text x="{cx(i):.1f}" y="{y(q[2])-7:.1f}" font-size="9.2" fill="{color}" text-anchor="middle">{q[2]:.4f}</text>')
    for i, (l1, l2, l3, _, color) in enumerate(datasets):
        for j, seg in enumerate((l1, l2, l3)):
            p.append(f'<text x="{cx(i):.1f}" y="{pt+H+17+j*13}" font-size="9.2" fill="{color if j == 0 else "#444"}" text-anchor="middle">{seg}</text>')
    p.append('</svg>')
    OUT_SVG.write_text("\n".join(p), encoding="utf-8")
    print("WROTE", OUT_JSON)
    print("WROTE", OUT_SVG)
    for name, stats in result["sets"].items(): print(name, stats)


if __name__ == "__main__":
    main()
