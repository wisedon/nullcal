#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Manuscript figures 2/3/4 (English, no in-figure titles/captions).
Reads frozen JSONs only. Run with the venv python (needs numpy).
Outputs: manuscript_figs_common_seed_v2/fig2_null_gradient.svg, fig3_freedom_ladder.svg, fig4_lit_overlay.svg
"""
import json, os
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "manuscript_figs_common_seed_v2")
os.makedirs(OUT, exist_ok=True)

A = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_cal_A_time_paired_oof_1000.json"), encoding="utf-8"))
B = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_cal_B_iri_paired_oof_1000.json"), encoding="utf-8"))
# paired-oof-v1：同一文件同时含 leaky 与 fold-nested 的 raw/flip 配对结果。
A5, B5 = A, B
G21 = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_GSE12720_paired_oof_1000.json"), encoding="utf-8"))
G24 = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_GSE15480_paired_oof_1000.json"), encoding="utf-8"))
G554 = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_GSE43974_paired_oof_1000.json"), encoding="utf-8"))

FONT = "Arial,Helvetica,sans-serif"

# ============================================================ Figure 2
def fig2():
    W0, H0 = 680, 452   # 452: 372 plot + 80 for the 4-row legend (was cut off)
    pl, pr, pt, pb = 56, 20, 30, 132
    W, H = W0 - pl - pr, H0 - pt - pb
    x0, x1 = np.log10(15), np.log10(900)
    y0, y1 = 0.5, 1.02
    def x(n): return pl + (np.log10(n) - x0) / (x1 - x0) * W
    def y(v): return pt + (y1 - v) / (y1 - y0) * H

    # leaky grid-max (red), leaky single variant (grey)
    GRID = [("GSE12720", 21, G21), ("GSE15480", 24, G24), ("GSE151648-B", 40, B),
            ("GSE151648-A", 80, A), ("GSE43974", 554, G554)]
    # within-GSE43974 subsampling (green): 5 draws per stratum, 200 perm each
    SUB = []
    for n in (60, 100, 150, 200, 300, 400):
        meds, ns = [], []
        for tag in [f"sub{n}"] + [f"sub{n}_s{s}" for s in (2, 3, 4, 5)]:
            d = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", f"null_GSE43974_{tag}_paired_oof.json"), encoding="utf-8"))
            meds.append(d["null_best_median"]); ns.append(d["n_samples"])
        SUB.append((int(np.median(ns)), float(np.median(meds)), float(min(meds)), float(max(meds))))
    SUB.append((554, G554["null_best_median"], G554["null_best_median"], G554["null_best_median"]))

    P = [f'<svg viewBox="0 0 {W0} {H0}" xmlns="http://www.w3.org/2000/svg" style="width:100%;max-width:{W0}px;font-family:{FONT}">',
         '<rect width="100%" height="100%" fill="white"/>']
    # gridlines + axes
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        P.append(f'<line x1="{pl}" y1="{y(v):.1f}" x2="{pl+W}" y2="{y(v):.1f}" stroke="#f0f0f0" stroke-width="0.8"/>')
    P.append(f'<line x1="{pl}" y1="{y(0.8):.1f}" x2="{pl+W}" y2="{y(0.8):.1f}" stroke="#e8890c" stroke-dasharray="4 3" stroke-width="1.2"/>')
    P.append(f'<text x="{pl+W-4}" y="{y(0.8)-5:.1f}" font-size="10" fill="#e8890c" text-anchor="end">commonly reported AUC 0.8 level</text>')
    for n in (20, 50, 100, 200, 500):
        P.append(f'<line x1="{x(n):.1f}" y1="{pt+H}" x2="{x(n):.1f}" y2="{pt+H+4}" stroke="#444"/>')
        P.append(f'<text x="{x(n):.1f}" y="{pt+H+16}" font-size="10.5" fill="#444" text-anchor="middle">{n}</text>')
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        P.append(f'<line x1="{pl-4}" y1="{y(v):.1f}" x2="{pl}" y2="{y(v):.1f}" stroke="#444"/>')
        P.append(f'<text x="{pl-8}" y="{y(v)+3:.1f}" font-size="10.5" fill="#444" text-anchor="end">{v:.1f}</text>')
    P.append(f'<line x1="{pl}" y1="{pt+H}" x2="{pl+W}" y2="{pt+H}" stroke="#444"/>')
    P.append(f'<line x1="{pl}" y1="{pt}" x2="{pl}" y2="{pt+H}" stroke="#444"/>')
    P.append(f'<text x="{pl+W/2}" y="{pt+H+34}" font-size="11" fill="#333" text-anchor="middle">Sample size n (log scale)</text>')
    P.append(f'<text x="16" y="{pt+H/2:.0f}" font-size="11" fill="#333" text-anchor="middle" transform="rotate(-90 16 {pt+H/2:.0f})">Null median AUC</text>')

    # grey: leaky single fixed reference variant
    pts = " ".join(f"{x(n):.1f},{y(d['null_single_median']):.1f}" for _, n, d in GRID)
    P.append(f'<polyline points="{pts}" fill="none" stroke="#7a8291" stroke-width="2" stroke-dasharray="5 3"/>')
    for _, n, d in GRID:
        P.append(f'<circle cx="{x(n):.1f}" cy="{y(d['null_single_median']):.1f}" r="4" fill="#7a8291"/>')

    # red: leaky grid-max, cross-dataset
    pts = " ".join(f"{x(n):.1f},{y(d['null_best_median']):.1f}" for _, n, d in GRID)
    P.append(f'<polyline points="{pts}" fill="none" stroke="#ED0000" stroke-width="2"/>')
    for _, n, d in GRID:
        P.append(f'<circle cx="{x(n):.1f}" cy="{y(d['null_best_median']):.1f}" r="4.5" fill="#ED0000"/>')
    # red labels (staggered two rows at the saturated top)
    lab = [("GSE12720", 21, G21, -22), ("GSE15480", 24, G24, -9), ("GSE151648-B", 40, B, -22),
           ("GSE151648-A", 80, A, -9)]
    for name, n, d, dy in lab:
        v = d["null_best_median"]
        P.append(f'<text x="{x(n):.1f}" y="{y(v)+dy:.1f}" font-size="10" fill="#ED0000" text-anchor="middle" stroke="white" stroke-width="3" stroke-opacity="0.9" paint-order="stroke" stroke-linejoin="round">{name} {v:.3f}</text>')
    # GSE43974: two-line label with dual unit in the free upper-right corner,
    # with a thin leader line down to the point (avoids the green range bars)
    v554 = G554["null_best_median"]
    P.append(f'<text x="{pl+W-6:.1f}" y="{pt+12:.1f}" font-size="10" fill="#ED0000" text-anchor="end">GSE43974 (554 samples / 211 donors)</text>')
    P.append(f'<text x="{pl+W-6:.1f}" y="{pt+23:.1f}" font-size="10" fill="#ED0000" text-anchor="end">{v554:.3f}</text>')
    P.append(f'<line x1="{x(554):.1f}" y1="{y(v554)-6:.1f}" x2="{pl+W-30:.1f}" y2="{pt+27:.1f}" stroke="#ED0000" stroke-width="0.8" stroke-opacity="0.6"/>')

    # blue: fold-nested FS grid-max (designs A/B; v4.3 per-fold scaling)
    for n, d in ((40, B5), (80, A5)):
        v = d["null_nested_best_median"]
        P.append(f'<circle cx="{x(n):.1f}" cy="{y(v):.1f}" r="4.5" fill="#00468B"/>')
        P.append(f'<text x="{x(n):.1f}" y="{y(v)+16:.1f}" font-size="10" fill="#00468B" text-anchor="middle">{v:.3f}</text>')

    # green: within-GSE43974 subsampling gradient
    pts3 = " ".join(f"{x(ns):.1f},{y(v):.1f}" for ns, v, _, _ in SUB)
    P.append(f'<polyline points="{pts3}" fill="none" stroke="#009B3E" stroke-width="2"/>')
    for ns, v, lo, hi in SUB:
        if hi > lo:
            P.append(f'<line x1="{x(ns):.1f}" y1="{y(lo):.1f}" x2="{x(ns):.1f}" y2="{y(hi):.1f}" stroke="#009B3E" stroke-width="1.4" stroke-opacity="0.55"/>')
            P.append(f'<line x1="{x(ns)-4:.1f}" y1="{y(hi):.1f}" x2="{x(ns)+4:.1f}" y2="{y(hi):.1f}" stroke="#009B3E" stroke-width="1.4" stroke-opacity="0.55"/>')
            P.append(f'<line x1="{x(ns)-4:.1f}" y1="{y(lo):.1f}" x2="{x(ns)+4:.1f}" y2="{y(lo):.1f}" stroke="#009B3E" stroke-width="1.4" stroke-opacity="0.55"/>')
        marker_half = 6 if ns == 554 else 4
        P.append(f'<rect x="{x(ns)-marker_half:.1f}" y="{y(v)-marker_half:.1f}" width="{2*marker_half}" height="{2*marker_half}" fill="#009B3E"/>')
    # n = 554: both series use the same full-data null median (0.837).
    # Keep the numerical coordinates identical; draw the red circle over a
    # slightly larger green square so both coincident series remain visible.
    P.append(f'<!-- coincident n=554 markers at {v554:.3f}: green square behind red circle -->')
    P.append(f'<circle cx="{x(554):.1f}" cy="{y(v554):.1f}" r="4.5" fill="#ED0000"/>')
    for ns, v, lo, hi in SUB:
        if ns == 554:
            continue  # same point as red full-data; labelled there
        # right-of-point labels avoid the staggered red series labels at the top
        P.append(f'<text x="{x(ns)+11:.1f}" y="{y(v)+4:.1f}" font-size="10" fill="#009B3E" text-anchor="start" stroke="white" stroke-width="3" stroke-opacity="0.9" paint-order="stroke" stroke-linejoin="round">{v:.3f}</text>')

    # legend (below plot; permutation counts annotated per series)
    lx, ly0 = pl + 4, pt + H + 52
    rows = [
        ('<circle cx="{x}" cy="{y}" r="4.5" fill="#ED0000"/>', "full-sample FS/scaling, grid max (cross-dataset; 1000 permutations)"),
        ('<circle cx="{x}" cy="{y}" r="4" fill="#7a8291"/>', "full-sample FS/scaling, single reference (1000 permutations)"),
        ('<circle cx="{x}" cy="{y}" r="4.5" fill="#00468B"/>', "fold-nested FS/scaling, grid max (A/B; 1000 permutations)"),
        ('<rect x="{x0}" y="{y0}" width="8" height="8" fill="#009B3E"/>', "full-sample FS/scaling, grid max (GSE43974 subsampling; 5 donor draws, range; 200 permutations/draw)"),
    ]
    for i, (mk, txt) in enumerate(rows):
        yy = ly0 + i * 18
        P.append(mk.format(x=lx, y=yy - 4, x0=lx - 4, y0=yy - 8))
        P.append(f'<text x="{lx+14}" y="{yy}" font-size="10" fill="#333">{txt}</text>')
    P.append('</svg>')
    return "".join(P)

# ============================================================ Figure 3
def fig3():
    rungs = [("fold-nested FS/scaling,", "single variant", "(direction maximized)"),
             ("+ variant search", "(fold-nested FS/scaling,", "36-config max)"),
             ("full-sample FS/scaling", "36-config max", "")]
    # Table 4a ladder: floor + nested rungs from v5 (v4.3), leaky rung from v4
    VA = [A5["null_nested_single_median"], A5["null_nested_best_median"], A["null_best_median"]]
    VB = [B5["null_nested_single_median"], B5["null_nested_best_median"], B["null_best_median"]]
    CA, CB = "#2f6fb2", "#d9822b"

    W0, H0 = 680, 356
    pl, pr, pt, pb = 60, 40, 20, 116
    W, H = W0 - pl - pr, H0 - pt - pb
    y0, y1 = 0.4, 1.05
    def y(v): return pt + (y1 - v) / (y1 - y0) * H
    xs = [pl + W * (i + 0.5) / 3 for i in range(3)]

    P = [f'<svg viewBox="0 0 {W0} {H0}" xmlns="http://www.w3.org/2000/svg" style="width:100%;max-width:{W0}px;font-family:{FONT}">',
         '<rect width="100%" height="100%" fill="white"/>']
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        P.append(f'<line x1="{pl}" y1="{y(v):.1f}" x2="{pl+W}" y2="{y(v):.1f}" stroke="#f0f0f0" stroke-width="0.8"/>')
        P.append(f'<line x1="{pl-4}" y1="{y(v):.1f}" x2="{pl}" y2="{y(v):.1f}" stroke="#444"/>')
        P.append(f'<text x="{pl-8}" y="{y(v)+3:.1f}" font-size="10.5" fill="#444" text-anchor="end">{v:.1f}</text>')
    P.append(f'<line x1="{pl}" y1="{pt+H}" x2="{pl+W}" y2="{pt+H}" stroke="#444"/>')
    P.append(f'<line x1="{pl}" y1="{pt}" x2="{pl}" y2="{pt+H}" stroke="#444"/>')
    P.append(f'<text x="18" y="{pt+H/2:.0f}" font-size="11" fill="#333" text-anchor="middle" transform="rotate(-90 18 {pt+H/2:.0f})">Null median AUC</text>')

    # fixed-direction reference
    P.append(f'<line x1="{pl}" y1="{y(0.5):.1f}" x2="{pl+W}" y2="{y(0.5):.1f}" stroke="#888" stroke-dasharray="6 4" stroke-width="1.2"/>')
    P.append(f'<text x="{pl+W-4}" y="{y(0.5)-5:.1f}" font-size="9.5" fill="#666" text-anchor="end">fixed-direction null centre &#8776; 0.5 (&#167;3.4)</text>')

    # series
    for vals, col, mk in ((VA, CA, "circle"), (VB, CB, "square")):
        pts = " ".join(f"{xs[i]:.1f},{y(v):.1f}" for i, v in enumerate(vals))
        P.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2"/>')
        for i, v in enumerate(vals):
            if mk == "circle":
                P.append(f'<circle cx="{xs[i]:.1f}" cy="{y(v):.1f}" r="4.5" fill="{col}"/>')
            else:
                P.append(f'<rect x="{xs[i]-4:.1f}" y="{y(v)-4:.1f}" width="8" height="8" fill="{col}"/>')
    # value labels
    for i, v in enumerate(VA):
        P.append(f'<text x="{xs[i]:.1f}" y="{y(v)+16:.1f}" font-size="10" fill="{CA}" text-anchor="middle">{v:.3f}</text>')
    for i, v in enumerate(VB):
        P.append(f'<text x="{xs[i]:.1f}" y="{y(v)-9:.1f}" font-size="10" fill="{CB}" text-anchor="middle">{v:.3f}</text>')

    # delta annotations (ordered decomposition, Table 4a)
    mx1 = (xs[0] + xs[1]) / 2
    mx2 = (xs[1] + xs[2]) / 2
    d2a, d2b = VA[1] - VA[0], VB[1] - VB[0]
    d1a, d1b = VA[2] - VA[1], VB[2] - VB[1]
    P.append(f'<text x="{mx1:.1f}" y="{y(0.80):.1f}" font-size="9.5" fill="#555" text-anchor="middle">variant search (D2): +{d2a:.3f} (A) / +{d2b:.3f} (B)</text>')
    P.append(f'<text x="{mx2:.1f}" y="12" font-size="9.5" fill="#555" text-anchor="middle">protocol contrast (D1): +{d1a:.3f} (A) / +{d1b:.3f} (B)</text>')
    # Same 1000 main-analysis permutations, single reference configuration.
    # Offsets are relative to 0.5, not flip-minus-fixed changes.
    off_a = float(np.median(A5["null_nested_single_flip_all"]) - 0.5)
    off_b = float(np.median(B5["null_nested_single_flip_all"]) - 0.5)
    P.append(f'<text x="{xs[0]:.1f}" y="{y(0.99):.1f}" font-size="9.5" fill="#666" text-anchor="middle">single reference (1000 permutations):</text>')
    P.append(f'<text x="{xs[0]:.1f}" y="{y(0.99)+12:.1f}" font-size="9.5" fill="#666" text-anchor="middle">median offsets above 0.5</text>')
    P.append(f'<text x="{xs[0]:.1f}" y="{y(0.99)+24:.1f}" font-size="9.5" fill="#666" text-anchor="middle">+{off_a:.3f} (A), +{off_b:.3f} (B)</text>')
    P.append(f'<text x="{xs[0]:.1f}" y="{y(0.99)+36:.1f}" font-size="9.5" fill="#666" text-anchor="middle">(direction maximized; &#167;3.4)</text>')

    # rung labels
    for i, (l1, l2, l3) in enumerate(rungs):
        for j, seg in enumerate((l1, l2, l3)):
            P.append(f'<text x="{xs[i]:.1f}" y="{pt+H+18+j*12}" font-size="10" fill="#444" text-anchor="middle">{seg}</text>')

    # legend (one row, well below the rung labels)
    ly = pt + H + 70
    P.append(f'<circle cx="{pl+10}" cy="{ly-4}" r="4.5" fill="{CA}"/>')
    P.append(f'<text x="{pl+22}" y="{ly}" font-size="10" fill="#333">Design A (pre/post-reperfusion, n = 80)</text>')
    P.append(f'<rect x="{pl+320}" y="{ly-8}" width="8" height="8" fill="{CB}"/>')
    P.append(f'<text x="{pl+332}" y="{ly}" font-size="10" fill="#333">Design B (post-reperfusion IRI status, n = 40)</text>')
    P.append('</svg>')
    return "".join(P)

# ============================================================ Figure 4
def fig4():
    audit = json.load(open(os.path.join(ROOT, "literature_auc_source_audit_v27.json"), encoding="utf-8"))
    records = [r for r in audit["records"] if r["verified_values"]]
    lit = np.array(sorted(v for r in records for v in r["verified_values"]))
    n_papers = len(records)
    lit_max = np.array(sorted(r["max_auc_in_audited_set"] for r in records))
    assert len(lit) == 62 and n_papers == 19

    nulls = [("n = 21", "GSE12720", "", G21), ("n = 24", "GSE15480", "", G24),
             ("n = 40", "design B", "", B), ("n = 80", "design A", "", A),
             ("n = 554 samples", "211 donors", "GSE43974", G554)]
    cols = [("Verified text AUCs", f"source-audited ({len(lit)},", f"{n_papers} papers)"),
            ("Audited-set max", f"({len(lit_max)} papers,", "1 value each)")] + [(a, b, c) for a, b, c, _ in nulls]

    W0, H0 = 680, 348
    pl, pr, pt, pb = 56, 20, 16, 74
    W, H = W0 - pl - pr, H0 - pt - pb
    y0, y1 = 0.45, 1.02
    def y(v): return pt + (y1 - v) / (y1 - y0) * H
    ncols = len(cols)
    cw = W / ncols
    def cx(i): return pl + cw * (i + 0.5)
    rng = np.random.default_rng(3)

    P = [f'<svg viewBox="0 0 {W0} {H0}" xmlns="http://www.w3.org/2000/svg" style="width:100%;max-width:{W0}px;font-family:{FONT}">',
         '<rect width="100%" height="100%" fill="white"/>']
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        P.append(f'<line x1="{pl}" y1="{y(v):.1f}" x2="{pl+W}" y2="{y(v):.1f}" stroke="#f0f0f0" stroke-width="0.8"/>')
    P.append(f'<line x1="{pl}" y1="{y(0.8):.1f}" x2="{pl+W}" y2="{y(0.8):.1f}" stroke="#e8890c" stroke-dasharray="4 3" stroke-width="1.2"/>')
    # orange 0.8 label in the empty space below the saturated n = 21 column
    P.append(f'<text x="{cx(2):.1f}" y="{y(0.8)-5:.1f}" font-size="10" fill="#e8890c" text-anchor="middle">AUC 0.8</text>')
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        P.append(f'<line x1="{pl-4}" y1="{y(v):.1f}" x2="{pl}" y2="{y(v):.1f}" stroke="#444"/>')
        P.append(f'<text x="{pl-8}" y="{y(v)+3:.1f}" font-size="10.5" fill="#444" text-anchor="end">{v:.1f}</text>')
    P.append(f'<line x1="{pl}" y1="{pt}" x2="{pl}" y2="{pt+H}" stroke="#444"/>')
    P.append(f'<line x1="{pl}" y1="{pt+H}" x2="{pl+W}" y2="{pt+H}" stroke="#444"/>')
    P.append(f'<text x="16" y="{pt+H/2:.0f}" font-size="11" fill="#333" text-anchor="middle" transform="rotate(-90 16 {pt+H/2:.0f})">AUC</text>')

    def strip(i, vals, color, box=True):
        vals = np.asarray(vals)
        show = vals if len(vals) <= 200 else rng.choice(vals, 200, replace=False)
        for v in show:
            jx = cx(i) + float(rng.uniform(-cw * 0.30, cw * 0.30))
            P.append(f'<circle cx="{jx:.1f}" cy="{y(v):.1f}" r="2.2" fill="{color}" fill-opacity="0.28"/>')
        if box and len(vals) >= 5:
            q = np.quantile(vals, [0.05, 0.25, 0.5, 0.75, 0.95])
            bw = cw * 0.30
            P.append(f'<line x1="{cx(i):.1f}" y1="{y(q[0]):.1f}" x2="{cx(i):.1f}" y2="{y(q[4]):.1f}" stroke="{color}" stroke-width="1.4"/>')
            P.append(f'<rect x="{cx(i)-bw:.1f}" y="{y(q[3]):.1f}" width="{2*bw:.1f}" height="{max(1.5, y(q[1])-y(q[3])):.1f}" fill="{color}" fill-opacity="0.15" stroke="{color}" stroke-width="1.4"/>')
            P.append(f'<line x1="{cx(i)-bw:.1f}" y1="{y(q[2]):.1f}" x2="{cx(i)+bw:.1f}" y2="{y(q[2]):.1f}" stroke="{color}" stroke-width="2.4"/>')

    strip(0, lit, "#7b2d8b")
    med = float(np.median(lit))
    # median label to the RIGHT of the box, outside the jitter band (jitter = cw*0.30)
    P.append(f'<text x="{cx(0)+cw*0.38:.1f}" y="{y(med)+3:.1f}" font-size="9.5" fill="#7b2d8b" text-anchor="start">median {med:.4f}</text>')
    strip(1, lit_max, "#c0541e")
    med_max = float(np.median(lit_max))
    P.append(f'<text x="{cx(1)+cw*0.38:.1f}" y="{y(med_max)+3:.1f}" font-size="9.5" fill="#c0541e" text-anchor="start">median {med_max:.4f}</text>')
    for i, (_, _, _, res) in enumerate(nulls, start=2):
        vals = res.get("null_best_all") or [res["null_best_median"]]
        strip(i, vals, "#ED0000")
    for i, segs in enumerate(cols):
        for j, seg in enumerate(segs):
            if seg:
                P.append(f'<text x="{cx(i):.1f}" y="{pt+H+16+j*12}" font-size="9.5" fill="#444" text-anchor="middle">{seg}</text>')
    P.append('</svg>')
    return "".join(P)

for name, fn in (("fig2_null_gradient", fig2), ("fig3_freedom_ladder", fig3), ("fig4_lit_overlay", fig4)):
    path = os.path.join(OUT, name + ".svg")
    with open(path, "w", encoding="utf-8") as f:
        f.write(fn())
    print("written:", path)
