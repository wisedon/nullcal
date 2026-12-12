#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5: donor-level vs sample-level null distributions for GSE43974.
Reads frozen JSONs only; outputs manuscript_figs/fig5_donor_vs_sample.svg.
Numbers match manuscript v9 sec.3.8 (analysis v4.1 / v4.2; leaky observed values).
"""
import json, os

ROOT = os.path.dirname(os.path.abspath(__file__))
SAMPLE = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_GSE43974_paired_oof_1000.json")))
DONOR = json.load(open(os.path.join(ROOT, "paired_oof_common_seed_v2", "null_GSE43974_donor_auc_paired_oof_1000.json")))

s_all = SAMPLE["null_best_all"]   # sample-level, 1000 perms
d_all = DONOR["null_best_all"]    # donor-level, 1000 perms
assert len(s_all) == 1000 and len(d_all) == 1000

s_med, s_q95, s_max = SAMPLE["null_best_median"], SAMPLE["null_best_q95"], SAMPLE["null_best_max"]
d_med, d_q95, d_max = DONOR["null_best_median"], DONOR["null_best_q95"], DONOR["null_best_max"]
# Match the leaky grid-maximum null distributions and Table 3 observed values.
s_obs, d_obs = SAMPLE["obs_best_leaky"], DONOR["obs_best_leaky"]

# ---- geometry ----
W, H = 680, 310
PL, PR, PT, PH = 56, 16, 16, 210
PW = W - PL - PR
X0, X1 = 0.70, 1.01
def X(v): return PL + (v - X0) / (X1 - X0) * PW

NB = 26
bins = [X0 + (X1 - X0) * i / NB for i in range(NB + 1)]
def hist(vals):
    c = [0] * NB
    for v in vals:
        i = min(int((v - X0) / (X1 - X0) * NB), NB - 1)
        if i >= 0: c[i] += 1
    return c
hs, hd = hist(s_all), hist(d_all)
ymax = max(max(hs), max(hd)) * 1.18
def Y(c): return PT + PH - c / ymax * PH
YBASE = PT + PH

def poly(counts, color, opacity):
    pts = []
    for i, c in enumerate(counts):
        pts.append(f"{X(bins[i]):.1f},{Y(c):.1f}")
        pts.append(f"{X(bins[i+1]):.1f},{Y(c):.1f}")
    d = f"M{X(bins[0]):.1f},{YBASE:.1f} L" + " L".join(pts) + f" L{X(bins[-1]):.1f},{YBASE:.1f} Z"
    return f'<path d="{d}" fill="{color}" fill-opacity="{opacity}" stroke="{color}" stroke-opacity="0.9" stroke-width="1"/>'

C_S, C_D = "#2f6fb2", "#c0392b"

P = []
P.append(f'<svg viewBox="0 0 {W} {H}" xmlns="http://www.w3.org/2000/svg" '
         f'style="width:100%;max-width:{W}px;font-family:Arial,Helvetica,sans-serif">')
P.append('<rect width="100%" height="100%" fill="white"/>')

# gridlines + axes
for v in [0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
    x = X(v)
    P.append(f'<line x1="{x:.1f}" y1="{PT}" x2="{x:.1f}" y2="{YBASE}" stroke="#eee" stroke-width="0.8"/>')
P.append(f'<line x1="{PL}" y1="{YBASE}" x2="{PL+PW}" y2="{YBASE}" stroke="#444"/>')
P.append(f'<line x1="{PL}" y1="{PT}" x2="{PL}" y2="{YBASE}" stroke="#444"/>')
for v in [0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
    x = X(v)
    P.append(f'<line x1="{x:.1f}" y1="{YBASE}" x2="{x:.1f}" y2="{YBASE+4}" stroke="#444"/>')
    P.append(f'<text x="{x:.1f}" y="{YBASE+16}" font-size="10" fill="#444" text-anchor="middle">{v:.2f}</text>')

# y ticks
step = 50 if ymax > 200 else 25
t = step
while t <= ymax:
    y = Y(t)
    P.append(f'<line x1="{PL-4}" y1="{y:.1f}" x2="{PL}" y2="{y:.1f}" stroke="#444"/>')
    P.append(f'<text x="{PL-6}" y="{y+3:.1f}" font-size="10" fill="#444" text-anchor="end">{t}</text>')
    t += step
P.append(f'<text x="16" y="{PT+PH/2:.0f}" font-size="11" fill="#333" text-anchor="middle" '
         f'transform="rotate(-90 16 {PT+PH/2:.0f})">Permutations</text>')

# histograms
P.append(poly(hs, C_S, 0.35))
P.append(poly(hd, C_D, 0.30))

def vline(v, color, dash, label, ly, anchor):
    x = X(v)
    P.append(f'<line x1="{x:.1f}" y1="{PT}" x2="{x:.1f}" y2="{YBASE}" stroke="{color}" '
             f'stroke-dasharray="{dash}" stroke-width="1.4"/>')
    P.append(f'<text x="{x:.1f}" y="{ly}" font-size="9.5" fill="{color}" text-anchor="{anchor}" stroke="white" stroke-width="3" stroke-opacity="0.9" paint-order="stroke" stroke-linejoin="round">{label}</text>')

def obsline(v, color, label, ly, anchor):
    x = min(X(v), PL + PW - 2)
    P.append(f'<line x1="{x:.1f}" y1="{PT+6}" x2="{x:.1f}" y2="{YBASE}" stroke="{color}" stroke-width="1.8"/>')
    P.append(f'<polygon points="{x-4:.1f},{PT} {x+4:.1f},{PT} {x:.1f},{PT+6}" fill="{color}"/>')
    P.append(f'<text x="{x:.1f}" y="{ly}" font-size="9.5" fill="{color}" text-anchor="{anchor}" stroke="white" stroke-width="3" stroke-opacity="0.9" paint-order="stroke" stroke-linejoin="round">{label}</text>')

# short in-plot labels (numbers live in the legend below)
vline(s_med, C_S, "5 3", "median", PT + 12, "end")
vline(d_med, C_D, "5 3", "median", PT + 12, "start")
vline(s_q95, C_S, "2 3", "q95",    PT + 28, "end")
vline(d_q95, C_D, "2 3", "q95",    PT + 28, "start")
obsline(s_obs, C_S, "sample obs.", PT + 12, "end")
obsline(d_obs, C_D, "donor obs.", PT + 44, "end")

# x-axis title
P.append(f'<text x="{PL+PW/2:.0f}" y="{YBASE+32}" font-size="11" fill="#333" text-anchor="middle">'
         f'Grid-maximum AUC under permuted labels (best of 36 variants, direction-maximized)</text>')

# legend (below plot, full numbers)
ly1, ly2 = YBASE + 50, YBASE + 66
P.append(f'<rect x="{PL}" y="{ly1-9}" width="12" height="10" fill="{C_S}" fill-opacity="0.4" stroke="{C_S}"/>')
P.append(f'<text x="{PL+17}" y="{ly1}" font-size="10" fill="#333">sample-level null: median {s_med:.3f}, '
         f'q95 {s_q95:.3f}, max {s_max:.3f} &#183; observed {s_obs:.3f}, p = {SAMPLE["p_best_of_variants"]:.6f}</text>')
P.append(f'<rect x="{PL}" y="{ly2-9}" width="12" height="10" fill="{C_D}" fill-opacity="0.35" stroke="{C_D}"/>')
P.append(f'<text x="{PL+17}" y="{ly2}" font-size="10" fill="#333">donor-level null: median {d_med:.3f}, '
         f'q95 {d_q95:.3f}, max {d_max:.3f} &#183; observed {d_obs:.3f}, p = {DONOR["p_best_of_variants"]:.6f}</text>')

P.append('</svg>')
svg = "\n".join(P)

outdir = os.path.join(ROOT, "manuscript_figs_common_seed_v2")
os.makedirs(outdir, exist_ok=True)
out = os.path.join(outdir, "fig5_donor_vs_sample.svg")
with open(out, "w", encoding="utf-8") as f:
    f.write(svg)
print("written:", out)
print(f"sample-level: median {s_med:.3f} q95 {s_q95:.3f} max {s_max:.3f} obs {s_obs:.3f}")
print(f"donor-level : median {d_med:.3f} q95 {d_q95:.3f} max {d_max:.3f} obs {d_obs:.3f}")
