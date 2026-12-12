#!/usr/bin/env python3
"""Update Figure 1 from validated common-seed-v2 manuscript metrics."""
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "manuscript_figs" / "fig1_study_design.svg"
OUTDIR = ROOT / "manuscript_figs_common_seed_v2"
METRICS = json.load(open(ROOT / "paired_oof_common_seed_v2" / "manuscript_metrics.json", encoding="utf-8"))


def fmt(value):
    return f"{value:.3f}"


def plus_range(values):
    return f"+{min(values):.3f}&#8211;{max(values):.3f}"


def main():
    svg = SOURCE.read_text(encoding="utf-8")
    offsets = [r["median_offset_above_0_5"] for r in METRICS["direction_single_reference_1000"].values()]
    d2 = [r["D2_variant_search_nested"] for r in METRICS["table4"].values()]
    d1 = [r["D1_protocol_contrast_grid"] for r in METRICS["table4"].values()]
    pa = METRICS["main"]["A"]["full_sample_flip"]["p"]
    pg = METRICS["main"]["GSE43974"]["full_sample_flip"]["p"]
    pan = METRICS["main"]["A"]["nested_flip"]["p"]
    replacements = {
        "+0.067&#8211;0.073": plus_range(offsets),
        "+0.067&#8211;0.109": plus_range(d2),
        "+0.260&#8211;0.308": plus_range(d1),
        "(source-audited, 19 papers)": "19 source-audited papers",
        "Design A + GSE43974 detected:": "Observed AUC vs null:",
        "full-sample p = 0.000999": f"A full-sample p = {pa:.6f}",
        "Design A: fold-nested": f"GSE43974 p = {pg:.6f}",
        '<text x="428" y="197" font-size="7.8" fill="#222">p = 0.000999</text>':
            f'<text x="428" y="197" font-size="7.8" fill="#222">A fold-nested p = {pan:.6f}</text>',
    }
    for old, new in replacements.items():
        if old not in svg:
            raise RuntimeError(f"Figure 1 source text not found: {old}")
        svg = svg.replace(old, new, 1)
    OUTDIR.mkdir(exist_ok=True)
    destination = OUTDIR / "fig1_study_design.svg"
    destination.write_text(svg, encoding="utf-8")
    print(f"written: {destination}")


if __name__ == "__main__":
    main()
