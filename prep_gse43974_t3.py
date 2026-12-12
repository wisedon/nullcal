#!/usr/bin/env python3
"""Freeze the GSE43974 T3 one-donor/one-sample sensitivity-analysis inputs."""
import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "grid" / "GSE43974"
OUT = ROOT / "grid" / "GSE43974_T3_paired_oof"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    labels_path = SOURCE / "labels.csv"
    matrix_path = SOURCE / "expr.csv"
    labels = pd.read_csv(labels_path)
    labels["timepoint"] = labels["sample"].str.extract(r"_(T[123])_", expand=False)
    if labels["timepoint"].isna().any():
        raise RuntimeError("Unrecognized timepoint in sample identifier")
    t3 = labels.loc[labels["timepoint"] == "T3"].copy()
    if len(t3) != 203 or t3["group"].nunique() != 203:
        raise RuntimeError("Frozen T3 rule requires 203 samples from 203 donors")
    if t3["group"].duplicated().any():
        raise RuntimeError("T3 unexpectedly contains repeated donors")
    if not t3["label"].isin(["living", "deceased"]).all():
        raise RuntimeError("Unexpected donor label")
    counts = t3.groupby("label").agg(samples=("sample", "size"),
                                     donors=("group", "nunique")).to_dict("index")
    if counts != {"deceased": {"samples": 169, "donors": 169},
                  "living": {"samples": 34, "donors": 34}}:
        raise RuntimeError(f"Unexpected T3 counts: {counts}")
    if OUT.exists() and any(OUT.iterdir()):
        raise FileExistsError(f"Refusing to overwrite prepared inputs in {OUT}")
    OUT.mkdir(exist_ok=True)
    t3.to_csv(OUT / "labels.csv", index=False)
    expr = pd.read_csv(matrix_path, index_col=0)
    missing = [s for s in t3["sample"] if s not in expr.columns]
    if missing:
        raise RuntimeError(f"Missing T3 expression columns: {missing[:5]}")
    expr.loc[:, t3["sample"].tolist()].to_csv(OUT / "expr.csv")
    qc = {
        "rule": "Sample identifier contains _T3_; one sample per full donor group; no outcome-based selection",
        "source": {"labels": str(labels_path), "matrix": str(matrix_path),
                   "labels_sha256": sha256(labels_path), "matrix_sha256": sha256(matrix_path)},
        "output": {"labels_sha256": sha256(OUT / "labels.csv"),
                   "matrix_sha256": sha256(OUT / "expr.csv")},
        "n_samples": int(len(t3)), "n_donors": int(t3["group"].nunique()),
        "counts": counts,
        "limitations": ["Controls biopsy time point only",
                        "Does not eliminate donor-background, BD/DCD-composition, chip or other technical differences"],
    }
    with open(OUT / "prep_qc.json", "w", encoding="utf-8") as f:
        json.dump(qc, f, ensure_ascii=False, indent=2)
    print(json.dumps(qc, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
