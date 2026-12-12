# NULLCAL

Reproducibility materials for the NULLCAL study, manuscript v38.

**Release:** v1.0.0  
**Archive DOI:** [10.5281/zenodo.25110062](https://doi.org/10.5281/zenodo.25110062)  
**Analysis protocol:** `paired-oof-common-seed-v2`  
**Repository:** https://github.com/wisedon/nullcal

## Contents

- Frozen analysis pipelines, runners, preparation scripts and figure-generation scripts.
- Thirty-seven full-precision result archives and thirty-seven corresponding PASS validation reports.
- Thirty whole-donor subsampling draws and their run manifests.
- Analysis protocol, environment record, independent cross-version validation and manuscript-metric derivations.
- Public-data inputs and labels, except one large GEO source matrix described in `DATA_SOURCES.md`.
- Literature-audit records and SVG figure sources.

Manuscript Word files and standalone production PNG files remain in the separate submission package and are not duplicated here.

## Core analysis rule

Observed data and every permutation use fold seed 0. Fold membership is regenerated from each current label realization and need not be identical across permutations. The original label-permutation sequence is retained. Raw and direction-maximized AUC values derive from the same complete pooled out-of-fold predictions. Empirical P values use `(1+b)/(1+R_valid)`.

## Environment and quick checks

The frozen run used Python 3.13.14. Install the numerical dependencies from the repository root:

```bash
python -m pip install -r paired_oof_common_seed_v2/requirements.txt
```

Run an archive check:

```bash
python validate_paired_oof_common_seed_v2.py paired_oof_common_seed_v2/null_cal_A_time_paired_oof_1000.json --require-current-code
```

`release_archive_revalidation.json` records the post-sanitization validation of all 37 result archives. `release_validation.json` summarizes release-level checks.

## Recalculation

Runners use repository-relative paths and refuse to overwrite existing results by default. Use a separate working copy for recalculation. Full analyses repeat the complete 36-configuration search and are computationally intensive.

Examples:

```bash
python run_paired_oof_common_seed_v2.py --scenario A
python run_paired_oof_common_seed_v2.py --scenario B
python run_paired_oof_common_seed_v2.py --scenario GSE43974
python run_paired_oof_common_seed_v2.py --scenario GSE43974_donor
python run_paired_oof_common_seed_v2.py --scenario GSE43974_T3
```

Subsampling groups `sub60_all`, `sub100_all`, `sub150_all`, `sub200_all`, `sub300_all` and `sub400_all` each contain five draws. Large expression matrices that can be regenerated from the included public-data sources and preparation scripts are not duplicated.

## Data availability

The study uses public GEO datasets GSE151648, GSE12720, GSE15480 and GSE43974. See `DATA_SOURCES.md` for accession links and instructions for restoring the single omitted source matrix.

## Integrity and portability

Absolute local execution paths in 118 JSON files were replaced with portable relative paths in the release copies. Numerical values, arrays, labels, fold diagnostics and statistical results were not transformed.

- `release_manifest.json`: source and release SHA256 for every payload file.
- `path_sanitization.json`: files changed only for path portability.
- `SHA256SUMS.txt`: hashes of the final release payload and documentation.

Hashes embedded in historical run/provenance records describe the original source-execution files. The release manifest and `SHA256SUMS.txt` describe the portable release files.

## Interpretation scope

Designs A and B use the same 40 recipients and are not independent validation. Literature AUC overlays are descriptive source audits, not per-paper workflow replications. The PMID 41808326 exclusion is a post-hoc descriptive sensitivity analysis.

## License

Original code, generated analysis outputs, and documentation in this release are provided under the MIT License; see `LICENSE`. Third-party public datasets remain subject to their original source terms, as described in `DATA_SOURCES.md`.
