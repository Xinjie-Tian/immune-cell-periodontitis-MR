# Reproducibility package v1.3 — pending release (2026-12-09)

**Status:** prepared locally; **not published**. User publishes GitHub and Zenodo versions.
**Associated OSF registration:** 10.17605/OSF.IO/4SW5J (public, 2026-12-09 17:14 CST)
**Zenodo concept DOI:** 10.5281/zenodo.24712236 (new version to be created under this concept)
**License:** CC0 1.0 Universal

## What changed from v1.2

- OSF DOI changed from the superseded 12-01 record to `10.17605/OSF.IO/4SW5J`.
- Inclusion set updated from 7 to **8 studies** (Zhu G 2025 reinstated after full-text appraisal).
- Screening tables rebuilt from the 302-record unique source: PRISMA is **667 / 302 / 294 / 8 / 0 / 8**.
- `TableS5_excluded_studies.csv` has **294** rows; `TableS6_strobe_mr_scores.csv` scores **8** studies.
- Colocalization description uses the 9-signal v2.3 source table and the default-prior limit; no 0.003–0.076 claim.
- Added p12 prior sensitivity outputs (9 signals × 5 priors; 45-row long table) and the user-rerun log.
- Removed the stale PRISMA figure and stale instrument-flow figure. New `Figure2_PRISMA_v4.png/.tiff` and `FigureS1_instrument_flow_v4.png/.tiff` are included and visually verified (667/302/294/8/0/8 and 731/328/301).

## Contents

| Path | Content |
|---|---|
| `scripts/` | 19 R scripts used for the analysis, including `24_coloc_sensitivity_p12.R` and `25_figures_v1.3.R` |
| `tables/` | Tables 1–2 and Supplementary Tables S1, S4–S6 from the current project |
| `results/` | Cleaned result tables, including 301-primary analysis, 206-row leave-one-out, 17-row weak-instrument check, 9 coloc signals and 45-row p12 sensitivity |
| `figures/` | Figure 1, Figure S2 and new Figure 2 (TIFF) |
| `sessionInfo.txt` | R 4.6.2 and package versions |
| `data_fingerprints_v3.2.csv` | SHA-256 and MD5 prefixes for the four source GWAS files |
| `analysis_scripts_manifest.txt` | Script-to-output map |
| `SHA256SUMS.txt` | Integrity checksum for all files in this package |

## Data availability text for the manuscript

The final manuscript should cite both:

- OSF: `https://doi.org/10.17605/OSF.IO/4SW5J`
- Zenodo: concept DOI `10.5281/zenodo.24712236` until the new version DOI is assigned by Zenodo, then the version DOI.

Raw GWAS summary statistics are not redistributed because of their size; sources and download locations are documented in `data_fingerprints_v3.2.csv`.

## Pre-release checks

- [x] New PRISMA and instrument-flow figures regenerated in both PNG and TIFF.
- [ ] Confirm `SHA256SUMS.txt` still matches after any file change.
- [ ] User publishes the GitHub commit/tag and Zenodo new version; model does not publish.
- [ ] After Zenodo version DOI is assigned, update the manuscript Data availability if a version DOI is preferred.
