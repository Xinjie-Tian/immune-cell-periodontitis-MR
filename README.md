# Reproducibility package — immune cell MR studies in periodontitis

**Associated manuscript:**&#8203; *A systematic appraisal and independent re-analysis of Mendelian randomization studies on immune cell traits and periodontitis*

**OSF registration (DOI):**&#8203; https://doi.org/10.17605/OSF.IO/EY9JU
**Zenodo archive (DOI):**&#8203; https://doi.org/10.5281/zenodo.24712236

This repository contains the analysis scripts, session information, data fingerprints, extracted tables and verification reports for the systematic appraisal and independent re-analysis. It is the code archive corresponding to the associated manuscript (v2.0).

## Contents

| Path | Content |
|---|---|
| `scripts/` | 25 R scripts (`01`–`24`; `23b` for the leave-one-out figure) |
| `tables/` | Table 1, Table S1–S6, Table 10–15b (CSV/XLSX/DOCX as applicable) |
| `figures/` | Figures 1, 2 (v2) and S1/S3 (PNG/TIFF) |
| `reports/` | Five Chinese-language verification reports with English summaries where available |
| `sessionInfo.txt` | R 4.6.2 package versions and timestamp |
| `data_fingerprints.csv` | MD5 values of the eight raw GWAS/NHANES input files |
| `analysis_scripts_manifest.txt` | Mapping from script to output |

## Software

R 4.6.2 (Windows, x86_64-w64-mingw32). Key packages: `TwoSampleMR` 0.7.14, `ieugwasr` 1.2.1, `coloc` 5.2.3, `data.table` 1.18.6.1, `ggplot2` 4.0.4. Full details in `sessionInfo.txt`.

## Input data

Raw GWAS summary statistics are **not** included because of their size (approximately 6 GB in total). They remain available from their original public repositories:

- FinnGen R13 (`finngen_R13_*`) — FinnGen
- OpenGWAS (`GCST90001391`–`GCST90002121`, `GCST90480844`) — MRC IEU OpenGWAS
- NHANES 2009–2012 files — CDC/NCHS

The expected MD5 fingerprints of the eight input files are listed in `data_fingerprints.csv`, so any locally downloaded copy can be verified before running the scripts.

## Reproduction

Scripts are intended to be run in numeric order. `01`–`04` prepare and inspect inputs, `05`–`07` run the primary analyses, `08`–`11` are pre-runs, `12`–`22` run colocalisation, replication, sensitivity checks and verification, and `23`/`23b`/`24` add heterogeneity, leave-one-out and the revised PRISMA diagram.

**Locale note (Windows):**&#8203; each script sets `LC_CTYPE` to `English_United States.utf8` at startup. Do not remove this line; without it, Windows R may silently read fewer rows from the raw files.

## Key results

- 654 tests; 35 nominal associations (expected 32.7); none survived FDR correction (minimum q = 0.21).
- Colocalisation PP.H4 ≤ 0.197 at the six leading signals.
- 0/16 signals replicated in the Million Veteran Program at P < 0.05 (14/16 directionally consistent).
- Independent recheck reproduced 301/301 estimates (maximum P-value difference 5.55e-16).

## Licence and citation

The archive is released under **CC0 1.0 Universal**. Please cite the OSF registration DOI and the Zenodo DOI when reusing the scripts or tables.

---

_This README was updated for the associated manuscript v2.0; the archived release tag remains v1.1. Correspondence: see the manuscript title page._
