# Reproducibility package — immune cell MR studies in periodontitis

**Associated manuscript:** *A systematic appraisal and independent re-analysis of Mendelian randomization studies on immune cell traits and periodontitis*

**OSF registration (DOI):** <https://doi.org/10.17605/OSF.IO/EY9JU>  
**Zenodo archive (DOI):** <https://doi.org/10.5281/zenodo.24712236>

This repository contains analysis scripts, session information, data fingerprints, extracted tables and verification reports for the systematic appraisal and independent re-analysis. It is the code archive corresponding to the associated manuscript (v3.0).

## Contents

| Path                            | Content                                                                                                  |
| ------------------------------- | -------------------------------------------------------------------------------------------------------- |
| `scripts/`                      | 25 R scripts (`01`–`24`, including `18b` and `23b`) and one Python script for the revised PRISMA diagram |
| `tables/`                       | Table 1, Table S1–S6, Table 10–15b (CSV/XLSX/DOCX as applicable)                                         |
| `figures/`                      | Figures 1, 2 and S1/S3 (PNG/TIFF as archived)                                                            |
| `reports/`                      | Chinese-language verification reports with English summaries where available                             |
| `sessionInfo.txt`               | R 4.6.2 package versions and timestamp                                                                   |
| `data_fingerprints.csv`         | MD5 values of eight archived data files from the broader working directory                               |
| `analysis_scripts_manifest.txt` | Mapping from script to output                                                                            |

## Software

R 4.6.2 (Windows, x86_64-w64-mingw32). Key packages: `TwoSampleMR` 0.7.14, `ieugwasr` 1.2.1, `coloc` 5.2.3, `data.table` 1.18.6.1, `ggplot2` 4.0.4. Full details in `sessionInfo.txt`.

## Input data

The input datasets used in the associated manuscript are:

- immune-cell phenotype instruments from OpenGWAS (`GCST90001391`–`GCST90002121`);
- periodontal and dental outcomes from FinnGen R13 (`K11_GINGIVITIS_PERIODONTAL`, `K11_CARIES_3`, `K11_PERIODON_CHRON_INCLAVO`);
- the Million Veteran Program dental phenotype from GWAS Catalog (`GCST90480844`).

Raw GWAS summary statistics are **not** included because of their size. Their public download locations and the analysis parameters are documented in the repository README/manual.

`data_fingerprints.csv` records MD5 values for eight files that were present in the broader local working directory at the time of archiving. Five are GWAS files and three are NHANES 2009–2012 files. The NHANES files belonged to a separate, unpublished exploratory project and were **not** used in the registered systematic review, the independent re-analysis, or the associated manuscript. They are retained only as part of the archival record of the project decision trail.

## Reproduction

Scripts are retained in numeric order. For the current manuscript, the core reproduction path is:

1. `04_fetch_immune_ivs.R` — retrieve immune-cell instruments from OpenGWAS;
2. `05_run_mr_primary.R` — primary analysis of 301 immune phenotypes against periodontitis;
3. `06_run_mr_caries.R` — secondary analysis against dental caries;
4. `11_prerun_B.R` — metabolite analyses, run twice for IDs 1–400 and 401–700;
5. `14_merge_screen.R` — combine the three analyses into the 654-test screen;
6. `12_coloc_top.R` — colocalisation of the six leading signals;
7. `13_replication.R` — replication in the Million Veteran Program;
8. `17_cd64_check.R` — CD64 monocyte phenotype check;
9. `18b_threshold_sensitivity.R`, `21_sensitivity_weak_iv.R`, `22_outcome_definition_check.R` — sensitivity analyses;
10. `23_heterogeneity_loo.R` and `23b_loo_figure.R` — Cochran Q and leave-one-out analysis;
11. `19_independent_recheck.R` and `16_verify_reproducible.R` — independent verification and data fingerprints.

Scripts `03`, `08`, `09`, `10` and `18` relate to exploratory analyses that were not part of the published study. `02_gcst_to_mr.R` is only needed if the converted Million Veteran Program file is regenerated from the raw GWAS Catalog file. `15_figures.R` generates legacy figures and is not used for the v3 manuscript figures.

**Locale note (Windows):** each R script sets `LC_CTYPE` to `English_United States.utf8` at startup. Do not remove this line; without it, Windows R may silently read fewer rows from the raw files.

## Key results

- Primary analysis: 301 immune phenotypes; 12 nominal associations against 15.1 expected; none survived FDR correction (minimum q = 0.841).
- Secondary analyses: dental caries, 301 tests and 19 nominal associations (minimum q = 0.374); 52 metabolites against chronic periodontitis, 4 nominal associations (minimum q = 0.210).
- Across primary and secondary analyses: 654 tests, 35 nominal associations against 32.7 expected, none FDR-significant (minimum q = 0.21 for the pooled screen).
- Colocalisation PP.H4 ≤ 0.197 at the six leading signals.
- 0/16 signals replicated in the Million Veteran Program at P < 0.05 (14/16 directionally consistent).
- Independent recheck reproduced 301/301 estimates (maximum P-value difference 5.55e-16).

## Licence and citation

The archive is released under **CC0 1.0 Universal**. Please cite the OSF registration DOI and the Zenodo DOI when reusing the scripts or tables.

---

*This README was updated for the associated manuscript v3.0; the archived release tag remains v1.1. Correspondence: see the manuscript title page.*

