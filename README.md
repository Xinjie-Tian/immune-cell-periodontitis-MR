# Reproducibility package v1.4 (2026-12-15)

**Status:** prepared locally; not yet published. The user publishes the GitHub release and the Zenodo new version.
**Associated OSF registration:** 10.17605/OSF.IO/4SW5J (public, 2026-12-09 17:14 CST)
**Zenodo concept DOI:** 10.5281/zenodo.24712236 (new version to be created under this concept)
**License:** CC0 1.0 Universal

## What changed from v1.3

- **Record counts corrected.** v1.3 reported 667 identified / 630 database / 365 duplicates removed; that
  figure added the date-limited run (publications 2023–2027) and the date-unrestricted re-run of the
  same search string together. Each search string is now counted once, at its final date-unrestricted
  run: 354 database records (PubMed 63 across three strings, Scopus 55, Web of Science Core Collection 36,
  CNKI 174, Wanfang 26) plus 37 citation-tracking records gives **391 identified**; **89 duplicates
  removed**; **302 unique records screened**. The screen-level numbers (302 screened, 294 excluded,
  8 full text, 0 excluded at full text, 8 included) are unchanged.
- **`tables/TableS1_search_strings.csv` rebuilt.** One row per search string, with the final
  (date-unrestricted) hit count; superseded or already-contained batches are listed but marked
  "not counted"; total = 354. Chinese-database strings are kept in Chinese exactly as executed.
- **`tables/TableS5_excluded_studies.csv` rebuilt.** Exclusion reasons, screening stage and record
  source are in English (294 rows); journal names and titles of Chinese-language records are kept in
  the original language for retrievability; source names are readable (no internal search-step codes).
- **`tables/TableS6_strobe_mr_justification.md`**: internal working path removed, wording neutral.
- **`tables/Table1_study_characteristics.csv`**, **`tables/Table2_reported_vs_reanalysis.csv`**:
  internal working columns removed.
- **New files:** `tables/Table3_PRISMA_flow.csv` (four columns: Phase, Stage, Number, Source) and
  `tables/Supplementary_notes_S1_S5.txt` (notes on the language rules for S1 and S5).
- **Figures regenerated with corrected structure**: Figure 1 (forest plot x-axis no longer compressed;
  OR text is a separate right-hand panel), Figure 2 (PRISMA 2020 with arrows connecting each exclusion
  box and with stage bands), Figure S1 (flow arrows), Figure S2 (panel titles); version labels removed
  from figure titles.
- **Scripts.** Figure scripts updated to `25a_figure1_forest.R`, `25b_figure2_prisma.R`,
  `25c_figureS1_flow.R` and `23b_loo_figure.R`; path handling in `24_coloc_sensitivity_p12.R` and the
  figure scripts is portable (set `MR_ROOT`; see comments in the scripts).

## Contents

| Path | Content |
|---|---|
| `scripts/` | 21 R scripts used for the analysis and figures |
| `tables/` | Tables 1–3 and Supplementary Tables S1, S4–S6 from the current project |
| `results/` | Result tables, including the 301-phenotype primary analysis, leave-one-out, weak-instrument check, 9 colocalisation signals and the p12 sensitivity |
| `figures/` | Figures 1, 2, S1 and S2 as PNG and TIFF |
| `sessionInfo.txt` | R 4.6.2 and package versions |
| `data_fingerprints_v3.2.csv` | SHA-256 and MD5 prefixes for the four source GWAS files |
| `analysis_scripts_manifest.txt` | Script-to-output map |
| `SHA256SUMS.txt` | Integrity checksum for all files in this package |

## Data availability text for the manuscript

Cite both:

- OSF: `https://doi.org/10.17605/OSF.IO/4SW5J`
- Zenodo: concept DOI `10.5281/zenodo.24712236`; the version DOI of this release is assigned by Zenodo
  when the new version is published.

Raw GWAS summary statistics are not redistributed because of their size; sources and download
locations are documented in `data_fingerprints_v3.2.csv`.

## Pre-release checks

- [x] TableS1 totals to 354; PRISMA chain reads 391 → 89 → 302 → 294 → 8 → 0 → 8.
- [x] TableS5, TableS6 justification, Table1 and Table2 scanned for internal working information: none.
- [x] Figures checked: no version labels in figure titles; structure corrected.
- [x] `SHA256SUMS.txt` recomputed for every file in this package.
- [ ] User publishes the GitHub release and the Zenodo new version.
- [ ] After Zenodo assigns the version DOI, update the manuscript Data availability version DOI.
