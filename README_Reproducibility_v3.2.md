# Reproducibility package for the periodontitis immune-cell MR appraisal

**Manuscript:** Systematic review and independent re-analysis of Mendelian randomization studies of immune cell traits and periodontitis  
**Manuscript version:** v3.2  
**Package version:** v3.2 (3 December 2026)

This package contains only material used in the submitted systematic review and independent re-analysis. Unrelated exploratory projects, failed pilot analyses, personal terminal evidence and editorial working notes are deliberately excluded.

## Contents

| Directory | Content |
|---|---|
| `scripts/` | R scripts used for instrument retrieval, primary and secondary MR, colocalisation, replication, monocyte analysis and sensitivity analyses |
| `results/` | Cleaned result tables underlying the manuscript, including full-region colocalisation and the corrected monocyte analysis |
| `sessionInfo.txt` | R and package versions |
| `data_fingerprints_v3.2.csv` | Full SHA-256 fingerprints, sizes and roles of the four source GWAS files; the 16-character MD5 prefixes are retained for cross-reference with earlier records |
| `analysis_scripts_manifest.txt` | Script-to-output map |
| `LICENSE.txt` | CC0 1.0 Universal |

## Software

R 4.6.2 on Windows x86_64. Key packages: TwoSampleMR 0.7.14, ieugwasr 1.2.1, coloc 5.2.3 and data.table 1.18.6.1. Full details are in `sessionInfo.txt`.

## Input data

- Immune-cell instruments: OpenGWAS / GWAS Catalog, GCST90001391-GCST90002121.
- Periodontal outcomes: FinnGen R13 endpoints `K11_GINGIVITIS_PERIODONTAL`, `K11_CARIES_3` and `K11_PERIODON_CHRON_INCLAVO`.
- Replication: Million Veteran Program dental phenotype GCST90480844.
- Metabolites: OpenGWAS metabolite GWAS identifiers listed in the result tables.

Raw GWAS files are not redistributed because they total approximately 3 GB. Their public download locations and the exact files used are documented in `data_fingerprints_v3.2.csv`.

## Executing the scripts

The scripts preserve the paths used for the executed analysis, including `ROOT` and the OpenGWAS token file. Before running elsewhere, set `ROOT` to the local project directory and provide a valid OpenGWAS token at the path expected by the script. Run scripts in numeric order where dependencies exist.

Core path:

1. `04_fetch_immune_ivs.R`
2. `05_run_mr_primary.R`
3. `06_run_mr_caries.R`
4. `11_prerun_B.R` (run for metabolite identifier ranges 1-400 and 401-700)
5. `14_merge_screen.R`
6. `12_coloc_top.R`
7. `13_replication.R`
8. `17_cd64_check.R`
9. `18b_threshold_sensitivity.R`, `21_sensitivity_weak_iv.R`, `22_outcome_definition_check.R`
10. `23_heterogeneity_loo.R`, `23b_loo_figure.R`
11. `19_independent_recheck.R`

`02_gcst_to_mr.R` and `20_verify_mvp_conversion.R` are needed only when rebuilding the Million Veteran Program file from the GWAS Catalog source.

## Version-specific methods

- Main screens required at least three SNPs per exposure.
- The targeted monocyte analysis used IVW and weighted median only and allowed a two-SNP IVW model. CD11c on monocyte contributed a two-SNP IVW estimate and no weighted-median estimate.
- Colocalisation initially examined the two nominal signals with the smallest IVW P values in each analysis (six signals), then added all remaining signals with P < 0.01 (three caries signals), giving nine signals. It used all eligible variants in a 1-Mb region defined on the OpenGWAS exposure coordinate. Exposure and outcome records were matched by rsID; effect alleles were aligned; outcome beta coefficients were sign-flipped when required; palindromic and incompatible variants were excluded. Observed per-SNP exposure sample sizes were used, with cached or metadata values only when a per-SNP value was missing.
- Weighted-median bootstrap analyses used seed 20261202.

## Key results

- Primary analysis: 301 immune phenotypes; 12 nominal associations against 15.1 expected; none survived FDR correction (minimum q = 0.841).
- Dental caries: 301 tests, 19 nominal associations, minimum q = 0.374.
- Metabolites against chronic periodontitis: 52 tests, 4 nominal associations, minimum q = 0.210.
- Pooled screen: 654 tests, 35 nominal associations against 32.7 expected; none FDR-significant (minimum q = 0.21).
- Full-region colocalisation: nine signals, 432-9,879 variants per region. PP.H4 = 0.003-0.076 for the four periodontitis signals; two dendritic-cell caries signals in the HLA class II region reached 0.807 and 0.864.
- Replication: 0 of 16 signals reached P < 0.05 in the Million Veteran Program; 14 of 16 were directionally consistent.
- CD64 on monocytes: OR 0.9965, 95% CI 0.980-1.013, P = 0.674.

## Licence and citation

Released under CC0 1.0 Universal. Cite the associated manuscript, the OSF retrospective registration (https://doi.org/10.17605/OSF.IO/EY9JU) and the Zenodo archive (https://doi.org/10.5281/zenodo.24712236).
