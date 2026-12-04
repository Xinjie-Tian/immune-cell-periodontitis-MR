# Reproducibility package — immune cell MR studies in periodontitis

**Associated manuscript:** Systematic review and independent re-analysis of Mendelian randomization studies of immune cell traits and periodontitis  
**Manuscript version:** v3.2  
**Archive version:** 1.2 (3 December 2026)

**OSF retrospective registration:** https://doi.org/10.17605/OSF.IO/EY9JU  
**Zenodo archive (concept DOI):** https://doi.org/10.5281/zenodo.24712236

## Contents

| Path | Content |
|---|---|
| `scripts/` | 17 R scripts used for the submitted analysis |
| `tables/` | Main Tables 1–3 and Supplementary Tables S1–S6 |
| `figures/` | Figures 1, 2, S1 and S2 |
| `results/` | Cleaned machine-readable result tables, including full-region colocalisation and corrected monocyte analysis |
| `sessionInfo.txt` | R and package versions |
| `data_fingerprints_v3.2.csv` | Full SHA-256 fingerprints, sizes and roles of the four source GWAS files; 16-character MD5 prefixes are retained for cross-reference with earlier records |
| `analysis_scripts_manifest.txt` | Script-to-output map |

## Changes in version 1.2

- Replaced the 300-SNP random-sampling colocalisation with full-region colocalisation using all eligible variants. Regions are defined on the OpenGWAS exposure coordinate; exposure and FinnGen records are matched by rsID; alleles are aligned; palindromic variants are excluded; observed per-SNP exposure sample sizes are used.
- Replaced the monocyte result table with the corrected version. `nsnp` and `n_snp` now both denote the number of SNPs actually used by the method-specific model; `n_harmonised` is retained separately. CD11c on monocyte uses a two-SNP IVW model; the weighted median is not reported for that phenotype.
- Updated the colocalisation results. The initial analysis examined the two nominal signals with the smallest IVW P values in each of the three analyses (six signals); all remaining signals with P < 0.01 were then added, giving nine signals. PP.H4 was 0.003–0.076 for the four periodontitis signals, all favouring an exposure-only association. Two dendritic-cell caries signals in the HLA class II region reached 0.807 and 0.864 and are reported as regional HLA signals, not as independent causal evidence.
- Removed unrelated exploratory projects, failed pilot analyses, personal evidence and internal working notes from the archive.
- Replaced local Windows/desktop paths in the scripts with `MR_ROOT` and `OPENGWAS_TOKEN_FILE` environment variables.
- Translated Supplementary Table S6 into English and renumbered the seven studies A01–A07.

## Software

R 4.6.2 (Windows, x86_64). Key packages: TwoSampleMR 0.7.14, ieugwasr 1.2.1, coloc 5.2.3, data.table 1.18.6.1 and ggplot2 4.0.4. Full versions are in `sessionInfo.txt`.

## Input data

- Immune-cell instruments: OpenGWAS / GWAS Catalog, GCST90001391–GCST90002121.
- Periodontal outcomes: FinnGen R13 `K11_GINGIVITIS_PERIODONTAL`, `K11_CARIES_3` and `K11_PERIODON_CHRON_INCLAVO`.
- Replication: Million Veteran Program dental phenotype GCST90480844.
- Metabolites: OpenGWAS metabolite identifiers listed in the result tables.

Raw GWAS summary statistics are not distributed because they total approximately 3 GB. The four source files and their full SHA-256 fingerprints are listed in `data_fingerprints_v3.2.csv`; 16-character MD5 prefixes are retained for cross-reference with earlier records.

## Reproduction

The scripts use the executed analysis structure. Before running elsewhere:

```r
Sys.setenv(MR_ROOT = "/path/to/project/keyan")
Sys.setenv(OPENGWAS_TOKEN_FILE = "/path/to/opengwas_token.txt")
```

Core path:

1. `04_fetch_immune_ivs.R`
2. `05_run_mr_primary.R`
3. `06_run_mr_caries.R`
4. `11_prerun_B.R` (run for metabolite identifier ranges 1–400 and 401–700)
5. `14_merge_screen.R`
6. `12_coloc_top.R`
7. `13_replication.R`
8. `17_cd64_check.R`
9. `18b_threshold_sensitivity.R`, `21_sensitivity_weak_iv.R`, `22_outcome_definition_check.R`
10. `23_heterogeneity_loo.R`, `23b_loo_figure.R`
11. `19_independent_recheck.R`

`02_gcst_to_mr.R` and `20_verify_mvp_conversion.R` are needed only when rebuilding the Million Veteran Program file from the GWAS Catalog source.

## Key results

- Primary analysis: 301 immune phenotypes; 12 nominal associations against 15.1 expected; none survived FDR correction (minimum q = 0.841).
- Dental caries: 301 tests, 19 nominal associations, minimum q = 0.374.
- Metabolites against chronic periodontitis: 52 tests, 4 nominal associations, minimum q = 0.210.
- Pooled screen: 654 tests, 35 nominal associations against 32.7 expected; none FDR-significant (minimum q = 0.21).
- Full-region colocalisation: nine signals, 432–9,879 variants per region. PP.H4 = 0.003–0.076 for the four periodontitis signals, all favouring an exposure-only association; two dendritic-cell caries signals in the HLA class II region reached 0.807 and 0.864.
- Replication: 0 of 16 signals reached P < 0.05 in the Million Veteran Program; 14 of 16 were directionally consistent.
- CD64 on monocytes: OR 0.9965, 95% CI 0.980–1.013, P = 0.674.

## Licence and citation

Released under CC0 1.0 Universal. Cite the associated manuscript, the OSF retrospective registration and the Zenodo archive.
