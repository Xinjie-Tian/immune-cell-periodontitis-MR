#!/usr/bin/env Rscript
# 24_coloc_sensitivity_p12.R
# Purpose: p12 prior sensitivity for the 9 colocalisation signals of v2.3.
# Data construction is identical to 12_coloc_top_v2_3.R; only the p12 grid is added.
# Non-ASCII directory names are written as \u escapes so this file stays pure ASCII
# (the Windows R console here does not read UTF-8 literals reliably).
# Outputs: Table_coloc_sensitivity_p12.csv (long) and Table_coloc_sensitivity_summary.csv

suppressPackageStartupMessages({
  library(data.table); library(ieugwasr); library(coloc)
})

BASE <- "D:/WorkBuddy/2026-11-29-11-17-02"
ROOT <- paste0(BASE, "/\u672c\u4eba\u590d\u523b_2026-12-02/keyan")
OUT  <- paste0(BASE, "/\u8bfe\u9898_\u514d\u75ab\u7ec6\u80de\u7259\u5468\u708eMR_2026-12-08",
               "/05_\u5206\u6790/coloc_sensitivity")
REF  <- paste0(BASE, "/github_release_v1.2_2026-12-04/results/TableS4_colocalisation_source.csv")
try(dir.create(OUT, recursive = TRUE, showWarnings = FALSE), silent = TRUE)
setwd(ROOT)   # absolute non-ASCII paths break fread on this Windows build; use relative paths

tok <- trimws(readLines("C:/Users/HP/Desktop/keyan/opengwas_token.txt", warn = FALSE))
Sys.setenv(OPENGWAS_JWT = tok)
options(warn = 1)

cat("coloc:", as.character(packageVersion("coloc")),
    " ieugwasr:", as.character(packageVersion("ieugwasr")), "\n")
cat("ROOT exists:", dir.exists(ROOT), "\n\n")

IN <- "output"
p  <- fread(file.path(IN, "Table2_MR_IVW_all.csv"))
c_ <- fread(file.path(IN, "Table2_MR_caries_IVW.csv"))
b  <- rbind(fread(file.path(IN, "Table_metabolite_mr_401_700.csv")),
            fread(file.path(IN, "Table_metabolite_mr.csv")))

pick_sig <- function(x, src, outcome, ofile, ncase, ncontrol, id_col, trait_col) {
  z <- copy(x[pval < 0.05]); if (!nrow(z)) return(NULL)
  setorder(z, pval)
  keep <- z$pval < 0.01
  if (sum(keep) < 2) keep[seq_len(min(2, .N))] <- TRUE
  z <- z[keep]
  data.table(id = z[[id_col]], trait = z[[trait_col]], outcome = outcome,
             ofile = ofile, ncase = ncase, ncontrol = ncontrol, src = src)
}

cand <- rbindlist(list(
  pick_sig(p,  "A-immune", "GINGIVITIS", "finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz", 153769, 346417, "exposure_id", "exposure"),
  pick_sig(c_, "A-immune", "CARIES",     "finngen_R13_K11_CARIES_3.gz",               233767, 266419, "exposure_id", "exposure"),
  pick_sig(b,  "B-metabolite", "INCLAVO", "finngen_R13_K11_PERIODON_CHRON_INCLAVO.gz",  54916, 445270, "exposure_id", "trait")
), use.names = TRUE)
cat("candidate signals:", nrow(cand), "\n")
print(cand[, .(id, outcome, src, trait = substr(trait, 1, 45))])
if (nrow(cand) != 9) stop("expected 9 candidate signals")

ref <- fread(REF)
ivs <- c(readRDS("raw/immune_ivs.rds"),
         readRDS("raw/metabolite_ivs.rds"),
         readRDS("raw/metabolite_ivs_401_700.rds"))

p12_grid <- c(1e-6, 5e-6, 1e-5, 5e-5, 1e-4)
cache <- list(); long <- list(); summ <- list()

for (i in seq_len(nrow(cand))) {
  x <- cand[i]
  cat("\n---", i, "/", nrow(cand), ":", x$id, "->", x$outcome, "---\n")
  iv <- as.data.table(ivs[[x$id]])
  if (is.null(iv) || nrow(iv) == 0) stop("missing cached instruments: ", x$id)
  lead <- as.character(iv$SNP[which.min(iv$pval.exposure)])

  if (!x$ofile %in% names(cache)) {
    cat("reading outcome file", x$ofile, "...\n")
    cache[[x$ofile]] <- fread(file.path("gwas_raw", x$ofile),
      select = c("#chrom", "pos", "rsids", "alt", "ref", "beta", "sebeta", "af_alt", "pval"))
  }
  fg <- cache[[x$ofile]]

  lead_d <- as.data.table(suppressMessages(associations(variants = lead, id = x$id, proxies = 0)))
  if (nrow(lead_d) == 0) stop("OpenGWAS returned no lead SNP: ", x$id)
  ch <- as.integer(lead_d$chr[1]); ps <- as.integer(lead_d$position[1])
  query_region <- paste0(ch, ":", max(0L, ps - 500000L), "-", ps + 500000L)

  info <- tryCatch(suppressMessages(gwasinfo(x$id)), error = function(e) NULL)
  n_meta <- if (!is.null(info) && "sample_size" %in% names(info)) as.numeric(info$sample_size[1]) else NA_real_
  d1 <- as.data.table(suppressMessages(associations(variants = query_region, id = x$id, proxies = 0)))
  if (nrow(d1) < 10) stop("exposure region too small: ", x$id)
  reg <- fg[rsids %in% unique(d1$rsid) & rsids != ""]

  if (!"n" %in% names(d1)) d1[, n := NA_real_]
  cached_n <- as.numeric(iv$samplesize.exposure[match(d1$rsid, iv$SNP)])
  d1[, N := as.numeric(n)]
  d1[, N := fifelse(is.na(N), cached_n, N)]
  d1[, N := fifelse(is.na(N) & !is.na(n_meta), n_meta, N)]
  d1 <- d1[, .(SNP = rsid, beta.exposure = beta, se.exposure = se,
               ea.exposure = ea, nea.exposure = nea, eaf.exposure = eaf,
               pval.exposure = p, N = N, pos = as.integer(position))]
  d2 <- reg[, .(SNP = rsids, beta.outcome = beta, se.outcome = sebeta,
                ea.outcome = alt, nea.outcome = ref, eaf.outcome = af_alt, pval.outcome = pval)]
  setorder(d1, SNP, pval.exposure); d1 <- d1[!duplicated(SNP)]
  setorder(d2, SNP, pval.outcome);  d2 <- d2[!duplicated(SNP)]

  m0 <- merge(d1, d2, by = "SNP")
  same <- m0$ea.exposure == m0$ea.outcome & m0$nea.exposure == m0$nea.outcome
  swapped <- m0$ea.exposure == m0$nea.outcome & m0$nea.exposure == m0$ea.outcome
  same[is.na(same)] <- FALSE; swapped[is.na(swapped)] <- FALSE
  m0[, alignment := "drop"]; m0[same, alignment := "same"]; m0[swapped, alignment := "swapped"]
  m0 <- m0[alignment %in% c("same", "swapped")]
  m0[alignment == "swapped", beta.outcome := -beta.outcome]
  pal <- (m0$ea.exposure == "A" & m0$nea.exposure == "T") |
         (m0$ea.exposure == "T" & m0$nea.exposure == "A") |
         (m0$ea.exposure == "C" & m0$nea.exposure == "G") |
         (m0$ea.exposure == "G" & m0$nea.exposure == "C")
  pal[is.na(pal)] <- FALSE
  m0 <- m0[!pal]
  m <- m0[!is.na(beta.exposure) & !is.na(se.exposure) & !is.na(eaf.exposure) &
          !is.na(beta.outcome) & !is.na(se.outcome) & !is.na(eaf.outcome) &
          !is.na(N) & N > 0 & se.exposure > 0 & se.outcome > 0 &
          eaf.exposure > 0 & eaf.exposure < 1 & eaf.outcome > 0 & eaf.outcome < 1]
  if (nrow(m) < 10) { cat("!! too few usable SNPs, skipped\n"); next }

  d1c <- list(beta = m$beta.exposure, varbeta = m$se.exposure^2, p = m$pval.exposure,
              MAF = pmin(m$eaf.exposure, 1 - m$eaf.exposure), N = m$N, type = "quant",
              snp = m$SNP, pos = m$pos, chr = ch)
  d2c <- list(beta = m$beta.outcome, varbeta = m$se.outcome^2, p = m$pval.outcome,
              MAF = pmin(m$eaf.outcome, 1 - m$eaf.outcome), N = x$ncase + x$ncontrol, type = "cc",
              ncase = x$ncase, ncontrol = x$ncontrol, snp = m$SNP, pos = m$pos, chr = ch)

  base <- coloc.abf(d1c, d2c)$summary
  ref4 <- as.numeric(ref[trait == x$trait & outcome == x$outcome]$PPH4[1])
  cat(sprintf("recomputed PP.H4=%.6f (v2.3 %.6f, diff %+.2e), n_snp=%d\n",
              base["PP.H4.abf"], ref4, base["PP.H4.abf"] - ref4, nrow(m)))

  # coloc 5.2.3 does not export coloc.sensitivity; equivalent grid over p12 at p1=p2=1e-4
  h4 <- rep(NA_real_, length(p12_grid)); h3 <- h4
  for (k in seq_along(p12_grid)) {
    tmp <- tryCatch(coloc.abf(d1c, d2c, p12 = p12_grid[k])$summary, error = function(e) NULL)
    if (!is.null(tmp)) { h4[k] <- as.numeric(tmp["PP.H4.abf"]); h3[k] <- as.numeric(tmp["PP.H3.abf"]) }
  }
  for (j in seq_along(p12_grid)) {
    long[[length(long) + 1]] <- data.table(
      trait = x$trait, outcome = x$outcome, src = x$src, n_snp = nrow(m),
      p12 = p12_grid[j], PP.H4 = h4[j], PP.H3 = h3[j],
      PP.H4_base = base["PP.H4.abf"], PP.H4_v23 = ref4)
  }
  summ[[length(summ) + 1]] <- data.table(
    trait = x$trait, outcome = x$outcome, src = x$src, n_snp = nrow(m),
    PPH4_default = base["PP.H4.abf"], PPH4_v23 = ref4,
    recompute_diff = base["PP.H4.abf"] - ref4,
    PPH4_min_p12 = min(h4, na.rm = TRUE), PPH4_max_p12 = max(h4, na.rm = TRUE),
    max_at_p12 = p12_grid[which.max(h4)],
    delta = max(h4, na.rm = TRUE) - base["PP.H4.abf"])
  cat(sprintf("p12 1e-6 -> 1e-4: PP.H4 %.4f -> %.4f (max %.4f @ %g)\n",
              h4[1], h4[length(h4)], max(h4, na.rm = TRUE), p12_grid[which.max(h4)]))
  rm(fg); gc()
}

L <- rbindlist(long); S <- rbindlist(summ)
setwd(OUT)
fwrite(L, "Table_coloc_sensitivity_p12.csv")
fwrite(S, "Table_coloc_sensitivity_summary.csv")

cat("\n==== summary ====\n")
print(S[, .(outcome, src, n_snp, PPH4_default = round(PPH4_default, 4),
            PPH4_v23 = round(PPH4_v23, 4), PPH4_max_p12 = round(PPH4_max_p12, 4),
            max_at_p12, delta = signif(delta, 3))])
cat("\nmax PP.H4 across p12, periodontitis-related:",
    round(max(S[outcome != "CARIES"]$PPH4_max_p12), 4), "\n")
cat("max PP.H4 across p12, caries:", round(max(S[outcome == "CARIES"]$PPH4_max_p12), 4), "\n")
cat("output dir:", OUT, "\n")
