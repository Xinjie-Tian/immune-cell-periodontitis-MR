#!/usr/bin/env Rscript
# =============================================================================
# 23_heterogeneity_loo.R
# 补 STROBE-MR 条目 12b（异质性统计量）与 13e（留一法图）
#
# 与 05_run_mr_primary.R 完全同参（同一 IV 集、同一 harmonise 参数），只加两项输出：
#   1) 每个暴露的 Cochran Q、自由度、Q 的 p 值（IVW 框架）
#   2) CD39 / CD64 相关表型的留一法结果与图
#
# 只读 keyan/ 原始数据；产物全部写入本项目 supplement/，不改 keyan/ 任何文件。
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(TwoSampleMR); library(ggplot2)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

ROOT <- Sys.getenv("MR_ROOT", getwd())
SUP  <- file.path(Sys.getenv("MR_ROOT", getwd()), "supplement")
dir.create(SUP, showWarnings = FALSE, recursive = TRUE)

OUTCOME <- file.path(ROOT, "gwas_raw/finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz")
if (!file.exists(OUTCOME))
  OUTCOME <- file.path(ROOT, "finngen-public-data-r13/finngen_R13_K11_GINGIVITIS_PERIODONTAL/summary_stats_finngen_R13_K11_GINGUITIS_PERIODONTAL.gz")
NCASE <- 153769; NCTRL <- 346417

ivs <- readRDS(file.path(ROOT, "raw/immune_ivs.rds"))
sm  <- fread(file.path(ROOT, "raw/immune_summary.csv")); setkey(sm, id)
for (id in names(ivs)) {
  tr <- if (id %in% sm$id) sm[id, trait] else id
  ivs[[id]][, `:=`(exposure = tr, id.exposure = id)]
}
all_snps <- unique(unlist(lapply(ivs, `[[`, "SNP")))
cat("暴露:", length(ivs), " 去重 SNP:", length(all_snps), "\n")

cat("读取结局文件 ...\n")
t0 <- Sys.time()
out1 <- read_outcome_data(
  filename = OUTCOME, snps = all_snps, sep = "\t",
  snp_col = "rsids", beta_col = "beta", se_col = "sebeta",
  effect_allele_col = "alt", other_allele_col = "ref",
  eaf_col = "af_alt", pval_col = "pval")
out1$id.outcome <- "K11_GINGIVITIS_PERIODONTAL"
out1$ncase.outcome <- NCASE; out1$ncontrol.outcome <- NCTRL
setDT(out1)
cat(sprintf("命中 SNP %d（%.0f 秒）\n", nrow(out1),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# ---------------------------------------------------------------- harmonise
cat("harmonise 全部暴露 ...\n")
harm <- list()
for (id in names(ivs)) {
  d <- harmonise_data(ivs[[id]], out1, action = 2)
  d <- d[d$mr_keep, ]
  if (nrow(d) >= 3) harm[[id]] <- d
}
cat("可分析暴露:", length(harm), "\n")

# ------------------------------------------------------- Cochran Q 异质性
cat("计算 Cochran Q ...\n")
het <- rbindlist(lapply(names(harm), function(id) {
  d <- harm[[id]]
  h <- tryCatch(mr_heterogeneity(d, method_list = "mr_ivw"), error = function(e) NULL)
  if (is.null(h) || nrow(h) == 0) return(NULL)
  data.table(exposure_id = id,
             exposure = d$exposure[1],
             nsnp     = length(unique(d$SNP)),
             Q        = h$Q[1],
             Q_df     = h$Q_df[1],
             Q_pval   = h$Q_pval[1])
}), fill = TRUE)
het <- het[!is.na(Q_pval)]
het[, Q_fdr := p.adjust(Q_pval, method = "BH")]
setorder(het, Q_pval)
fwrite(het, file.path(SUP, "Table14_heterogeneity_Q.csv"))

cat("\n==== Cochran Q 汇总 ====\n")
cat("可计算暴露数:", nrow(het), "\n")
cat(sprintf("Q p<0.05: %d（期望假阳性 %.1f）\n",
            het[Q_pval < 0.05, .N], 0.05 * nrow(het)))
cat("Q p<0.05 且 Q_fdr<0.05:", het[Q_pval < 0.05 & Q_fdr < 0.05, .N], "\n")
cat("Q p 中位数:", signif(median(het$Q_pval, na.rm = TRUE), 3),
    " 最小:", signif(min(het$Q_pval, na.rm = TRUE), 3), "\n\n")

# ------------------------------------------------------------ 留一法 LOO
targets <- names(harm)[grepl("CD39|CD64", sapply(harm, function(d) d$exposure[1]),
                             ignore.case = TRUE)]
cat("留一法目标表型:", length(targets), "\n")
for (t in targets) cat("  -", harm[[t]]$exposure[1], "\n")

loo_all <- rbindlist(lapply(targets, function(id) {
  d <- harm[[id]]
  l <- tryCatch(mr_leaveoneout(d), error = function(e) NULL)
  if (is.null(l)) return(NULL)
  l$exposure_id <- id
  l$exposure <- d$exposure[1]
  l
}), fill = TRUE)
if (nrow(loo_all)) {
  fwrite(loo_all, file.path(SUP, "Table15_leaveoneout.csv"))
  cat("留一法行数:", nrow(loo_all), "\n")

  plots <- lapply(targets, function(id) {
    l <- loo_all[exposure_id == id]
    if (!nrow(l)) return(NULL)
    ggplot(l, aes(x = b, y = reorder(SNP, b))) +
      geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
      geom_point(size = 1.6, colour = "#b2182b") +
      geom_errorbarh(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se),
                     height = 0, colour = "#b2182b") +
      labs(x = "Log odds ratio (periodontitis)", y = NULL,
           title = substr(unique(l$exposure), 1, 55)) +
      theme_bw(base_size = 9) +
      theme(plot.title = element_text(size = 8, face = "plain"))
  })
  plots <- Filter(Negate(is.null), plots)
  if (length(plots) && requireNamespace("patchwork", quietly = TRUE)) {
    p <- patchwork::wrap_plots(plots, ncol = 2)
    ggsave(file.path(SUP, "FigureS2_leaveoneout.png"), p,
           width = 9, height = 2.6 * ceiling(length(plots) / 2), dpi = 300)
    cat("图已保存: FigureS2_leaveoneout.png\n")
  }
}

cat("\n产物目录:", SUP, "\n")
