#!/usr/bin/env Rscript
# =============================================================================
# 06_run_mr_caries.R
# 课题 A 的第二半：328 个免疫表型 -> 龋病（用于双结局对比）
#
# 加速策略（相对 05）：
#   - 只跑 IVW + 加权中位数做【筛查】（不跑 Egger / 加权模式，那两个最慢）
#   - 屏蔽 harmonise 的逐条提示（05 里光打印就吃掉几分钟）
#   - 筛查出 p<0.05 的暴露再补全套敏感性（脚本末尾自动做）
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
options(warn = -1)

ROOT <- Sys.getenv("MR_ROOT", getwd())
OUT  <- file.path(ROOT, "output")

OUTCOME <- file.path(ROOT, "gwas_raw/finngen_R13_K11_CARIES_3.gz")
NCASE <- 233767; NCTRL <- 266419

ivs <- readRDS(file.path(ROOT, "raw/immune_ivs.rds"))
sm  <- fread(file.path(ROOT, "raw/immune_summary.csv")); setkey(sm, id)
for (id in names(ivs)) {
  tr <- if (id %in% sm$id) sm[id, trait] else id
  ivs[[id]][, `:=`(exposure = tr, id.exposure = id)]
}
cat("入组暴露:", length(ivs), "\n")

all_snps <- unique(unlist(lapply(ivs, `[[`, "SNP")))
cat("工具变量 SNP（去重）:", length(all_snps), "\n读取龋病结局...\n")

t0 <- Sys.time()
out1 <- suppressMessages(read_outcome_data(
  filename = OUTCOME, snps = all_snps, sep = "\t",
  snp_col = "rsids", beta_col = "beta", se_col = "sebeta",
  effect_allele_col = "alt", other_allele_col = "ref",
  eaf_col = "af_alt", pval_col = "pval"))
cat("命中 SNP:", nrow(out1), "/", length(all_snps),
    sprintf("（%.0f 秒）\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
stopifnot(!is.null(out1), nrow(out1) > 0)
out1$id.outcome <- "K11_CARIES_3"
out1$ncase.outcome <- NCASE; out1$ncontrol.outcome <- NCTRL
setDT(out1)

cat("\n筛查中（IVW + 加权中位数）...\n")
res <- list()
for (i in seq_along(ivs)) {
  id <- names(ivs)[i]
  d <- suppressMessages(harmonise_data(ivs[[id]], out1, action = 2))
  d <- d[d$mr_keep, ]
  if (nrow(d) < 3) next
  r <- tryCatch(suppressMessages(mr(d, method_list = c("mr_ivw", "mr_weighted_median"))),
                error = function(e) NULL)
  if (is.null(r)) next
  r$exposure_id <- id; r$n_snp <- nrow(d)
  res[[id]] <- r
  if (i %% 60 == 0) cat("  ", i, "/", length(ivs), " 用时",
                        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分\n")
}
R <- rbindlist(res)

ivw <- R[method == "Inverse variance weighted"]
ivw[, pval_fdr := p.adjust(pval, method = "BH")]
ivw[, OR := exp(b)]; ivw[, OR_low := exp(b - 1.96*se)]; ivw[, OR_high := exp(b + 1.96*se)]
setorder(ivw, pval)
fwrite(ivw, file.path(OUT, "Table2_MR_caries_IVW.csv"))

n_tot <- nrow(ivw); n05 <- ivw[pval < 0.05, .N]; nfdr <- ivw[pval_fdr < 0.05, .N]
cat("\n==== 龋病结果 ====\n")
cat(sprintf("暴露数 %d | p<0.05: %d（随机期望 %.1f）| FDR<0.05: %d\n",
            n_tot, n05, n_tot*0.05, nfdr))
print(ivw[1:min(10, nrow(ivw)), .(exposure, n_snp, OR = round(OR,3),
      low = round(OR_low,3), high = round(OR_high,3), pval = signif(pval,2),
      fdr = signif(pval_fdr,2))])

# 事后补充完整敏感性分析（仅 p<0.05 的）
hits <- ivw[pval < 0.05, exposure_id]
if (length(hits)) {
  cat("\n对", length(hits), "个名义显著暴露补做完整敏感性...\n")
  full <- rbindlist(lapply(hits, function(id) {
    d <- suppressMessages(harmonise_data(ivs[[id]], out1, action = 2)); d <- d[d$mr_keep, ]
    r <- suppressMessages(mr(d, method_list = c("mr_ivw","mr_egger_regression",
                                                "mr_weighted_median","mr_weighted_mode")))
    r$exposure_id <- id; r
  }), fill = TRUE)
  fwrite(full, file.path(OUT, "Table4_caries_nominal_full.csv"))
  cat("已写 Table4_caries_nominal_full.csv\n")
}
cat("\n总用时:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
