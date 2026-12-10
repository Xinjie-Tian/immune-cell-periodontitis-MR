#!/usr/bin/env Rscript
# =============================================================================
# 05_run_mr_primary.R
# 课题 A 主分析：328 个免疫细胞表型 -> 牙周炎
#
# 设计要点（均已按实测修正）：
#   - 结局用最大表型 K11_GINGIVITIS_PERIODONTAL（153,769 / 346,417）
#   - 结局文件直接读原始 .gz，不做预转换
#   - FDR 只在 IVW 内部做（不对 4 种方法混在一起校正）
#   - 稳健信号需同时满足：FDR<0.05 + 至少 2 种方法同向 + Egger 截距 p>0.05
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

ROOT <- Sys.getenv("MR_ROOT", getwd())
OUT  <- file.path(ROOT, "output"); dir.create(OUT, showWarnings = FALSE)

OUTCOME <- file.path(ROOT, "gwas_raw/finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz")
if (!file.exists(OUTCOME))
  OUTCOME <- file.path(ROOT, "finngen-public-data-r13/finngen_R13_K11_GINGIVITIS_PERIODONTAL/summary_stats_finngen_R13_K11_GINGUITIS_PERIODONTAL.gz")
NCASE <- 153769; NCTRL <- 346417

ivs <- readRDS(file.path(ROOT, "raw/immune_ivs.rds"))
cat("入组暴露:", length(ivs), "\n")

# TwoSampleMR 的 harmonise_data() 要求暴露表含 exposure（表型名）列，缺了会报
# "The following required columns are missing from exposure: exposure"
sm <- tryCatch(fread(file.path(ROOT, "raw/immune_summary.csv")), error = function(e) NULL)
if (!is.null(sm)) setkey(sm, id)
for (id in names(ivs)) {
  tr <- if (!is.null(sm) && id %in% sm$id) sm[id, trait] else id
  ivs[[id]][, `:=`(exposure = tr, id.exposure = id)]
}
cat("示例暴露名:", ivs[[1]]$exposure[1], "\n")

all_snps <- unique(unlist(lapply(ivs, `[[`, "SNP")))
cat("工具变量总 SNP 数（去重）:", length(all_snps), "\n")

cat("\n读取结局文件（约 1 分钟）...\n")
t0 <- Sys.time()
out1 <- read_outcome_data(
  filename = OUTCOME, snps = all_snps, sep = "\t",
  snp_col = "rsids", beta_col = "beta", se_col = "sebeta",
  effect_allele_col = "alt", other_allele_col = "ref",
  eaf_col = "af_alt", pval_col = "pval")
cat("结局端命中 SNP:", nrow(out1), "/", length(all_snps),
    sprintf("（%.1f 秒）\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
if (is.null(out1) || nrow(out1) == 0) stop("结局端没有命中，检查 rsID 与文件列名")
out1$id.outcome <- "K11_GINGIVITIS_PERIODONTAL"
out1$ncase.outcome <- NCASE; out1$ncontrol.outcome <- NCTRL
setDT(out1)

cat("\n逐个暴露做 MR ...\n")
res <- list(); harm <- list()
for (i in seq_along(ivs)) {
  id <- names(ivs)[i]
  d  <- harmonise_data(ivs[[id]], out1, action = 2)
  d  <- d[d$mr_keep, ]
  if (nrow(d) < 3) next
  harm[[id]] <- d

  r <- tryCatch(mr(d, method_list = c("mr_ivw", "mr_egger_regression",
                                      "mr_weighted_median", "mr_weighted_mode")),
                error = function(e) NULL)
  if (is.null(r)) next
  r$exposure_id <- id
  r$n_snp <- nrow(d)
  r$mean_F <- mean(d$beta.exposure^2 / d$se.exposure^2, na.rm = TRUE)
  res[[id]] <- r
  if (i %% 50 == 0) cat("  ", i, "/", length(ivs), " 完成:", length(res), "\n")
}
R <- rbindlist(res)
cat("成功分析的暴露:", length(unique(R$exposure_id)), "\n")

# ---- FDR：只在 IVW 内做 ----
ivw <- R[method == "Inverse variance weighted"]
ivw[, pval_fdr := p.adjust(pval, method = "BH")]
ivw[, OR := exp(b)]
ivw[, OR_low := exp(b - 1.96 * se)]
ivw[, OR_high := exp(b + 1.96 * se)]
setorder(ivw, pval)

# ---- 方向一致性 ----
dir_ok <- R[method != "Inverse variance weighted", .(
  n_same = sum(sign(b) == sign(ivw[match(.BY$x, exposure_id), b]), na.rm = TRUE),
  n_tot  = .N), by = .(x = exposure_id)]
ivw <- merge(ivw, dir_ok, by.x = "exposure_id", by.y = "x", all.x = TRUE)

# ---- 多效性（逐暴露，SNP>=4 才可估）----
pleio <- rbindlist(lapply(names(harm), function(id) {
  d <- harm[[id]]
  if (nrow(d) < 4) return(NULL)
  p <- tryCatch(mr_pleiotropy_test(d), error = function(e) NULL)
  if (is.null(p)) return(NULL)
  data.table(exposure_id = id, egger_p = p$pval)
}), fill = TRUE)
ivw <- merge(ivw, pleio, by = "exposure_id", all.x = TRUE)

fwrite(ivw, file.path(OUT, "Table2_MR_IVW_all.csv"))
fwrite(R,   file.path(OUT, "Table2b_all_methods.csv"))

robust <- ivw[pval_fdr < 0.05 & n_same >= 2 & (is.na(egger_p) | egger_p > 0.05)]
fwrite(robust, file.path(OUT, "Table3_MR_robust.csv"))

cat("\n==== 结果 ====\n")
cat("暴露数:", nrow(ivw), "\n")
cat("名义显著 (p<0.05):", ivw[pval < 0.05, .N], "\n")
cat("FDR<0.05:", ivw[pval_fdr < 0.05, .N], "\n")
cat("稳健信号(FDR+同向+无多效性):", nrow(robust), "\n\n")
if (nrow(robust)) {
  print(robust[order(pval_fdr), .(exposure_id, n_snp, OR = round(OR,3),
                                  low = round(OR_low,3), high = round(OR_high,3),
                                  pval = signif(pval,2), fdr = signif(pval_fdr,2))][1:min(15, nrow(robust))])
}
cat("\n产物:", OUT, "\n")
