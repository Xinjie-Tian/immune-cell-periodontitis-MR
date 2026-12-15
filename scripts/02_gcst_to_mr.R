#!/usr/bin/env Rscript
# =============================================================================
# 02_gcst_to_mr.R
# 把 GWAS Catalog 的 GCST 汇总统计（GWAS-SSF 格式）转成 TwoSampleMR 可读格式
#
# 为什么必须转（2026-11-29 实盘核查，GCST90480844 逐列验证）：
#   1. 该文件【没有 beta 列】，效应量是 odds_ratio  -> 必须 beta = log(OR)
#   2. 该文件 standard_error 列【100% 是 #NA】
#      （实测前 50 万行，非缺失 0 个）-> 无法直接做 MR
#      但 ci_upper / ci_lower 【100% 有值】，可用下式还原：
#          SE = (ln(ci_upper) - ln(ci_lower)) / (2 * 1.96)
#   3. 等位基因频率列名是 effect_allele_frequency
#   4. 病例/对照数在 num_cases / num_controls
#   5. 文件 is_sorted: false, is_harmonised: false -> 需自行排序、TwoSampleMR 会在
#      harmonise_data() 里对齐方向
#
# 本脚本会自动做一致性校验：用还原出的 beta/SE 反算 z 与 p，跟原文件 p_value 比对，
# 并打印吻合率。吻合率 >99% 才说明还原正确。
#
# 用法：
#   Rscript 02_gcst_to_mr.R
#   Rscript 02_gcst_to_mr.R --in "..../GCST90480844.tsv.gz" --out "..../processed"
# =============================================================================

suppressPackageStartupMessages(library(data.table))

# --- Windows 必备：R 默认 LC_CTYPE=C 时【看不到】含中文/括号的目录与文件名 ---
# 实测：同一目录 7 个 .gz，默认 C 只列出 1 个；切成 utf8 后 7 个全出。
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  i <- match(flag, args); if (is.na(i) || i == length(args)) return(default); args[i + 1]
}

IN  <- get_arg("--in",  file.path(Sys.getenv("MR_ROOT", getwd()), "GWAS Catalog", "GCST90480844", "GCST90480844.tsv.gz"))
OUT <- get_arg("--out", file.path(dirname(dirname(IN)), "processed"))
SNPLIST <- get_arg("--extract", NA_character_)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 全量转换约 2.8 GB / 27.9M 行。若只为跑 MR，用 --extract 只导出工具变量子集（几 MB），快 100 倍。
# 若要做 coloc（需要整个位点全部 SNP），才需要全量文件。

stopifnot(file.exists(IN))
cat("输入:", IN, "\n")

d <- fread(IN, sep = "\t", header = TRUE,
           select = c("chromosome","base_pair_location","effect_allele","other_allele",
                      "odds_ratio","effect_allele_frequency","p_value","rsid",
                      "ci_upper","ci_lower","num_cases","num_controls"),
           na.strings = c("#NA","NA","",".","N/A"),
           colClasses = list(character = c("effect_allele","other_allele","rsid")))

cat("读入行数:", format(nrow(d), big.mark = ","), "\n")
cat("原始列:", paste(names(d), collapse = ", "), "\n\n")

n0 <- nrow(d)
# ---- 有效性过滤 ----
d <- d[!is.na(rsid) & rsid != "" &
       !is.na(odds_ratio) & odds_ratio > 0 &
       !is.na(ci_upper) & !is.na(ci_lower) &
       ci_upper > ci_lower & ci_lower > 0 &
       !is.na(effect_allele) & !is.na(other_allele) &
       !is.na(p_value) & p_value > 0 & p_value <= 1]
cat("过滤后可用:", format(nrow(d), big.mark=","), "行（丢弃", format(n0-nrow(d), big.mark=","), "）\n")

# ---- 还原 beta 与 SE ----
d[, beta := log(odds_ratio)]
d[, se   := (log(ci_upper) - log(ci_lower)) / (2 * 1.96)]

# ---- 一致性校验：反算 p 与原 p 是否吻合 ----
d[, p_calc := 2 * pnorm(-abs(beta / se))]
agree <- d[, mean(abs(log10(p_calc) - log10(p_value)) < 0.05, na.rm = TRUE)]
cat(sprintf("\n【校验】反算 p 与原 p_value 在 0.05 个 log10 单位内吻合的比例: %.4f\n", agree))
if (agree < 0.99) warning("吻合率偏低，请检查该 GCST 文件是否确为 OR+CI 格式")
cat(sprintf("【校验】beta 范围 [%.3f, %.3f]，SE 中位数 %.5f\n",
            min(d$beta), max(d$beta), median(d$se)))

# ---- 同一 rsID 多行（多等位）保留 p 最小 ----
setorder(d, rsid, p_value)
d <- d[!duplicated(rsid)]

# ---- 可选：只导出指定 SNP 子集 ----
suffix <- "_outcome"
if (!is.na(SNPLIST) && file.exists(SNPLIST)) {
  want <- unique(trimws(fread(SNPLIST, header = FALSE)[[1]]))
  n_before <- nrow(d)
  d <- d[rsid %in% want]
  cat(sprintf("\n【抽子集】目标 %d 个 SNP，命中 %d 个（原表 %s 行）\n",
              length(want), nrow(d), format(n_before, big.mark=",")))
  if (nrow(d) / length(want) < 0.5)
    warning("命中率不足 50%：检查暴露与结局是否同一基因组版本（都应 GRCh38）、rsID 是否同批")
  suffix <- "_outcome_subset"
}

acc <- sub("\\.tsv\\.gz$", "", basename(IN))
out <- data.table(
  SNP                   = d$rsid,
  beta.outcome          = d$beta,
  se.outcome            = d$se,
  effect_allele.outcome = d$effect_allele,
  other_allele.outcome  = d$other_allele,
  eaf.outcome           = d$effect_allele_frequency,
  pval.outcome          = d$p_value,
  chr.outcome           = d$chromosome,
  pos.outcome           = d$base_pair_location,
  id.outcome            = acc,
  ncase.outcome         = d$num_cases,
  ncontrol.outcome      = d$num_controls
)
of <- file.path(OUT, paste0(acc, suffix, ".tsv"))
fwrite(out, of, sep = "\t")
cat(sprintf("\n写出 %s（%s 个唯一 rsID）\n", of, format(nrow(out), big.mark=",")))
cat("病例/对照:", unique(out$ncase.outcome), "/", unique(out$ncontrol.outcome), "\n")
cat("\n下一步：\n")
cat("  out <- read_outcome_data(filename = '", of, "',\n", sep="")
cat("    snps = ivs$SNP, sep = '\\t', snp_col = 'SNP',\n")
cat("    beta_col = 'beta.outcome', se_col = 'se.outcome',\n")
cat("    effect_allele_col = 'effect_allele.outcome', other_allele_col = 'other_allele.outcome',\n")
cat("    eaf_col = 'eaf.outcome', pval_col = 'pval.outcome')\n")
