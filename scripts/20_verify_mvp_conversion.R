#!/usr/bin/env Rscript
# 20_verify_mvp_conversion.R — 独立核查转换后的 TSV
# 不依赖 02 脚本的任何输出，直接从原始 .gz 与转换后 .tsv 逐字段对照
suppressPackageStartupMessages({library(data.table)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
set.seed(20261130)
ROOT <- Sys.getenv("MR_ROOT", getwd())
RAW  <- file.path(ROOT,"GWAS Catalog/GCST90480844/GCST90480844.tsv.gz")
CNV  <- file.path(ROOT,"GWAS Catalog/processed/GCST90480844_outcome.tsv")

cat("\n===== MVP 转换文件独立核查 =====\n")
cat("[1] 读原始文件（只取需要的列）...\n")
raw <- fread(RAW, sep="\t", header=TRUE,
  select=c("rsid","odds_ratio","ci_upper","ci_lower","p_value",
           "effect_allele","other_allele","effect_allele_frequency",
           "num_cases","num_controls","chromosome","base_pair_location"),
  na.strings=c("#NA","NA","",".","N/A"),
  colClasses=list(character=c("effect_allele","other_allele","rsid")))
cat("  原始行数:", format(nrow(raw),big.mark=","), "\n")

cat("[2] 读转换后文件...\n")
cnv <- fread(CNV, sep="\t", header=TRUE)
cat("  转换后行数:", format(nrow(cnv),big.mark=","), "\n")
cat("  转换后列:", paste(names(cnv),collapse=", "), "\n")

cat("\n[3] 独立还原 beta / SE（不调用 02 脚本）...\n")
raw <- raw[!is.na(rsid)&rsid!=""&!is.na(odds_ratio)&odds_ratio>0&
           !is.na(ci_upper)&!is.na(ci_lower)&ci_upper>ci_lower&
           ci_lower>0&!is.na(effect_allele)&!is.na(other_allele)&
           !is.na(p_value)&p_value>0&p_value<=1]
raw[, beta_chk := log(odds_ratio)]
raw[, se_chk   := (log(ci_upper)-log(ci_lower))/(2*1.96)]
raw[, p_chk    := 2*pnorm(-abs(beta_chk/se_chk))]
agree <- raw[, mean(abs(log10(p_chk)-log10(p_value))<0.05, na.rm=TRUE)]
cat(sprintf("  反算 p 与原 p 吻合率: %.5f\n", agree))
cat(sprintf("  beta 范围: [%.4f, %.4f]\n", min(raw$beta_chk), max(raw$beta_chk)))
cat(sprintf("  SE 中位数: %.5f\n", median(raw$se_chk)))

cat("\n[4] 逐字段对照（随机抽 2000 个 SNP）...\n")
setorder(raw, rsid, p_value)
raw <- raw[!duplicated(rsid)]
set.seed(42)
samp <- sample(raw$rsid, min(2000, nrow(raw)))
m <- merge(raw[rsid %in% samp, .(SNP=rsid, beta_chk, se_chk, p_chk,
             p_raw=p_value, ea=effect_allele, oa=other_allele,
             eaf=effect_allele_frequency)],
           cnv[SNP %in% samp, .(SNP, beta.outcome, se.outcome, pval.outcome,
             effect_allele.outcome, other_allele.outcome, eaf.outcome)],
           by="SNP")
cat("  匹配 SNP:", nrow(m), "\n")
cat(sprintf("  beta 最大差异:  %.3e\n", max(abs(m$beta_chk-m$beta.outcome))))
cat(sprintf("  SE   最大差异:  %.3e\n", max(abs(m$se_chk-m$se.outcome))))
cat(sprintf("  p    最大差异:  %.3e\n", max(abs(m$p_raw-m$pval.outcome))))
cat("  等位基因一致:", sum(m$ea==m$effect_allele.outcome & m$oa==m$other_allele.outcome),
    "/", nrow(m), "\n")
cat(sprintf("  EAF  最大差异:  %.3e\n", max(abs(m$eaf-m$eaf.outcome), na.rm=TRUE)))

cat("\n[5] 病例/对照数核对...\n")
cat("  原始:", unique(raw$num_cases), "/", unique(raw$num_controls), "\n")
cat("  转换:", unique(cnv$ncase.outcome), "/", unique(cnv$ncontrol.outcome), "\n")

cat("\n[6] 抽样打印前 5 行对照...\n")
print(m[1:5, .(SNP, beta_chk, beta.outcome, se_chk, se.outcome, p_raw, pval.outcome)])
cat("\n===== 核查完成 =====\n")
