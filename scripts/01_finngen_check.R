#!/usr/bin/env Rscript
# =============================================================================
# 01_finngen_check.R
# FinnGen R13 文件「体检 + 抽子集」工具
#
# 为什么需要它：
#   1. MR 的结局端【不需要转换】—— TwoSampleMR::read_outcome_data() 能直接读 .gz，
#      指定 snp_col="rsids" 等即可。旧指南让你先转成 TSV，是多余的一步。
#   2. 但你需要知道每个表型到底有几个全基因组显著变异 —— 这决定「反向 MR 能不能做」
#      以及「这个表型值不值得当主结局」。本脚本一次跑完给你这张表。
#   3. 反复跑 MR 时，直接读 2130 万行会很慢；本脚本可抽子集（按 rsID 清单）加速。
#
# 用法：
#   # 只体检（生成 Methods 表）
#   Rscript 01_finngen_check.R
#
#   # 抽子集：给定 rsID 清单（每行一个 SNP）
#   Rscript 01_finngen_check.R --extract instruments_snps.txt
# =============================================================================

suppressPackageStartupMessages(library(data.table))

# --- Windows 必备：R 默认 LC_CTYPE=C 时【看不到】含中文/括号的目录与文件名 ---
# 实测：同一目录 7 个 .gz，默认 C 只列出 1 个；切成 utf8 后 7 个全出。
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  i <- match(flag, args); if (is.na(i) || i == length(args)) return(default); args[i + 1]
}

DIR      <- get_arg("--dir",      file.path(Sys.getenv("MR_ROOT", getwd()), "finngen-public-data-r13"))
MANIFEST <- get_arg("--manifest", file.path(Sys.getenv("MR_ROOT", getwd()), "finngen_R13_manifest.tsv"))
OUT      <- get_arg("--out",      file.path(dirname(DIR), "processed"))
SNPLIST  <- get_arg("--extract",  NA_character_)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

man <- NULL
if (file.exists(MANIFEST)) {
  man <- fread(MANIFEST, sep = "\t", select = c("phenocode","phenotype","num_cases","num_controls"))
  setkey(man, phenocode)
}

files <- list.files(DIR, pattern = "\\.gz$", recursive = TRUE, full.names = TRUE)
files <- files[!grepl("\\.tbi$", files)]

code_from_name <- function(f) {
  b <- basename(f); b <- sub("\\.gz$", "", b)
  b <- sub("^summary_stats_", "", b); b <- sub("^finngen_R13_", "", b)
  b <- sub("\\s*\\(\\d+\\)$", "", b); b
}

snps_want <- NULL
if (!is.na(SNPLIST) && file.exists(SNPLIST)) {
  snps_want <- unique(trimws(fread(SNPLIST, header = FALSE)[[1]]))
  cat("将抽取", length(snps_want), "个 SNP\n")
}

rows <- list()
for (f in files) {
  pheno <- code_from_name(f)
  cat("\n---", pheno, "---\n")
  d <- fread(f, sep = "\t", header = TRUE,
             select = c("#chrom","pos","ref","alt","rsids","pval","beta","sebeta","af_alt"),
             colClasses = list(character = c("#chrom","ref","alt","rsids")))
  setnames(d, c("chr","pos","ref","alt","SNP","pval","beta","se","eaf"))

  n_all  <- nrow(d)
  d_ok   <- d[!is.na(SNP) & SNP != "" & SNP != "." & is.finite(beta) & is.finite(se) & se > 0]
  n_sig  <- d_ok[pval < 5e-8, .N]
  n_sug  <- d_ok[pval < 1e-5, .N]

  nc <- NA_integer_; nk <- NA_integer_; ph <- NA_character_
  if (!is.null(man) && pheno %in% man$phenocode) {
    nc <- man[pheno, num_cases]; nk <- man[pheno, num_controls]; ph <- man[pheno, phenotype]
  }

  cat(sprintf("变异 %d | 可用 %d | p<5e-8: %d | p<1e-5: %d | 病例 %s / 对照 %s\n",
              n_all, nrow(d_ok), n_sig, n_sug,
              ifelse(is.na(nc), "?", format(nc, big.mark=",")),
              ifelse(is.na(nk), "?", format(nk, big.mark=","))))

  rows[[length(rows)+1]] <- data.table(phenocode = pheno, phenotype = ph,
                                       n_variants = n_all, n_usable = nrow(d_ok),
                                       n_p5e8 = n_sig, n_p1e5 = n_sug,
                                       num_cases = nc, num_controls = nk)

  if (!is.null(snps_want)) {
    sub <- d_ok[SNP %in% snps_want]
    setorder(sub, SNP, pval); sub <- sub[!duplicated(SNP)]
    of <- file.path(OUT, paste0(pheno, "_subset.tsv"))
    fwrite(sub, of, sep = "\t")
    cat("  抽到", nrow(sub), "/", length(snps_want), "个 ->", basename(of), "\n")
  }
}

chk <- rbindlist(rows)
fwrite(chk, file.path(OUT, "_finngen_check_summary.csv"))
cat("\n==== 体检汇总（同时写入 _finngen_check_summary.csv）====\n")
print(chk)
cat("\n判读提示：\n")
cat("  n_p5e8 < 10  -> 该表型不能用作 MR 的【暴露】（反向 MR 不可行）\n")
cat("  num_cases < 5000 -> 作为主结局功效不足，最多做敏感性分析\n")
