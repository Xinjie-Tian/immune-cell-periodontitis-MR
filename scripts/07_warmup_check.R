#!/usr/bin/env Rscript
# =============================================================================
# 07_warmup_check.R
# 开机 60 秒自检：确认「上次的东西还在」，并告诉你下一步该干什么
#
# 为什么需要它：
#   隔几天回来最容易出的问题不是不会做，而是环境悄悄变了——
#   token 过期、RDS 被清、文件被移动、包被更新。这些都会让你误以为是代码错了。
#
# 用法：Rscript 07_warmup_check.R
# 退出码：0=一切正常  1=有阻塞项（会打印在哪一步）
# =============================================================================

suppressPackageStartupMessages({library(data.table)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
options(warn = -1)

ROOT  <- "C:/Users/HP/Desktop/keyan"
ok    <- function(...) cat("  \u2713 ", ..., "\n", sep = "")
bad   <- function(...) cat("  \u2717 ", ..., "\n", sep = "")
warn  <- function(...) cat("  ! ", ..., "\n", sep = "")
block <- 0

cat("\n=== 口腔课题 · 开机自检 ===\n")
cat(format(Sys.time(), "  %Y-%m-%d %H:%M"), "\n\n")

# ---------- 1. R 与包 ----------
cat("[1/5] 运行环境\n")
cat("  R ", R.version.string, "\n", sep = "")
pkgs <- c("data.table", "tidyverse", "TwoSampleMR", "ieugwasr", "R.utils")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { bad("缺包: ", paste(miss, collapse = ", ")); block <- block + 1 } else ok("核心包齐全")

# ---------- 2. 数据文件 ----------
cat("\n[2/5] 数据文件\n")
gz <- list.files(file.path(ROOT, "gwas_raw"), pattern = "[.]gz$", full.names = FALSE)
if (length(gz) == 0) { bad("gwas_raw/ 里没有 .gz —— 目录被移动或改名？"); block <- block + 1 } else if (length(gz) < 8) { warn("只有 ", length(gz), "/8 个 .gz（缺的可能是判定不用的那 3 个）") } else ok(length(gz), " 个 .gz 就位")

need <- c("finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz", "finngen_R13_K11_CARIES_3.gz")
for (f in need) {
  p <- file.path(ROOT, "gwas_raw", f)
  if (!file.exists(p)) { bad("缺主结局文件: ", f); block <- block + 1 }
}

# ---------- 3. token ----------
cat("\n[3/5] OpenGWAS token\n")
tp <- file.path(ROOT, "opengwas_token.txt")
if (!file.exists(tp) || file.info(tp)$size < 100) {
  bad("token 缺失或过短 —— 见 P3"); block <- block + 1
} else {
  tok <- trimws(readLines(tp, warn = FALSE))[1]
  ok("token 存在（", nchar(tok), " 字符）")
  # 解析 JWT 的 exp（不联网，也不打印内容）
  pl <- tryCatch({
    seg <- strsplit(tok, ".", fixed = TRUE)[[1]][2]
    seg <- gsub("-", "+", gsub("_", "/", seg))
    pad <- (4 - nchar(seg) %% 4) %% 4
    jsonlite::fromJSON(rawToChar(jsonlite::base64_dec(paste0(seg, strrep("=", pad)))))
  }, error = function(e) NULL)
  if (!is.null(pl) && !is.null(pl$exp)) {
    left <- as.numeric(difftime(as.POSIXct(pl$exp, origin = "1970-01-01"), Sys.time(), units = "days"))
    if (left < 0)       { bad(sprintf("token 已过期 %.0f 天 —— 重新登录换新 token", -left)); block <- block + 1 } else if (left < 7)  { warn(sprintf("token 还有 %.1f 天到期（%s）—— 近期换掉，别等赶论文时", left,
                                       format(as.POSIXct(pl$exp, origin = "1970-01-01"), "%m-%d"))) } else                ok(sprintf("token 有效期还有 %.1f 天", left))
  }
}

# ---------- 4. 中间产物 ----------
cat("\n[4/5] 中间产物\n")
ivs_path <- file.path(ROOT, "raw", "immune_ivs.rds")
if (!file.exists(ivs_path)) {
  warn("raw/immune_ivs.rds 不存在 —— 需要重跑 04（约 8 分钟）")
} else {
  n <- tryCatch(length(readRDS(ivs_path)), error = function(e) NA)
  if (is.na(n)) { bad("immune_ivs.rds 读不出来（文件损坏？重跑 04）"); block <- block + 1 } else if (n < 300) warn("只读到 ", n, " 个暴露（正常应为 328）")
  else ok(n, " 个暴露的工具变量已缓存")
}

outs <- c("Table2_MR_IVW_all.csv", "Table2_MR_caries_IVW.csv")
for (f in outs) {
  p <- file.path(ROOT, "output", f)
  if (file.exists(p)) {
    d <- tryCatch(fread(p, select = 1), error = function(e) NULL)
    ok(f, "（", ifelse(is.null(d), "?", nrow(d)), " 行）")
  } else warn("缺 ", f, " —— 对应主分析尚未跑")
}

# ---------- 5. 下一步建议 ----------
cat("\n[5/5] 下一步\n")
if (block > 0) {
  cat("  有 ", block, " 个阻塞项，先按上面的提示处理，别继续往下跑。\n", sep = "")
} else {
  steps <- character()
  if (!file.exists(ivs_path))                                    steps <- c(steps, "M2 取工具变量（04）")
  if (!file.exists(file.path(ROOT, "output", "Table2_MR_IVW_all.csv")))  steps <- c(steps, "M4 牙周炎主分析（05）")
  if (!file.exists(file.path(ROOT, "output", "Table2_MR_caries_IVW.csv"))) steps <- c(steps, "M5 龋病主分析（06）")
  if (!file.exists(file.path(ROOT, "output", "Table5_dual_outcome.csv"))) steps <- c(steps, "M6 双结局并表")
  if (!file.exists(file.path(ROOT, "output", "Table4_sensitivity.csv")))  steps <- c(steps, "M7 敏感性四件套")
  if (!length(steps)) steps <- "分析侧已齐，进入写作或共定位（M8）"
  for (s in steps) cat("  → ", s, "\n", sep = "")
}

cat("\n")
quit(status = if (block > 0) 1 else 0)
