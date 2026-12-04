#!/usr/bin/env Rscript
# =============================================================================
# 04_fetch_immune_ivs.R
# 一次性取回 731 种免疫细胞表型的工具变量（绕开 gwasinfo 的致命慢）
#
# 为什么不用 gwasinfo()：
#   实测 /api/gwasinfo 会流式返回整个数据集目录（>13 MB），耗时 >590 秒仍未传完，
#   R 的默认 60 秒超时会直接中断。而且 ?id= 参数【不做服务端过滤】，照样传全表。
#   -> 结论：根本不需要 gwasinfo。731 个登录取自 Orrù 2020，编号是【连续】的：
#      GCST90001391 … GCST90002121，共 731 个（90002121 - 90001391 + 1 = 731）。
#
# 直接 POST /api/tophits 取 p<5e-8 的独立位点，实测每个约 0.7–1.1 秒。
#
# 用法：Rscript 04_fetch_immune_ivs.R
# 产物：raw/immune_ivs.rds   raw/immune_summary.csv
# =============================================================================

suppressPackageStartupMessages({library(httr); library(jsonlite); library(data.table)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

TOKEN <- trimws(readLines(Sys.getenv("OPENGWAS_TOKEN_FILE", "opengwas_token.txt"), warn = FALSE))
ROOT  <- Sys.getenv("MR_ROOT", getwd())
dir.create(file.path(ROOT, "raw"), showWarnings = FALSE)

H   <- add_headers(Authorization = paste("Bearer", TOKEN), `Content-Type` = "application/json")
URL <- "https://api.opengwas.io/api/tophits"
P1  <- 5e-8

fetch <- function(id) {
  body <- toJSON(list(id = id, pval = P1, clump = 1, r2 = 0.001, kb = 10000),
                 auto_unbox = TRUE)
  r <- tryCatch(POST(URL, H, body = body, timeout(60)), error = function(e) NULL)
  if (is.null(r)) return(list(st = "req_fail"))
  if (status_code(r) != 200) return(list(st = paste0("http_", status_code(r))))
  j <- tryCatch(fromJSON(content(r, "text", encoding = "UTF-8")), error = function(e) NULL)
  if (is.null(j) || length(j) == 0) return(list(st = "no_sig"))
  if (!is.data.frame(j)) return(list(st = "bad_json"))
  list(st = "ok", d = as.data.table(j))
}

nums <- 90001391:90002121
cat("目标:", length(nums), "个免疫表型\n")

ivs  <- list()
rows <- vector("list", length(nums))
t0   <- Sys.time()

for (i in seq_along(nums)) {
  id <- paste0("ebi-a-GCST", nums[i])
  x  <- fetch(id)
  if (x$st == "ok") {
    d <- x$d
    d[, F := beta^2 / se^2]
    d <- d[is.finite(F) & F > 10]
    if (nrow(d) >= 3) {
      # 转成 TwoSampleMR 暴露格式
      ivs[[id]] <- data.table(
        SNP = d$rsid, beta.exposure = d$beta, se.exposure = d$se,
        effect_allele.exposure = d$ea, other_allele.exposure = d$nea,
        eaf.exposure = d$eaf, pval.exposure = d$p,
        samplesize.exposure = d$n, id.exposure = id
      )
    }
    rows[[i]] <- data.table(id = id, status = "ok", trait = d$trait[1], n = d$n[1],
                            n_snp_F10 = nrow(d), usable = nrow(d) >= 3,
                            min_p = if (nrow(d)) min(d$p, na.rm = TRUE) else NA_real_)
  } else {
    rows[[i]] <- data.table(id = id, status = x$st, trait = NA_character_, n = NA_integer_,
                            n_snp_F10 = 0L, usable = FALSE, min_p = NA_real_)
  }
  if (i %% 25 == 0) {
    cat(sprintf("  %3d/%d  已入组 %d  用时 %.1f 分\n", i, length(nums),
                length(ivs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    saveRDS(ivs, file.path(ROOT, "raw/immune_ivs.rds"))
  }
  Sys.sleep(0.2)
}

summ <- rbindlist(rows, fill = TRUE)
saveRDS(ivs, file.path(ROOT, "raw/immune_ivs.rds"))
fwrite(summ, file.path(ROOT, "raw/immune_summary.csv"))

cat("\n==== 完成 ====\n")
cat("总暴露:", length(nums), "\n")
print(summ[, .N, by = status])
cat("可做 MR（F>10 且 >=3 SNP）:", sum(summ$usable), "个\n")
cat("工具变量总数:", sum(summ$n_snp_F10), "\n")
cat("每个暴露 SNP 数 中位/最大:", median(summ[usable == TRUE, n_snp_F10]),
    "/", max(summ[usable == TRUE, n_snp_F10]), "\n")
cat("暴露样本量 中位:", median(summ[usable == TRUE, n], na.rm = TRUE), "\n")
cat("总用时:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "分钟\n")
cat("\n论文 Methods 可写：\n")
cat(sprintf("  Of 731 immune cell traits, %d had >=3 genome-wide significant (p<5e-8)\n", sum(summ$usable)))
cat(sprintf("  independent variants with F>10 and were carried forward (median %d variants, range %d-%d).\n",
            median(summ[usable == TRUE, n_snp_F10]), min(summ[usable == TRUE, n_snp_F10]),
            max(summ[usable == TRUE, n_snp_F10])))
