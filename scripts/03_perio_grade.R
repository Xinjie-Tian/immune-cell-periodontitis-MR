#!/usr/bin/env Rscript
# =============================================================================
# 03_perio_grade.R
# NHANES 牙周炎分级：修正版（修掉旧指南 3 个会导致结论全错的缺陷）
#
# 旧指南的三个缺陷
#   1. 缺失码用 >=70000 过滤。OHXPER 的特殊码是 99 = "Cannot be assessed"，
#      不会被过滤，会被当成 99 毫米的深袋 -> 几乎人人被判重度。
#   2. 用全部 6 个位点。CDC/AAP 病例定义只算【邻面位点】。
#   3. 没有"不同牙"约束。官方要求 2 个位点"not on the same tooth"。
#   另外：文档写"CDC/AAP 2015"——不存在这个标准。监视用定义是 Page & Eke 2007
#   （Eke 2012 修订）；2017 年的是 World Workshop 的 staging/grading，另一套体系。
#
# 位点命名（来自 OHXPER 官方 codebook，务必按此顺序，不要凭直觉）
#   每颗牙 6 个位点，后缀顺序为：
#     D = 远中-颊面   M = 颊面中央   S = 近中-颊面
#     P = 远中-舌面   L = 舌面中央   A = 近中-舌面
#   -> 邻面(interproximal) = D, S, P, A 四个；M, L 是中央位点，不计入
#   探诊深度:  OHX<牙位>PC<suffix>     例 OHX02PCD
#   附着丧失:  OHX<牙位>LA<suffix>     例 OHX02LAD
#   牙位: 02-15, 17-31（不含第三磨牙 01/16/32）
#
# 用法：
#   source("03_perio_grade.R")
#   res <- grade_periodontitis(dat)          # dat 是含 OHX* 列的 data.frame/data.table
#   dat[, perio_stage := res$perio_stage]
#
# 末尾自带 5 例合成数据自检，运行脚本即验证逻辑是否正确。
# =============================================================================

suppressPackageStartupMessages(library(data.table))

# --- Windows 必备：R 默认 LC_CTYPE=C 时【看不到】含中文/括号的目录与文件名 ---
# 实测：同一目录 7 个 .gz，默认 C 只列出 1 个；切成 utf8 后 7 个全出。
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

TEETH <- sprintf("%02d", c(2:15, 17:31))   # 28 颗牙
INTERPROX <- c("D", "S", "P", "A")         # 邻面位点

grade_periodontitis <- function(dat, verbose = TRUE) {
  dat <- as.data.table(dat)
  n <- nrow(dat)

  # ---- 组装列名（只保留实际存在的，兼容不同周期）----
  pd_cols <- as.vector(outer(paste0("OHX", TEETH, "PC"), INTERPROX, paste0))
  al_cols <- as.vector(outer(paste0("OHX", TEETH, "LA"), INTERPROX, paste0))
  pd_cols <- intersect(pd_cols, names(dat))
  al_cols <- intersect(al_cols, names(dat))
  if (length(pd_cols) < 40 || length(al_cols) < 40)
    stop("OHX 位点列太少（PD=", length(pd_cols), ", AL=", length(al_cols),
         ")，请确认读的是 OHXPER_F/G 且未被改名")

  # ---- 取矩阵并清洗 ----
  clean <- function(cols) {
    m <- as.matrix(dat[, ..cols])
    m <- suppressWarnings(matrix(as.numeric(m), nrow = nrow(m)))
    # 关键修正：99 = Cannot be assessed；再兜底拦掉明显不可能的巨值
    m[m == 99 | m < 0 | m > 20] <- NA
    m
  }
  PD <- clean(pd_cols); AL <- clean(al_cols)

  # ---- 每颗牙的位点归属 ----
  tooth_of_col <- function(cols) as.integer(sub("^OHX(\\d{2}).*$", "\\1", cols))

  # 在给定阈值下，每人有多少颗【不同的牙】至少有一个位点达标
  n_teeth_at <- function(m, cols, thr) {
    hit <- m >= thr
    tk <- tooth_of_col(cols)
    per_tooth <- vapply(unique(tk), function(k)
      as.integer(rowSums(hit[, tk == k, drop = FALSE], na.rm = TRUE) > 0),
      integer(n))
    as.integer(rowSums(per_tooth, na.rm = TRUE))
  }
  n_sites_at <- function(m, thr)
    as.integer(rowSums(m >= thr, na.rm = TRUE))

  # ---- 可评估性 ----
  n_exam_teeth <- {
    ok <- !is.na(PD) | !is.na(AL)
    tk <- tooth_of_col(pd_cols)
    if (length(al_cols) != length(pd_cols)) stop("PD/AL 列数不一致，检查列名")
    per_tooth <- vapply(unique(tk), function(k)
      as.integer(rowSums(ok[, tk == k, drop = FALSE], na.rm = TRUE) > 0), integer(n))
    as.integer(rowSums(per_tooth, na.rm = TRUE))
  }

  # ---- 计数 ----
  n_cal6 <- n_teeth_at(AL, al_cols, 6)
  n_cal4 <- n_teeth_at(AL, al_cols, 4)
  n_cal3 <- n_teeth_at(AL, al_cols, 3)
  n_pd5t <- n_teeth_at(PD, pd_cols, 5)
  n_pd4t <- n_teeth_at(PD, pd_cols, 4)
  n_pd5s <- n_sites_at(PD, 5)
  n_pd4s <- n_sites_at(PD, 4)

  # ---- CDC/AAP (Page & Eke 2007) 判级 ----
  # 重度: >=2 邻面位点 CAL>=6mm(不同牙) 且 >=1 邻面位点 PD>=5mm
  # 中度: >=2 邻面位点 CAL>=4mm(不同牙) 或 >=2 邻面位点 PD>=5mm(不同牙)
  # 轻度: >=2 邻面位点 CAL>=3mm 且 >=2 邻面位点 PD>=4mm(不同牙)，或 >=1 位点 PD>=5mm
  stage <- rep(NA_character_, n)
  severe   <- !is.na(n_cal6) & n_cal6 >= 2 & n_pd5s >= 1
  moderate <- !severe & ((n_cal4 >= 2) | (n_pd5t >= 2))
  mild     <- !severe & !moderate &
              (((n_cal3 >= 2) & (n_pd4t >= 2)) | (n_pd5s >= 1))
  none     <- !severe & !moderate & !mild

  stage[severe]   <- "severe"
  stage[moderate] <- "moderate"
  stage[mild]     <- "mild"
  stage[none]     <- "none"

  # 无牙 / 可评估牙数不足 -> 不能判定为"无牙周炎"，必须 NA
  stage[n_exam_teeth < 2] <- NA_character_

  out <- data.table(
    perio_stage    = factor(stage, levels = c("none","mild","moderate","severe"),
                            ordered = TRUE),
    perio_code     = match(stage, c("none","mild","moderate","severe")) - 1L,
    n_exam_teeth   = n_exam_teeth,
    n_cal6_teeth   = n_cal6, n_cal4_teeth = n_cal4,
    n_pd5_teeth    = n_pd5t, n_pd5_sites = n_pd5s
  )
  out[n_exam_teeth < 2, perio_code := NA_integer_]

  if (verbose) {
    cat("可判定人数:", sum(!is.na(out$perio_stage)), "/", n, "\n")
    print(table(out$perio_stage, useNA = "ifany"))
  }
  out
}

# =============================================================================
# 自检：5 例合成数据，覆盖 健康/轻度/中度/重度/全部缺失
# =============================================================================
.build_case <- function(spec) {
  # spec: list(teeth = 牙位号, pd = 4 个值按 D,S,P,A 顺序, al = 同)
  cols <- c()
  for (t in TEETH) {
    for (i in seq_along(INTERPROX)) {
      pdn <- paste0("OHX", t, "PC", INTERPROX[i])
      aln <- paste0("OHX", t, "LA", INTERPROX[i])
      v <- if (as.integer(t) %in% spec$teeth) spec$pd[i] else 0
      w <- if (as.integer(t) %in% spec$teeth) spec$al[i] else 0
      cols[pdn] <- v; cols[aln] <- w
    }
  }
  as.data.table(as.list(cols))
}

self_test <- function() {
  cat("\n================ 牙周分级自检 ================\n")
  cases <- list(
    # 全部 0 -> 无牙周炎
    none = .build_case(list(teeth = integer(0), pd = rep(0,4), al = rep(0,4))),
    # 仅 1 颗牙 CAL3+PD4 -> 不足 2 颗牙，应判 none
    sub  = .build_case(list(teeth = 3, pd = c(4,0,0,0), al = c(3,0,0,0))),
    # 2 颗不同牙 各有 CAL3 且 PD4 -> 轻度
    mild = .build_case(list(teeth = c(3,4), pd = c(4,0,0,0), al = c(3,0,0,0))),
    # 2 颗不同牙 CAL4 -> 中度
    mod  = .build_case(list(teeth = c(3,4), pd = c(6,0,0,0), al = c(4,0,0,0))),
    # 2 颗不同牙 CAL6 且 PD5 -> 重度
    sev  = .build_case(list(teeth = c(3,4), pd = c(5,0,0,0), al = c(6,0,0,0))),
    # CAL 与 PD 全为 99（无法评估）-> 不能判重度，应退化为 none
    na99 = .build_case(list(teeth = c(3,4), pd = c(99,0,0,0), al = c(99,0,0,0)))
  )
  dat <- rbindlist(cases, fill = TRUE)
  res <- grade_periodontitis(dat, verbose = FALSE)
  got <- as.character(res$perio_stage)
  want <- c("none", "none", "mild", "moderate", "severe", "none")
  ok <- identical(got, want)
  for (i in seq_along(want))
    cat(sprintf("  %-6s 期望 %-9s 实际 %-9s %s\n",
                names(cases)[i], want[i], got[i],
                ifelse(got[i] == want[i], "OK", "FAIL")))

  # 反证：若把 99 当有效值（旧指南漏洞），第 6 例会怎样
  pc_cols <- grep("^OHX.*PC[DSPA]$", names(dat), value = TRUE)
  al_cols <- grep("^OHX.*LA[DSPA]$", names(dat), value = TRUE)
  naive_pd <- as.numeric(dat[6, pc_cols, with = FALSE])
  naive_al <- as.numeric(dat[6, al_cols, with = FALSE])
  naive_pd[is.na(naive_pd)] <- 0; naive_al[is.na(naive_al)] <- 0
  naive_sev <- sum(naive_pd >= 5, na.rm = TRUE) >= 1 &&
               sum(naive_al >= 6, na.rm = TRUE) >= 2
  cat("\n  反证（旧指南口径：99 当有效值）：第 6 例会被判为 ",
      ifelse(naive_sev, "severe —— 这就是旧代码的错", "none"), "\n", sep = "")
  cat("\n自检结果:", ifelse(ok, "全部通过", "有失败项，勿使用"), "\n")
  invisible(ok)
}

if (sys.nframe() == 0L) self_test()
