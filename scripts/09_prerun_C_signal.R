#!/usr/bin/env Rscript
# =============================================================================
# 09_prerun_C_signal.R
# 课题 C 信号预跑：菌群 → 牙周炎 / 死亡，看有没有值得写成论文的效应
# 只做主分析，不做中介（中介在确认有信号后再做）
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(haven); library(survey)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
options(warn = -1)
source("03_perio_grade.R")

ROOT <- "C:/Users/HP/Desktop/keyan/nhanes/data"
readx <- function(cycle, code){
  p <- file.path(ROOT, "xpt", sprintf("%s_%s.XPT", code, cycle))
  if (!file.exists(p) || file.info(p)$size < 2000) { cat("  跳过不可用文件:", basename(p), "\n"); return(NULL) }
  d <- as.data.table(read_xpt(p)); d[, CYCLE := if (cycle == "F") 0L else 1L]; d
}
stackx <- function(code){
  a <- readx("F", code); b <- readx("G", code)
  if (is.null(a) || is.null(b)) return(NULL)
  rbindlist(list(a, b), use.names = TRUE, fill = TRUE)
}

cat("\n===== 课题 C 信号预跑 =====\n")

# 菌群（用注释文件找菌名！）
omp <- fread(file.path(ROOT, "omp/dada2rb-genus-relative.txt"), check.names = FALSE)
tax <- fread(file.path(ROOT, "omp/dada2rb-taxonomy-annotate.txt"))
setnames(tax, c("Name", "Taxonomy"))
fuso_col <- tax[grepl("Fusobacterium", Taxonomy, ignore.case = TRUE), Name][1]
cat("梭杆菌列:", fuso_col, "\n")
omp <- omp[, .(SEQN, fuso = get(fuso_col))]

# 合并
demo <- stackx("DEMO"); bm <- stackx("BMX"); crp <- stackx("CRP")
smq <- stackx("SMQ"); diq <- stackx("DIQ"); pax <- stackx("OHXPER")
dat <- copy(omp)
for (x in list(pax, demo, bm, crp, smq, diq)){
  if (is.null(x)) next
  cn <- setdiff(names(x), "CYCLE")
  dat <- merge(dat, x[, cn, with = FALSE], by = "SEQN", all.x = TRUE)
}
if (!is.null(demo)) dat <- merge(dat, demo[, .(SEQN, CYCLE)], by = "SEQN", all.x = TRUE)
cat("合并后:", nrow(dat), "\n")

# 年龄
dat <- dat[RIDAGEYR >= 30 & RIDAGEYR <= 69]

# 牙周分级
res <- grade_periodontitis(dat, verbose = FALSE)
dat[, perio_stage := res$perio_stage]
dat[, severe := as.integer(perio_stage == "severe")]

# 协变量
dat[, female := as.integer(RIAGENDR == 2)]
dat[, smoker := as.integer(SMQ040 %in% c(1,2))]
dat[, dm := as.integer(DIQ010 %in% c(1,3))]
dat <- dat[!is.na(fuso) & !is.na(RIDAGEYR) & !is.na(BMXBMI) & !is.na(female)]

# 权重与设计（4 年 MEC）
dat[, wt4yr := WTMEC2YR / 2]
dat[, strata_g := as.integer(SDMVSTRA) + 100L * CYCLE]
dat[, psu_g := as.integer(SDMVPSU) + 1000L * strata_g]
des <- svydesign(id = ~psu_g, strata = ~strata_g, weights = ~wt4yr, nest = TRUE, data = dat)

# 分组
bk <- unique(quantile(dat$fuso, probs = 0:4/4, na.rm = TRUE))
cat("四分位断点:", paste(round(bk, 5), collapse = ", "), "\n")
if (length(bk) < 5) { cat("断点重复，改用二分位\n"); bk <- median(dat$fuso, na.rm = TRUE) }
dat[, fuso_q := cut(fuso, breaks = bk, include.lowest = TRUE, labels = paste0("Q", 1:(length(bk)-1)))]
des <- svydesign(id = ~psu_g, strata = ~strata_g, weights = ~wt4yr, nest = TRUE, data = dat)

cat("\n--- 分析样本 ---\n")
cat("n =", nrow(dat), "| 重度牙周炎:", sum(dat$severe, na.rm = TRUE), "\n")

# ---- 分析 1：菌群 → 重度牙周炎 ----
cat("\n[1] 梭杆菌属 → 重度牙周炎（加权 logistic）\n")
f1 <- svyglm(severe ~ fuso_q + RIDAGEYR + female + BMXBMI + smoker + dm,
             design = des, family = quasibinomial())
s1 <- summary(f1)$coefficients
for (r in grep("fuso_q", rownames(s1), value = TRUE)){
  cat(sprintf("  %-10s OR %.3f (%.3f–%.3f) p=%.3f\n", r,
              exp(s1[r,1]), exp(s1[r,1]-1.96*s1[r,2]), exp(s1[r,1]+1.96*s1[r,2]), s1[r,4]))
}

# ---- 分析 2：菌群 → 全因死亡 ----
mort_files <- list.files(file.path(ROOT, "mortality"), pattern = "MORT_2019_PUBLIC[.]dat$", full.names = TRUE)
mo <- data.table()
for (f in mort_files){
  d0 <- readr::read_fwf(f, col_types = "iiiiiiii",
    readr::fwf_cols(seqn = c(1,6), eligstat = c(15,15), mortstat = c(16,16),
                    ucod_leading = c(17,19), diabetes = c(20,20), hyperten = c(21,21),
                    permth_int = c(43,45), permth_exm = c(46,48)), na = c("", "."))
  mo <- rbind(mo, as.data.table(d0))
}
dat <- merge(dat, mo[eligstat == 1, .(SEQN = seqn, mortstat, ucod_leading, permth_int, permth_exm)],
             by = "SEQN", all.x = TRUE)
dat[, death := as.integer(mortstat == 1)]
dat[, cvd := as.integer(ucod_leading %in% c(1,5))]
cat("\n[2] 死亡链接\n")
cat("  可分析:", sum(!is.na(dat$permth_int)), "| 全因死亡:", sum(dat$death, na.rm=TRUE),
    "| 心血管死亡(1+5):", sum(dat$cvd, na.rm=TRUE), "\n")

des2 <- subset(svydesign(id=~psu_g, strata=~strata_g, weights=~wt4yr, nest=TRUE, data=dat),
               !is.na(permth_int) & permth_int > 0)
f2 <- svycoxph(Surv(permth_int, death) ~ fuso_q + RIDAGEYR + female + BMXBMI + smoker + dm, design = des2)
s2 <- summary(f2)$coefficients
cat("\n  梭杆菌属 → 全因死亡:\n")
for (r in grep("fuso_q", rownames(s2), value = TRUE)){
  cat(sprintf("  %-10s HR %.3f (%.3f–%.3f) p=%.3f\n", r,
              exp(s2[r,1]), exp(s2[r,1]-1.96*s2[r,2]), exp(s2[r,1]+1.96*s2[r,2]), s2[r,4]))
}
cat("\n===== 预跑结束 =====\n")
