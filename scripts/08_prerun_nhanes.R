#!/usr/bin/env Rscript
# =============================================================================
# 08_prerun_nhanes.R
# 课题 C / D 预跑：回答三个决定性问题
#   Q1 实际样本量是多少？和文献对得上吗？
#   Q2 牙周分级做出来严重度分布合理吗？（验证 99 修正是否生效）
#   Q3 死亡事件数多少？够不够做 Cox / 亚组 / 中介？
#   Q4 甲状腺亚样本 n 多少？AIT 阳性多少？够不够做四个升级点？
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(haven); library(survey); library(readr)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
options(warn = -1)

ROOT <- "C:/Users/HP/Desktop/keyan/nhanes/data"
readx <- function(cycle, code){
  p <- file.path(ROOT, "xpt", sprintf("%s_%s.XPT", code, cycle))
  if (!file.exists(p)) { warning("缺文件: ", p); return(NULL) }
  as.data.table(read_xpt(p))
}
stack <- function(code){
  a <- readx("F", code); b <- readx("G", code)
  if (is.null(a) || is.null(b)) return(NULL)
  a[, CYCLE := 0L]; b[, CYCLE := 1L]
  common <- intersect(names(a), names(b))
  rbindlist(list(a[, ..common], b[, ..common]), use.names = TRUE, fill = TRUE)
}

cat("\n================ 课题 C/D 预跑 ================\n")

# ---------- 微生物组 ----------
cat("\n[1] 口腔微生物组\n")
omp <- fread(file.path(ROOT, "omp/dada2rb-genus-relative.txt"), check.names = FALSE)
cat("  行数:", nrow(omp), "| 列数:", ncol(omp), "\n")
cat("  列名样例:", paste(head(names(omp), 6), collapse = ", "), "\n")
setnames(omp, "SEQN", "SEQN")
tax <- fread(file.path(ROOT, "omp/dada2rb-taxonomy-annotate.txt"))
setnames(tax, c("Name", "Taxonomy"))
fuso <- tax[grepl("Fusobacterium", Taxonomy, ignore.case = TRUE), Name]
cat("  注释文件里的 Fusobacterium 列:", paste(fuso, collapse = ", "), "\n")
cat("  关键发现: 列名是 RB_genusNNN 匿名编号，菌名只在注释文件里！\n")
if (length(fuso)) cat("  梭杆菌丰度: 中位", median(omp[[fuso[1]]], na.rm = TRUE),
                      " 零值比例", round(mean(omp[[fuso[1]]] == 0, na.rm = TRUE), 3), "\n")

# ---------- 牙周 ----------
cat("\n[2] 牙周检查\n")
pax <- stack("OHXPER")
cat("  合并行数:", nrow(pax), "\n")
teeth <- sprintf("%02d", c(2:15, 17:31))
pc <- as.vector(outer(paste0("OHX", teeth, "PC"), c("D","S","P","A"), paste0))
la <- as.vector(outer(paste0("OHX", teeth, "LA"), c("D","S","P","A"), paste0))
pc <- intersect(pc, names(pax)); la <- intersect(la, names(pax))
cat("  邻面位点列: PD", length(pc), " AL", length(la), "\n")

# 99 问题复现
m <- as.matrix(pax[, ..pc])
suppressWarnings(m <- matrix(as.numeric(m), ncol = ncol(m)))
cat("  99 出现次数:", sum(m == 99, na.rm = TRUE),
    "| 含 99 的人数:", sum(apply(m, 1, function(r) any(r == 99, na.rm = TRUE))), "\n")
m[m == 99 | m < 0 | m > 20] <- NA
n_pd5 <- rowSums(m >= 5, na.rm = TRUE); n_pd4 <- rowSums(m >= 4, na.rm = TRUE)
ma <- as.matrix(pax[, ..la]); suppressWarnings(ma <- matrix(as.numeric(ma), ncol = ncol(ma)))
ma[ma == 99 | ma < 0 | ma > 20] <- NA
n_al6 <- rowSums(ma >= 6, na.rm = TRUE); n_al3 <- rowSums(ma >= 3, na.rm = TRUE)
severe <- n_al6 >= 2 & n_pd5 >= 1
cat("  简化 CDC/AAP 重度占比:", round(mean(severe, na.rm = TRUE), 3), "（文献 ~0.08）\n")
cat("  可评估人数:", sum(!is.na(n_pd5)), "\n")

# ---------- 人口学 + 年龄交集 ----------
demo <- stack("DEMO")
cat("\n[3] 人群交集（决定课题 C 的实际样本量）\n")
cat("  人口学行数:", nrow(demo), "\n")
ids <- intersect(intersect(omp$SEQN, pax$SEQN), demo$SEQN)
cat("  菌群 ∩ 牙周:", length(intersect(omp$SEQN, pax$SEQN)), "\n")
cat("  三者交集:", length(ids), "\n")
d <- demo[SEQN %in% ids, .(SEQN, RIDAGEYR, RIAGENDR)]
d <- d[RIDAGEYR >= 30 & RIDAGEYR <= 69]
cat("  再加 30–69 岁:", nrow(d), "  ← 课题 C 主分析样本量\n")

# ---------- 死亡 ----------
cat("\n[4] 死亡链接（public-use）\n")
mort_files <- list.files(file.path(ROOT, "mortality"), pattern = "MORT_2019_PUBLIC[.]dat$", full.names = TRUE)
dath <- data.table()
for (f in mort_files){
  d0 <- readr::read_fwf(f,
    col_types = "iiiiiiii",
    readr::fwf_cols(seqn = c(1,6), eligstat = c(15,15), mortstat = c(16,16),
                    ucod_leading = c(17,19), diabetes = c(20,20), hyperten = c(21,21),
                    permth_int = c(43,45), permth_exm = c(46,48)),
    na = c("", "."))
  setDT(d0)
  dath <- rbind(dath, d0[, .(SEQN = seqn, eligstat, mortstat,
                             ucod = ucod_leading, permth_int, permth_exm)])
}
cat("  死亡文件行数:", nrow(dath), "\n")
cat("  有链接资格(eligstat==1):", dath[eligstat == 1, .N], "\n")
cat("  死亡数(mortstat==1):", dath[mortstat == 1, .N], "\n")
print(dath[mortstat == 1, .N, by = ucod][order(-N)][1:6])
mm <- merge(d[d, on = "SEQN"], dath[eligstat == 1], by = "SEQN")
cat("  30–69 岁有资格者:", nrow(mm), "\n")
cat("  其中死亡:", mm[mortstat == 1, .N], "  ← 课题 C 的事件数\n")
cat("  心脏病死亡(ucod==1):", mm[ucod == 1, .N], "\n")

# ---------- 甲状腺 ----------
cat("\n[5] 甲状腺亚样本（课题 D）\n")
thy <- stack("THYROD")
cat("  THYROD 行数:", nrow(thy), "\n")
thy_ids <- Reduce(intersect, list(omp$SEQN, pax$SEQN, thy$SEQN))
cat("  菌群 ∩ 牙周 ∩ 甲状腺:", length(thy_ids), "  ← 与已发表 n=1346 对照\n")
tv <- thy[SEQN %in% thy_ids, .(SEQN, LBXTPO, LBXATG)]
tv <- tv[!is.na(LBXTPO) & !is.na(LBXATG)]
ait <- tv[LBXTPO >= 9 | LBXATG >= 4, .N]
cat("  有抗体数据:", nrow(tv), "| AIT 阳性:", ait,
    "(", round(ait/nrow(tv)*100, 1), "%)\n")

cat("\n================ 预跑结束 ================\n")
