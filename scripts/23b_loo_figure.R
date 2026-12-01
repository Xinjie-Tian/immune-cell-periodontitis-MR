#!/usr/bin/env Rscript
# =============================================================================
# 23b_loo_figure.R
# 由 23_heterogeneity_loo.R 已保存的 Table15_leaveoneout.csv 出补充图，
# 不重读 773MB 结局文件，也不依赖 patchwork（用 facet_wrap 单图实现）。
#
# 输出：supplement/FigureS3_leaveoneout.png/.tiff
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(ggplot2)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))

SUP <- "D:/WorkBuddy/2026-11-29-11-17-02/投稿总包_英文/05_数据与代码_复现包/supplement"
loo <- fread(file.path(SUP, "Table15_leaveoneout.csv"))

# 论文里点名的先导信号（六个表型 + 两个 CD64 单核细胞）
keep <- c(
  "CD39+ resting CD4 regulatory T cell %CD4 regulatory T cell",
  "CD39+ activated CD4 regulatory T cell %CD4 regulatory T cell",
  "CD39+ secreting CD4 regulatory T cell %CD4 regulatory T cell",
  "CD64 on monocyte",
  "CD64 on CD14+ CD16- monocyte"
)
d <- loo[exposure %in% keep]
d[, panel := exposure]
d[, panel := gsub(" regulatory T cell ", " Treg ", panel)]
d[, panel := gsub("%CD4 regulatory T cell", "(%CD4 Treg)", panel)]
d[, panel := gsub("CD14+ CD16- monocyte", "CD14+CD16- mono", panel)]
d[, panel := gsub("CD64 on monocyte", "CD64 monocyte", panel)]
d[, panel := gsub(" on ", " ", panel)]

cat("作图表型数:", uniqueN(d$exposure), " 行数:", nrow(d), "\n")
for (k in keep) {
  sub <- d[exposure == k]
  if (nrow(sub)) cat(sprintf("  %-58s SNP %d  估计范围 %.4f ~ %.4f\n",
                             k, nrow(sub), min(sub$b), max(sub$b)))
}

p <- ggplot(d, aes(x = b, y = reorder(SNP, b))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = 0.3) +
  geom_errorbar(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se),
                orientation = "y", height = 0, colour = "#b2182b", linewidth = 0.35) +
  geom_point(size = 1.1, colour = "#b2182b") +
  facet_wrap(~ panel, scales = "free_y", ncol = 3) +
  labs(x = "Log odds ratio for periodontitis (leave-one-out)", y = NULL) +
  theme_bw(base_size = 8) +
  theme(strip.text = element_text(size = 6.5),
        axis.text.y = element_text(size = 5.5),
        panel.grid.minor = element_blank())

ggsave(file.path(SUP, "FigureS3_leaveoneout.png"), p,
       width = 7.2, height = 5.4, dpi = 300)
ggsave(file.path(SUP, "FigureS3_leaveoneout.tiff"), p,
       width = 7.2, height = 5.4, dpi = 300, compression = "lzw")

# 判读：去掉任一 SNP 后，估计是否跨过 0
chk <- d[, .(n_snp = .N,
             min_b = min(b), max_b = max(b),
             crosses_null = min(b) < 0 & max(b) > 0), by = exposure]
fwrite(chk, file.path(SUP, "Table15b_loo_stability.csv"))
cat("\n==== 留一法稳定性 ====\n")
print(chk)
cat("\n跨过无效线的表型数:", chk[crosses_null == TRUE, .N], "/", nrow(chk), "\n")
cat("图已保存: FigureS3_leaveoneout.png / .tiff\n")
