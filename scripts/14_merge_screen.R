#!/usr/bin/env Rscript
# A+B 合并为统一 systematic screen 总表
suppressPackageStartupMessages({library(data.table)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
OUT <- file.path(Sys.getenv("MR_ROOT", getwd()), "output")

p <- fread(file.path(OUT,"Table2_MR_IVW_all.csv"))
c <- fread(file.path(OUT,"Table2_MR_caries_IVW.csv"))
b <- rbind(fread(file.path(OUT,"Table_metabolite_mr.csv")),
           fread(file.path(OUT,"Table_metabolite_mr_401_700.csv")))

# 统一字段。注意：不沿用各输入文件自带的 pval_fdr（那是按文件分别校正的，
# 13 个与 39 个代谢物会被拆成两次校正）；p_fdr 一律在本脚本内按分析重算。
std <- function(d, oc, cls){
  oc <- as.character(oc)
  d[, .(id=exposure_id, trait=exposure, class=cls, outcome=oc,
        nsnp=nsnp, beta=b, se=se, pval=pval,
        OR=exp(b), lo=exp(b-1.96*se), hi=exp(b+1.96*se))]
}
A <- rbind(std(p,"periodontitis_gingivitis","immune"),
           std(c,"dental_caries","immune"))
B <- std(b,"periodontitis_chron","metabolite")
S <- rbind(A,B)
# 每个分析（outcome）内对全部检验统一做 BH：301、301、52 三组各自校正。
# 这是论文 Results 报告的 q 值口径（最小 q = 0.841 / 0.374 / 0.210）。
S[, p_fdr := p.adjust(pval, method="BH"), by=outcome]
S[, sig := p_fdr < 0.05]
S[, nominal := pval < 0.05]
setcolorder(S, c("id","trait","class","outcome","nsnp","beta","se","pval",
                 "p_fdr","OR","lo","hi","sig","nominal"))
setorder(S, outcome, pval)
fwrite(S, file.path(OUT,"Table_SYSTEMATIC_screen.csv"))

cat("===== A+B 合并总表 =====\n")
cat("总检验数:",nrow(S),"\n")
print(S[, .(n=.N, nominal=sum(nominal), fdr_sig=sum(sig), min_fdr=round(min(p_fdr),3)), by=outcome])
cat("\n按暴露类别:\n")
print(S[, .(n=.N, nominal=sum(nominal), min_fdr=round(min(p_fdr),3)), by=class])
cat("\n最显著的 10 个:\n")
print(S[order(pval)][1:10, .(id,trait=substr(trait,1,30),class,outcome,nsnp,
      OR=round(OR,3),lo=round(lo,2),hi=round(hi,2),p=signif(pval,2),fdr=round(p_fdr,2))])

# Flow counts（论文 Figure S1；与正文筛选链逐级对应）
flow <- data.table(
  step=c("免疫细胞表型筛查","无全基因组显著位点（剔除）","有全基因组显著位点",
         "仅1-2个工具变量（剔除）","F>10且≥3 SNP","harmonise 后不足3个变异（剔除）","进入主分析"),
  n=c(731,119,612,284,328,27,301))
fwrite(flow,file.path(OUT,"Table1_flow_counts.csv"))
cat("\n流程图数据已写 Table1_flow_counts.csv\n")
cat("完成\n")
