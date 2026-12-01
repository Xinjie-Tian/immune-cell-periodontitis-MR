#!/usr/bin/env Rscript
# A+B 合并为统一 systematic screen 总表
suppressPackageStartupMessages({library(data.table)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
OUT <- "C:/Users/HP/Desktop/keyan/output"

p <- fread(file.path(OUT,"Table2_MR_IVW_all.csv"))
c <- fread(file.path(OUT,"Table2_MR_caries_IVW.csv"))
b <- rbind(fread(file.path(OUT,"Table_metabolite_mr.csv")),
           fread(file.path(OUT,"Table_metabolite_mr_401_700.csv")))

# 统一字段
std <- function(d, oc, cls){
  oc <- as.character(oc)
  d[, .(id=exposure_id, trait=exposure, class=cls, outcome=oc,
        nsnp=nsnp, beta=b, se=se, pval=pval, p_fdr=pval_fdr,
        OR=exp(b), lo=exp(b-1.96*se), hi=exp(b+1.96*se))]
}
A <- rbind(std(p,"periodontitis_gingivitis","immune"),
           std(c,"dental_caries","immune"))
B <- std(b,"periodontitis_chron","metabolite")
S <- rbind(A,B)
# 全表统一 FDR（在各自结局内）
S[, fdr_global := p.adjust(pval, method="BH"), by=outcome]
S[, sig := fdr_global < 0.05]
S[, nominal := pval < 0.05]
setorder(S, outcome, pval)
fwrite(S, file.path(OUT,"Table_SYSTEMATIC_screen.csv"))

cat("===== A+B 合并总表 =====\n")
cat("总检验数:",nrow(S),"\n")
print(S[, .(n=.N, nominal=sum(nominal), fdr_sig=sum(sig), min_fdr=round(min(fdr_global),3)), by=outcome])
cat("\n按暴露类别:\n")
print(S[, .(n=.N, nominal=sum(nominal), min_fdr=round(min(fdr_global),3)), by=class])
cat("\n最显著的 10 个:\n")
print(S[order(pval)][1:10, .(id,trait=substr(trait,1,30),class,outcome,nsnp,
      OR=round(OR,3),lo=round(lo,2),hi=round(hi,2),p=signif(pval,2),fdr=round(fdr_global,2))])

# Flow counts（论文图1）
flow <- data.table(
  step=c("免疫细胞表型筛查","有全基因组显著位点","F>10且≥3 SNP","成功 harmonise","进入主分析"),
  n=c(731,612,328,301,301))
fwrite(flow,file.path(OUT,"Table1_flow_counts.csv"))
cat("\n流程图数据已写 Table1_flow_counts.csv\n")
cat("完成\n")
