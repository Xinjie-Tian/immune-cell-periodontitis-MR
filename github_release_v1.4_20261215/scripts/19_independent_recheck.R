#!/usr/bin/env Rscript
# 19_independent_recheck.R — 完全独立复检
# 不读任何已有结果表，从原始 GWAS + 工具变量重新算一遍
suppressPackageStartupMessages({library(data.table);library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
ROOT<-Sys.getenv("MR_ROOT", getwd())

cat("\n===== 完全独立复检（不读结果表）=====\n")

# 1. 从原始 GWAS 读结局
cat("[1] 从原始 .gz 读结局...\n")
o<-suppressMessages(read_outcome_data(
  filename=file.path(ROOT,"gwas_raw/finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz"),
  sep="\t",snp_col="rsids",beta_col="beta",se_col="sebeta",
  effect_allele_col="alt",other_allele_col="ref",eaf_col="af_alt",pval_col="pval"))
o<-as.data.table(o)[!is.na(beta.outcome)&!is.na(se.outcome)]
cat("    结局 SNP:",nrow(o),"\n")

# 2. 从工具变量缓存读暴露
cat("[2] 从 RDS 读工具变量...\n")
ivs<-readRDS(file.path(ROOT,"raw/immune_ivs.rds"))
sm<-fread(file.path(ROOT,"raw/immune_summary.csv")); setkey(sm,id)
for(id in names(ivs)){
  tr<-if(id %in% sm$id) sm[id,trait] else id
  ivs[[id]][, `:=`(exposure=tr, id.exposure=id)]
}
snps<-unique(unlist(lapply(ivs,`[[`,"SNP")))
cat("    IV SNP:",length(snps),"| 暴露数:",length(ivs),"\n")

# 3. 重新 harmonise + MR（全部暴露）
cat("[3] 重新跑 MR...\n")
o_sub<-o[SNP %in% snps]
cat("    命中 SNP:",nrow(o_sub),"\n")
res<-list()
for(nm in names(ivs)){
  iv<-as.data.table(ivs[[nm]])
  # 暴露表需含 exposure 列（表型名），否则 harmonise_data 报缺列
  iv <- iv[, .(SNP, beta.exposure, se.exposure,
               effect_allele.exposure, other_allele.exposure,
               eaf.exposure, exposure, id.exposure)]
  d<-tryCatch(suppressMessages(harmonise_data(iv,as.data.table(o_sub),action=2)),error=function(e)NULL)
  if(is.null(d)||nrow(d)<3) next
  r<-tryCatch(suppressMessages(mr(d,method_list="mr_ivw")),error=function(e)NULL)
  if(!is.null(r)) res[[length(res)+1]]<-r
}
R<-rbindlist(res)
cat("  MR 返回列名:",paste(names(R),collapse=", "),"\n")
pv<-if("pval" %in% names(R)) "pval" else if("p.value" %in% names(R)) "p.value" else "p"
R[,fdr:=p.adjust(get(pv),method="BH")]
cat("\n===== 独立复检结果 =====\n")
cat("成功分析暴露:",nrow(R),"\n")
cat("名义 p<0.05:",sum(R[[pv]]<0.05),"\n")
cat("FDR<0.05:",sum(R$fdr<0.05),"\n")
cat("最小 FDR:",round(min(R$fdr),3),"\n")

# 4. 与已存结果表逐条比对
cat("\n===== 与已存结果表比对 =====\n")
old<-fread(file.path(ROOT,"output/Table2_MR_IVW_all.csv"))
old<-old[method=="Inverse variance weighted"]
cat("结果表行数:",nrow(old),"| 复检行数:",nrow(R),"\n")
Rnew<-R[,.(id.exposure, pval_new=get(pv), fdr)]
m<-merge(Rnew,old[,.(id.exposure,pval_old=pval,pval_fdr)],
         by="id.exposure")
cat("成功匹配:",nrow(m),"\n")
d<-abs(m$pval_new-m$pval_old)
cat("p 值最大差异:",format(max(d),digits=3),"\n")
cat("完全一致的条数:",sum(d<1e-10),"/",nrow(m),"\n")
fwrite(R[,.(id.exposure,b,se,pval=get(pv),fdr)],file.path(ROOT,"output/Table11_independent_recheck.csv"))
cat("\n独立复检完成\n")
