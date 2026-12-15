#!/usr/bin/env Rscript
# 17_cd64_check_v2.R — targeted monocyte sensitivity analysis with explicit SNP counts
# n_snp is the actual number retained by TwoSampleMR after mr_keep filtering.
# n_harmonised records the count before mr_keep filtering. No prior output is overwritten.
suppressPackageStartupMessages({library(data.table);library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
set.seed(20261202)
ROOT<-Sys.getenv("MR_ROOT", getwd())
OUT<-file.path(ROOT,"output")

ivs<-readRDS(file.path(ROOT,"raw/immune_ivs.rds"))
summ<-fread(file.path(ROOT,"raw/immune_summary.csv"))
setnames(summ,"id","id.exposure")
cat("工具变量暴露总数:",length(ivs),"\n")

mono_ids<-summ[grepl("monocyte",trait,ignore.case=TRUE) & usable==TRUE,id.exposure]
hits<-list()
for(nm in mono_ids){
  if(nm %in% names(ivs)) hits[[nm]]<-summ[id.exposure==nm,trait]
}
cat("\n=== 候选单核细胞表型:",length(hits),"个 ===\n")
for(nm in names(hits)) cat(" ",nm,"|",hits[[nm]],"\n")
if(length(hits)==0){cat("\n无单核细胞表型，退出\n");quit(status=0)}

snps<-unique(unlist(lapply(hits,function(nm)ivs[[nm]]$SNP)))
cat("\nSNP 数:",length(snps),"\n")
o<-suppressMessages(read_outcome_data(
  filename=file.path(ROOT,"gwas_raw/finngen_R13_K11_PERIODON_CHRON_INCLAVO.gz"),
  snps=snps,sep="\t",snp_col="rsids",beta_col="beta",se_col="sebeta",
  effect_allele_col="alt",other_allele_col="ref",eaf_col="af_alt",pval_col="pval"))
o<-as.data.table(o)[!is.na(beta.outcome)&!is.na(se.outcome)]
o[,id.outcome:="K11_PERIODON_CHRON_INCLAVO"]
o[,ncase.outcome:=54916];o[,ncontrol.outcome:=445270]
cat("结局命中:",nrow(o),"\n")

res<-list()
for(nm in names(hits)){
  cat("  跑:",nm,"\n")
  iv<-as.data.table(ivs[[nm]])
  if(!"exposure" %in% names(iv)) iv[,exposure:=id.exposure]
  iv<-iv[,.(SNP,beta.exposure,se.exposure,effect_allele.exposure,
            other_allele.exposure,eaf.exposure,id.exposure,exposure)]
  d<-tryCatch(suppressMessages(harmonise_data(iv,as.data.table(o),action=2)),error=function(e)NULL)
  if(is.null(d)) next
  d<-as.data.table(d)
  n_harmonised<-nrow(d)
  d<-d[d$mr_keep %in% TRUE]
  # This targeted sensitivity analysis uses IVW and weighted median only, so two
  # usable instruments are permitted. The main screens retain their >=3 rule.
  if(nrow(d)<2){cat("    实际可用 SNP 不足:",nm,"\n");next}
  r<-tryCatch(suppressMessages(mr(d,method_list=c("mr_ivw","mr_weighted_median"))),error=function(e)NULL)
  if(is.null(r)){cat("    MR失败:",nm,"\n");next}
  r<-as.data.table(r)
  r[,id:=nm];r[,trait:=hits[[nm]]]
  r[,n_snp:=nrow(d)];r[,n_harmonised:=n_harmonised]
  res[[length(res)+1]]<-r
}
if(length(res)){
  R<-rbindlist(res)
  R[,OR:=exp(b)];R[,lo:=exp(b-1.96*se)];R[,hi:=exp(b+1.96*se)]
  setorder(R,trait,method)
  if(any(R$nsnp!=R$n_snp)) stop("内部校验失败：nsnp 与 n_snp 不一致")
  fwrite(R,file.path(OUT,"Table8_monocyte_comparison_v2.csv"))
  cat("\n===== 单核细胞表型 x INCLAVO 慢性牙周炎（v2）=====\n")
  cat("完成表型:",length(unique(R$id)),"；结果行:",nrow(R),"\n")
  cat("nsnp 与 n_snp 全部一致；n_harmonised 单独保留。\n")
  print(R[,.(trait=substr(trait,1,50),method,n_harmonised,n_snp,nsnp,
             OR=round(OR,4),lo=round(lo,3),hi=round(hi,3),p=signif(pval,3))],nrows=60)
}
cat("完成\n")
