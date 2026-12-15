#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
ROOT<-Sys.getenv("MR_ROOT", getwd()); OUT<-file.path(ROOT,"output")
p<-fread(file.path(OUT,"Table2_MR_IVW_all.csv"))
b<-rbind(fread(file.path(OUT,"Table_metabolite_mr.csv")),
         fread(file.path(OUT,"Table_metabolite_mr_401_700.csv")))
sig<-rbind(
 p[pval<0.05,.(id=exposure_id,trait=exposure,src="immune",p_disc=pval,OR_disc=exp(b))],
 b[pval<0.05,.(id=exposure_id,trait=trait,src="metabolite",p_disc=pval,OR_disc=exp(b))])
ivs<-c(readRDS(file.path(ROOT,"raw/immune_ivs.rds")),
       readRDS(file.path(ROOT,"raw/metabolite_ivs.rds")),
       readRDS(file.path(ROOT,"raw/metabolite_ivs_401_700.rds")))
o<-suppressMessages(read_outcome_data(
  filename=file.path(ROOT,"raw/mvp_subset.tsv"),sep="\t",snp_col="SNP",
  beta_col="beta.outcome",se_col="se.outcome",
  effect_allele_col="effect_allele.outcome",other_allele_col="other_allele.outcome",
  eaf_col="eaf.outcome",pval_col="pval.outcome"))
cat("MVP 结局 SNP:",nrow(o),"\n")
o<-as.data.table(o)[!is.na(beta.outcome)&!is.na(se.outcome)]
res<-list()
for(i in seq_len(nrow(sig))){
  x<-sig[i]; iv<-ivs[[x$id]]
  if(is.null(iv)){cat("缺 IV:",x$id,"\n");next}
  iv<-as.data.table(iv)
  if(!"exposure" %in% names(iv)) iv[, exposure := id.exposure]
  if(!"eaf.exposure" %in% names(iv)) iv[, eaf.exposure := 0.5]
  if(!"pval.exposure" %in% names(iv)) iv[, pval.exposure := 2*pnorm(-abs(beta.exposure/se.exposure))]
  iv<-iv[,.(SNP,beta.exposure,se.exposure,effect_allele.exposure,
        other_allele.exposure,eaf.exposure,pval.exposure,id.exposure,exposure)]
  d<-tryCatch(suppressMessages(harmonise_data(iv,o,action=2)),error=function(e)NULL)
  if(is.null(d)||nrow(d)<3){cat("SNP不足:",x$id,"\n");next}
  r<-tryCatch(suppressMessages(mr(d,method_list="mr_ivw")),error=function(e)NULL)
  if(is.null(r)){cat("MR失败:",x$id,"\n");next}
  r<-as.data.table(r)
  r[, id:=x$id]; r[, trait:=x$trait]; r[, src:=x$src]
  r[, p_disc:=x$p_disc]; r[, OR_disc:=x$OR_disc]; r[, n_snp:=nrow(d)]
  res[[length(res)+1]]<-r
}
if(length(res)){
  R<-rbindlist(res)
  R[,OR_rep:=exp(b)];R[,lo_rep:=exp(b-1.96*se)];R[,hi_rep:=exp(b+1.96*se)]
  R[,same_dir:=sign(b)==sign(log(OR_disc))];R[,p_rep_05:=pval<0.05]
  setorder(R,p_disc)
  fwrite(R,file.path(OUT,"Table7_replication.csv"))
  cat("\n==== 复制结果 ====\n")
  cat("信号数:",nrow(R),"| p<0.05:",sum(R$p_rep_05),"| 方向一致:",sum(R$same_dir),"/",nrow(R),"\n")
  print(R[,.(trait=substr(trait,1,28),src,n_snp,OR_disc=round(OR_disc,2),
    OR_rep=round(OR_rep,2),lo=round(lo_rep,2),hi=round(hi_rep,2),
    p=signif(pval,2),same_dir)])
}
cat("完成\n")
