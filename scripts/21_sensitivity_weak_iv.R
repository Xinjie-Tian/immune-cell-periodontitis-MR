#!/usr/bin/env Rscript
# 21_sensitivity_weak_instruments.R — 核查被排除的 1-2 SNP 表型是否藏有信号
suppressPackageStartupMessages({library(data.table);library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
ROOT<-Sys.getenv("MR_ROOT", getwd())

cat("\n===== 敏感性分析：1-2 SNP 表型 =====\n")
# 从 OpenGWAS tophits 取这些表型的 1-2 个 SNP
TOK<-trimws(readLines(Sys.getenv("OPENGWAS_TOKEN_FILE", "opengwas_token.txt"),warn=FALSE))
suppressPackageStartupMessages(library(httr)); suppressPackageStartupMessages(library(jsonlite))
H<-add_headers(Authorization=paste("Bearer",TOK),`Content-Type`="application/json")

sm<-fread(file.path(ROOT,"raw/immune_summary.csv")); setkey(sm,id)
weak<-sm[usable=="FALSE" & n_snp_F10 %in% c("1","2") & !is.na(min_p) & min_p<5e-8]
setkey(weak,id)
cat("候选弱工具表型:",nrow(weak),"\n")

# 随机抽 40 个做代表（全跑太慢）
set.seed(20261130)
if(nrow(weak)>40) weak<-weak[sample(.N,40)]
cat("本次抽样:",nrow(weak),"\n")

o<-suppressMessages(read_outcome_data(
  filename=file.path(ROOT,"gwas_raw/finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz"),
  sep="\t",snp_col="rsids",beta_col="beta",se_col="sebeta",
  effect_allele_col="alt",other_allele_col="ref",eaf_col="af_alt",pval_col="pval"))
o<-as.data.table(o)[!is.na(beta.outcome)&!is.na(se.outcome)]

res<-list(); k<-0
for(id in weak$id){
  b<-toJSON(list(id=id,pval=5e-8,clump=1,r2=0.001,kb=10000),auto_unbox=TRUE)
  r<-tryCatch(POST("https://api.opengwas.io/api/tophits",H,body=b,timeout(30)),error=function(e)NULL)
  if(is.null(r)||status_code(r)!=200) next
  j<-tryCatch(fromJSON(content(r,"text",encoding="UTF-8")),error=function(e)NULL)
  if(is.null(j)||!is.data.frame(j)||nrow(j)<1||nrow(j)>2) next
  j<-as.data.table(j)
  iv<-data.table(SNP=j$rsid,beta.exposure=j$beta,se.exposure=j$se,
    effect_allele.exposure=j$ea,other_allele.exposure=j$nea,
    eaf.exposure=j$eaf,id.exposure=id,exposure=weak$trait[match(id, weak$id)])
  d<-tryCatch(suppressMessages(harmonise_data(iv,as.data.table(o),action=2)),error=function(e)NULL)
  if(is.null(d)||nrow(d)<1) next
  rr<-tryCatch(suppressMessages(mr(d,method_list="mr_ivw")),error=function(e)NULL)
  if(!is.null(rr)){rr<-as.data.table(rr);rr[,n_snp:=nrow(d)];res[[length(res)+1]]<-rr}
  k<-k+1
  if(k>=40) break
  Sys.sleep(0.2)
}
if(length(res)){
  R<-rbindlist(res, fill=TRUE); R<-R[!is.na(pval)]; R[,fdr:=p.adjust(pval,method="BH")]
  cat("\n成功分析:",nrow(R),"\n")
  cat("名义 p<0.05:",sum(R$pval<0.05),"\n")
  cat("FDR<0.05:",sum(R$fdr<0.05),"\n")
  cat("最小 FDR:",round(min(R$fdr),3),"\n")
  fwrite(R,file.path(ROOT,"output/Table12_weak_iv_sensitivity.csv"))
  print(R[pval<0.05,.(exposure,method,n_snp,b,pval,fdr)])
}else cat("\n无有效结果\n")
cat("\n完成\n")
