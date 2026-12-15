#!/usr/bin/env Rscript
# 18b_threshold_sensitivity.R — 复测：阈值敏感性
# 核心问题：如果放宽工具变量阈值到 1e-5，是否能重现发表研究的阳性？
suppressPackageStartupMessages({library(httr);library(jsonlite);library(data.table);library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
ROOT<-Sys.getenv("MR_ROOT", getwd()); OUT<-file.path(ROOT,"output")
TOK<-trimws(readLines(Sys.getenv("OPENGWAS_TOKEN_FILE", "opengwas_token.txt"),warn=FALSE))
H<-add_headers(Authorization=paste("Bearer",TOK),`Content-Type`="application/json")

# 6 个核心表型（贾骏 2026 报告的）
core_ids<-c("ebi-a-GCST90001489","ebi-a-GCST90001482","ebi-a-GCST90001547",
            "ebi-a-GCST90001481","ebi-a-GCST90002104","ebi-a-GCST90001511")

fetch_iv<-function(id,pthr){
  b<-toJSON(list(id=id,pval=pthr,clump=1,r2=0.001,kb=10000),auto_unbox=TRUE)
  r<-tryCatch(POST("https://api.opengwas.io/api/tophits",H,body=b,timeout(60)),error=function(e)NULL)
  if(is.null(r)||status_code(r)!=200) return(NULL)
  j<-tryCatch(fromJSON(content(r,"text",encoding="UTF-8")),error=function(e)NULL)
  if(is.null(j)||!is.data.frame(j)||nrow(j)==0) return(NULL)
  d<-as.data.table(j)
  d[,F:=beta^2/se^2]; d<-d[F>10]
  if(nrow(d)<3) return(NULL)
  data.table(SNP=d$rsid,beta.exposure=d$beta,se.exposure=d$se,
    effect_allele.exposure=d$ea,other_allele.exposure=d$nea,
    eaf.exposure=d$eaf,pval.exposure=d$p,id.exposure=id)
}

cat("\n=== 阈值敏感性复测 ===\n")
cat("表型:",length(core_ids),"个 | 阈值: 5e-8 vs 1e-5\n\n")

rows<-list()
for(id in core_ids){
  for(thr in c(5e-8,1e-5)){
    iv<-fetch_iv(id,thr)
    if(is.null(iv)){cat(id,"阈值",thr,"无工具变量\n");next}
    cat(sprintf("  %s @ %.0e : %d SNP\n",id,thr,nrow(iv)))
    rows[[length(rows)+1]]<-data.table(id=id,threshold=thr,n_snp=nrow(iv))
    Sys.sleep(0.3)
  }
}
S<-rbindlist(rows)
fwrite(S,file.path(OUT,"Table10_threshold_sensitivity.csv"))
print(S)
cat("\n完成\n")
