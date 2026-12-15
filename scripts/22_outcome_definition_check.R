#!/usr/bin/env Rscript
# 22_outcome_definition_check.R — 核查结局定义是否解释不复现
# 用贾骏2026报告的6个表型 × 慢性牙周炎结局(INCLAVO)重跑
suppressPackageStartupMessages({library(data.table);library(TwoSampleMR)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
ROOT<-Sys.getenv("MR_ROOT", getwd())

core<-c("ebi-a-GCST90001489","ebi-a-GCST90001482","ebi-a-GCST90001547",
        "ebi-a-GCST90001481","ebi-a-GCST90002104","ebi-a-GCST90001511")
sm<-fread(file.path(ROOT,"raw/immune_summary.csv")); setkey(sm,id)
ivs<-readRDS(file.path(ROOT,"raw/immune_ivs.rds"))
for(id in names(ivs)){
  tr<-if(id %in% sm$id) sm[id,trait] else id
  ivs[[id]][,`:=`(exposure=tr,id.exposure=id)]
}

for(gw in c("finngen_R13_K11_PERIODON_CHRON_INCLAVO.gz")){
  cat("\n=== 结局:",gw,"===\n")
  o<-suppressMessages(read_outcome_data(
    filename=file.path(ROOT,"gwas_raw",gw),sep="\t",snp_col="rsids",
    beta_col="beta",se_col="sebeta",effect_allele_col="alt",
    other_allele_col="ref",eaf_col="af_alt",pval_col="pval"))
  o<-as.data.table(o)[!is.na(beta.outcome)&!is.na(se.outcome)]
  snps<-unique(unlist(lapply(ivs[core],`[[`,"SNP")))
  os<-o[SNP %in% snps]
  cat("结局 SNP:",nrow(os),"\n")
  res<-list()
  for(id in core){
    iv<-ivs[[id]]
    if(is.null(iv)) next
    d<-tryCatch(suppressMessages(harmonise_data(iv,as.data.table(os),action=2)),error=function(e)NULL)
    if(is.null(d)||nrow(d)<3) next
    r<-tryCatch(suppressMessages(mr(d,method_list="mr_ivw")),error=function(e)NULL)
    if(!is.null(r)){r<-as.data.table(r);r[,trait:=sm[id,trait]];r[,outcome:=gw];res[[length(res)+1]]<-r}
  }
  if(length(res)){
    R<-rbindlist(res);R[,OR:=exp(b)];R[,fdr:=p.adjust(pval,method="BH")]
    print(R[,.(trait=substr(trait,1,44),nsnp,b,OR=round(OR,4),pval,fdr=round(fdr,3))])
    fwrite(R,file.path(ROOT,"output/Table13_outcome_definition.csv"))
  }
}
cat("\n完成\n")
