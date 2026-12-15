suppressPackageStartupMessages({library(httr); library(jsonlite); library(data.table)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn = -1)
ROOT <- Sys.getenv("MR_ROOT", getwd())
TOK  <- trimws(readLines(Sys.getenv("OPENGWAS_TOKEN_FILE", "opengwas_token.txt"), warn=FALSE))
H    <- add_headers(Authorization=paste("Bearer",TOK), `Content-Type`="application/json")
U    <- "https://api.opengwas.io/api/tophits"
fetch <- function(id){
  b <- toJSON(list(id=id,pval=5e-8,clump=1,r2=0.001,kb=10000), auto_unbox=TRUE)
  r <- tryCatch(POST(U,H,body=b,timeout(45)),error=function(e)NULL)
  if(is.null(r)||status_code(r)!=200) return(NULL)
  j <- tryCatch(fromJSON(content(r,"text",encoding="UTF-8")),error=function(e)NULL)
  if(is.null(j)||!is.data.frame(j)||nrow(j)==0) return(NULL)
  as.data.table(j)
}
NMIN <- as.integer(Sys.getenv("NMIN","1"))
NMAX <- as.integer(Sys.getenv("NMAX","400"))
OUTSUF <- Sys.getenv("OUTSUF","")
cat("扫描 met-a-",NMIN," .. met-a-",NMAX,"\n",sep="")
ivs<-list(); rows<-list(); t0<-Sys.time()
for(i in seq.int(NMIN,NMAX)){
  id <- paste0("met-a-",i)
  d <- fetch(id)
  if(!is.null(d)){
    d[,F:=beta^2/se^2]; d<-d[is.finite(F)&F>10]
    if(nrow(d)>=3){
      ivs[[id]]<-data.table(SNP=d$rsid,beta.exposure=d$beta,se.exposure=d$se,
        effect_allele.exposure=d$ea,other_allele.exposure=d$nea,
        eaf.exposure=d$eaf,pval.exposure=d$p,samplesize.exposure=d$n,
        id.exposure=id,exposure=d$trait[1])
    }
    rows[[length(rows)+1]]<-data.table(id=id,status="sig",trait=d$trait[1],n=d$n[1],nsnp=nrow(d),usable=nrow(d)>=3)
  }
  if(i%%50==0) cat(" ",i,"/",NMAX," 入组",length(ivs)," 用时",round(as.numeric(difftime(Sys.time(),t0,units="mins")),1),"分\n")
  Sys.sleep(0.15)
}
saveRDS(ivs,file.path(ROOT,paste0("raw/metabolite_ivs",OUTSUF,".rds")))
summ<-rbindlist(rows,fill=TRUE)
fwrite(summ,file.path(ROOT,paste0("raw/metabolite_summary",OUTSUF,".csv")))
cat("\n有显著位点的代谢物:",nrow(summ),"| 可入MR:",length(ivs),"\n")
if(length(ivs)==0){cat("无可用工具变量，课题 B 不可行\n");quit(status=0)}
suppressPackageStartupMessages(library(TwoSampleMR))
snps<-unique(unlist(lapply(ivs,`[[`,"SNP")))
cat("工具变量 SNP:",length(snps),"| 读取结局...\n")
o<-suppressMessages(read_outcome_data(
  filename=file.path(ROOT,"gwas_raw/finngen_R13_K11_PERIODON_CHRON_INCLAVO.gz"),
  snps=snps,sep="\t",snp_col="rsids",beta_col="beta",se_col="sebeta",
  effect_allele_col="alt",other_allele_col="ref",eaf_col="af_alt",pval_col="pval"))
cat("结局命中:",nrow(o),"/",length(snps),"\n")
o$id.outcome<-"K11_PERIODON_CHRON_INCLAVO";o$ncase.outcome<-54916;o$ncontrol.outcome<-445270
setDT(o)
res<-list()
for(id in names(ivs)){
  d<-suppressMessages(harmonise_data(ivs[[id]],o,action=2));d<-d[d$mr_keep,]
  if(nrow(d)<3)next
  r<-tryCatch(suppressMessages(mr(d,method_list=c("mr_ivw","mr_weighted_median"))),error=function(e)NULL)
  if(is.null(r))next
  r$exposure_id<-id;r$trait<-ivs[[id]]$exposure[1];res[[id]]<-r
}
R<-rbindlist(res);ivw<-R[method=="Inverse variance weighted"]
ivw[,pval_fdr:=p.adjust(pval,method="BH")]
ivw[,OR:=exp(b)];ivw[,lo:=exp(b-1.96*se)];ivw[,hi:=exp(b+1.96*se)]
setorder(ivw,pval)
fwrite(ivw,file.path(ROOT,paste0("output/Table_metabolite_mr",OUTSUF,".csv")))
cat("\n=== 代谢物 -> 牙周炎 ===\n")
cat("暴露数:",nrow(ivw),"| p<0.05:",ivw[pval<0.05,.N],"| 期望:",round(nrow(ivw)*0.05,1),
    "| FDR<0.05:",ivw[pval_fdr<0.05,.N],"\n")
print(ivw[1:min(12,nrow(ivw)),.(exposure_id,trait=substr(trait,1,26),nsnp,OR=round(OR,3),lo=round(lo,3),hi=round(hi,3),p=signif(pval,2),fdr=signif(pval_fdr,2))])
cat("用时:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),1),"分钟\n")
