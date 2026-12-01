#!/usr/bin/env Rscript
# A+B 名义信号的共定位：PPH4 > 0.8 才算共享因果变异
suppressPackageStartupMessages({library(ieugwasr);library(data.table);library(coloc)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
tok<-trimws(readLines("C:/Users/HP/Desktop/keyan/opengwas_token.txt",warn=FALSE))
Sys.setenv(OPENGWAS_JWT=tok)
ROOT<-"C:/Users/HP/Desktop/keyan"
OUT<-file.path(ROOT,"output")

# 候选信号：每个结局取 p 最小的 2 个
p <- fread(file.path(OUT,"Table2_MR_IVW_all.csv"))
c <- fread(file.path(OUT,"Table2_MR_caries_IVW.csv"))
b <- fread(file.path(OUT,"Table_metabolite_mr_401_700.csv"))
b1 <- fread(file.path(OUT,"Table_metabolite_mr.csv"))
b <- rbind(b,b1)
cand <- rbind(
  p[pval<0.05, .(id=exposure_id, trait=exposure, outcome="GINGIVITIS", ofile="finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz", ncase=153769, ncontrol=346417, src="A-immune")][1:min(2,.N)],
  c[pval<0.05, .(id=exposure_id, trait=exposure, outcome="CARIES", ofile="finngen_R13_K11_CARIES_3.gz", ncase=233767, ncontrol=266419, src="A-immune")][1:min(2,.N)],
  b[pval<0.05, .(id=exposure_id, trait=trait, outcome="INCLAVO", ofile="finngen_R13_K11_PERIODON_CHRON_INCLAVO.gz", ncase=54916, ncontrol=445270, src="B-metabolite")][1:min(2,.N)]
)
cat("候选信号:",nrow(cand),"\n")
print(cand[,.(id,outcome,src,trait=substr(trait,1,28))])

cache<-list(); res<-list()
for(i in seq_len(nrow(cand))){
  x<-cand[i]
  cat("\n---",x$id,"->",x$outcome,"---\n")
  # 取 lead SNP
  th<-tryCatch(suppressMessages(tophits(x$id,pval=5e-8)),error=function(e)NULL)
  if(is.null(th)||nrow(th)==0){cat("无 tophits，跳过\n");next}
  lead<-as.character(th$rsid[which.min(th$p)])
  # 读结局文件（缓存）
  if(!x$ofile %in% names(cache)){
    cat("读取结局文件...\n")
    cache[[x$ofile]]<-fread(file.path(ROOT,"gwas_raw",x$ofile),
      select=c("#chrom","pos","rsids","beta","sebeta","af_alt","pval"))
  }
  fg<-cache[[x$ofile]]
  l<-fg[rsids==lead]
  if(nrow(l)==0){cat("lead SNP 不在结局文件，跳过\n");next}
  ch<-l[1,get("#chrom")]; ps<-l[1,pos]
  reg<-fg[get("#chrom")==ch & pos>(ps-500000) & pos<(ps+500000) & rsids!=""]
  snps<-unique(reg$rsids)
  # 均匀抽样 + lead
  if(length(snps)>300) snps<-c(lead, sample(snps[snps!=lead],299)) else snps<-unique(c(lead,snps))
  cat("区域SNP总数",nrow(reg),"用于查询",length(snps),"\n")
  d1<-tryCatch(suppressMessages(associations(x$id,variants=snps,proxies=0,assocs_per_request=64)),error=function(e)NULL)
  if(is.null(d1)||nrow(d1)<10){cat("暴露端命中不足，跳过\n");next}
  d1<-as.data.table(d1)[,.(SNP=rsid,beta.exposure=beta,se.exposure=se,
                           eaf.exposure=eaf,pval.exposure=p,N=n)]
  d2<-reg[rsids %in% d1$SNP, .(SNP=rsids,beta.outcome=beta,se.outcome=sebeta,
                              eaf.outcome=af_alt,pval.outcome=pval,pos=pos)]
  setorder(d1,SNP,pval.exposure); d1<-d1[!duplicated(SNP)]
  setorder(d2,SNP,pval.outcome); d2<-d2[!duplicated(SNP)]
  m<-merge(d1,d2,by="SNP")
  m<-m[!is.na(beta.exposure)&!is.na(se.exposure)&!is.na(eaf.exposure)&
       !is.na(beta.outcome)&!is.na(se.outcome)&!is.na(eaf.outcome)&se.exposure>0]
  if(nrow(m)<10){cat("合并后 SNP 不足，跳过\n");next}
  sx<-as.integer(sub(".*GCST","",x$id))
  d1c<-list(beta=m$beta.exposure,varbeta=m$se.exposure^2,p=m$pval.exposure,
            MAF=m$eaf.exposure,N=3656,type="quant",snp=m$SNP,pos=m$pos,chr=as.integer(ch))
  d2c<-list(beta=m$beta.outcome,varbeta=m$se.outcome^2,p=m$pval.outcome,
            MAF=m$eaf.outcome,N=x$ncase+x$ncontrol,type="cc",
            ncase=x$ncase,ncontrol=x$ncontrol,snp=m$SNP,pos=m$pos,chr=as.integer(ch))
  r<-tryCatch(coloc.abf(dataset1=d1c,dataset2=d2c),error=function(e){cat("COLOC ERR:",conditionMessage(e),"\n");NULL})
  if(is.null(r)){cat("coloc 失败\n");next}
  s<-r$summary
  cat(sprintf("SNP=%d  PPH4=%.4f  PPH3=%.4f\n",nrow(m),s["PP.H4.abf"],s["PP.H3.abf"]))
  res[[length(res)+1]]<-data.table(id=x$id,trait=x$trait,outcome=x$outcome,src=x$src,
     lead=lead,chr=ch,pos=ps,n_snp=nrow(m),
     PPH0=s["PP.H0.abf"],PPH1=s["PP.H1.abf"],PPH2=s["PP.H2.abf"],
     PPH3=s["PP.H3.abf"],PPH4=s["PP.H4.abf"])
}
if(length(res)){
  R<-rbindlist(res); setorder(R,-PPH4)
  fwrite(R,file.path(OUT,"Table_coloc.csv"))
  cat("\n==== 共定位汇总 ====\n"); print(R[,.(id,outcome,n_snp,PPH4=round(PPH4,4),PPH3=round(PPH3,4))])
  cat("\nPPH4>0.8 的个数:",sum(R$PPH4>0.8),"\n")
}
cat("完成\n")
