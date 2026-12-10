#!/usr/bin/env Rscript
# 12_coloc_top.R  (v2.3)
# Full-region colocalisation: one region query per signal, no random SNP sampling.
# Lead SNPs come from the cached instruments; observed per-SNP exposure N is used.
#
# Sampling rule: the initial analysis examined the two nominal signals with the
# smallest IVW P values in each of the three analyses (six signals). Because MR
# significance does not rank evidence for a shared causal variant, all remaining
# signals with P < 0.01 were then examined, adding three caries signals and
# giving nine signals in total.
# The script fails explicitly unless all nine planned signals produce a result.
suppressPackageStartupMessages({library(ieugwasr);library(data.table);library(coloc)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=1)
tok<-trimws(readLines(Sys.getenv("OPENGWAS_TOKEN_FILE", "opengwas_token.txt"),warn=FALSE))
Sys.setenv(OPENGWAS_JWT=tok)
ROOT<-Sys.getenv("MR_ROOT", getwd())
IN<-file.path(ROOT,"output")
OUT<-Sys.getenv("COLOC_OUT_DIR",IN)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

p<-fread(file.path(IN,"Table2_MR_IVW_all.csv"))
c<-fread(file.path(IN,"Table2_MR_caries_IVW.csv"))
b<-rbind(fread(file.path(IN,"Table_metabolite_mr_401_700.csv")),
         fread(file.path(IN,"Table_metabolite_mr.csv")))
pick_sig<-function(x,src,outcome,ofile,ncase,ncontrol,id_col,trait_col){
  z<-copy(x[pval<0.05])
  if(!nrow(z)) return(NULL)
  setorder(z,pval)
  keep<-z$pval<0.01
  if(sum(keep)<2) keep[seq_len(min(2,.N))]<-TRUE
  z<-z[keep]
  data.table(id=z[[id_col]],trait=z[[trait_col]],outcome=outcome,
             ofile=ofile,ncase=ncase,ncontrol=ncontrol,src=src)
}
cand<-rbindlist(list(
  pick_sig(p,"A-immune","GINGIVITIS","finngen_R13_K11_GINGIVITIS_PERIODONTAL.gz",153769,346417,"exposure_id","exposure"),
  pick_sig(c,"A-immune","CARIES","finngen_R13_K11_CARIES_3.gz",233767,266419,"exposure_id","exposure"),
  pick_sig(b,"B-metabolite","INCLAVO","finngen_R13_K11_PERIODON_CHRON_INCLAVO.gz",54916,445270,"exposure_id","trait")
),use.names=TRUE)
cat("候选信号:",nrow(cand),"\n")
print(cand[,.(id,outcome,src,trait=substr(trait,1,45))])
if(nrow(cand)!=9) stop("预期9个候选信号，请检查输入表")

ivs<-c(readRDS(file.path(ROOT,"raw/immune_ivs.rds")),
       readRDS(file.path(ROOT,"raw/metabolite_ivs.rds")),
       readRDS(file.path(ROOT,"raw/metabolite_ivs_401_700.rds")))
cache<-list();res<-list()
for(i in seq_len(nrow(cand))){
  x<-cand[i]
  cat("\n---",i,"/",nrow(cand),":",x$id,"->",x$outcome,"---\n")
  iv<-as.data.table(ivs[[x$id]])
  if(is.null(iv)||nrow(iv)==0) stop("缓存工具变量缺失: ",x$id)
  lead<-as.character(iv$SNP[which.min(iv$pval.exposure)])
  if(!x$ofile %in% names(cache)){
    cat("读取结局文件...\n")
    cache[[x$ofile]]<-fread(file.path(ROOT,"gwas_raw",x$ofile),
      select=c("#chrom","pos","rsids","alt","ref","beta","sebeta","af_alt","pval"))
  }
  fg<-cache[[x$ofile]]
  if(!any(fg$rsids==lead)) stop("lead SNP 不在结局文件: ",x$id," ",lead)
  lead_d<-tryCatch(
    suppressMessages(associations(variants=lead,id=x$id,proxies=0)),
    error=function(e)stop("OpenGWAS lead-SNP 查询失败 ",x$id,": ",conditionMessage(e),call.=FALSE)
  )
  lead_d<-as.data.table(lead_d)
  if(nrow(lead_d)==0) stop("OpenGWAS 未返回 lead SNP: ",x$id," ",lead)
  ch<-as.integer(lead_d$chr[1]);ps<-as.integer(lead_d$position[1])
  if(is.na(ch)||is.na(ps)) stop("lead SNP 坐标缺失: ",x$id," ",lead)
  lo_pos<-max(0L,ps-500000L);hi_pos<-ps+500000L
  query_region<-paste0(ch,":",lo_pos,"-",hi_pos)
  cat("lead:",lead,"；暴露坐标区域:",query_region,"\n")

  info<-tryCatch(suppressMessages(gwasinfo(x$id)),error=function(e)NULL)
  n_meta<-NA_real_
  if(!is.null(info)&&"sample_size" %in% names(info)) n_meta<-as.numeric(info$sample_size[1])
  d1<-tryCatch(
    suppressMessages(associations(variants=query_region,id=x$id,proxies=0)),
    error=function(e)stop("OpenGWAS 区域查询失败 ",x$id,": ",conditionMessage(e),call.=FALSE)
  )
  d1<-as.data.table(d1)
  cat("暴露区域记录:",nrow(d1),"；唯一SNP:",uniqueN(d1$rsid),"\n")
  if(nrow(d1)<10) stop("暴露端区域记录不足: ",x$id)
  reg<-fg[rsids %in% unique(d1$rsid) & rsids!=""]
  cat("结局按rsID可匹配SNP:",uniqueN(reg$rsids),"\n")
  if(!"n" %in% names(d1)) d1[,n:=NA_real_]
  cached_n<-as.numeric(iv$samplesize.exposure[match(d1$rsid,iv$SNP)])
  d1[,N:=as.numeric(n)]
  d1[,N:=fifelse(is.na(N),cached_n,N)]
  d1[,N:=fifelse(is.na(N)&!is.na(n_meta),n_meta,N)]
  d1<-d1[,.(SNP=rsid,beta.exposure=beta,se.exposure=se,
            ea.exposure=ea,nea.exposure=nea,eaf.exposure=eaf,
            pval.exposure=p,N=N,pos=as.integer(position))]
  d2<-reg[,.(SNP=rsids,beta.outcome=beta,se.outcome=sebeta,
             ea.outcome=alt,nea.outcome=ref,eaf.outcome=af_alt,pval.outcome=pval)]
  setorder(d1,SNP,pval.exposure);d1<-d1[!duplicated(SNP)]
  setorder(d2,SNP,pval.outcome);d2<-d2[!duplicated(SNP)]
  m0<-merge(d1,d2,by="SNP")
  same<-!is.na(m0$ea.exposure)&!is.na(m0$nea.exposure)&
        m0$ea.exposure==m0$ea.outcome&m0$nea.exposure==m0$nea.outcome
  swapped<-!is.na(m0$ea.exposure)&!is.na(m0$nea.exposure)&
           m0$ea.exposure==m0$nea.outcome&m0$nea.exposure==m0$ea.outcome
  m0[,alignment:="drop"];m0[same,alignment:="same"];m0[swapped,alignment:="swapped"]
  m0<-m0[alignment %in% c("same","swapped")]
  n_flipped<-sum(m0$alignment=="swapped")
  m0[alignment=="swapped",beta.outcome:=-beta.outcome]
  pal<-(m0$ea.exposure=="A"&m0$nea.exposure=="T")|
       (m0$ea.exposure=="T"&m0$nea.exposure=="A")|
       (m0$ea.exposure=="C"&m0$nea.exposure=="G")|
       (m0$ea.exposure=="G"&m0$nea.exposure=="C")
  pal[is.na(pal)]<-FALSE
  n_palindromic_dropped<-sum(pal)
  m0<-m0[!pal]
  m<-m0[!is.na(beta.exposure)&!is.na(se.exposure)&!is.na(eaf.exposure)&
       !is.na(beta.outcome)&!is.na(se.outcome)&!is.na(eaf.outcome)&
       !is.na(N)&N>0&se.exposure>0&se.outcome>0&
       eaf.exposure>0&eaf.exposure<1&eaf.outcome>0&eaf.outcome<1]
  if(nrow(m)<10) stop("等位基因协调和质控后有效 SNP 或真实样本量不足: ",x$id)
  cat("等位基因同向:",sum(m0$alignment=="same"),"；结局beta翻转:",n_flipped,
      "；回文SNP剔除:",n_palindromic_dropped,"\n")
  cat("最终匹配SNP:",nrow(m),"；暴露N min/median/max:",
      min(m$N),median(m$N),max(m$N),"\n")

  d1c<-list(beta=m$beta.exposure,varbeta=m$se.exposure^2,p=m$pval.exposure,
            MAF=pmin(m$eaf.exposure,1-m$eaf.exposure),N=m$N,type="quant",
            snp=m$SNP,pos=m$pos,chr=ch)
  d2c<-list(beta=m$beta.outcome,varbeta=m$se.outcome^2,p=m$pval.outcome,
            MAF=pmin(m$eaf.outcome,1-m$eaf.outcome),N=x$ncase+x$ncontrol,type="cc",
            ncase=x$ncase,ncontrol=x$ncontrol,snp=m$SNP,pos=m$pos,chr=ch)
  r<-coloc.abf(dataset1=d1c,dataset2=d2c)
  s<-r$summary
  cat(sprintf("SNP=%d  PPH4=%.6f  PPH3=%.6f\n",nrow(m),s["PP.H4.abf"],s["PP.H3.abf"]))
  res[[length(res)+1]]<-data.table(id=x$id,trait=x$trait,outcome=x$outcome,src=x$src,
    lead=lead,chr=ch,pos=ps,query_region=query_region,
    regional_outcome_snps=uniqueN(reg$rsids),exposure_region_rows=nrow(d1),n_snp=nrow(m),
    n_flipped=n_flipped,n_palindromic_dropped=n_palindromic_dropped,
    exposure_N_min=min(m$N),exposure_N_median=median(m$N),exposure_N_max=max(m$N),
    PPH0=s["PP.H0.abf"],PPH1=s["PP.H1.abf"],PPH2=s["PP.H2.abf"],
    PPH3=s["PP.H3.abf"],PPH4=s["PP.H4.abf"])
}
if(length(res)!=9) stop("仅完成 ",length(res),"/9 个共定位分析；不输出部分结果")
R<-rbindlist(res);setorder(R,-PPH4)
fwrite(R,file.path(OUT,"Table_coloc_v2_3.csv"))
cat("\n==== 共定位汇总 v2.3：9/9 完成 ====\n")
print(R[,.(id,outcome,n_snp,exposure_N_min,exposure_N_median,exposure_N_max,
           PPH4=round(PPH4,6),PPH3=round(PPH3,6))])
cat("\nPPH4>0.8 的个数:",sum(R$PPH4>0.8),"\n")
cat("输出:",file.path(OUT,"Table_coloc_v2_3.csv"),"\n")
