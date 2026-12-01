suppressPackageStartupMessages({library(data.table); library(haven); library(survey)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
source("03_perio_grade.R")
ROOT <- "C:/Users/HP/Desktop/keyan/nhanes/data"
readx <- function(cyc, code){
  p <- file.path(ROOT,"xpt",sprintf("%s_%s.XPT",code,cyc))
  if(!file.exists(p)||file.info(p)$size<2000) return(NULL)
  d <- as.data.table(read_xpt(p)); d[, CYCLE := if(cyc=="F") 0L else 1L]; d
}
stackx <- function(code){a<-readx("F",code);b<-readx("G",code);if(is.null(a)||is.null(b))return(NULL);rbindlist(list(a,b),use.names=TRUE,fill=TRUE)}
cat("\n===== 课题 D 信号预跑 =====\n")
thy<-stackx("THYROD"); pax<-stackx("OHXPER"); demo<-stackx("DEMO")
omp<-fread(file.path(ROOT,"omp/dada2rb-genus-relative.txt"),check.names=FALSE)
tax<-fread(file.path(ROOT,"omp/dada2rb-taxonomy-annotate.txt")); setnames(tax,c("Name","Taxonomy"))
fc<-tax[grepl("Fusobacterium",Taxonomy,ignore.case=TRUE),Name][1]
omp<-omp[,.(SEQN,fuso=get(fc))]
dat<-copy(thy)
for(x in list(pax,demo,omp)){ if(is.null(x))next; cn<-setdiff(names(x),"CYCLE"); dat<-merge(dat,x[,cn,with=FALSE],by="SEQN",all.x=TRUE) }
dat<-dat[RIDAGEYR>=30&RIDAGEYR<=69]
res<-grade_periodontitis(dat,verbose=FALSE); dat[,perio:=res$perio_stage]
dat<-dat[!is.na(LBXTPO)&!is.na(LBXATG)&!is.na(perio)]
dat[,ait:=as.integer(LBXTPO>=9|LBXATG>=4)]
dat[,female:=as.integer(RIAGENDR==2)]
cat("n =",nrow(dat),"| AIT阳性:",sum(dat$ait),sprintf("(%.1f%%)\n",mean(dat$ait)*100))
print(table(dat$perio,dat$ait))
cat("\n权重: WTSA2YR/2 (甲状腺亚样本)\n")
dat[,wt:=WTSA2YR/2]
dat[,strata_g:=as.integer(SDMVSTRA)+100L*CYCLE]
dat[,psu_g:=as.integer(SDMVPSU)+1000L*strata_g]
des<-svydesign(id=~psu_g,strata=~strata_g,weights=~wt,nest=TRUE,data=dat)
cat("\n牙周炎严重程度 -> AIT (加权logistic)\n")
f<-svyglm(ait~perio+RIDAGEYR+female,design=des,family=quasibinomial())
s<-summary(f)$coefficients
for(r in grep("perio",rownames(s),value=TRUE)){
  cat(sprintf("  %-18s OR %.2f (%.2f-%.2f) p=%.3f\n",r,exp(s[r,1]),exp(s[r,1]-1.96*s[r,2]),exp(s[r,1]+1.96*s[r,2]),s[r,4]))
}
cat("\n计算功效: AIT事件",sum(dat$ait),"=> EPV≈",round(sum(dat$ait)/20,1),"(按20参数)\n")
cat("===== 结束 =====\n")
