#!/usr/bin/env Rscript
# 可复现性核验：重算关键数字 + 文件完整性 + MD5
suppressPackageStartupMessages({library(data.table);library(digest)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
options(warn=-1)
ROOT<-"C:/Users/HP/Desktop/keyan"; OUT<-file.path(ROOT,"output")
cat("\n========== 可复现性核验 ==========\n")
cat("核验时间:",format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"\n")

# 1 重算 FDR 与名义显著数（独立于原脚本）
cat("\n[1] 重算 FDR（从原始 p 值独立计算）\n")
chk <- function(f, label){
  if(!file.exists(file.path(OUT,f))){cat("  缺文件:",f,"\n");return(NULL)}
  d<-fread(file.path(OUT,f))
  d<-as.data.table(d)
  if(!"pval" %in% names(d)) return(NULL)
  ivw<-d[method=="Inverse variance weighted"]
  if(!nrow(ivw)) ivw<-d
  ivw[,fdr:=p.adjust(pval,method="BH")]
  cat(sprintf("  %-28s 检验=%-4d 名义=%-3d FDR<0.05=%-2d 最小FDR=%.3f\n",
      label,nrow(ivw),sum(ivw$pval<0.05),sum(ivw$fdr<0.05),min(ivw$fdr)))
  invisible(ivw)
}
a1<-chk("Table2_MR_IVW_all.csv","A 牙周炎(免疫)")
a2<-chk("Table2_MR_caries_IVW.csv","A 龋病(免疫)")
b1<-chk("Table_metabolite_mr.csv","B 牙周炎(代谢,1-400)")
b2<-chk("Table_metabolite_mr_401_700.csv","B 牙周炎(代谢,401-700)")

# 2 总表核对
cat("\n[2] 合并总表核对\n")
S<-fread(file.path(OUT,"Table_SYSTEMATIC_screen.csv"))
cat("  总检验数:",nrow(S)," 名义显著:",sum(S$nominal)," FDR显著:",sum(S$sig),
    " 最小FDR:",round(min(S$fdr_global),3),"\n")
S2<-S[,.(n=.N,nom=sum(nominal),sig=sum(sig)),by=outcome]
print(S2)

# 3 共定位与复制
cat("\n[3] 共定位与复制\n")
if(file.exists(file.path(OUT,"Table_coloc.csv"))){
  C<-fread(file.path(OUT,"Table_coloc.csv"))
  cat("  共定位信号:",nrow(C),"| PPH4最大:",round(max(C$PPH4),3),
      "| PPH4>0.8:",sum(C$PPH4>0.8),"\n")
}
if(file.exists(file.path(OUT,"Table7_replication.csv"))){
  Rp<-fread(file.path(OUT,"Table7_replication.csv"))
  cat("  复制信号:",nrow(Rp),"| p<0.05:",sum(Rp$pval<0.05),
      "| 最小p:",round(min(Rp$pval),4),"| 方向一致:",sum(Rp$same_dir),"/",nrow(Rp),"\n")
}

# 4 工具变量缓存
cat("\n[4] 工具变量缓存\n")
iv<-readRDS(file.path(ROOT,"raw/immune_ivs.rds"))
cat("  免疫表型可入组:",length(iv),"（预期 328）\n")
sm<-fread(file.path(ROOT,"raw/immune_summary.csv"))
cat("  扫描总数:",nrow(sm),"| 有信号:",sm[status=="sig",.N],"| 无信号:",sm[status=="no_sig",.N],"\n")

# 5 原始数据 MD5（前 8 位，供溯源表）
cat("\n[5] 原始数据指纹（MD5 前 16 位）\n")
fs <- c(list.files(file.path(ROOT,"gwas_raw"),pattern="[.]gz$",full.names=TRUE),
        file.path(ROOT,"nhanes/data/omp/dada2rb-genus-relative.txt"),
        file.path(ROOT,"nhanes/data/xpt/OHXPER_F.XPT"),
        file.path(ROOT,"nhanes/data/mortality/NHANES_2009_2010_MORT_2019_PUBLIC.dat"))
md5tab <- data.table()
for(f in fs){
  if(!file.exists(f)) next
  md5tab <- rbind(md5tab, data.table(
    file=basename(f),
    MB=round(file.size(f)/1024^2,1),
    md5=substr(digest(f,algo="md5",file=TRUE,serialize=FALSE),1,16)))
}
fwrite(md5tab,file.path(OUT,"Table0_data_fingerprints.csv"))
print(md5tab)

cat("\n核验完成。指纹表已写 Table0_data_fingerprints.csv\n")
