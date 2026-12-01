#!/usr/bin/env Rscript
# 生成论文级图表：森林图 + 效应谱对比
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
OUT <- "C:/Users/HP/Desktop/keyan/output"
S <- fread(file.path(OUT,"Table_SYSTEMATIC_screen.csv"))

# 森林图：名义显著的 35 个
d <- S[nominal==TRUE]
d[, label := paste0(substr(trait,1,34), " (", id, ")")]
d[, outcome_lab := c(dental_caries="Dental caries",
                     periodontitis_gingivitis="Periodontitis (gingivitis+)",
                     periodontitis_chron="Periodontitis (chronic)")[outcome]]
p <- ggplot(d, aes(x=OR, y=reorder(label, OR), color=outcome_lab)) +
  geom_point(size=2.2) + geom_errorbarh(aes(xmin=lo,xmax=hi),height=.25) +
  geom_vline(xintercept=1,linetype="dashed",color="grey40") +
  facet_wrap(~outcome_lab, scales="free_y", ncol=1) +
  scale_color_manual(values=c("Dental caries"="#2F6BFF",
    "Periodontitis (gingivitis+)"="#0E9F6E","Periodontitis (chronic)"="#C77700")) +
  labs(x="Odds ratio (95% CI)", y=NULL, color="Outcome",
       title="Nominally significant MR associations (p<0.05; none survived FDR)") +
  theme_bw() + theme(axis.text.y=element_text(size=7), legend.position="top")
ggsave(file.path(OUT,"Fig1_forest.png"),p,width=11,height=10,dpi=300)

# 效应谱对比：同一暴露对两结局（免疫细胞）
w <- dcast(S[class=="immune"], id+trait ~ outcome, value.var="OR")
if(ncol(w)>=4){
  cc <- grep("dental",names(w),value=TRUE)[1]
  pp <- grep("gingivitis",names(w),value=TRUE)[1]
  if(!is.na(cc)&&!is.na(pp)){
    z <- w[!is.na(get(cc))&!is.na(get(pp))]
    p2 <- ggplot(z,aes(x=get(pp),y=get(cc)))+
      geom_point(alpha=.5,size=1.8)+
      geom_abline(slope=1,intercept=0,linetype="dashed",color="grey40")+
      labs(x="OR for periodontitis",y="OR for dental caries",
           title="Effect comparison across the two oral outcomes")+
      theme_bw()
    ggsave(file.path(OUT,"Fig2_effect_correlation.png"),p2,width=7,height=6,dpi=300)
  }
}
cat("图表已生成。森林图条目:",nrow(d),"\n")
