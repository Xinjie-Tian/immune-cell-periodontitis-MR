## Figure 1 (forest plot) - structure-corrected build v2
## Fix: forest panel uses a data-driven x range (0.90-1.16); the OR (95% CI) text
## column is a SEPARATE right-hand panel assembled with cowplot, so it never
## occupies or compresses the plotting area of the forest itself.
suppressPackageStartupMessages({library(ggplot2); library(cowplot)})
OUT <- file.path(Sys.getenv("MR_ROOT", getwd()), "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

ph <- c("CD39+ activated CD4 Treg","CD39+ resting CD4 Treg",
        "CD39 on CD39+ secreting CD4 Treg","CD39 on CD39+ CD4+ T",
        "CD25++ CD45RA- CD4 non-Treg","CD11c on myeloid DC")
pub <- data.frame(est=c(0.960,0.950,0.960,0.960,1.070,1.090),
                  lo =c(0.940,0.920,0.930,0.940,1.000,1.020),
                  hi =c(0.990,0.980,0.990,0.990,1.130,1.150))
pre <- data.frame(est=c(0.999,1.003,0.998,0.998,0.999,0.987),
                  lo =c(0.987,0.993,0.988,0.988,0.977,0.963),
                  hi =c(1.012,1.012,1.009,1.008,1.021,1.011))
n <- length(ph); ycen <- rev(seq_len(n))

d1 <- data.frame(phenotype=ph, group="Published", est=pub$est, lo=pub$lo, hi=pub$hi, y=ycen+0.21)
d2 <- data.frame(phenotype=ph, group="Present study", est=pre$est, lo=pre$lo, hi=pre$hi, y=ycen-0.21)
dd <- rbind(d1,d2)
dd$group <- factor(dd$group, levels=c("Published","Present study"))
dd$lab <- sprintf("%.3f (%.3f\u2013%.3f)", dd$est, dd$lo, dd$hi)

## --- left: forest panel (data range only) ---
pforest <- ggplot(dd) +
  geom_vline(xintercept=1, linetype="dashed", colour="grey45", linewidth=0.35) +
  geom_segment(aes(x=lo, xend=hi, y=y, yend=y, colour=group), linewidth=0.5) +
  geom_point(aes(x=est, y=y, colour=group, shape=group), size=2.0) +
  scale_colour_manual(values=c("Published"="#B85450","Present study"="#2F6B8A"), name=NULL) +
  scale_shape_manual(values=c("Published"=16,"Present study"=15), name=NULL) +
  scale_x_continuous(limits=c(0.90,1.16), breaks=seq(0.90,1.15,0.05), expand=c(0,0)) +
  scale_y_continuous(breaks=ycen, labels=ph, expand=expansion(add=0.55)) +
  labs(x="Odds ratio (95% confidence interval)", y=NULL) +
  theme_classic(base_size=9) +
  theme(axis.line.y=element_blank(), axis.ticks.y=element_blank(),
        axis.text.y=element_text(size=8.1, colour="grey10", hjust=1),
        axis.text.x=element_text(size=8, colour="grey25"),
        axis.title.x=element_text(size=9),
        legend.position="top", legend.justification="left",
        legend.key.size=unit(0.35,"cm"), legend.text=element_text(size=8.2),
        plot.margin=margin(24,2,6,6))

## --- right: text column panel (same y scale) ---
ptxt <- ggplot(dd) +
  geom_text(aes(x=0, y=y, label=lab, colour=group), hjust=0, size=2.5, show.legend=FALSE) +
  scale_colour_manual(values=c("Published"="#B85450","Present study"="#2F6B8A"), name=NULL) +
  scale_x_continuous(limits=c(0,1), expand=c(0,0)) +
  scale_y_continuous(limits=c(min(ycen)-0.55, max(ycen)+0.55), expand=c(0,0)) +
  labs(x=NULL, y=NULL, title="OR (95% CI)") +
  theme_void(base_size=9) +
  theme(plot.title=element_text(size=8, hjust=0, face="bold", margin=margin(b=4)),
        plot.margin=margin(24,6,6,2))

## --- assemble: forest (wide) + text (narrow), aligned by y ---
p1 <- plot_grid(pforest, ptxt, nrow=1, rel_widths=c(4.2,1.55), align="h", axis="tb")
p1 <- ggdraw(p1) +
  draw_label("Figure 1. Published and re-analysed effects for the six re-analysable phenotypes",
             x=0.02, y=0.995, hjust=0, vjust=1, size=9.4) +
  draw_label("upper row published, lower row present study",
             x=0.02, y=0.962, hjust=0, vjust=1, size=7.2, colour="grey35")

png(file.path(OUT,"Figure1_forest.png"), width=10.6, height=7.2, units="in", res=300, type="cairo", bg="white")
print(p1); dev.off()
tiff(file.path(OUT,"Figure1_forest.tiff"), width=10.6, height=7.2, units="in", res=300, compression="lzw", bg="white")
print(p1); dev.off()
cat("FIG1_FIX_DONE\n")
