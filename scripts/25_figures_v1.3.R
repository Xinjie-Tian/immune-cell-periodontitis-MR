## 25_figures_v1.3.R
## Regenerate Figure 2 (PRISMA) and Figure S1 (instrument flow) for package v1.3.
## Writes to an ASCII temp directory, then copy the four files into figures/.
suppressPackageStartupMessages({library(ggplot2); library(grid)})
OUT <- "C:/Users/HP/AppData/Local/Temp/figs_v13"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

save_plot <- function(file, plot, w, h) {
  png(file.path(OUT, paste0(file, ".png")), width = w, height = h,
      units = "in", res = 300, type = "cairo", bg = "white")
  print(plot)
  dev.off()
  tiff(file.path(OUT, paste0(file, ".tiff")), width = w, height = h,
       units = "in", res = 300, compression = "lzw", bg = "white")
  print(plot)
  dev.off()
}

## Figure 2: PRISMA 2020 (v1.3 numbers)
fig2 <- ggplot() +
  annotate("rect", xmin=0, xmax=1, ymin=0, ymax=1, fill="white", colour=NA) +
  annotate("rect", xmin=.04, xmax=.48, ymin=.72, ymax=.90, fill="#E8F0F7", colour="grey55") +
  annotate("text", x=.26, y=.84, label="Records identified", fontface="bold", size=4) +
  annotate("text", x=.26, y=.78, label="Database search 630\nCitation tracking 37\nTotal 667", size=3.1) +
  annotate("rect", xmin=.55, xmax=.96, ymin=.72, ymax=.90, fill="#E8F0F7", colour="grey55") +
  annotate("text", x=.755, y=.84, label="Duplicates removed", fontface="bold", size=4) +
  annotate("text", x=.755, y=.78, label="365", size=3.1) +
  annotate("rect", xmin=.04, xmax=.48, ymin=.52, ymax=.67, fill="#FFF4E0", colour="grey55") +
  annotate("text", x=.26, y=.62, label="Records screened", fontface="bold", size=4) +
  annotate("text", x=.26, y=.56, label="302", size=3.1) +
  annotate("rect", xmin=.55, xmax=.96, ymin=.52, ymax=.67, fill="#FFF4E0", colour="grey55") +
  annotate("text", x=.755, y=.62, label="Excluded at title/abstract", fontface="bold", size=3.6) +
  annotate("text", x=.755, y=.56, label="294", size=3.1) +
  annotate("rect", xmin=.04, xmax=.48, ymin=.32, ymax=.47, fill="#FFF4E0", colour="grey55") +
  annotate("text", x=.26, y=.42, label="Full-text assessed", fontface="bold", size=4) +
  annotate("text", x=.26, y=.36, label="8", size=3.1) +
  annotate("rect", xmin=.55, xmax=.96, ymin=.32, ymax=.47, fill="#FFF4E0", colour="grey55") +
  annotate("text", x=.755, y=.42, label="Excluded at full text", fontface="bold", size=3.6) +
  annotate("text", x=.755, y=.36, label="0", size=3.1) +
  annotate("rect", xmin=.04, xmax=.48, ymin=.10, ymax=.26, fill="#E6F4EA", colour="grey55") +
  annotate("text", x=.26, y=.20, label="Studies included", fontface="bold", size=4) +
  annotate("text", x=.26, y=.14, label="8", size=3.1) +
  annotate("segment", x=.26, xend=.26, y=c(.72,.52,.32), yend=c(.67,.47,.26),
           arrow=arrow(length=unit(.02,"in")), colour="grey45") +
  annotate("text", x=.5, y=.97, label="Figure 2. PRISMA 2020 flow diagram (v1.3)", size=4.5, fontface="bold") +
  coord_cartesian(xlim=c(0,1), ylim=c(0,1), expand=FALSE) + theme_void()
save_plot("Figure2_PRISMA_v4", fig2, 7.4, 7.6)

## Figure S1: instrument selection flow (v1.3 numbers)
flow <- data.frame(y=c(9,7.5,6,4.5,3,1.5),
  label=c("731 immune phenotypes","119 excluded: no P<5e-8 instrument","612 with at least one instrument",
          "284 excluded: 1-2 instruments only","328 eligible: at least 3 independent instruments with F>10",
          "301 analysed: 27 failed harmonisation"),
  fill=c("#E8F0F7","#FCE8E6","#E8F0F7","#FCE8E6","#E6F4EA","#F3E8FD"))
figs1 <- ggplot() +
  geom_rect(data=flow, aes(xmin=.10, xmax=.90, ymin=y-.55, ymax=y+.55, fill=fill),
            colour="grey55", linewidth=.3, inherit.aes=FALSE) +
  geom_text(data=flow, aes(x=.5, y=y, label=label), size=3.3, fontface="bold", inherit.aes=FALSE) +
  scale_fill_identity() +
  coord_cartesian(xlim=c(0,1), ylim=c(.5,10), expand=FALSE) + theme_void() +
  labs(title="Supplementary Figure S1. Instrument selection flow (v1.3)") +
  theme(plot.title=element_text(size=11, hjust=.5, face="bold"))
save_plot("FigureS1_instrument_flow_v4", figs1, 7.4, 8.2)

cat("FIGURES_V13_DONE\n")
