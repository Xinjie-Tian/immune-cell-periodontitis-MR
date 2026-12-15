## Figure S1 (instrument selection flow) - structure-corrected build
## Fix: main flow is now a single vertical spine (731 -> 612 -> 328 -> 301) with each
## exclusion box attached by a horizontal arrow, instead of six stacked boxes with no
## connectors. Numbers unchanged: 731, 119 (no P<5e-8 instrument), 612, 284 (1-2 only),
## 328 (>=3 with F>10), 27 (failed harmonisation), 301 analysed.
suppressPackageStartupMessages({library(ggplot2)})
OUT <- file.path(Sys.getenv("MR_ROOT", getwd()), "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MX0 <- 20; MX1 <- 60
RX0 <- 70; RX1 <- 99

box <- function(x0,x1,y0,y1,fill) data.frame(xmin=x0,xmax=x1,ymin=y0,ymax=y1,fill=fill)
boxes <- rbind(
  box(MX0,MX1,78,92,"#E8F0F7"), box(RX0,RX1,78,92,"#FCE8E6"),
  box(MX0,MX1,58,72,"#E8F0F7"), box(RX0,RX1,58,72,"#FCE8E6"),
  box(MX0,MX1,38,52,"#E8F0F7"), box(RX0,RX1,38,52,"#FCE8E6"),
  box(MX0,MX1,16,30,"#E6F4EA")
)
heads <- data.frame(
  x=c((MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2),
  y=c(87,87,67,67,47,47,23),
  label=c("731 immune phenotypes","Excluded: no instrument",
          "612 with at least one instrument","Excluded: 1-2 only",
          "328 with at least 3 instruments (F>10)","Excluded: failed harmonisation",
          "301 analysed")
)
subs <- data.frame(
  x=c((MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2),
  y=c(82.5,82.5,62.5,62.5,42.5,42.5,18.5),
  label=c("from the 731-phenotype panel","119 (no variant at P<5e-8)",
          "","284 (1-2 instruments only)",
          "","27",
          "")
)
vdown <- data.frame(x=(MX0+MX1)/2, y=c(78,58,38), yend=c(72,52,30))
hright <- data.frame(y=c(85,65,45), x=MX1, xend=RX0-0.5)

pS1 <- ggplot() +
  annotate("rect", xmin=boxes$xmin, xmax=boxes$xmax, ymin=boxes$ymin, ymax=boxes$ymax,
           fill=boxes$fill, colour="grey62", linewidth=0.3) +
  annotate("text", x=heads$x, y=heads$y, label=heads$label, fontface="bold", size=2.7, colour="grey8") +
  annotate("text", x=subs$x, y=subs$y, label=subs$label, size=2.4, colour="grey25") +
  annotate("segment", x=vdown$x, y=vdown$y, xend=vdown$x, yend=vdown$yend,
           linewidth=0.3, colour="grey35", arrow=arrow(length=unit(0.06,"in"), type="closed")) +
  annotate("segment", x=hright$x, y=hright$y, xend=hright$xend, yend=hright$y,
           linewidth=0.3, colour="grey35", arrow=arrow(length=unit(0.06,"in"), type="closed")) +
  annotate("text", x=50, y=98, label="Supplementary Figure S1. Instrument selection flow",
           size=3.3, colour="grey8", fontface="bold") +
  coord_cartesian(xlim=c(0,100), ylim=c(12,100), expand=FALSE) +
  theme_void() + theme(plot.margin=margin(4,4,4,4))

png(file.path(OUT,"FigureS1_instrument_flow.png"), width=7.4, height=6.8, units="in", res=300, type="cairo", bg="white")
print(pS1); dev.off()
tiff(file.path(OUT,"FigureS1_instrument_flow.tiff"), width=7.4, height=6.8, units="in", res=300, compression="lzw", bg="white")
print(pS1); dev.off()
cat("FIGS1_FIX_DONE\n")
