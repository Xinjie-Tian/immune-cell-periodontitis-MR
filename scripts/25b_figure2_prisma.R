## Figure 2 (PRISMA 2020) - structure-corrected build
## Fix: each right-hand exclusion box is connected to its main-flow box by a
## horizontal arrow; left-hand stage bands (Identification / Screening / Included)
## are drawn; wording aligned to PRISMA ("removed before screening").
## Numbers: 391 identified (354 databases + 37 citations), 89 duplicates,
## 302 screened, 294 excluded at title/abstract, 8 full text, 0 excluded at full text, 8 included.
suppressPackageStartupMessages({library(ggplot2)})
OUT <- file.path(Sys.getenv("MR_ROOT", getwd()), "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MX0 <- 24; MX1 <- 60      # main column
RX0 <- 70; RX1 <- 99      # right (exclusion) column
LX0 <- 2;  LX1 <- 20      # left stage band

box <- function(x0,x1,y0,y1,fill="#FFFFFF") data.frame(xmin=x0,xmax=x1,ymin=y0,ymax=y1,fill=fill)
boxes <- rbind(
  box(MX0,MX1,80,92,"#E8F0F7"), box(RX0,RX1,80,92,"#FFF4E0"),   # identified / removed before screening
  box(MX0,MX1,64,76,"#E8F0F7"), box(RX0,RX1,64,76,"#FFF4E0"),   # screened / excluded
  box(MX0,MX1,48,60,"#E8F0F7"), box(RX0,RX1,48,60,"#FFF4E0"),   # full-text / excluded at full text
  box(MX0,MX1,30,42,"#E6F4EA")                                  # included
)

heads <- data.frame(
  x=c((MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2),
  y=c(88.6,88.6,72.6,72.6,56.6,56.6,38.6),
  label=c("Records identified","Removed before screening",
          "Records screened","Records excluded",
          "Full-text assessed","Excluded at full text",
          "Studies included")
)
subs <- data.frame(
  x=c((MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2,(RX0+RX1)/2,(MX0+MX1)/2),
  y=c(83.6,83.4,68.0,68.0,52.0,52.0,34.0),
  label=c("Databases 354 + citations 37\nTotal 391",
          "Duplicates 89",
          "302","At title/abstract 294",
          "8","0",
          "8")
)
stages <- data.frame(ymin=c(80,64,30), ymax=c(92,76,42),
  lab=c("Identification","Screening","Included"))

vdown <- data.frame(x=(MX0+MX1)/2, y=c(80,64,48), yend=c(76,60,42))
hright <- data.frame(y=c(86,70,54), x=MX1, xend=RX0-0.5)

p2 <- ggplot() +
  annotate("rect", xmin=LX0, xmax=LX1, ymin=stages$ymin, ymax=stages$ymax, fill="grey93", colour=NA) +
  annotate("text", x=(LX0+LX1)/2, y=(stages$ymin+stages$ymax)/2, label=stages$lab,
           angle=90, size=2.9, colour="grey15") +
  annotate("rect", xmin=boxes$xmin, xmax=boxes$xmax, ymin=boxes$ymin, ymax=boxes$ymax,
           fill=boxes$fill, colour="grey62", linewidth=0.3) +
  annotate("text", x=heads$x, y=heads$y, label=heads$label, fontface="bold", size=2.75, colour="grey8") +
  annotate("text", x=subs$x, y=subs$y, label=subs$label, size=2.45, colour="grey25", lineheight=0.95) +
  annotate("segment", x=vdown$x, y=vdown$y, xend=vdown$x, yend=vdown$yend,
           linewidth=0.3, colour="grey35", arrow=arrow(length=unit(0.06,"in"), type="closed")) +
  annotate("segment", x=hright$x, y=hright$y, xend=hright$xend, yend=hright$y,
           linewidth=0.3, colour="grey35", arrow=arrow(length=unit(0.06,"in"), type="closed")) +
  annotate("text", x=50, y=99, label="Figure 2. PRISMA 2020 flow diagram", size=3.4, colour="grey8", fontface="bold") +
  coord_cartesian(xlim=c(0,100), ylim=c(26,101), expand=FALSE) +
  theme_void() + theme(plot.margin=margin(4,4,4,4))

png(file.path(OUT,"Figure2_PRISMA.png"), width=7.4, height=6.6, units="in", res=300, type="cairo", bg="white")
print(p2); dev.off()
tiff(file.path(OUT,"Figure2_PRISMA.tiff"), width=7.4, height=6.6, units="in", res=300, compression="lzw", bg="white")
print(p2); dev.off()
cat("FIG2_FIX_DONE\n")
