suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119; H <- 142

ax <- fread(file.path(data_dir,"endocrine_axis_summary.tsv"))[order(order)]
d <- data.frame(label=ax$label, OR=ax$OR, lo=ax$OR_lo, hi=ax$OR_hi, sig=ax$sig, stringsAsFactors=FALSE)
y <- c(118 - (0:9)*7.2, 39.5, 31.5)
d$y <- y
d$label[d$label=="Hypopituitarism"] <- "Hypopituitarism*"
d$label <- gsub(" \\(index\\)", "", d$label)

x0 <- 57; x1 <- 85; lmin <- log10(0.85); lmax <- log10(3.6)
X <- function(v) x0 + (log10(v)-lmin)/(lmax-lmin)*(x1-x0)

p <- ggplot() + coord_fixed(xlim=c(0,W), ylim=c(0,H), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0))
p <- p + annotate("segment", x=X(1), xend=X(1), y=23, yend=121, linetype=2, colour=pal["grey"], linewidth=0.3)
p <- p + annotate("segment", x=x0, xend=x1, y=23, yend=23, linewidth=0.25, colour=pal["ink"])
for (t in c(1.0,1.5,2.0,3.0)) {
  p <- p + annotate("segment", x=X(t), xend=X(t), y=23, yend=24.2, linewidth=0.25, colour=pal["ink"]) +
    annotate("text", x=X(t), y=21.0, label=format(t, nsmall=1), size=fs(8.5), colour=pal["ink"], family=FONT, hjust=0.5, vjust=1)
}
p <- p + annotate("text", x=(x0+x1)/2, y=13.0, label="OR per rs76895963-G allele (log scale)", size=fs(9), colour=pal["ink"], family=FONT)

for (i in seq_len(nrow(d))) {
  r <- d[i,]; colr <- if (r$sig) pal["accent"] else pal["grey"]
  p <- p + annotate("segment", x=X(1), xend=X(r$OR), y=r$y, yend=r$y, colour=colr, linewidth=0.25, alpha=0.55) +
    annotate("segment", x=X(r$lo), xend=X(r$hi), y=r$y, yend=r$y, colour=colr, linewidth=0.4) +
    annotate("segment", x=X(r$lo), xend=X(r$lo), y=r$y-0.8, yend=r$y+0.8, colour=colr, linewidth=0.3) +
    annotate("segment", x=X(r$hi), xend=X(r$hi), y=r$y-0.8, yend=r$y+0.8, colour=colr, linewidth=0.3)
  if (i==4) {
    p <- p + annotate("point", x=X(r$OR), y=r$y, shape=23, size=2.1, fill=pal["accent"], colour=pal["ink"], stroke=0.3)
  } else if (r$sig) {
    p <- p + annotate("point", x=X(r$OR), y=r$y, shape=16, size=1.9, colour=pal["accent"])
  } else {
    p <- p + annotate("point", x=X(r$OR), y=r$y, shape=21, size=1.9, fill="white", colour=pal["ink_grey"], stroke=0.6)
  }
  p <- p + annotate("text", x=10.5, y=r$y, label=r$label, hjust=0, vjust=0.5, size=fs(8.5), family=FONT, colour=pal["ink"],
                    fontface=ifelse(i==4,"bold","plain")) +
    annotate("text", x=88.5, y=r$y, label=sprintf("%.2f (%.2f-%.2f)", r$OR, r$lo, r$hi), hjust=0, vjust=0.5,
             size=fs(8.5), family=FONT, colour=pal["ink"], fontface=ifelse(i==4,"bold","plain"))
}
p <- p + annotate("text", x=11.5, y=129.5, label="Tumour / hormone excess", hjust=0, vjust=0.5, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=10.5, y=47.5, label="Hypofunction (imprecise)", hjust=0, vjust=0.5, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=88.5, y=129.5, label="OR (95% CI)", hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("segment", x=9, xend=117, y=124.5, yend=124.5, colour=pal["grey_tint"], linewidth=0.3)

p <- add_icon(p, "pituitary_g", 6.2, 129.5, 4.6, col=pal["primary"])
p <- add_icon(p, "parathyroid_g", 5.2, 71.2, 4.6, col=pal["primary"])
p <- add_icon(p, "bone_g", 5.2, 60.4, 4.6, col=pal["primary"])
p <- add_icon(p, "balance_g", 5.2, 35.5, 4.6, col=pal["primary"])
save_hg(p, "Fig3", W, H)
