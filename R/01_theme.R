suppressPackageStartupMessages(library(ggplot2))
FONT <- "Helvetica"
theme_hg <- function(base_size=9.5) {
  theme_classic(base_size=base_size, base_family=FONT) +
    theme(axis.text=element_text(size=9, colour=pal["ink"], family=FONT),
          axis.title=element_text(size=9.5, colour=pal["ink"], family=FONT),
          axis.line=element_line(linewidth=0.25, colour=pal["ink"]),
          axis.ticks=element_line(linewidth=0.25, colour=pal["ink"]),
          axis.ticks.length=unit(1.8,"mm"),
          legend.position="none", plot.title=element_blank(),
          panel.background=element_rect(fill="#FFFFFF", colour=NA),
          plot.background=element_rect(fill="#FFFFFF", colour=NA),
          strip.background=element_blank(),
          strip.text=element_text(size=9.5, face="bold", hjust=0, family=FONT, colour=pal["ink"]),
          plot.margin=margin(1, 1.5, 1, 1))
}
theme_canvas <- function() {
  theme_void(base_family=FONT) +
    theme(plot.margin=margin(0,0,0,0),
          panel.background=element_rect(fill="#FFFFFF", colour=NA),
          plot.background=element_rect(fill="#FFFFFF", colour=NA))
}
fs <- function(pt) min(max(pt, 8.5), 11.5) / .pt
