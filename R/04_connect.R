add_icon <- function(p, fn, x, y, size, col, lwd=0.8, fill=NA) {
  g <- do.call(fn, list(col=col, fill=fill))
  p + annotation_custom(g, xmin=x-size/2, xmax=x+size/2, ymin=y-size/2, ymax=y+size/2)
}
ring <- function(p, x, y, r_mm, col, lwd=0.9, fill="white") {
  theta <- seq(0, 2*pi, length.out=181)
  df <- data.frame(x=x+r_mm*cos(theta), y=y+r_mm*sin(theta))
  p + geom_polygon(data=df, aes(x,y), fill=fill, colour=col, linewidth=lwd*0.353)
}
draw_ccnd2_gene <- function(p, xmin_g, xmax_g, baseline_mm, exons, Ydata, Ygene,
                            col="primary", boxh_mm=1.3, tss_flag=TRUE,
                            label="CCND2", label_offset_mm=2.0, show_tss_label=TRUE) {
  stopifnot(xmin_g < xmax_g, length(exons) == 5)
  colv <- if (col %in% names(pal)) pal[[col]] else col
  xm <- function(v) xmin_g + (v - 4.273762)/(4.305353 - 4.273762) * (xmax_g - xmin_g)
  x1 <- xm(exons$start[1]); x5 <- xm(exons$end[5])
  p <- p + annotate("segment", x=x1, xend=x5, y=baseline_mm, yend=baseline_mm, linewidth=0.3, colour=colv)
  for (i in seq_along(exons)) {
    xc <- xm((exons$start[i] + exons$end[i])/2)
    w <- max(xm(exons$end[i]) - xm(exons$start[i]), 1.6)
    p <- p + annotate("rect", xmin=xc-w/2, xmax=xc+w/2, ymin=baseline_mm-boxh_mm, ymax=baseline_mm+boxh_mm,
                      fill=colv, colour=colv, linewidth=0.2)
    if (i < 5) {
      xnext <- xm((exons$start[i+1] + exons$end[i+1])/2)
      midx <- (xc + w/2 + xnext - max(xm(exons$end[i+1]) - xm(exons$start[i+1]), 1.6)/2) / 2
      p <- p + annotate("polygon", x=c(midx-0.8, midx+0.8, midx),
                        y=c(baseline_mm-0.9, baseline_mm-0.9, baseline_mm+0.9),
                        fill=colv, colour=colv, linewidth=0.2)
    }
  }
  if (tss_flag) {
    xt <- xm(exons$start[1])
    p <- p + annotate("segment", x=xt, xend=xt, y=baseline_mm-boxh_mm-1.0, yend=baseline_mm+boxh_mm+2.0,
                      linewidth=0.3, colour=colv) +
      annotate("polygon", x=c(xt, xt+2.2, xt), y=c(baseline_mm+boxh_mm+2.0, baseline_mm+boxh_mm+2.0, baseline_mm+boxh_mm+0.9),
               fill=colv, colour=colv, linewidth=0.2)
    if (show_tss_label) {
      p <- p + annotate("text", x=xt, y=baseline_mm-boxh_mm-3.0, label="TSS", hjust=0.5, vjust=1,
                        size=fs(8.5), colour=pal["ink"], fontface="bold", family=FONT)
    }
  }
  if (!is.null(label)) {
    p <- p + annotate("text", x=x5+label_offset_mm, y=baseline_mm, label=label, hjust=0, vjust=0.5,
                      size=fs(9), fontface="italic", colour=pal["ink"], family=FONT)
  }
  p
}
