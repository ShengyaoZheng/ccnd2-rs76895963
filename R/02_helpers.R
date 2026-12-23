suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(grid); library(data.table)})
args_cli <- commandArgs(trailingOnly = FALSE)
filearg <- sub("^--file=", "", grep("^--file=", args_cli, value = TRUE))
script_dir <- dirname(normalizePath(filearg[1]))
root <- dirname(script_dir)
data_dir <- file.path(root, "derived_data")
rdir <- file.path(root, "results")
figdir <- file.path(root, "reproduced_figures")
dir.create(file.path(figdir, "preview"), recursive = TRUE, showWarnings = FALSE)
cis_path <- file.path(data_dir, "OID31316_CCND2.tsv")

load_ld_r2 <- function(lead_pos=4275678) {
  sdir <- file.path(root, "upstream", "inputs", "susie")
  m <- fread(file.path(sdir, "OID31316__CD2_BENIGN_PITUITARY_CRANIPHAR.meta.tsv"))
  n <- nrow(m)
  con <- file(file.path(sdir, "OID31316__CD2_BENIGN_PITUITARY_CRANIPHAR.R.bin"), "rb")
  v <- readBin(con, what="numeric", n=n*n, size=4); close(con)
  R <- matrix(v, nrow=n, ncol=n, byrow=TRUE)
  ri <- which(m$pos == lead_pos)
  stopifnot(length(ri) == 1L)
  data.table(pos=m$pos, r2=as.numeric(R[ri,]^2))
}

ccnd2_exons <- function() {
  data.frame(start=c(4.273762,4.276005,4.278760,4.288842,4.299860),
             end=c(4.274235,4.276220,4.278919,4.288990,4.305353))
}

save_hg <- function(plot, name, w_mm=119, h_mm) {
  stopifnot(abs(w_mm - 119) < 1e-6, h_mm <= 195, h_mm >= 60)
  w <- w_mm/25.4; h <- h_mm/25.4
  cairo_ps(filename=file.path(figdir, paste0(name,".eps")), width=w, height=h,
           family=FONT, fallback_resolution=600, bg="white")
  print(plot); dev.off()
  ragg::agg_tiff(file.path(figdir, paste0(name,".tif")), width=w_mm, height=h_mm,
                 units="mm", res=600, compression="lzw", background="white")
  print(plot); dev.off()
  ragg::agg_png(file.path(figdir, "preview", paste0(name,".png")), width=w_mm, height=h_mm,
                units="mm", res=200, background="white")
  print(plot); dev.off()
  cat("saved", name, "\n")
}
place <- function(canvas, p, x_mm, y_mm, w_mm, h_mm, W, H) {
  canvas + draw_plot(p, x=x_mm/W, y=y_mm/H, width=w_mm/W, height=h_mm/H)
}
lab <- function(canvas, letter, x_mm, y_mm, W, H, size=11) {
  canvas + draw_grob(grid::textGrob(letter, x=x_mm/W, y=y_mm/H, hjust=0, vjust=1,
             gp=grid::gpar(fontsize=min(max(size, 8.5), 12), fontface="bold", fontfamily=FONT, col="#111111")))
}
plab_p <- function(p) {
  e <- floor(log10(p)); m <- p/10^e
  if (m >= 9.95) { m <- m/10; e <- e + 1 }
  ms <- sub("\\.?0+$", "", sprintf("%.2f", m))
  parse(text=sprintf("italic(P) == %s %%*%% 10^{%d}", ms, e))
}
