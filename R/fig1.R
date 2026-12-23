suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table); library(ggforce)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119

gm <- fread(file.path(data_dir, "ccnd2_gene_model.tsv"))
ex <- gm[, .(start=start/1e6, end=end/1e6)]
tss_mb <- gm$canonical_tss[1]/1e6
index_pos <- 4275678
index_mb <- index_pos/1e6

pq <- fread(cis_path)
out <- fread(file.path(data_dir,"ccnd2_t2d_pituitary_input.tsv"))
ep <- fread(file.path(data_dir,"ccnd2_all_endpoints_counts.tsv"))
S <- fread(file.path(data_dir,"scan_design_summary.tsv"))
sv <- function(nm) as.numeric(S$value[S$metric==nm])
r2t <- load_ld_r2(index_pos)
pq[, r2 := r2t$r2[match(Pos, r2t$pos)]]
out[, r2 := r2t$r2[match(pos, r2t$pos)]]
pq[, mlp := -log10(Pval)]
out[, mlp := -log10(2*pnorm(-abs(bo/seo)))]
idx_q <- index_mb
mlp_q_max <- max(pq$mlp)
mlp_o_max <- max(out$mlp)

p <- ggplot() + coord_fixed(xlim=c(0,W), ylim=c(14.5,176), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0))

for (r in 0:1) for (cc in 1:5) {
  p <- add_icon(p, "person_g", x=9+(cc-1)*4.3, y=171.5-r*3.8, size=3.5,
                col=pal["primary"], fill=if (r==1 && cc==5) "white" else pal["primary_tint"])
}
p <- p + annotate("text", x=4, y=161, label="UKB-PPP cis-pQTLs", hjust=0, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=4, y=156.8, label=sprintf("%s assays (CCND2 n = 46,215)", format(sv("proteins_in_scan"), big.mark=",", scientific=FALSE)), hjust=0, size=fs(8.5), colour=pal["ink"], family=FONT)

for (r in 0:1) for (cc in 1:5) {
  p <- add_icon(p, "person_g", x=79+(cc-1)*4.3, y=171.5-r*3.8, size=3.5,
                col=pal["accent"], fill=if (r==1 && cc==5) "white" else pal["accent_tint"])
}
p <- p + annotate("text", x=74, y=161, label="FinnGen R12", hjust=0, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=74, y=156.8, label=sprintf("%s endpoints", format(sv("endpoints_scanned"), big.mark=",", scientific=FALSE)), hjust=0, size=fs(8.5), colour=pal["ink"], family=FONT)

curve1 <- data.frame(x=c(18, 21, 13, 11), y=c(153, 146, 139, 134))
curve2 <- data.frame(x=c(88, 83, 40, 30), y=c(153, 146, 138, 134))
p <- p + geom_bezier(data=curve1, aes(x,y), linewidth=0.55, colour=pal["grey"], lineend="round") +
  geom_bezier(data=curve2, aes(x,y), linewidth=0.55, colour=pal["grey"], lineend="round")

nodes <- data.frame(x=c(11, 30, 49, 68, 87, 106), y=rep(134,6),
                    icon=c("protein_g","chromosome_g","funnel_g","coloc_g","window_g","target_g"), r=4.3)
p <- p + annotate("segment", x=11, xend=106, y=134, yend=134, linewidth=0.8, colour=pal["grey"], lineend="round")
for (i in 1:5) {
  p <- ring(p, nodes$x[i], nodes$y[i], nodes$r[i], col=pal["grey"], lwd=0.9)
  p <- add_icon(p, nodes$icon[i], nodes$x[i], nodes$y[i], size=5.2, col=pal["primary"])
}
p <- ring(p, nodes$x[6], nodes$y[6], nodes$r[6], col=pal["primary"], lwd=1.1)
p <- add_icon(p, nodes$icon[6], nodes$x[6], nodes$y[6], size=5.8, col=pal["primary"])

labels <- list(c("cis-pQTL","per assay"), c("FinnGen", paste0(format(sv("endpoints_scanned"), big.mark=",", scientific=FALSE), " traits")),
               c(sprintf("%.2fM", sv("tests_total")/1e6),"tests"),
               c(format(sv("hits_qglob_005"), big.mark=",", scientific=FALSE),"q < 0.05"),
               c(format(sv("coloc_pairs_h4_ge_080"), big.mark=",", scientific=FALSE),"coloc. pairs"),
               c(sprintf("CCND2: %d", as.integer(sv("ccnd2_endpoints_q05"))), sprintf("%d risk", sum(ep$beta>0)), sprintf("%d prot.", sum(ep$beta<0))))
for (i in 1:6) {
  for (j in seq_along(labels[[i]])) {
    p <- p + annotate("text", x=nodes$x[i], y=125.5-(j-1)*4.5, label=labels[[i]][j],
                      hjust=0.5, size=fs(8.5), family=FONT,
                      fontface=if (j==1) "bold" else "plain", colour=pal["ink"])
  }
}
p <- p + annotate("text", x=2, y=175.2, label="a", hjust=0, vjust=1, size=fs(11), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=2, y=110.5, label="b", hjust=0, vjust=1, size=fs(11), fontface="bold", colour=pal["ink"], family=FONT)

ideo_x0 <- 20; ideo_x1 <- 114; ideo_y <- 103.0
p <- p + annotate("rect", xmin=ideo_x0, xmax=ideo_x1, ymin=ideo_y-1.3, ymax=ideo_y+1.3, fill=pal["grey_tint"], colour=pal["grey"], linewidth=0.25)
cen_x <- ideo_x0 + (17.6/133.3)*(ideo_x1-ideo_x0)
p <- p + annotate("rect", xmin=cen_x-1.4, xmax=cen_x+1.4, ymin=ideo_y-1.3, ymax=ideo_y+1.3, fill="white", colour="white")
band_x <- ideo_x0 + (index_mb/133.3)*(ideo_x1-ideo_x0)
p <- p + annotate("rect", xmin=band_x-1.1, xmax=band_x+1.1, ymin=ideo_y-1.3, ymax=ideo_y+1.3, fill=pal["primary"], colour=pal["primary"], linewidth=0.2) +
  annotate("text", x=band_x+2.4, y=ideo_y, label="12p13.32", hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=ideo_x1, y=ideo_y, label="chr12", hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)

x0 <- 20; x1 <- 114; lmin <- 3.769789; lmax <- 4.769547
X <- function(v) x0 + (v-lmin)/(lmax-lmin)*(x1-x0)
Yp <- function(v) 79 + v/18*16
Yo <- function(v) 31 + v/13*13

p <- p + geom_point(data=pq[is.na(r2)], aes(x=X(Pos/1e6), y=Yp(mlp)), colour=pal["grey"], size=0.32, alpha=0.6) +
  geom_point(data=pq[!is.na(r2)], aes(x=X(Pos/1e6), y=Yp(mlp), colour=r2), shape=16, size=0.7) +
  scale_colour_gradient(low=pal["primary_tint"], high=pal["primary"], guide="none")
p <- p + annotate("segment", x=x0, xend=x0, y=79, yend=95, linewidth=0.25, colour=pal["ink"]) +
  annotate("segment", x=x0, xend=x1, y=79, yend=79, linewidth=0.25, colour=pal["ink"])
for (t in c(0,5,10,15)) p <- p + annotate("segment", x=x0-1.0, xend=x0, y=Yp(t), yend=Yp(t), linewidth=0.25, colour=pal["ink"]) +
  annotate("text", x=x0-1.8, y=Yp(t), label=t, hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)
p <- p + annotate("text", x=6.5, y=87, label="-log10 P", angle=90, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=x0, y=97.8, label="Plasma CCND2 pQTL", hjust=0, vjust=0.5, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT)
cb_cols <- colorRampPalette(c(pal["primary_tint"], pal["primary"]))(20)
for (k in 1:20) {
  p <- p + annotate("rect", xmin=92+(k-1)*0.8, xmax=92+k*0.8, ymin=96.9, ymax=98.7, fill=cb_cols[k], colour=NA)
}
p <- p + annotate("text", x=90.8, y=97.8, label=expression(r^2), parse=TRUE, hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=92, y=95.5, label="0", hjust=0.5, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=108, y=95.5, label="1", hjust=0.5, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)

gx0 <- 24; gx1 <- 100; g_lo <- 4.2695; g_hi <- 4.3065
xm <- function(v) gx0 + (v-g_lo)/(g_hi-g_lo)*(gx1-gx0)
gx_a <- X(4.2695); gx_b <- X(4.3065)
p <- p + annotate("segment", x=gx_a, xend=gx0, y=78, yend=71.5, linetype=2, linewidth=0.25, colour=pal["grey"]) +
  annotate("segment", x=gx_b, xend=gx1, y=78, yend=71.5, linetype=2, linewidth=0.25, colour=pal["grey"])

base <- 64.5
p <- p + annotate("segment", x=xm(ex$start[1]), xend=xm(ex$end[5]), y=base, yend=base, linewidth=0.35, colour=pal["primary"])
for (i in seq_len(nrow(ex))) {
  xc <- xm((ex$start[i]+ex$end[i])/2); w <- max(xm(ex$end[i])-xm(ex$start[i]), 1.2)
  p <- p + annotate("rect", xmin=xc-w/2, xmax=xc+w/2, ymin=base-1.4, ymax=base+1.4, fill=pal["primary"], colour=pal["primary"], linewidth=0.2)
  if (i < 5) {
    xn <- xm((ex$start[i+1]+ex$end[i+1])/2)
    midx <- (xc+w/2 + xn-1.0)/2
    p <- p + annotate("polygon", x=c(midx-0.7, midx+0.7, midx), y=c(base-0.8, base-0.8, base+0.8), fill=pal["primary"], colour=NA)
  }
}
xt <- xm(tss_mb); xv <- xm(index_mb)
p <- p + annotate("segment", x=xt, xend=xt, y=base-2.4, yend=base+3.6, linewidth=0.35, colour=pal["primary"]) +
  annotate("polygon", x=c(xt, xt+2.2, xt), y=c(base+3.6, base+3.6, base+2.1), fill=pal["primary"], colour=NA) +
  annotate("segment", x=xv, xend=xv, y=base+1.8, yend=base+5.2, linetype=2, linewidth=0.3, colour=pal["accent"]) +
  annotate("point", x=xv, y=base, shape=23, size=2.0, fill=pal["accent"], colour=pal["ink"], stroke=0.3) +
  annotate("text", x=xt-1.0, y=base-5.2, label="TSS", hjust=1, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=xv+1.8, y=base-4.2, label="rs76895963 (intron 1)", hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=xv+1.8, y=base-8.4, label=sprintf("+%.2f kb from canonical TSS", (index_pos - gm$canonical_tss[1])/1000), hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink_grey"], family=FONT) +
  annotate("text", x=xm(ex$end[5])+2.2, y=base, label="CCND2", hjust=0, vjust=0.5, size=fs(9), fontface="italic", colour=pal["ink"], family=FONT)

p <- p + geom_point(data=out, aes(x=X(pos/1e6), y=Yo(mlp)), colour=pal["accent"], shape=16, size=0.6, alpha=0.85)
p <- p + annotate("segment", x=x0, xend=x0, y=31, yend=44, linewidth=0.25, colour=pal["ink"]) +
  annotate("segment", x=x0, xend=x1, y=31, yend=31, linewidth=0.25, colour=pal["ink"])
for (t in c(0,4,8,12)) p <- p + annotate("segment", x=x0-1.0, xend=x0, y=Yo(t), yend=Yo(t), linewidth=0.25, colour=pal["ink"]) +
  annotate("text", x=x0-1.8, y=Yo(t), label=t, hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)
p <- p + annotate("text", x=6.5, y=37.5, label="-log10 P", angle=90, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=x0, y=46.5, label="Benign pituitary neoplasm (FinnGen R12)", hjust=0, vjust=0.5, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT)

xv2 <- X(index_mb)
p <- p + annotate("segment", x=xv2, xend=xv2, y=31, yend=Yo(mlp_o_max)-1.8, linetype=2, linewidth=0.3, colour=pal["accent"]) +
  annotate("segment", x=xv2, xend=xv2, y=Yp(mlp_q_max)+1.8, yend=96.5, linetype=2, linewidth=0.3, colour=pal["accent"]) +
  annotate("point", x=X(idx_q), y=Yp(mlp_q_max), shape=23, size=2.2, fill="white", colour=pal["ink"], stroke=0.4) +
  annotate("point", x=X(index_mb), y=Yo(mlp_o_max), shape=23, size=2.2, fill="white", colour=pal["ink"], stroke=0.4) +
  annotate("text", x=X(idx_q)-2.4, y=Yp(mlp_q_max), label=plab_p(min(pq$Pval)), parse=TRUE, hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=X(index_mb)+2.4, y=Yo(mlp_o_max), label=plab_p(2*pnorm(-max(out$bo/out$seo))), parse=TRUE, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)

for (t in c(3.8,4.0,4.2,4.4,4.6)) p <- p + annotate("segment", x=X(t), xend=X(t), y=31, yend=29.8, linewidth=0.25, colour=pal["ink"]) +
  annotate("text", x=X(t), y=27.2, label=sprintf("%.1f",t), size=fs(8.5), colour=pal["ink"], family=FONT)
p <- p + annotate("text", x=(x0+x1)/2, y=22.6, label="Position on chromosome 12 (Mb)", size=fs(9), colour=pal["ink"], family=FONT)

save_hg(p, "Fig1", 119, 176 - 14.5)
