suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119; H <- 174

gm <- fread(file.path(data_dir, "ccnd2_gene_model.tsv"))
eq <- fread(file.path(data_dir,"eqtl/gtex_v10_pituitary_CCND2_window.tsv"))
eq <- unique(eq[, .(position, pvalue)])
eq <- eq[position >= 3769789 & position <= 4769547]
eq[, posmb := position/1e6]; eq[, mlp := -log10(pvalue)]
cl <- fread(file.path(data_dir,"ccnd2_pit_eqtl_coloc_input.tsv"))
pq <- fread(cis_path); pq[, posmb := Pos/1e6]; pq[, mlp := -log10(Pval)]
outd <- fread(file.path(data_dir,"ccnd2_t2d_pituitary_input.tsv")); outd[, posmb := pos/1e6]; outd[, mlp := -log10(2*pnorm(-abs(bo/seo)))]

index_pos <- 4275678
mlp_e <- max(eq$mlp[eq$position == index_pos])
mlp_q <- max(pq$mlp[pq$Pos == index_pos])
mlp_o <- max(outd$mlp[outd$pos == index_pos])
plead_eqtl <- min(eq$pvalue)

brk <- c(3.8,4.0,4.2,4.4,4.6)
x0 <- 20; x1 <- 115
X <- function(v) x0 + (v-3.769789)/(4.769547-3.769789)*(x1-x0)
Ye <- function(v) 80 + v/9*12
Yq <- function(v) 57 + v/18*12
Yo <- function(v) 33 + v/13*12
pa <- ggplot() + coord_fixed(xlim=c(0,119), ylim=c(0,106), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0))
band_px <- X(4.275678)
pa <- pa + annotate("rect", xmin=20, xmax=115, ymin=100.2, ymax=102.4, fill=pal["grey_tint"], colour=pal["grey"], linewidth=0.25) +
  annotate("rect", xmin=band_px-1.1, xmax=band_px+1.1, ymin=100.2, ymax=102.4, fill=pal["primary"], colour=NA) +
  annotate("text", x=band_px+3.0, y=101.3, label="12p13.32 (chr12)", hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)
for (spec in list(list(y0=80,y1=92,ymax=9,br=c(0,4,8),lab="Pituitary CCND2 eQTL (eQTL Catalogue)"),
                  list(y0=57,y1=69,ymax=18,br=c(0,6,12),lab="Plasma CCND2 pQTL (UKB-PPP)"),
                  list(y0=33,y1=45,ymax=13,br=c(0,5,10),lab="Pituitary neoplasm (FinnGen R12)"))) {
  pa <- pa + annotate("segment", x=x0, xend=x0, y=spec$y0, yend=spec$y1, linewidth=0.25, colour=pal["ink"]) +
    annotate("segment", x=x0, xend=x1, y=spec$y0, yend=spec$y0, linewidth=0.25, colour=pal["ink"]) +
    annotate("text", x=6.2, y=(spec$y0+spec$y1)/2, label="-log10 P", angle=90, size=fs(8.5), colour=pal["ink"], family=FONT) +
    annotate("text", x=x0, y=spec$y1+2.4, label=spec$lab, hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT)
  for (t in spec$br) {
    yy <- spec$y0 + t/spec$ymax*(spec$y1-spec$y0)
    pa <- pa + annotate("segment", x=x0-1.0, xend=x0, y=yy, yend=yy, linewidth=0.25, colour=pal["ink"]) +
      annotate("text", x=x0-1.8, y=yy, label=t, hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)
  }
}
pa <- pa +
  geom_point(data=eq, aes(x=X(posmb), y=Ye(mlp)), colour=pal["primary"], size=0.42, alpha=0.8) +
  geom_point(data=pq, aes(x=X(posmb), y=Yq(mlp)), colour=pal["grey"], size=0.3, alpha=0.7) +
  geom_point(data=outd, aes(x=X(posmb), y=Yo(mlp)), colour=pal["accent"], size=0.48, alpha=0.85) +
  annotate("segment", x=X(4.275678), xend=X(4.275678), y=33, yend=92, linetype=2, linewidth=0.25, colour=pal["acc_text"])
for (yy in c(Ye(mlp_e), Yq(mlp_q), Yo(mlp_o))) {
  pa <- pa + annotate("point", x=X(4.275678), y=yy, shape=23, size=2.0, fill="white", colour=pal["ink"], stroke=0.4)
}
pa <- pa + annotate("text", x=X(4.275678)+1.6, y=Ye(mlp_e)-0.8, label=plab_p(plead_eqtl), parse=TRUE, hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT)
for (t in brk) {
  pa <- pa + annotate("segment", x=X(t), xend=X(t), y=33, yend=31.8, linewidth=0.25, colour=pal["ink"]) +
    annotate("text", x=X(t), y=29.4, label=sprintf("%.1f",t), size=fs(8.5), colour=pal["ink"], family=FONT)
}
pa <- pa + annotate("text", x=(x0+x1)/2, y=25.0, label="Position on chromosome 12 (Mb)", size=fs(8.5), colour=pal["ink"], family=FONT)

gx0 <- 22; gx1 <- 98; g_lo <- 4.2695; g_hi <- 4.3065
xm <- function(v) gx0 + (v-g_lo)/(g_hi-g_lo)*(gx1-gx0)
base_y <- 13.5
ex <- gm[, .(start=start/1e6, end=end/1e6)]
tss_mb <- gm$canonical_tss[1]/1e6
pa <- pa + annotate("segment", x=xm(ex$start[1]), xend=xm(ex$end[5]), y=base_y, yend=base_y, linewidth=0.35, colour=pal["primary"])
for (i in seq_len(nrow(ex))) {
  xc <- xm((ex$start[i]+ex$end[i])/2); w <- max(xm(ex$end[i])-xm(ex$start[i]), 1.2)
  pa <- pa + annotate("rect", xmin=xc-w/2, xmax=xc+w/2, ymin=base_y-1.4, ymax=base_y+1.4, fill=pal["primary"], colour=pal["primary"], linewidth=0.2)
  if (i < 5) {
    xn <- xm((ex$start[i+1]+ex$end[i+1])/2)
    midx <- (xc+w/2 + xn-1.0)/2
    pa <- pa + annotate("polygon", x=c(midx-0.7, midx+0.7, midx), y=c(base_y-0.8, base_y-0.8, base_y+0.8), fill=pal["primary"], colour=NA)
  }
}
xt <- xm(tss_mb); xv <- xm(index_pos/1e6)
pa <- pa + annotate("segment", x=xt, xend=xt, y=base_y-2.4, yend=base_y+3.8, linewidth=0.35, colour=pal["primary"]) +
  annotate("polygon", x=c(xt,xt+2.2,xt), y=c(base_y+3.8,base_y+3.8,base_y+2.3), fill=pal["primary"], colour=NA) +
  annotate("point", x=xv, y=base_y, shape=23, size=2.2, fill=pal["accent"], colour=pal["ink"], stroke=0.3) +
  annotate("text", x=xt-1.0, y=base_y-5.0, label="TSS", hjust=1, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=xv+1.6, y=base_y-5.0, label=sprintf("rs76895963 (+%.2f kb from TSS)", (index_pos - gm$canonical_tss[1])/1000), hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("curve", x=xv-0.3, xend=xt+0.3, y=base_y+2.0, yend=base_y+3.8, curvature=-0.3, linewidth=0.3, colour=pal["primary"], arrow=arrow(length=unit(1.3,"mm"))) +
  annotate("text", x=xm(ex$end[5])+2.0, y=base_y, label="CCND2", hjust=0, vjust=0.5, size=fs(9), fontface="italic", colour=pal["ink"], family=FONT)

bx_q <- cl$beta_q[cl$pos == 4275678][1]
bx_e <- cl$beta_eqtl[cl$pos == 4275678][1]
pb <- ggplot(cl, aes(beta_q, beta_eqtl)) +
  geom_hline(yintercept=0, linetype=2, colour=pal["grey"], linewidth=0.25) +
  geom_vline(xintercept=0, linetype=2, colour=pal["grey"], linewidth=0.25) +
  geom_point(colour=pal["grey"], size=0.55, alpha=0.65) +
  annotate("segment", x=bx_q, xend=bx_q, y=0, yend=bx_e, linetype=2, linewidth=0.25, colour=pal["accent"]) +
  annotate("segment", x=0, xend=bx_q, y=bx_e, yend=bx_e, linetype=2, linewidth=0.25, colour=pal["accent"]) +
  annotate("point", x=bx_q, y=bx_e, shape=23, size=2.2, fill=pal["accent"], colour=pal["ink"], stroke=0.3) +
  annotate("text", x=bx_q-0.004, y=bx_e+0.045, label="rs76895963", hjust=1, vjust=0, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  scale_x_continuous(limits=c(-0.11,0.24), breaks=c(-0.10,0,0.10,0.20), labels=c("-0.10","0","0.10","0.20"), expand=c(0,0)) +
  scale_y_continuous(limits=c(-0.35,1.00), breaks=c(-0.25,0,0.25,0.50,0.75,1.00), labels=c("-0.25","0","0.25","0.50","0.75","1.00"), expand=c(0,0)) +
  labs(x="pQTL beta (SD per allele)", y="eQTL beta (per allele)") + theme_hg(base_size=9) +
  theme(axis.title=element_text(size=8.5, colour=pal["ink"]), axis.text=element_text(size=8.5, colour=pal["ink"]))

su <- fread(file.path(rdir,"pit_eqtl_susie_coloc_summary.tsv"))
ab_all <- fread(file.path(rdir,"pit_eqtl_coloc_results.tsv"))
pmap <- c("pituitary_eQTL_vs_pQTL"=3,"pituitary_eQTL_vs_T2D"=2,"pituitary_eQTL_vs_Pituitary"=1)
ab_all[, y := pmap[pair]]
su[, y := pmap[pair]]
rng_df <- ab_all[, .(rng=sprintf("%.3f-%.4f", min(H4), max(H4))), by=y]
pc <- ggplot() +
  geom_segment(data=data.frame(y=1:3), aes(x=0.95, xend=1.0, y=y, yend=y), linewidth=0.4, colour=pal["grey_tint"]) +
  geom_point(data=ab_all, aes(x=H4, y=y), shape=21, size=2.0, fill="white", colour=pal["primary"], stroke=0.5) +
  geom_point(data=su, aes(x=H4, y=y), shape=23, size=2.2, fill=pal["accent"], colour=pal["ink"], stroke=0.25) +
  annotate("text", x=rep(1.035, nrow(rng_df)), y=rng_df$y, label=rng_df$rng, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=1.035, y=3.62, label="abf range", hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink_grey"], family=FONT) +
  scale_x_continuous(limits=c(0.945,1.14), breaks=c(0.95,1.0), labels=c("0.95","1.00"), expand=c(0,0)) +
  scale_y_continuous(limits=c(0.4,3.95), breaks=1:3, labels=c("vs pituitary","vs T2D","vs pQTL"), expand=c(0,0)) +
  labs(x="PP.H4", y=NULL) + theme_hg(base_size=9) +
  theme(axis.line.y=element_blank(), axis.ticks.y=element_blank(),
        axis.text=element_text(size=8.5, colour=pal["ink"]), axis.title.x=element_text(size=8.5, colour=pal["ink"]))

cv <- ggdraw()
cv <- place(cv, pa, 0, 74, 119, 100, W, H)
cv <- place(cv, pb, 17, 11, 44, 55, W, H)
cv <- place(cv, pc, 65, 11, 53, 55, W, H)
cv <- lab(cv, "a", 2, H-1, W, H)
cv <- lab(cv, "b", 2, 69, W, H)
cv <- lab(cv, "c", 63, 69, W, H)
save_hg(cv, "Fig6", W, H)
