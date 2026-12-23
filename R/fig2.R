suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119; H <- 158

inp <- fread(file.path(data_dir,"ccnd2_t2d_pituitary_input.tsv"))
pd  <- fread(file.path(rdir,"fig2_susie_pip.tsv"))
inp[, pip_q := pd$pip_pqtl[match(pos, pd$pos)]]
inp[, pip_p := pd$pip_pit[match(pos, pd$pos)]]
inp[is.na(pip_q), pip_q := 0]
inp[is.na(pip_p), pip_p := 0]
inp[, posmb := pos/1e6]
inp[, mlp_q := -log10(2*pnorm(-abs(beta/se)))]
inp[, mlp_p := -log10(2*pnorm(-abs(bo/seo)))]
xlim <- c(3.769789, 4.769547); brk <- c(3.8,4.0,4.2,4.4,4.6)
szfun <- function(p) cut(p, c(-1,0.05,0.5,0.99,1.01), labels=c("a","b","c","d"))
inp[, szq := szfun(pip_q)]; inp[, szp := szfun(pip_p)]
sizes <- c(a=0.5, b=0.95, c=1.35, d=1.9)

pup <- ggplot(inp, aes(posmb, mlp_q)) +
  annotate("rect", xmin=4.275678-0.012, xmax=4.275678+0.012, ymin=0, ymax=18.6,
           fill=pal["primary_tint"], alpha=0.5, colour=NA) +
  geom_point(data=inp[szq=="a"], colour=pal["primary"], size=sizes["a"], alpha=0.85) +
  geom_point(data=inp[szq=="b"], colour=pal["primary"], size=sizes["b"], alpha=0.9) +
  geom_point(data=inp[szq=="c"], colour=pal["primary"], size=sizes["c"]) +
  geom_point(data=inp[szq=="d"], colour=pal["primary"], size=sizes["d"]) +
  annotate("point", x=4.275678, y=max(inp$mlp_q), shape=23, size=2.2, fill="white", colour=pal["ink"], stroke=0.4) +
  annotate("text", x=3.79, y=17.4, label="Plasma CCND2 pQTL", hjust=0, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=4.48, y=17.4, label="PIP", hjust=1, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("point", x=c(4.52,4.57,4.62,4.68), y=17.4, colour=pal["primary"],
           size=c(sizes["a"],sizes["b"],sizes["c"],sizes["d"])) +
  annotate("text", x=c(4.52,4.68), y=15.9, label=c("0.05","1"), hjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  scale_x_continuous(limits=xlim, breaks=brk, labels=function(x) sprintf("%.1f",x), expand=c(0,0)) +
  scale_y_continuous(limits=c(0,18.6), breaks=c(0,5,10,15), expand=c(0,0)) +
  labs(x=NULL, y=expression(-log[10]*" "*italic(P))) + theme_hg(base_size=9) +
  theme(axis.text=element_text(size=8.5, colour=pal["ink"]),
        axis.title=element_text(size=9, colour=pal["ink"]),
        axis.text.x=element_blank(), axis.ticks.x=element_blank(), axis.line.x=element_blank())

plo <- ggplot(inp, aes(posmb, mlp_p)) +
  annotate("rect", xmin=4.275678-0.012, xmax=4.275678+0.012, ymin=0, ymax=13.5,
           fill=pal["accent_tint"], alpha=0.5, colour=NA) +
  geom_point(data=inp[szp=="a"], colour=pal["accent"], size=sizes["a"], alpha=0.85) +
  geom_point(data=inp[szp=="b"], colour=pal["accent"], size=sizes["b"], alpha=0.9) +
  geom_point(data=inp[szp=="c"], colour=pal["accent"], size=sizes["c"]) +
  geom_point(data=inp[szp=="d"], colour=pal["accent"], size=sizes["d"]) +
  annotate("point", x=4.275678, y=max(inp$mlp_p), shape=23, size=2.2, fill="white", colour=pal["ink"], stroke=0.4) +
  annotate("text", x=3.79, y=12.3, label="Benign pituitary neoplasm", hjust=0, size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  scale_x_continuous(limits=xlim, breaks=brk, labels=function(x) sprintf("%.1f",x), expand=c(0,0)) +
  scale_y_reverse(limits=c(13.5,0), breaks=c(0,4,8,12), expand=c(0,0)) +
  labs(x="Position on chromosome 12 (Mb)", y=expression(-log[10]*" "*italic(P))) + theme_hg(base_size=9) +
  theme(axis.text=element_text(size=8.5, colour=pal["ink"]),
        axis.title=element_text(size=9, colour=pal["ink"]))

gm <- fread(file.path(data_dir, "ccnd2_gene_model.tsv"))
g_lo <- 4.2695; g_hi <- 4.320
ex <- gm[, .(start=start/1e6, end=end/1e6)]
tss_mb <- gm$canonical_tss[1]/1e6
gt <- ggplot() + coord_cartesian(xlim=c(g_lo, g_hi), ylim=c(0,11), clip="off") + theme_void(base_family=FONT) +
  annotate("segment", x=ex$start[1], xend=ex$end[5], y=5.0, yend=5.0, linewidth=0.3, colour=pal["primary"])
for (i in seq_len(nrow(ex))) {
  w <- max(ex$end[i]-ex$start[i], 0.001)
  gt <- gt + annotate("rect", xmin=(ex$start[i]+ex$end[i])/2-w/2, xmax=(ex$start[i]+ex$end[i])/2+w/2,
                      ymin=3.4, ymax=6.6, fill=pal["primary"], colour=pal["primary"], linewidth=0.2)
}
for (i in 1:4) {
  xm <- (ex$end[i] + ex$start[i+1])/2
  gt <- gt + annotate("polygon", x=c(xm-0.00035,xm+0.00035,xm), y=c(4.2,4.2,5.8), fill=pal["primary"], colour=NA)
}
gt <- gt + annotate("segment", x=tss_mb, xend=tss_mb, y=2.4, yend=9.2, linewidth=0.3, colour=pal["primary"]) +
  annotate("polygon", x=c(tss_mb,tss_mb+0.0016,tss_mb), y=c(9.2,9.2,7.4), fill=pal["primary"], colour=NA) +
  annotate("text", x=tss_mb, y=1.1, label="TSS", hjust=0.5, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("segment", x=4.275678, xend=4.275678, y=2.5, yend=10.6, linetype=2, linewidth=0.25, colour=pal["accent"]) +
  annotate("point", x=4.275678, y=5, shape=23, size=1.8, fill=pal["accent"], colour=pal["ink"], stroke=0.3) +
  annotate("text", x=4.275678+0.0025, y=9.0, label="rs76895963", hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=ex$end[5]+0.0012, y=5, label="CCND2", hjust=0, vjust=0.5, size=fs(9), fontface="italic", colour=pal["ink"], family=FONT)

pr <- fread(file.path(rdir,"coloc_prior_sensitivity.tsv"))[symbol=="CCND2"][order(p12)]
pr[, yf := factor(p12, levels=c(1e-4,1e-5,1e-6), labels=c("10^{-4}","10^{-5}","10^{-6}"))]
pr[, miss := 1 - H4]
pr[, lab_h4 := ifelse(H4 < 0.999998, sprintf("%.6f", H4), ifelse(H4 < 0.9999998, sprintf("%.7f", H4), sprintf("%.8f", H4)))]
pb <- ggplot(pr, aes(x=miss, y=yf)) +
  geom_point(shape=16, size=2.1, colour=pal["primary"]) +
  annotate("text", x=pr$miss * 2.2, y=as.numeric(pr$yf), label=pr$lab_h4, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  scale_x_log10(limits=c(1e-8, 5e-3), breaks=c(1e-8, 1e-6), labels=function(b) parse(text=paste0("10^{", round(log10(b)), "}")), expand=c(0,0)) +
  scale_y_discrete(labels=function(x) parse(text=x), expand=expansion(add=c(0.8,0.8))) +
  labs(x="1 - PP.H4 (log10 scale)", y=expression(italic(p)[12])) + theme_hg(base_size=9) +
  theme(axis.text=element_text(size=8.5, colour=pal["ink"]), axis.title=element_text(size=8.5, colour=pal["ink"]))

o <- readRDS(file.path(rdir,"t2d_pituitary_susie.rds"))
sc <- as.data.table(o$cs_pq_pit$summary)
diag <- fread(file.path(rdir,"susie_fit_diagnostics.tsv"))
h4_main <- max(sc$PP.H4.abf)
ncs_q <- diag$n_cs[diag$label=="pQTL_panelA"][1]
ncs_p <- diag$n_cs[diag$label=="Pituitary_panelA"][1]
h4_txt <- if (h4_main >= 0.9995) "PP.H4 = 1.000" else sprintf("PP.H4 = %.4f", h4_main)

circ <- function(cx, cy, r, n=160) data.frame(x=cx+r*cos(seq(0,2*pi,length.out=n)), y=cy+r*sin(seq(0,2*pi,length.out=n)))
tt <- seq(0,1,length.out=120); xx <- 14 + tt*(50-14)
wob <- 3.2 + 5.0*(2*tt-1)^2
rib <- data.frame(x=c(xx, rev(xx)), y=c(41+wob, rev(41-wob)))
nL <- circ(14,41,10.0); nR <- circ(50,41,10.0)
pc_base <- ggplot() + coord_fixed(xlim=c(0,66), ylim=c(0,64), clip="off") + theme_canvas() +
  geom_polygon(data=rib, aes(x,y), fill=pal["primary_tint"], alpha=0.6, colour=NA) +
  geom_polygon(data=nL, aes(x,y), fill=pal["primary"], colour="white", linewidth=0.4) +
  geom_polygon(data=nR, aes(x,y), fill=pal["accent_tint"], colour=pal["accent"], linewidth=0.4)
pc_base <- add_icon(pc_base, "pituitary_g", 50, 41, size=11, col=pal["acc_text"])
pc <- pc_base +
  annotate("text", x=14, y=41, label="pQTL", size=fs(9), fontface="bold", colour="white", family=FONT) +
  annotate("text", x=14, y=27.5, label="Plasma CCND2", size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=50, y=27.5, label="Pituitary", size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=32, y=59.5, label=h4_txt, size=fs(10), fontface="bold", colour=pal["primary_text"], family=FONT) +
  annotate("text", x=32, y=18.0, label=sprintf("%d CS and %d CS, rs76895963", ncs_q, ncs_p), size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=32, y=11.8, label=sprintf("%s variants (PIP by size in a)", format(nrow(pd), big.mark=",")), size=fs(8.5), colour=pal["ink_grey"], family=FONT) +
  annotate("text", x=32, y=5.6, label=sprintf("External LD (s = %.2f)", diag$s_est[diag$label=="pQTL_panelA"][1]), size=fs(8.5), colour=pal["ink_grey"], family=FONT)

cv <- ggdraw()
cv <- place(cv, pup, 14, 115, 101, 39, W, H)
cv <- place(cv, gt,  14, 99, 101, 15.5, W, H)
cv <- place(cv, plo, 14, 56, 101, 42, W, H)
cv <- place(cv, pb, 14, 5, 45, 36, W, H)
cv <- place(cv, pc, 61, 4, 56, 38, W, H)
cv <- lab(cv, "a", 2, H-1, W, H)
cv <- lab(cv, "b", 2, 45, W, H)
cv <- lab(cv, "c", 61, 45, W, H)
save_hg(cv, "Fig2", W, H)
