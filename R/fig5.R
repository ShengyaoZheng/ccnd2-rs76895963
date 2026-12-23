suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table); library(grid)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119; H <- 184

sc <- 0.1929
cnt <- fread(file.path(data_dir,"ccnd2_all_endpoints_counts.tsv"))
ukrep <- fread(file.path(data_dir,"external_replication_panukb.tsv"))
t2r <- cnt[pheno=="T2D"]; pitr <- cnt[pheno=="CD2_BENIGN_PITUITARY_CRANIPHAR"]
t2_lbl <- sprintf("OR %.3f (%.3f-%.3f)", exp(t2r$beta*sc), exp(t2r$ci_low*sc), exp(t2r$ci_high*sc))
pit_lbl <- sprintf("OR %.3f (%.3f-%.3f)", exp(pitr$beta*sc), exp(pitr$ci_low*sc), exp(pitr$ci_high*sc))
t2_uk_lbl <- sprintf("Pan-UKB OR %.3f", ukrep[phenotype_key=="phecode_250.2", OR_EUR])
pit_uk_lbl <- sprintf("Pan-UKB OR %.3f", ukrep[phenotype_key=="phecode_227.3", OR_EUR])

pa <- ggplot() + coord_fixed(xlim=c(0,119), ylim=c(0,56), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0)) +
  annotate("polygon", x=c(59.5,66.0,59.5,53.0), y=c(48,43,38,43), fill=pal["primary"], colour=pal["primary"]) +
  annotate("text", x=59.5, y=53.5, label="rs76895963-G", size=fs(9.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=59.5, y=43, label="G", size=fs(11), fontface="bold", colour="white", family=FONT) +
  geom_curve(aes(x=53.0, y=43.0, xend=28, yend=31.5), curvature=0.20, linewidth=0.6,
             colour=pal["primary"]) +
  geom_curve(aes(x=66.0, y=43.0, xend=91, yend=31.5), curvature=-0.20, linewidth=0.6,
             colour=pal["accent"]) +
  annotate("point", x=c(28,91), y=c(31.5,31.5), shape=16, size=1.6,
           colour=c(pal["primary"], pal["accent"])) +
  annotate("text", x=22, y=19, label="Type 2 diabetes", size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=22, y=14.6, label=t2_lbl, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=22, y=10.2, label=t2_uk_lbl, size=fs(8.5), colour=pal["ink_grey"], family=FONT) +
  annotate("text", x=22, y=5.4, label="Protective association", size=fs(8.0), fontface="bold", colour=pal["primary_text"], family=FONT) +
  annotate("text", x=97, y=19, label="Pituitary neoplasm", size=fs(9), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=97, y=14.6, label=pit_lbl, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=97, y=10.2, label=pit_uk_lbl, size=fs(8.5), colour=pal["ink_grey"], family=FONT) +
  annotate("text", x=97, y=5.4, label="Risk association", size=fs(8.0), fontface="bold", colour=pal["acc_text"], family=FONT)
pa <- add_icon(pa, "pancreas_g", 22, 26.2, 8.2, col=pal["primary"])
pa <- add_icon(pa, "pituitary_g", 97, 26.2, 8.2, col=pal["accent"])

meta <- fread(file.path(rdir,"meta_replication.tsv"))
plab <- function(p) {
  if (p < 0.001) return(plab_p(p))
  parse(text=sprintf("italic(P) == %.4f", p))
}
db <- data.table(y=c(27,17.5,8), lab1=c("FinnGen R12","Pan-UKB 227.3","Fixed-effect pool"),
                 lab2=c("1,893 / 498,455","396 / 418,625",""),
                 OR=meta$OR, lo=meta$OR_l95, hi=meta$OR_u95)
Xb <- function(v) 28 + (log(v)-log(1.0))/(log(4.3)-log(1.0))*(60-28)
pb <- ggplot() + coord_fixed(xlim=c(0,100), ylim=c(0,33), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0)) +
  annotate("segment", x=Xb(1), xend=Xb(1), y=3.8, yend=31.5, linetype=2, colour=pal["grey"], linewidth=0.3) +
  annotate("segment", x=28, xend=60, y=3.8, yend=3.8, colour=pal["ink"], linewidth=0.25)
for (t in c(1.5,2,3,4)) {
  pb <- pb + annotate("segment", x=Xb(t), xend=Xb(t), y=3.8, yend=5.0, linewidth=0.25, colour=pal["ink"]) +
    annotate("text", x=Xb(t), y=2.1, label=format(t, nsmall=1), size=fs(8.5), colour=pal["ink"], family=FONT)
}
for (i in seq_len(nrow(db))) {
  r <- db[i]
  pb <- pb + annotate("segment", x=Xb(r$lo), xend=Xb(r$hi), y=r$y, yend=r$y, colour=c(pal["accent"],pal["primary"],pal["ink"])[i], linewidth=0.45) +
    annotate("segment", x=Xb(r$lo), xend=Xb(r$lo), y=r$y-0.8, yend=r$y+0.8, colour=pal["ink"], linewidth=0.25) +
    annotate("segment", x=Xb(r$hi), xend=Xb(r$hi), y=r$y-0.8, yend=r$y+0.8, colour=pal["ink"], linewidth=0.25)
  if (i==1) pb <- pb + annotate("point", x=Xb(r$OR), y=r$y, shape=23, size=2.2, fill=pal["accent"], colour=pal["ink"], stroke=0.3)
  if (i==2) pb <- pb + annotate("point", x=Xb(r$OR), y=r$y, shape=16, size=1.8, colour=pal["primary"])
  if (i==3) pb <- pb + annotate("point", x=Xb(r$OR), y=r$y, shape=22, size=2.0, fill="white", colour=pal["ink"], stroke=0.4)
  pb <- pb + annotate("text", x=0.5, y=r$y+1.4, label=r$lab1, hjust=0, vjust=0.5, size=fs(8.5), fontface=ifelse(i==3,"bold","plain"), colour=pal["ink"], family=FONT) +
    annotate("text", x=0.5, y=r$y-1.8, label=r$lab2, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink_grey"], family=FONT) +
    annotate("text", x=62, y=r$y+1.4, label=sprintf("%.2f (%.2f-%.2f)", r$OR, r$lo, r$hi), hjust=0, vjust=0.5, size=fs(8.5), fontface=ifelse(i==3,"bold","plain"), colour=pal["ink"], family=FONT) +
    annotate("text", x=62, y=r$y-1.8, label=plab(meta$P[i]), parse=TRUE, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink_grey"], family=FONT)
}

cs_sum <- as.data.table(fread(file.path(rdir,"t2d_pituitary_susie_summary.tsv")))
diag <- fread(file.path(rdir,"susie_fit_diagnostics.tsv"))
j_main <- which.max(cs_sum$PP.H4.abf)
h4_1 <- cs_sum$PP.H4.abf[j_main]
others <- cs_sum$PP.H4.abf[-j_main]
max_o <- max(others)
lead_pos_s <- cs_sum$hit1[j_main]
pip_tab_s <- fread(file.path(rdir,"fig2_susie_pip.tsv"))
pip_lead <- pip_tab_s$pip_t2d[match(lead_pos_s, pip_tab_s$pos)]
eo_ <- floor(log10(max_o)); mo_ <- sprintf("%.1f", max_o/10^eo_)
max_lbl <- parse(text=sprintf('%s %%*%% 10^{%d}', mo_, eo_))
xl <- function(v) 42 + (log10(v)-(-8))/(0-(-8))*(90-42)
pc <- ggplot() + coord_fixed(xlim=c(0,98), ylim=c(0,31), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0)) +
  annotate("segment", x=xl(1e-8), xend=xl(1), y=6.5, yend=6.5, colour=pal["ink"], linewidth=0.25) +
  annotate("segment", x=xl(1), xend=xl(1), y=6.5, yend=27.5, linetype=2, colour=pal["grey"], linewidth=0.3)
for (tv in c(1e-8,1e-6,1e-4,0.01,1)) {
  labv <- if (tv==1) "1" else parse(text=sprintf("10^{%d}", round(log10(tv))))
  pc <- pc + annotate("segment", x=xl(tv), xend=xl(tv), y=6.5, yend=7.8, linewidth=0.25, colour=pal["ink"]) +
    annotate("text", x=xl(tv), y=4.9, label=labv, parse=TRUE, size=fs(8.5), colour=pal["ink"], family=FONT)
}
pc <- pc +
  annotate("point", x=xl(others), y=11.5, shape=16, size=1.6, colour=pal["grey"]) +
  annotate("point", x=xl(h4_1), y=23.5, shape=23, size=2.5, fill=pal["primary"], colour=pal["ink"], stroke=0.3) +
  annotate("text", x=1, y=25.2, label="rs76895963 CS pair", hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=1, y=21.2, label=sprintf("PP.H4 = %.3f (PIP %.3f)", h4_1, pip_lead), hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=1, y=13.2, label=sprintf("%d other T2D CS pairs", length(others)), hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=61, y=13.4, label="max PP.H4", hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink_grey"], family=FONT) +
  annotate("text", x=61, y=9.8, label=max_lbl, parse=TRUE, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=66, y=1.2, label="PP.H4 (log scale)", size=fs(8.5), colour=pal["ink"], family=FONT)

mr <- fread(file.path(rdir,"mr_external_results.tsv"))
mr <- mr[method %in% c("IVW random","Weighted median","MR-Egger slope")]
mr[, mgroup := factor(method, levels=c("IVW random","Weighted median","MR-Egger slope"), labels=c("IVW","WM","Egger"))]
base_y <- c(BMI=1, HEIGHT=2, T2D=3)
mr[, y := base_y[exposure]]
mr[mgroup=="IVW", y := y + 0.25]; mr[mgroup=="Egger", y := y - 0.25]
ivwr <- mr[mgroup=="IVW"]; wmr <- mr[mgroup=="WM"]
pd <- ggplot(mr, aes(x=beta, y=y)) +
  annotate("segment", x=0, xend=0, y=0.45, yend=3.45, linetype=2, colour=pal["grey"], linewidth=0.3) +
  geom_errorbar(aes(xmin=beta-1.96*se, xmax=beta+1.96*se, colour=mgroup), width=0, orientation="y", linewidth=0.3) +
  geom_point(aes(colour=mgroup, shape=mgroup, fill=mgroup), size=1.8, stroke=0.4) +
  scale_colour_manual(values=c(IVW=unname(pal["primary"]), WM=unname(pal["accent"]), Egger=unname(pal["ink_grey"]))) +
  scale_fill_manual(values=c(IVW=unname(pal["primary"]), WM="white", Egger="white")) +
  scale_shape_manual(values=c(IVW=16, WM=21, Egger=22)) +
  annotate("text", x=0.33, y=3.65, label="IVW P", hjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=0.45, y=3.65, label="WM P", hjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
  annotate("text", x=0.33, y=base_y, label=sprintf("%.3f", ivwr$pval[match(names(base_y), ivwr$exposure)]), hjust=0.5, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("text", x=0.45, y=base_y, label=sprintf("%.2f", wmr$pval[match(names(base_y), wmr$exposure)]), hjust=0.5, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  scale_x_continuous(limits=c(-0.26,0.50), breaks=c(-0.2,0,0.2), labels=c("-0.2","0","0.2"), expand=c(0,0)) +
  scale_y_continuous(limits=c(0.45,3.88), breaks=1:3,
                     labels=c(sprintf("BMI (k = %d)", ivwr$nsnp[ivwr$exposure=="BMI"]),
                              sprintf("Height (k = %s)", format(ivwr$nsnp[ivwr$exposure=="HEIGHT"], big.mark=",", scientific=FALSE)),
                              sprintf("T2D (k = %d)", ivwr$nsnp[ivwr$exposure=="T2D"])), expand=c(0,0)) +
  labs(x="MR estimate (log OR per unit liability)", y=NULL) + theme_hg(base_size=9) +
  theme(axis.line.y=element_blank(), axis.ticks.y=element_blank(),
        axis.text=element_text(size=8.5, colour=pal["ink"]), axis.title.x=element_text(size=8.5, colour=pal["ink"]))

cv <- ggdraw()
cv <- place(cv, pa, 0, 128, 119, 56, W, H)
cv <- place(cv, pb, 7, 92, 108, 33, W, H)
cv <- place(cv, pc, 7, 54, 108, 33, W, H)
cv <- place(cv, pd, 14, 4, 103, 38, W, H)
cv <- cv + draw_grob(pointsGrob(x=19/W, y=46.8/H, pch=16, size=unit(2,"mm"), gp=gpar(col=pal["primary"]))) +
  draw_grob(textGrob("IVW (random)", x=21.2/W, y=46.8/H, hjust=0, vjust=0.5, gp=gpar(fontsize=8.5, fontfamily=FONT, col="#111111"))) +
  draw_grob(pointsGrob(x=44/W, y=46.8/H, pch=21, size=unit(2,"mm"), gp=gpar(col=pal["accent"], fill="white"))) +
  draw_grob(textGrob("WM", x=46.2/W, y=46.8/H, hjust=0, vjust=0.5, gp=gpar(fontsize=8.5, fontfamily=FONT, col="#111111"))) +
  draw_grob(pointsGrob(x=54/W, y=46.8/H, pch=22, size=unit(2,"mm"), gp=gpar(col=pal["ink_grey"], fill="white"))) +
  draw_grob(textGrob("Egger", x=56.2/W, y=46.8/H, hjust=0, vjust=0.5, gp=gpar(fontsize=8.5, fontfamily=FONT, col="#111111")))
cv <- lab(cv, "a", 2, H-1, W, H)
cv <- lab(cv, "b", 1.5, 124.8, W, H)
cv <- lab(cv, "c", 1.5, 86.5, W, H)
cv <- lab(cv, "d", 1.5, 47.5, W, H)
save_hg(cv, "Fig5", W, H)
