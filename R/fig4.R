suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119; H <- 188
d <- fread(file.path(data_dir,"ccnd2_all_endpoints_counts.tsv"))
b_scale <- 0.1929
d[, `:=`(beta_a=beta*b_scale, lo_a=ci_low*b_scale, hi_a=ci_high*b_scale)]
grp <- list(
  "Glycaemic / diabetes"=c("T2D","T2D_WIDE","KELA_DIAB_INSUL_EXMORE","GEST_DIABETES"),
  "Cardiometabolic / renal"=c("RX_STATIN","E4_HYPERLIPNAS","N14_CHRONKIDNEYDIS","E4_LIPOPROT","E4_HYPERCHOL","C_STROKE","E4_METABOLIA"),
  "Growth / anthropometric"=c("BMI_IRN","WEIGHT_IRN","HEIGHT_IRN"),
  "Endocrine / bone"=c("E4_ENDOGLAND","M13_OSTEOPOROSIS","E4_PARATHYRO","E4_HYPERPARA","N14_AMENORRHEAPRIM","CD2_BENIGN_ENDOCRINE_OTH","E4_HYPERPIT","E4_HYPERPRO","CD2_BENIGN_PITUITARY_CRANIPHAR","E4_ACROMEG"),
  "Other"=c("N14_HYPERTROPHYBREAST","N14_HYPERTROPHYBREAST_BOTH","O15_PRETERM","O15_PREG_OTHER_MAT_DISORD","J10_UPPERDIS","K11_PULPITIS_1_ONLYAVO","FALLS","J10_LOWCHRON","J10_ASTHMACOPDKELA","I9_DISVEINLYMPH","M13_OSTEOCHONDRO","MIGRAINE_TRIPTAN","I9_VARICVE","I9_AF","J10_VOCALLARYNX","I9_VEINSOTH","I9_AF_REIMB","AB1_ERYSIPELAS","J10_SEPTDEV","CD2_BENIGN_TRANSVERSE_COLON"))
dn <- c(T2D="Type 2 diabetes", T2D_WIDE="Type 2 diabetes, wide definition", KELA_DIAB_INSUL_EXMORE="Diabetes, insulin-treated",
  GEST_DIABETES="Gestational diabetes", RX_STATIN="Statin use", E4_HYPERLIPNAS="Hyperlipidaemia, other/unspecified",
  N14_CHRONKIDNEYDIS="Chronic kidney disease", E4_LIPOPROT="Lipoprotein disorders", E4_HYPERCHOL="Hypercholesterolaemia",
  C_STROKE="Stroke", E4_METABOLIA="Metabolic disorders", BMI_IRN="Body mass index", WEIGHT_IRN="Weight", HEIGHT_IRN="Height",
  E4_ENDOGLAND="Other endocrine gland disorders", M13_OSTEOPOROSIS="Osteoporosis", E4_PARATHYRO="Parathyroid disorders",
  E4_HYPERPARA="Hyperparathyroidism", N14_AMENORRHEAPRIM="Amenorrhoea", CD2_BENIGN_ENDOCRINE_OTH="Other benign endocrine neoplasm",
  E4_HYPERPIT="Pituitary hyperfunction", E4_HYPERPRO="Hyperprolactinaemia", CD2_BENIGN_PITUITARY_CRANIPHAR="Benign pituitary neoplasm",
  E4_ACROMEG="Acromegaly / gigantism", N14_HYPERTROPHYBREAST="Breast hypertrophy", N14_HYPERTROPHYBREAST_BOTH="Breast hypertrophy, both sexes",
  O15_PRETERM="Preterm labour and delivery", O15_PREG_OTHER_MAT_DISORD="Other maternal disorder of pregnancy", J10_UPPERDIS="Other upper respiratory disease",
  K11_PULPITIS_1_ONLYAVO="Dental pulpitis (primary care)", FALLS="Falls", J10_LOWCHRON="Chronic lower respiratory disease",
  J10_ASTHMACOPDKELA="Asthma / COPD (KELA 203)", I9_DISVEINLYMPH="Venous / lymphatic disease", M13_OSTEOCHONDRO="Osteopathies and chondropathies",
  MIGRAINE_TRIPTAN="Migraine, triptan use", I9_VARICVE="Varicose veins", I9_AF="Atrial fibrillation/flutter", J10_VOCALLARYNX="Vocal cord/larynx + other URT",
  I9_VEINSOTH="Other venous disorders", I9_AF_REIMB="Atrial fibrillation/flutter, reimbursed", AB1_ERYSIPELAS="Erysipelas",
  J10_SEPTDEV="Deviated nasal septum", CD2_BENIGN_TRANSVERSE_COLON="Benign transverse colon neoplasm")

x0 <- 60; x1 <- 102; bmin <- -0.62; bmax <- 1.42
X <- function(b) x0 + (b-bmin)/(bmax-bmin)*(x1-x0)
p <- ggplot() + coord_fixed(xlim=c(0,W), ylim=c(0,H), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0))
p <- p + annotate("segment", x=x0, xend=x1, y=11.5, yend=11.5, linewidth=0.25, colour=pal["ink"]) +
  annotate("text", x=(x0+x1)/2, y=4.8, label="Effect per rs76895963-G allele (log OR or SD)", size=fs(9), colour=pal["ink"], family=FONT)
for (t in c(-0.6,-0.3,0,0.3,0.6,0.9,1.2)) {
  p <- p + annotate("segment", x=X(t), xend=X(t), y=11.5, yend=12.8, linewidth=0.25, colour=pal["ink"]) +
    annotate("text", x=X(t), y=9.2, label=sprintf("%.1f", t), size=fs(8.5), colour=pal["ink"], family=FONT)
}
p <- p + annotate("segment", x=X(0), xend=X(0), y=13.0, yend=178.5, linetype=2, colour=pal["grey"], linewidth=0.3)

icons <- c("Glycaemic / diabetes"="pancreas_g","Cardiometabolic / renal"="heart_g",
           "Growth / anthropometric"="person_g","Endocrine / bone"="bone_g","Other"="balance_g")
cur <- 180.5; rows <- list(); lanes <- list()
for (g in names(grp)) {
  top <- cur; hdr_y <- cur - 2.0
  cur <- cur - 4.0
  p <- p + annotate("text", x=7.5, y=hdr_y, label=sprintf("%s  (n = %d)", g, length(grp[[g]])), hjust=0, vjust=0.5, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT) +
    annotate("segment", x=7.5, xend=116, y=cur+0.1, yend=cur+0.1, colour=pal["grey_tint"], linewidth=0.25)
  p <- add_icon(p, icons[[g]], 4.2, hdr_y, 4.0, col=pal["primary"])
  rowstart <- cur - 0.1
  cur <- rowstart - length(grp[[g]])*3.2
  bottom <- cur
  lanes[[g]] <- c(top,bottom)
  for (j in seq_along(grp[[g]])) {
    ph <- grp[[g]][j]
    ys <- rowstart - (j-0.5)*3.2
    rows[[ph]] <- ys
    b <- d$beta_a[d$pheno==ph]; lo <- d$lo_a[d$pheno==ph]; hi <- d$hi_a[d$pheno==ph]
    stopifnot(length(b)==1)
    col <- if (b<0) pal["primary"] else pal["accent"]
    p <- p + annotate("segment", x=X(lo), xend=X(hi), y=ys, yend=ys, colour=col, linewidth=0.25, alpha=0.65) +
      annotate("segment", x=X(lo), xend=X(lo), y=ys-0.4, yend=ys+0.4, colour=col, linewidth=0.25, alpha=0.8) +
      annotate("segment", x=X(hi), xend=X(hi), y=ys-0.4, yend=ys+0.4, colour=col, linewidth=0.25, alpha=0.8) +
      annotate("segment", x=X(0), xend=X(b), y=ys, yend=ys, colour=col, linewidth=0.3, alpha=0.85)
    if (b<0) p <- p + annotate("point", x=X(b), y=ys, shape=21, size=1.65, fill="white", colour=col, stroke=0.6)
    else     p <- p + annotate("point", x=X(b), y=ys, shape=16, size=1.55, colour=col)
    p <- p + annotate("text", x=55.0, y=ys, label=dn[ph], hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)
  }
  cur <- cur - 0.9
}
for (g in names(lanes)) {
  l <- lanes[[g]]
  p <- p + annotate("rect", xmin=1.0, xmax=1.6, ymin=l[2]+0.6, ymax=l[1]-0.3, fill=pal["primary"], colour=NA)
}
lab_box <- function(cvs, xx, yy, txt) {
  cvs + annotate("label", x=xx, y=yy, label=txt, hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"],
                 fontface="bold", family=FONT, fill="white", linewidth=0, label.r=unit(0,"mm"), label.padding=unit(0.4,"mm"))
}
p <- lab_box(p, X(d$hi_a[d$pheno=="T2D"])+1.5, rows[["T2D"]], sprintf("OR %.3f", exp(d$beta_a[d$pheno=="T2D"])))
p <- lab_box(p, X(d$hi_a[d$pheno=="HEIGHT_IRN"])+1.5, rows[["HEIGHT_IRN"]], sprintf("%+.3f SD", d$beta_a[d$pheno=="HEIGHT_IRN"]))
p <- lab_box(p, X(d$hi_a[d$pheno=="CD2_BENIGN_PITUITARY_CRANIPHAR"])+1.5, rows[["CD2_BENIGN_PITUITARY_CRANIPHAR"]], sprintf("OR %.3f", exp(d$beta_a[d$pheno=="CD2_BENIGN_PITUITARY_CRANIPHAR"])))
p <- lab_box(p, X(d$hi_a[d$pheno=="E4_ACROMEG"])+1.5, rows[["E4_ACROMEG"]], sprintf("OR %.2f", exp(d$beta_a[d$pheno=="E4_ACROMEG"])))
n_risk <- sum(d$beta_a>0); n_prot <- sum(d$beta_a<0)
p <- p + annotate("point", x=45, y=185.2, shape=16, size=1.8, colour=pal["accent"]) +
  annotate("text", x=47, y=185.2, label=sprintf("Risk-increasing (n = %d)", n_risk), hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("point", x=85, y=185.2, shape=21, size=1.8, fill="white", colour=pal["primary"], stroke=0.6) +
  annotate("text", x=87, y=185.2, label=sprintf("Protective (n = %d)", n_prot), hjust=0, vjust=0.5, size=fs(8.5), colour=pal["ink"], family=FONT)
save_hg(p, "Fig4", W, H)
