suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(data.table)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here,"00_palette.R")); source(file.path(here,"01_theme.R")); source(file.path(here,"02_helpers.R"))
source(file.path(here,"03_icons.R")); source(file.path(here,"04_connect.R"))
W <- 119; H <- 136

eg <- fread(file.path(data_dir,"eqtl/gtex_v10_CCND2_eGene_by_tissue.tsv"))
eg[, egene := qval < 0.05]
eg[, rs := rs_id_dbSNP155_GRCh38p13 == "rs76895963"]
eg[, cat := ifelse(egene & rs, 1, ifelse(egene & !rs, 2, ifelse(!egene & rs, 3, 4)))]
short <- c(
 Brain_Cerebellar_Hemisphere="Cerebellar hemisphere", Brain_Cerebellum="Cerebellum",
 Brain_Nucleus_accumbens_basal_ganglia="Nucleus accumbens", Brain_Cortex="Cortex",
 Brain_Hypothalamus="Hypothalamus", Brain_Frontal_Cortex_BA9="Frontal cortex",
 Brain_Caudate_basal_ganglia="Caudate", Brain_Amygdala="Amygdala",
 Brain_Substantia_nigra="Substantia nigra", Brain_Putamen_basal_ganglia="Putamen",
 Brain_Anterior_cingulate_cortex_BA24="ACC (BA24)", Brain_Hippocampus="Hippocampus",
 `Brain_Spinal_cord_cervical_c-1`="Spinal cord c-1", Pituitary="Pituitary",
 Artery_Tibial="Tibial artery", Artery_Coronary="Coronary artery", Artery_Aorta="Aorta",
 Small_Intestine_Terminal_Ileum="Terminal ileum", Esophagus_Muscularis="Esophagus - muscularis",
 Esophagus_Gastroesophageal_Junction="Esophagus - GE junction", Esophagus_Mucosa="Esophagus - mucosa",
 Stomach="Stomach", Colon_Sigmoid="Colon - sigmoid", Colon_Transverse="Colon - transverse", Pancreas="Pancreas",
 Kidney_Cortex="Kidney - cortex", Prostate="Prostate", Vagina="Vagina", Ovary="Ovary",
 Breast_Mammary_Tissue="Breast - mammary", Testis="Testis", Uterus="Uterus",
 Skin_Sun_Exposed_Lower_leg="Skin - sun-exposed leg", Skin_Not_Sun_Exposed_Suprapubic="Skin - suprapubic",
 `Cells_EBV-transformed_lymphocytes`="EBV-lymphoblastoid", Whole_Blood="Whole blood", Spleen="Spleen",
 Heart_Atrial_Appendage="Atrial appendage", Heart_Left_Ventricle="Left ventricle",
 Muscle_Skeletal="Skeletal muscle", Cells_Cultured_fibroblasts="Cultured fibroblasts",
 Adipose_Subcutaneous="Adipose - subcutaneous", Adipose_Visceral_Omentum="Adipose - visceral",
 Liver="Liver", Nerve_Tibial="Nerve - tibial", Lung="Lung", Thyroid="Thyroid",
 Adrenal_Gland="Adrenal gland", Bladder="Bladder", Minor_Salivary_Gland="Minor salivary gland")
grps <- list(
 "Brain"=c("Brain_Cerebellar_Hemisphere","Brain_Cerebellum","Brain_Nucleus_accumbens_basal_ganglia","Brain_Cortex","Brain_Hypothalamus","Brain_Frontal_Cortex_BA9","Brain_Caudate_basal_ganglia","Brain_Amygdala","Brain_Substantia_nigra","Brain_Putamen_basal_ganglia","Brain_Anterior_cingulate_cortex_BA24","Brain_Hippocampus","Brain_Spinal_cord_cervical_c-1"),
 "Pituitary"="Pituitary",
 "Vascular"=c("Artery_Tibial","Artery_Coronary","Artery_Aorta"),
 "Gut / pancreas"=c("Small_Intestine_Terminal_Ileum","Esophagus_Muscularis","Esophagus_Gastroesophageal_Junction","Esophagus_Mucosa","Stomach","Colon_Sigmoid","Colon_Transverse","Pancreas"),
 "Kidney"="Kidney_Cortex",
 "Reproductive"=c("Prostate","Vagina","Ovary","Breast_Mammary_Tissue","Testis","Uterus"),
 "Skin"=c("Skin_Sun_Exposed_Lower_leg","Skin_Not_Sun_Exposed_Suprapubic"),
 "Blood / immune"=c("Cells_EBV-transformed_lymphocytes","Whole_Blood","Spleen"),
 "Muscle / heart"=c("Heart_Atrial_Appendage","Heart_Left_Ventricle","Muscle_Skeletal"),
 "Other"=c("Cells_Cultured_fibroblasts","Adipose_Subcutaneous","Adipose_Visceral_Omentum","Liver","Nerve_Tibial","Lung","Thyroid","Adrenal_Gland","Bladder","Minor_Salivary_Gland"))
colmap <- c("Brain"=1,"Pituitary"=1,"Vascular"=1,"Gut / pancreas"=1,"Kidney"=1,
            "Reproductive"=2,"Skin"=2,"Blood / immune"=2,"Muscle / heart"=2,"Other"=2)
c0s <- c(1.5, 62); pl0 <- c(39.0, 100.0); xr <- 14.0
xxfun <- function(v, col) pl0[col] + (v+0.8)/3.0*xr
q_pit <- eg$qval[eg$tissue=="Pituitary"]; q_pan <- eg$qval[eg$tissue=="Pancreas"]
rows_df <- list(); spans <- list()
cur <- c(121.5,121.5)
for (g in names(grps)) {
  cc <- colmap[[g]]
  top <- cur[cc]; hdr_y <- cur[cc] - 1.65
  cur[cc] <- cur[cc] - 4.0
  sub <- eg[tissue %in% grps[[g]]][order(-slope)]
  stopifnot(nrow(sub)==length(grps[[g]]))
  for (i in 1:nrow(sub)) {
    ys <- cur[cc] - 3.05/2
    lbl <- gsub(" - ", " ", short[[sub$tissue[i]]])
    is_q <- sub$tissue[i] %in% c("Pituitary", "Pancreas")
    if (sub$tissue[i]=="Pituitary") {
      eq_ <- floor(log10(q_pit)); mq_ <- q_pit/10^eq_
      ms_ <- sub("\\.?0+$", "", sprintf("%.2f", mq_))
      lbl <- sprintf('"Pituitary (" * italic(q) * " = " * %s %%*%% 10^{%d} * ")"', ms_, eq_)
    }
    if (sub$tissue[i]=="Pancreas") lbl <- sprintf('"Pancreas (" * italic(q) * " = " * %.2f * ")"', q_pan)
    rows_df[[length(rows_df)+1]] <- data.table(group=g, tissue=sub$tissue[i], lab=lbl, is_q=is_q, col=cc, y=ys, slope=sub$slope[i], cat=sub$cat[i])
    cur[cc] <- cur[cc] - 3.05
  }
  bot <- cur[cc]
  spans[[length(spans)+1]] <- data.table(group=g, col=cc, top=top, bottom=bot, hdr_y=hdr_y)
  cur[cc] <- cur[cc] - 0.9
}
rd <- rbindlist(rows_df); sp <- rbindlist(spans)

p <- ggplot() + coord_fixed(xlim=c(0,W), ylim=c(0,H), clip="off") + theme_canvas() +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0))
for (i in 1:nrow(sp)) {
  c0 <- c0s[sp$col[i]]
  p <- p + annotate("rect", xmin=c0+0.7, xmax=c0+1.5, ymin=sp$bottom[i]+0.4, ymax=sp$top[i]-0.4, fill=pal["primary"], colour=NA) +
    annotate("text", x=c0+3.5, y=sp$hdr_y[i], label=sprintf("%s  (n = %d)", sp$group[i], sum(rd$group==sp$group[i])),
             hjust=0, size=fs(8.5), fontface="bold", colour=pal["ink"], family=FONT)
}
for (cc in 1:2) {
  x0 <- pl0[cc]; x1 <- x0+xr
  p <- p + annotate("segment", x=x0, xend=x1, y=12.5, yend=12.5, linewidth=0.25, colour=pal["ink"]) +
    annotate("segment", x=xxfun(0,cc), xend=xxfun(0,cc), y=12.5, yend=123.0, linetype=2, colour=pal["grey"], linewidth=0.25)
  for (t in c(0,1,2)) {
    p <- p + annotate("segment", x=xxfun(t,cc), xend=xxfun(t,cc), y=12.5, yend=11.3, linewidth=0.25, colour=pal["ink"]) +
      annotate("text", x=xxfun(t,cc), y=9.4, label=sprintf("%.0f",t), size=fs(8.5), colour=pal["ink"], family=FONT)
  }
}
p <- p + annotate("text", x=59.5, y=4.2, label="Top cis-eQTL slope per allele (GTEx v10)", size=fs(9), colour=pal["ink"], family=FONT)
for (i in 1:nrow(rd)) {
  r <- rd[i]; x0 <- xxfun(0, r$col); xp <- xxfun(r$slope, r$col); labx <- c0s[r$col] + (if (r$tissue=="Pituitary") 35.2 else 33.0)
  p <- p + annotate("segment", x=x0, xend=xp, y=r$y, yend=r$y, colour=pal["grey"], linewidth=0.25)
  if (r$cat==1) p <- p + annotate("point", x=xp, y=r$y, shape=16, size=1.25, colour=pal["primary"])
  if (r$cat==2) p <- p + annotate("point", x=xp, y=r$y, shape=21, size=1.3, fill="white", colour=pal["primary"], stroke=0.5)
  if (r$cat==3) p <- p + annotate("point", x=xp, y=r$y, shape=16, size=1.25, colour="#595959")
  if (r$cat==4) p <- p + annotate("point", x=xp, y=r$y, shape=4, size=1.2, colour=pal["ink_grey"], stroke=0.5)
  tf <- if (r$tissue %in% c("Pituitary","Pancreas")) "bold" else "plain"
  p <- p + annotate("text", x=labx+1.5, y=r$y, label=r$lab, parse=isTRUE(r$is_q), hjust=1, vjust=0.5, size=fs(8.5), colour=pal["ink"], fontface=tf, family=FONT)
}
ly1 <- 132.0; ly2 <- 127.2
p <- p + annotate("point", x=6, y=ly1, shape=16, size=1.4, colour=pal["primary"]) +
  annotate("text", x=8, y=ly1, label="eGene, rs76895963 top", hjust=0, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("point", x=64, y=ly1, shape=21, size=1.4, fill="white", colour=pal["primary"], stroke=0.5) +
  annotate("text", x=66, y=ly1, label="eGene, other top", hjust=0, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("point", x=6, y=ly2, shape=16, size=1.4, colour="#595959") +
  annotate("text", x=8, y=ly2, label="Non-eGene, rs76895963 top", hjust=0, size=fs(8.5), colour=pal["ink"], family=FONT) +
  annotate("point", x=64, y=ly2, shape=4, size=1.2, colour=pal["ink_grey"], stroke=0.5) +
  annotate("text", x=66, y=ly2, label="Non-eGene, other top", hjust=0, size=fs(8.5), colour=pal["ink"], family=FONT)
save_hg(p, "Fig7", W, H)
