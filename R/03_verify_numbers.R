suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
filearg <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- dirname(dirname(normalizePath(filearg[1])))
ddir <- file.path(root, "derived_data")
odir <- file.path(root, "results")
pass_n <- 0L
chk <- function(name, cond) {
  if (!isTRUE(cond)) stop(paste("FAIL:", name))
  pass_n <<- pass_n + 1L
  cat("PASS:", name, "\n")
}

cnt <- fread(file.path(ddir, "ccnd2_all_endpoints_counts.tsv"))
cnt[, `:=`(ba=beta*0.1929, lo=ci_low*0.1929, hi=ci_high*0.1929)]
sc_sum <- fread(file.path(ddir,"scan_design_summary.tsv"))
col_full <- fread(file.path(ddir,"phenome_coloc_summary.tsv"))
sv <- function(nm) as.numeric(sc_sum$value[sc_sum$metric==nm])
chk("44 phenome-wide endpoints with 29 risk-increasing and 15 protective", nrow(cnt)==44 && sum(cnt$beta>0)==29 && sum(cnt$beta<0)==15 && nrow(col_full)==3163 && sum(col_full$H4>=0.8)==1296 && sv("proteins_in_scan")*sv("endpoints_scanned")==sv("tests_total"))

mref <- fread(file.path(ddir, "mr_external_reference.tsv"))
mr <- fread(file.path(odir, "mr_external_results.tsv"))
key <- function(d) paste(d$exposure, d$method, sep="|")
i1 <- match(key(mref), key(mr))
chk("external MR table matches reference (k, beta, se, pval) within 1e-12",
    nrow(mr)==15 && !anyNA(i1) && all(mref$nsnp == mr$nsnp[i1]) &&
    max(abs(mref$beta - mr$beta[i1])) < 1e-12 && max(abs(mref$se - mr$se[i1])) < 1e-12 &&
    max(abs(mref$pval - mr$pval[i1])) < 1e-12)

ps <- fread(file.path(odir, "mr_external_per_snp.tsv"))
has_cols <- all(c("pos_chr","pos_hg38") %in% names(ps)) && nrow(ps) > 0
in_locus <- if (has_cols) !is.na(ps$pos_chr) & !is.na(ps$pos_hg38) & as.character(ps$pos_chr)=="12" & ps$pos_hg38>=3275678 & ps$pos_hg38<=5275678 else TRUE
chk("CCND2 +/-1 Mb locus exclusion verified on explicit GRCh38 coordinates", has_cols && !any(in_locus) && !anyNA(ps$pos_hg38))

hm <- lapply(c("T2D","HEIGHT","BMI"), function(nm) fread(file.path(odir, "harmonised", paste0("mr_ext_", nm, "_harmonised.tsv"))))
names(hm) <- c("T2D","HEIGHT","BMI")
hm_ok <- nrow(hm$T2D)==268 && nrow(hm$HEIGHT)==3266 && nrow(hm$BMI)==930
if (hm_ok) {
  for (nm in names(hm)) {
    d <- hm[[nm]]
    stopifnot(all(c("ea","nea") %in% names(d)))
    is_pal <- paste0(d$ea, d$nea) %in% c("AT","TA","CG","GC")
    if (any(abs(d$eaf_exp[is_pal] - d$eaf_out_ea[is_pal]) > 0.2 + 1e-12)) hm_ok <- FALSE
  }
}
chk("harmonised counts 268/3266/930 and palindromic |EAF difference| all <= 0.2", hm_ok)

mt <- fread(file.path(odir, "meta_replication.tsv"))
z <- qnorm(0.975)
mt_ok <- nrow(mt)==3 && abs(mt$OR[3]-1.77449478931038) < 1e-8 &&
         abs(mt$OR_l95[3] - exp(mt$beta[3]-z*mt$se[3])) < 1e-12 &&
         abs(mt$OR_u95[3] - exp(mt$beta[3]+z*mt$se[3])) < 1e-12
chk("replication meta-analysis pooled OR and exact CI self-consistent", mt_ok)

dg <- fread(file.path(odir, "susie_fit_diagnostics.tsv"))
chk("all seven SuSiE fits converged within iteration limits and non-empty CS",
    nrow(dg)==7 && all(dg$converged) && all(dg$niter <= dg$max_iter_limit) && all(dg$n_cs >= 1))

pqc <- fread(file.path(odir, "pq_pit_susie_summary.tsv"))
pipt <- fread(file.path(odir, "fig2_susie_pip.tsv"))
chk("pQTL and pituitary each single CS with coloc.susie PP.H4 > 0.999999 at rs76895963",
    nrow(pqc)==1 && pqc$PP.H4.abf > 0.999999 && pqc$hit1==4275678 && pqc$hit2==4275678 &&
    pipt$pos[which.max(pipt$pip_pqtl)]==4275678 && pipt$pos[which.max(pipt$pip_pit)]==4275678)

t2c <- fread(file.path(odir, "t2d_pituitary_susie_summary.tsv"))
t2ncs <- dg$n_cs[dg$label=="T2D_panelA"][1]
im <- which.max(t2c$PP.H4.abf)
others <- t2c$PP.H4.abf[-im]
chk("T2D-pituitary SuSiE primary rs76895963 pair H4 > 0.999999 and other pairs H4 < 1e-5",
    nrow(t2c)==t2ncs && t2c$hit1[im]==4275678 && t2c$hit2[im]==4275678 &&
    t2c$PP.H4.abf[im] > 0.999999 && max(others) < 1e-5)

eqcol <- fread(file.path(odir, "pit_eqtl_coloc_results.tsv"))
e_d5 <- eqcol[abs(p12-1e-5)<1e-12]; e_d6 <- eqcol[abs(p12-1e-6)<1e-12]
chk("eQTL coloc.abf with sdY=1 gives PP.H4 > 0.99 at p12=1e-5 and > 0.95 at p12=1e-6",
    nrow(e_d5)==3 && all(e_d5$H4 > 0.99) && nrow(e_d6)==3 && all(e_d6$H4 > 0.95))

eqsu <- fread(file.path(odir, "pit_eqtl_susie_coloc_summary.tsv"))
chk("eQTL coloc.susie gives PP.H4 > 0.9999 with rs76895963 as both hits for all three pairings",
    nrow(eqsu)==3 && all(eqsu$H4 > 0.9999) && all(eqsu$hit_eqtl==4275678) && all(eqsu$hit_other==4275678))

wc <- fread(file.path(odir, "winners_curse.tsv"))
wcl <- wc[.N]
chk("winner's curse inflation at two-sided P=5e-8 cutoff positive and below 0.1%",
    wcl$p_select_two_sided==5e-8 && wcl$inflation_pct > 0 && wcl$inflation_pct < 0.1)

fig_ok <- TRUE
for (i in 1:7) {
  for (ext in c("eps","tif")) {
    fp <- file.path(root, "reproduced_figures", paste0("Fig", i, ".", ext))
    if (!file.exists(fp) || file.info(fp)$size < 10000) fig_ok <- FALSE
  }
}
chk("all seven figures generated in EPS and TIFF formats and non-empty", fig_ok)

cpq <- fread(file.path(odir, "coloc_prior_sensitivity.tsv"))
ct2 <- fread(file.path(odir, "t2d_pituitary_coloc_abf.tsv"))
chk("coloc.abf H4 within [0,1] with expected SNP counts 2730 and 2244",
    nrow(cpq)==3 && all(cpq$nsnps==2730) && all(cpq$H4 > 0.99999) &&
    nrow(ct2)==3 && all(ct2$nsnps==2730) && all(ct2$H4 > 0.99999) &&
    all(fread(file.path(odir, "t2d_height_coloc.tsv"))$nsnps==2244))

si <- fread(file.path(odir, "ccnd2_strict_instruments.tsv"))
ax <- fread(file.path(ddir, "endocrine_axis_summary.tsv"))
pit_ax <- ax[endpoint=="CD2_BENIGN_PITUITARY_CRANIPHAR"]
chk("strict cis instrument is unique rs76895963 and endocrine axis has 12 rows",
    nrow(si)==1 && any(as.matrix(si) == "rs76895963") && nrow(ax)==12 && nrow(pit_ax)==1 && abs(pit_ax$OR[1]-1.73929) < 1e-4)

sdys <- fread(file.path(odir, "eqtl_sdY_sensitivity.tsv"))
eqm <- fread(file.path(odir, "pit_eqtl_coloc_results.tsv"))
s1_sub <- sdys[sdY_value == 1]
mrg <- merge(s1_sub, eqm, by = c("pair", "p12"), suffixes = c("_s4", "_main"))
s75 <- sdys[sdY_value == 0.75 & p12 == 1e-6 & pair == "pituitary_eQTL_vs_pQTL"]
chk("eQTL sdY sensitivity table has 45 rows, sdY=1 matches main coloc.abf and sdY=0.75 p12=1e-6 H4 is 0.73-0.75",
    nrow(sdys) == 45L && nrow(mrg) == 9L && all(abs(mrg$PP_H4 - mrg$H4) < 1e-12) &&
    all(sdys[sdY_mode == "estimated"]$sdY_value > 0.46 & sdys[sdY_mode == "estimated"]$sdY_value < 0.48) &&
    nrow(s75) == 1L && s75$PP_H4 > 0.73 && s75$PP_H4 < 0.75)
cat("all numeric checks passed\n")

