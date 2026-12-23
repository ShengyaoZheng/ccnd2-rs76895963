suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
filearg <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- dirname(dirname(normalizePath(filearg[1])))
ddir <- file.path(root, "derived_data")
hdir <- file.path(root, "results", "harmonised")
dir.create(hdir, showWarnings = FALSE, recursive = TRUE)

out <- fread(file.path(ddir, "finngen_pit_variants_ext.tsv"))
stopifnot(!anyDuplicated(out$rsid))
out <- out[, .(rsid, pos_chr = chrom, pos_hg38 = pos, ref, alt, beta_out_raw = beta, se_out_raw = se, af_out_raw = af)]

harm <- function(ex, ea, nea, eaf, bx, sx) {
  m <- merge(ex, out, by.x = "SNP", by.y = "rsid")
  a_ea <- toupper(m[[ea]]); a_nea <- toupper(m[[nea]])
  r <- toupper(m$ref); a <- toupper(m$alt)
  same <- a_ea == a & a_nea == r
  flip <- a_ea == r & a_nea == a
  m <- m[same | flip]
  fl <- flip[same | flip]
  m[, beta_out := ifelse(fl, -beta_out_raw, beta_out_raw)]
  m[, se_out := se_out_raw]
  m[, eaf_out_ea := ifelse(fl, 1 - af_out_raw, af_out_raw)]
  pal <- paste0(toupper(m[[ea]]), toupper(m[[nea]])) %in% c("AT", "TA", "CG", "GC")
  m[, delta_eaf := abs(get(eaf) - eaf_out_ea)]
  m <- m[!(pal & delta_eaf > 0.2)]
  m[, beta_exp := get(bx)]
  m[, se_exp := get(sx)]
  m[, eaf_exp := get(eaf)]
  m[, .(SNP, ea = toupper(get(ea)), nea = toupper(get(nea)), pos_chr, pos_hg38, beta_exp, se_exp, beta_out, se_out, eaf_exp, eaf_out_ea)]
}

h <- harm(fread(file.path(ddir, "height_top3290.txt.gz")),
          "Tested_Allele", "Other_Allele", "Freq_Tested_Allele_in_HRS", "BETA_COJO", "SE_COJO")
b <- harm(fread(file.path(ddir, "bmi_top941.txt.gz")),
          "Tested_Allele", "Other_Allele", "Freq_Tested_Allele_in_HRS", "BETA_COJO", "SE_COJO")

t0 <- fread(file.path(ddir, "diagram_t2d_finngen_pit.tsv"))
m0 <- t0
r <- toupper(m0$o_ref); a <- toupper(m0$o_alt)
ea <- toupper(m0$EA); nea <- toupper(m0$NEA)
same <- ea == a & nea == r
flip <- ea == r & nea == a
m0 <- m0[same | flip]
fl <- flip[same | flip]
m0[, beta_out := ifelse(fl, -o_beta, o_beta)]
m0[, se_out := o_se]
m0[, eaf_out_ea := ifelse(fl, 1 - o_eaf, o_eaf)]
m0[, pal := paste0(toupper(EA), toupper(NEA)) %in% c("AT", "TA", "CG", "GC")]
m0[, delta_eaf := abs(EAF - eaf_out_ea)]
m0 <- m0[!(pal & delta_eaf > 0.2)]
t <- m0[, .(SNP, ea = toupper(EA), nea = toupper(NEA), pos_chr = Chr, pos_hg38 = Pos_hg38, beta_exp = Beta, se_exp = SE, beta_out, se_out, eaf_exp = EAF, eaf_out_ea)]

for (nm in c("T2D", "HEIGHT", "BMI")) {
  d <- switch(nm, T2D = t, HEIGHT = h, BMI = b)
  d <- d[is.finite(beta_exp) & is.finite(se_exp) & is.finite(beta_out) & is.finite(se_out) & beta_exp != 0]
  stopifnot(!anyNA(d$pos_hg38), !anyDuplicated(d$SNP))
  d[, rat := beta_out / beta_exp]
  d[, se_rat := se_out / abs(beta_exp)]
  fwrite(d, file.path(hdir, paste0("mr_ext_", nm, "_harmonised.tsv")), sep = "\t")
  cat(nm, "harmonised instruments before locus exclusion:", nrow(d), "\n")
}
