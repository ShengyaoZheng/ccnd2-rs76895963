suppressPackageStartupMessages({library(data.table); library(TwoSampleMR)})

args <- commandArgs(trailingOnly = FALSE)
filearg <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- dirname(dirname(normalizePath(filearg[1])))
odir <- file.path(root, "results")
ddir <- file.path(odir, "harmonised")
dir.create(odir, showWarnings = FALSE, recursive = TRUE)

params <- TwoSampleMR::default_parameters()
params$nboot <- 1000L

res <- list()
pers <- list()
for (nm in c("T2D", "HEIGHT", "BMI")) {
  d <- fread(file.path(ddir, paste0("mr_ext_", nm, "_harmonised.tsv")))
  d <- d[!(as.character(pos_chr) == "12" & pos_hg38 >= 3275678 & pos_hg38 <= 5275678)]
  d <- d[is.finite(beta_exp) & is.finite(beta_out) & is.finite(se_exp) & is.finite(se_out) & beta_exp != 0]
  b_exp <- d$beta_exp; b_out <- d$beta_out; se_exp <- d$se_exp; se_out <- d$se_out
  w <- (b_exp^2) / (se_out^2)
  rat <- b_out / b_exp
  df <- length(b_exp) - 1L
  b_ivw <- sum(w * rat) / sum(w)
  se_ivw <- sqrt(1 / sum(w))
  Q <- sum(w * (rat - b_ivw)^2)
  p_q <- pchisq(Q, df, lower.tail = FALSE)
  phi <- max(1, Q / df)
  se_ivw_re <- sqrt(phi / sum(w))
  egg <- TwoSampleMR::mr_egger_regression(b_exp, b_out, se_exp, se_out, parameters = params)
  set.seed(2026)
  wm <- TwoSampleMR::mr_weighted_median(b_exp, b_out, se_exp, se_out, parameters = params)
  rows <- data.table(
    exposure = nm,
    outcome = "Pituitary neoplasm (FinnGen R12)",
    nsnp = nrow(d),
    method = c("IVW fixed", "IVW random", "Weighted median", "MR-Egger slope", "MR-Egger intercept"),
    beta = c(b_ivw, b_ivw, wm$b[1], egg$b[1], egg$b_i),
    se = c(se_ivw, se_ivw_re, wm$se[1], egg$se[1], egg$se_i),
    pval = c(2 * pnorm(-abs(b_ivw / se_ivw)), 2 * pnorm(-abs(b_ivw / se_ivw_re)),
             wm$pval[1], egg$pval[1], egg$pval_i),
    Q = Q, Q_df = df, Q_p = p_q, I2 = if (Q > 0) max(0, (Q - df) / Q) else 0,
    egg_intercept_p = egg$pval_i
  )
  res[[nm]] <- rows
  d[, `:=`(exposure = nm, Q_overall = Q, Q_df = df, Q_p = p_q)]
  pers[[nm]] <- d[, .(exposure, SNP, pos_chr, pos_hg38, beta_exp, se_exp, beta_out, se_out, rat = beta_out / beta_exp, se_rat = se_out / abs(beta_exp), Q_overall, Q_df, Q_p)]
}
fwrite(rbindlist(res, fill = TRUE), file.path(odir, "mr_external_results.tsv"), sep = "\t")
fwrite(rbindlist(pers, fill = TRUE), file.path(odir, "mr_external_per_snp.tsv"), sep = "\t")
cat("external MR written\n")
