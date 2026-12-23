suppressPackageStartupMessages({library(data.table)})
args <- commandArgs(trailingOnly = FALSE)
filearg <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- dirname(dirname(normalizePath(filearg[1])))
ddir <- file.path(root, "derived_data")
odir <- file.path(root, "results")
dir.create(odir, showWarnings = FALSE, recursive = TRUE)

scale <- 0.1929
fg <- fread(file.path(ddir, "ccnd2_all_endpoints_counts.tsv"))[pheno == "CD2_BENIGN_PITUITARY_CRANIPHAR"]
uk <- fread(file.path(ddir, "external_replication_panukb.tsv"))[phenotype_key == "phecode_227.3"]
b1 <- fg$beta * scale
se1 <- fg$se * scale
b2 <- uk$beta_EUR
se2 <- uk$se_EUR
w1 <- 1 / se1^2
w2 <- 1 / se2^2
b <- (w1 * b1 + w2 * b2) / (w1 + w2)
se <- sqrt(1 / (w1 + w2))
Q <- w1 * (b1 - b)^2 + w2 * (b2 - b)^2
p <- 2 * pnorm(-abs(b / se))
pq <- pchisq(Q, 1, lower.tail = FALSE)
zc <- qnorm(0.975)
out <- data.table(
  cohort = c("FinnGen R12", "Pan-UKB phecode 227.3", "Fixed-effect pool"),
  beta = c(b1, b2, b),
  se = c(se1, se2, se),
  OR = exp(c(b1, b2, b)),
  OR_l95 = exp(c(b1, b2, b) - zc * c(se1, se2, se)),
  OR_u95 = exp(c(b1, b2, b) + zc * c(se1, se2, se)),
  P = c(fg$p, uk$pval_EUR, p),
  Q = c(NA, NA, Q),
  Q_df = c(NA, NA, 1),
  Q_p = c(NA, NA, pq)
)
fwrite(out, file.path(odir, "meta_replication.tsv"), sep = "\t")
cat("replication meta written\n")
