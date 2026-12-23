suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1])
outdir <- file.path(root, "results")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

t2 <- read.delim(file.path(root, "derived_data", "ccnd2_t2d_pituitary_input.tsv"))
d_pq <- list(beta = t2$beta, varbeta = t2$se^2, snp = t2$rsid, position = t2$pos,
             N = t2$n1, MAF = pmin(t2$maf, 1 - t2$maf), type = "quant", sdY = 1)
d_pit <- list(beta = t2$bo, varbeta = t2$seo^2, snp = t2$rsid, position = t2$pos,
              N = t2$n2[1], MAF = pmin(t2$af_alt, 1 - t2$af_alt), s = t2$s2[1], type = "cc")
d_t2 <- list(beta = t2$b_t2d_s, varbeta = t2$se_t2d^2, snp = t2$rsid, position = t2$pos,
             N = 82878 + 403489, MAF = pmin(t2$af_t2d, 1 - t2$af_t2d), s = 82878 / (82878 + 403489), type = "cc")
quiet_abf <- function(a, b, p12) {
  val <- NULL
  invisible(capture.output(val <- suppressWarnings(suppressMessages(coloc.abf(a, b, p1 = 1e-4, p2 = 1e-4, p12 = p12)))) )
  val$summary
}
res <- data.frame()
t2res <- data.frame()
for (p12 in c(1e-6, 1e-5, 1e-4)) {
  s1 <- quiet_abf(d_pq, d_pit, p12)
  s2 <- quiet_abf(d_t2, d_pit, p12)
  res <- rbind(res, data.frame(symbol = "CCND2", p12 = p12, H3 = s1["PP.H3.abf"], H4 = s1["PP.H4.abf"], nsnps = s1["nsnps"]))
  t2res <- rbind(t2res, data.frame(pair = "T2D_vs_pituitary", p12 = p12, H3 = s2["PP.H3.abf"], H4 = s2["PP.H4.abf"], nsnps = s2["nsnps"]))
}
write.table(res, file.path(outdir, "coloc_prior_sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(t2res, file.path(outdir, "t2d_pituitary_coloc_abf.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ht <- read.delim(file.path(root, "upstream", "inputs", "ccnd2_t2d_height_coloc_input.tsv"))
d_q <- list(beta = ht$beta_pqd, varbeta = ht$se_pqd^2, snp = ht$rsid, position = ht$pos,
            N = ht$n_pqd[1], MAF = pmin(ht$maf_pqd, 1 - ht$maf_pqd), type = "quant", sdY = 1)
d_th <- list(beta = ht$bo_t2d, varbeta = ht$se_t2d^2, snp = ht$rsid, position = ht$pos,
             N = 82878 + 403489, MAF = pmin(ht$af_t2d, 1 - ht$af_t2d), s = 82878 / (82878 + 403489), type = "cc")
d_h <- list(beta = ht$bo_ht, varbeta = ht$se_ht^2, snp = ht$rsid, position = ht$pos,
            N = 500348, MAF = pmin(ht$af_ht, 1 - ht$af_ht), type = "quant", sdY = 1)
hres <- data.frame()
for (p12 in c(1e-6, 1e-5, 1e-4)) {
  s1 <- quiet_abf(d_q, d_th, p12)
  s2 <- quiet_abf(d_q, d_h, p12)
  hres <- rbind(hres,
                data.frame(pair = "pQTL_vs_T2D", p12 = p12, H3 = s1["PP.H3.abf"], H4 = s1["PP.H4.abf"], nsnps = s1["nsnps"]),
                data.frame(pair = "pQTL_vs_height", p12 = p12, H3 = s2["PP.H3.abf"], H4 = s2["PP.H4.abf"], nsnps = s2["nsnps"]))
}
write.table(hres, file.path(outdir, "t2d_height_coloc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

x <- read.delim(file.path(root, "derived_data", "ccnd2_pit_eqtl_coloc_input.tsv"))
d_eq <- list(beta = x$beta_eqtl, varbeta = x$se_eqtl^2, snp = x$rsid_q, position = x$pos,
             N = 311, MAF = pmin(x$maf_eqtl, 1 - x$maf_eqtl), type = "quant", sdY = 1)
d_pq2 <- list(beta = x$beta_q, varbeta = x$se_q^2, snp = x$rsid_q, position = x$pos,
              N = 46215, MAF = pmin(x$maf_q, 1 - x$maf_q), type = "quant", sdY = 1)
d_t2e <- list(beta = x$b_t2d_s, varbeta = x$se_t2d^2, snp = x$rsid_q, position = x$pos,
              N = 82878 + 403489, MAF = pmin(x$af_t2d, 1 - x$af_t2d), s = 82878 / (82878 + 403489), type = "cc")
d_pe <- list(beta = x$bo, varbeta = x$seo^2, snp = x$rsid_q, position = x$pos,
             N = 1893 + 498455, MAF = pmin(x$af_alt, 1 - x$af_alt), s = 1893 / (1893 + 498455), type = "cc")
pairs <- list(pQTL = d_pq2, T2D = d_t2e, Pituitary = d_pe)
out <- data.frame()
for (nm in names(pairs)) {
  for (p12 in c(1e-6, 1e-5, 1e-4)) {
    s <- quiet_abf(d_eq, pairs[[nm]], p12)
    out <- rbind(out, data.frame(pair = paste0("pituitary_eQTL_vs_", nm), p12 = p12, nsnps = s["nsnps"],
                                 H0 = s["PP.H0.abf"], H1 = s["PP.H1.abf"], H2 = s["PP.H2.abf"],
                                 H3 = s["PP.H3.abf"], H4 = s["PP.H4.abf"]))
  }
}
write.table(out, file.path(outdir, "pit_eqtl_coloc_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("coloc.abf P1 results written\n")
