suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1])
outdir <- file.path(root, "results")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
x <- read.delim(file.path(root, "derived_data", "ccnd2_pit_eqtl_coloc_input.tsv"))
base_eq <- list(beta = x$beta_eqtl, varbeta = x$se_eqtl^2, snp = x$rsid_q, position = x$pos,
                N = 311, MAF = pmin(x$maf_eqtl, 1 - x$maf_eqtl), type = "quant")
d_pq2 <- list(beta = x$beta_q, varbeta = x$se_q^2, snp = x$rsid_q, position = x$pos,
              N = 46215, MAF = pmin(x$maf_q, 1 - x$maf_q), type = "quant", sdY = 1)
d_t2e <- list(beta = x$b_t2d_s, varbeta = x$se_t2d^2, snp = x$rsid_q, position = x$pos,
              N = 82878 + 403489, MAF = pmin(x$af_t2d, 1 - x$af_t2d), s = 82878 / (82878 + 403489), type = "cc")
d_pe <- list(beta = x$bo, varbeta = x$seo^2, snp = x$rsid_q, position = x$pos,
             N = 1893 + 498455, MAF = pmin(x$af_alt, 1 - x$af_alt), s = 1893 / (1893 + 498455), type = "cc")
pairs <- list(pQTL = d_pq2, T2D = d_t2e, Pituitary = d_pe)
sdy_grid <- list(c("estimated", NA), c("fixed", 0.6), c("fixed", 0.75), c("fixed", 0.85), c("fixed", 1))
out <- data.frame()
for (g in sdy_grid) {
  de <- base_eq
  if (!is.na(as.numeric(g[2]))) {
    de$sdY <- as.numeric(g[2])
    sdy_val <- de$sdY
  } else {
    de$sdY <- NULL
    sdy_val <- coloc:::sdY.est(de$varbeta, de$MAF, de$N)
  }
  for (nm in names(pairs)) {
    for (p12 in c(1e-6, 1e-5, 1e-4)) {
      s <- NULL
      invisible(capture.output(s <- suppressWarnings(suppressMessages(coloc.abf(de, pairs[[nm]], p1 = 1e-4, p2 = 1e-4, p12 = p12)))))
      ss <- s$summary
      out <- rbind(out, data.frame(pair = paste0("pituitary_eQTL_vs_", nm), sdY_mode = g[1],
                                   sdY_value = sdy_val, p12 = p12, nsnps = ss["nsnps"],
                                   PP_H3 = ss["PP.H3.abf"], PP_H4 = ss["PP.H4.abf"]))
    }
  }
}
rownames(out) <- NULL
write.table(out, file.path(outdir, "eqtl_sdY_sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("eQTL sdY sensitivity written:", nrow(out), "rows\n")
