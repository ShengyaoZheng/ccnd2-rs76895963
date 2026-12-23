suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly = TRUE)
indir <- args[1]
outfile <- args[2]
fs <- sort(list.files(indir, pattern = "\\.tsv$", full.names = TRUE))
logc <- file(outfile, "wt")
writeLines("pair\tnsnps\tH0\tH1\tH2\tH3\tH4\ttop_pos\ttop_rsid\ttop_pp", logc)
for (f in fs) {
  pair <- sub("\\.tsv$", "", basename(f))
  d <- tryCatch(read.delim(f), error = function(e) NULL)
  n <- if (is.null(d)) 0 else nrow(d)
  if (n < 100) {
    writeLines(paste0(pair, "\t", n, "\t", paste(rep("NA", 8), collapse = "\t")), logc)
    next
  }
  d1 <- list(beta = d$beta, varbeta = d$se^2, snp = as.character(d$pos), position = d$pos,
             N = d$n1, MAF = pmin(d$maf, 1 - d$maf), type = "quant", sdY = 1)
  if (d$s2[1] >= 1 - 1e-9) {
    d2 <- list(beta = d$bo, varbeta = d$seo^2, snp = as.character(d$pos), position = d$pos,
               N = d$n2[1], MAF = pmin(d$af_alt, 1 - d$af_alt), type = "quant", sdY = 1)
  } else {
    d2 <- list(beta = d$bo, varbeta = d$seo^2, snp = as.character(d$pos), position = d$pos,
               N = d$n2, MAF = pmin(d$af_alt, 1 - d$af_alt), s = d$s2[1], type = "cc")
  }
  r <- tryCatch(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5), error = function(e) NULL)
  if (is.null(r)) {
    writeLines(paste0(pair, "\t", n, "\t", paste(rep("NA", 8), collapse = "\t")), logc)
    next
  }
  s <- r$summary
  res <- r$results
  j <- which.max(res$SNP.PP.H4)
  top_pos <- res$snp[j]
  top_rsid <- d$rsid[match(top_pos, as.character(d$pos))]
  if (is.na(top_rsid)) top_rsid <- ""
  writeLines(paste(pair, s["nsnps"], s["PP.H0.abf"], s["PP.H1.abf"], s["PP.H2.abf"], s["PP.H3.abf"], s["PP.H4.abf"],
                   top_pos, top_rsid, res$SNP.PP.H4[j], sep = "\t"), logc)
  flush(logc)
}
close(logc)
