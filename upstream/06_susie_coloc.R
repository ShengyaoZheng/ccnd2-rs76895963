suppressPackageStartupMessages({library(susieR); library(coloc)})
args <- commandArgs(trailingOnly = TRUE)
pairs <- read.delim(args[1], stringsAsFactors = FALSE)
sdir <- args[2]
outf <- args[3]

run_susie_clean <- function(z, R, n_samp, L = 10L) {
  R <- (R + t(R)) / 2
  diag(R) <- 1
  s_est <- estimate_s_rss(z, R, n_samp)
  Rreg <- (1 - s_est) * R + s_est * diag(nrow(R))
  ee <- eigen(Rreg, symmetric = TRUE)
  if (min(ee$values) < 1e-4) {
    Rreg <- ee$vectors %*% diag(pmax(ee$values, 1e-4)) %*% t(ee$vectors)
    Rreg <- (Rreg + t(Rreg)) / 2
    dd <- sqrt(diag(Rreg)); Rreg <- Rreg / outer(dd, dd); diag(Rreg) <- 1
  }
  rownames(Rreg) <- names(z); colnames(Rreg) <- names(z)
  fit <- susie_rss(z = z, R = Rreg, n = n_samp, L = L, max_iter = 1000L, estimate_residual_variance = FALSE, verbose = FALSE)
  if (!fit$converged) fit <- susie_rss(z = z, R = Rreg, n = n_samp, L = L, max_iter = 5000L, estimate_residual_variance = FALSE, verbose = FALSE)
  if (!fit$converged) stop("susie_rss failed to converge")
  fit
}

out <- file(outf, "wt")
writeLines("pair\toid\tsymbol\tpheno\tnsnps\tn_cs1\tn_cs2\tcoloc_h4_max\tbest_hit1\tbest_hit2\tpp_h3_at_h4max\tconv", out)
for (i in seq_len(nrow(pairs))) {
  oid <- pairs$oid[i]; symbol <- pairs$symbol[i]; pheno <- pairs$pheno[i]
  meta_f <- file.path(sdir, sprintf("%s__%s.meta.tsv", oid, pheno))
  r_f <- file.path(sdir, sprintf("%s__%s.R.bin", oid, pheno))
  if (!file.exists(meta_f) || !file.exists(r_f)) {
    writeLines(paste(oid, pheno, sep = "__"), "missing_input", sep = "\t")
    writeLines(paste(paste0(oid, "__", pheno), oid, symbol, pheno, rep(NA, 8), "missing_input", sep = "\t"), out)
    next
  }
  m <- read.delim(meta_f)
  n <- nrow(m)
  con <- file(r_f, "rb"); v <- readBin(con, what = "numeric", n = n * n, size = 4); close(con)
  R <- matrix(v, nrow = n, ncol = n, byrow = TRUE)
  rownames(R) <- as.character(m$pos); colnames(R) <- as.character(m$pos)
  z1 <- setNames(m$z_exp, as.character(m$pos))
  z2 <- setNames(m$z_out, as.character(m$pos))
  s1 <- run_susie_clean(z1, R, median(m$n1))
  s2 <- run_susie_clean(z2, R, median(m$n2))
  cc <- coloc.susie(s1, s2)
  sm <- cc$summary
  j <- which.max(sm$PP.H4.abf)
  conv <- paste0(as.integer(s1$converged), as.integer(s2$converged))
  writeLines(paste(paste0(oid, "__", pheno), oid, symbol, pheno, n, length(s1$sets$cs), length(s2$sets$cs),
                   sm$PP.H4.abf[j], sm$hit1[j], sm$hit2[j], sm$PP.H3.abf[j], conv, sep = "\t"), out)
  flush(out)
}
close(out)
