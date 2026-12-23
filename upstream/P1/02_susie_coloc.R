suppressPackageStartupMessages({library(susieR); library(coloc)})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1])
outdir <- file.path(root, "results")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

sdir <- file.path(root, "upstream", "inputs", "susie")
m <- read.delim(file.path(sdir, "OID31316__CD2_BENIGN_PITUITARY_CRANIPHAR.meta.tsv"))
n <- nrow(m)
con <- file(file.path(sdir, "OID31316__CD2_BENIGN_PITUITARY_CRANIPHAR.R.bin"), "rb")
v <- readBin(con, what = "numeric", n = n * n, size = 4)
close(con)
stopifnot(length(v) == n * n, !anyDuplicated(m$pos))
R0 <- matrix(v, nrow = n, ncol = n, byrow = TRUE)
R0 <- (R0 + t(R0)) / 2
diag(R0) <- 1
rownames(R0) <- as.character(m$pos)
colnames(R0) <- as.character(m$pos)

diag_list <- list()
fit_susie <- function(z, pos_vec, n_samp, label, L = 10L) {
  stopifnot(all(pos_vec %in% m$pos), !anyNA(z), all(is.finite(z)))
  Rm <- R0[as.character(pos_vec), as.character(pos_vec), drop = FALSE]
  s_est <- estimate_s_rss(z, Rm, n_samp)
  Rreg <- (1 - s_est) * Rm + s_est * diag(length(pos_vec))
  ee <- eigen(Rreg, symmetric = TRUE)
  if (min(ee$values) < 1e-4) {
    Rreg <- ee$vectors %*% diag(pmax(ee$values, 1e-4)) %*% t(ee$vectors)
    Rreg <- (Rreg + t(Rreg)) / 2
    dd <- sqrt(diag(Rreg))
    Rreg <- Rreg / outer(dd, dd)
    diag(Rreg) <- 1
  }
  rownames(Rreg) <- as.character(pos_vec)
  colnames(Rreg) <- as.character(pos_vec)
  names(z) <- as.character(pos_vec)
  fit <- susie_rss(z = z, R = Rreg, n = n_samp, L = L, max_iter = 1000L,
                   estimate_residual_variance = FALSE, verbose = FALSE)
  max_used <- 1000L
  if (!fit$converged) {
    fit <- susie_rss(z = z, R = Rreg, n = n_samp, L = L, max_iter = 5000L,
                     estimate_residual_variance = FALSE, verbose = FALSE)
    max_used <- 5000L
  }
  if (!fit$converged) stop(paste("SuSiE did not converge for", label))
  purity <- if (length(fit$sets$purity) > 0) min(fit$sets$purity) else NA_real_
  diag_list[[label]] <<- data.frame(label = label, nsnps = length(pos_vec), n = n_samp,
                                    s_est = s_est, niter = fit$niter, max_iter_limit = max_used,
                                    converged = fit$converged, n_cs = length(fit$sets$cs), min_purity = purity)
  fit
}

t2 <- read.delim(file.path(root, "upstream", "inputs", "ccnd2_susie_t2d.tsv"))
inp <- read.delim(file.path(root, "derived_data", "ccnd2_t2d_pituitary_input.tsv"))

idx_m <- match(t2$pos, m$pos)
pos_A <- m$pos[idx_m]
inp_i <- inp[match(pos_A, inp$pos), ]
stopifnot(!anyNA(inp_i$pos), nrow(inp_i) == 2244)

fit_pq <- fit_susie(inp_i$beta / inp_i$se, pos_A, 46215, "pQTL_panelA")
fit_pit <- fit_susie(inp_i$bo / inp_i$seo, pos_A, 1893 + 498455, "Pituitary_panelA")
fit_t2 <- fit_susie(t2$beta / t2$se, pos_A, 82878 + 403489, "T2D_panelA")

cs_pq_pit <- coloc.susie(fit_pq, fit_pit)
cs_t2_pit <- coloc.susie(fit_t2, fit_pit)

write.table(cs_pq_pit$summary, file.path(outdir, "pq_pit_susie_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(cs_t2_pit$summary, file.path(outdir, "t2d_pituitary_susie_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

pip_tab <- data.frame(pos = pos_A, pip_pqtl = as.numeric(fit_pq$pip[as.character(pos_A)]),
                      pip_pit = as.numeric(fit_pit$pip[as.character(pos_A)]),
                      pip_t2d = as.numeric(fit_t2$pip[as.character(pos_A)]))
write.table(pip_tab, file.path(outdir, "fig2_susie_pip.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(list(st = fit_t2, sp = fit_pit, cs = cs_t2_pit, fit_pq = fit_pq, cs_pq_pit = cs_pq_pit),
        file.path(outdir, "t2d_pituitary_susie.rds"))

x <- read.delim(file.path(root, "derived_data", "ccnd2_pit_eqtl_coloc_input.tsv"))
idx_x <- match(m$pos, x$pos)
keep <- which(!is.na(idx_x))
pos_B <- m$pos[keep]
xe <- x[idx_x[keep], ]

fit_eq <- fit_susie(xe$beta_eqtl / xe$se_eqtl, pos_B, 311, "eQTL_panelB")
fit_pq2 <- fit_susie(xe$beta_q / xe$se_q, pos_B, 46215, "pQTL_panelB")
fit_t2e <- fit_susie(xe$b_t2d_s / xe$se_t2d, pos_B, 82878 + 403489, "T2D_panelB")
fit_pe <- fit_susie(xe$bo / xe$seo, pos_B, 1893 + 498455, "Pituitary_panelB")

others <- list(pQTL = fit_pq2, T2D = fit_t2e, Pituitary = fit_pe)
best_rows <- list()
all_rows <- list()
for (nm in names(others)) {
  f_o <- others[[nm]]
  cc <- coloc.susie(fit_eq, f_o)
  sm <- as.data.frame(cc$summary)
  sm$pair <- paste0("pituitary_eQTL_vs_", nm)
  sm$n_cs_eqtl <- length(fit_eq$sets$cs)
  sm$n_cs_other <- length(f_o$sets$cs)
  all_rows[[nm]] <- sm
  sm$nsnps_panel <- length(pos_B)
  j <- which.max(sm$PP.H4.abf)
  r <- data.frame(pair = paste0("pituitary_eQTL_vs_", nm), nsnps = length(pos_B),
                  n_cs_eqtl = length(fit_eq$sets$cs), n_cs_other = length(f_o$sets$cs),
                  hit_eqtl = sm$hit1[j], hit_other = sm$hit2[j],
                  H3 = sm$PP.H3.abf[j], H4 = sm$PP.H4.abf[j], idx_eqtl = sm$idx1[j], idx_other = sm$idx2[j])
  best_rows[[nm]] <- r
}
write.table(do.call(rbind, best_rows), file.path(outdir, "pit_eqtl_susie_coloc_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, all_rows), file.path(outdir, "pit_eqtl_susie_coloc_all_pairs.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, diag_list), file.path(outdir, "susie_fit_diagnostics.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("all SuSiE fits converged and coloc.susie written\n")
