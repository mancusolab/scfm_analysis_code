suppressMessages({
  library(mvsusieR)
  library(mashr)
})

# Time mvSuSiE per (gene, k) on the PERSISTED X.sim/Y.sim from sweep_k_final.
# Same mvsusie() call as run_mvSuSiE_on_sim_sweep_shared.r (verbosity = 0).
# Times the fit CALL only, to match how CASE/baseline times are measured.

args     <- commandArgs(trailingOnly = TRUE)
gene_dir <- args[1]
gene     <- args[2]
out_file <- args[3]

xfiles <- sort(Sys.glob(file.path(gene_dir,
            paste0(gene, "_*.sweep_k_final.X.sim.tsv"))))

res <- data.frame()
for (xf in xfiles) {
  base <- sub("\\.X\\.sim\\.tsv$", "", basename(xf))
  toks <- strsplit(sub("\\.sweep_k_final$", "", base), "_")[[1]]
  N <- as.integer(toks[2]); L <- as.integer(toks[3]); k <- as.integer(toks[4])
  yf <- sub("\\.X\\.sim\\.tsv$", ".Y.sim.tsv", xf)

  X <- as.matrix(read.table(xf, sep = "\t", header = FALSE))
  Y <- as.matrix(read.table(yf, sep = "\t", header = FALSE))
  k_num <- ncol(Y)

  prior_effect_cov <- matrix(0.001, nrow = k_num, ncol = k_num)
  diag(prior_effect_cov) <- 1

  t0 <- Sys.time()
  fit <- mvsusie(X, Y, L = L, prior_variance = prior_effect_cov,
                 standardize = FALSE, coverage = 0.9, verbosity = 0,
                 estimate_residual_variance = TRUE)
  t_mv <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  res <- rbind(res, data.frame(gene = gene, k = k, N = N, L = L,
                               method = "mv_susie", time_sec = t_mv))
  cat(sprintf("%s k=%d: mv_susie=%.1fs\n", gene, k, t_mv))
}

write.table(res, out_file, sep = "\t", row.names = FALSE, quote = FALSE)
cat("wrote", out_file, "\n")
