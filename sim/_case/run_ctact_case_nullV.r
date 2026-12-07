library(CASE)
library(magrittr)

# Cell-type activity for CASE, PREVIEW variant (docs/sim_case_rerun.md).
#
# CASE half of run_ctact_mvsusie_case.r with two changes: V is the CASE paper's
# null-SNP estimate (uncentred second moment of hatB over SNPs with |z| < 2 in
# every cell type) in place of cor(Z), and a 12th argument `outdir` receives
# the outputs under a `.case_nullV.` infix so the existing `.ct_activity*.r.tsv`
# files are never touched. The activity rule is unchanged: a cell type is
# ACTIVE iff CASE gives it >= 1 credible set (90% coverage, cor.min = 0.5).
# mvSuSiE is not refitted.
#
# Emits <outdir>/<prefix>.ct_activity.case_nullV.tsv     (gene level)
#       <outdir>/<prefix>.ct_activity_cs.case_nullV.tsv  (per credible set)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12) {
    stop("Usage: Rscript run_ctact_case_nullV.r ID N L k c rho_g rho_y h2g seed line sweep_tag outdir")
}
ID        <- args[1]
N         <- args[2]
L         <- args[3]
k         <- args[4]
cc        <- args[5]
rho_g     <- args[6]
rho_y     <- args[7]
h2g       <- args[8]
seed      <- args[9]
line      <- args[10]
sweep_tag <- args[11]
outdir    <- args[12]

h2g_f <- gsub(" ", "", gsub(",", "_", gsub("\\[|\\]", "", h2g)))
prefix <- paste0(ID, "_", N, "_", L, "_", k, "_", cc, "_",
                 rho_g, "_", rho_y, "_", h2g_f, "_", seed, ".", sweep_tag)
out_prefix <- file.path(outdir, basename(prefix))

X <- as.matrix(read.table(paste0(prefix, ".X.sim.tsv"), sep = "\t", header = FALSE))
Y <- as.matrix(read.table(paste0(prefix, ".Y.sim.tsv"), sep = "\t", header = FALSE))

N_num <- nrow(X)
M     <- ncol(X)
C     <- ncol(Y)
k_num <- C

Xs <- scale(X)
Ys <- scale(Y)
hatB <- crossprod(Xs, Ys) / (N_num - 1)
hatS <- sqrt((1 - hatB^2) / (N_num - 1))
Z <- hatB / hatS
Z[!is.finite(Z)] <- 0
R <- cor(X); R[!is.finite(R)] <- 0; diag(R) <- 1

null_rows <- which(apply(abs(Z) < 2, 1, all))
v_fallback <- length(null_rows) < 50
if (!v_fallback) {
    hatB_case <- Z / sqrt(N_num - 1 + Z^2)
    hatB_null <- hatB_case[null_rows, , drop = FALSE]
    V <- cov2cor(crossprod(hatB_null) / nrow(hatB_null))
} else {
    V <- cor(Z)
}
V[!is.finite(V)] <- 0; diag(V) <- 1

set.seed(as.integer(seed))
start_time <- Sys.time()
fit_case <- CASE(Z = Z, R = R, N = rep(N_num, C), V = V, cs = FALSE, verbose = FALSE)
pip <- as.matrix(fit_case$pip)
if (nrow(pip) != M) pip <- matrix(0, M, C)
pip <- pmin(pmax(pip, 0), 1)

cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                               cor.min = 0.5, coverage_thres = 0.90)
exec_time <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

case_active <- rep(0L, C)
case_cs <- list()
for (t in seq_len(C)) {
  css_t <- cs_per_ct[[t]]$cs
  if (!is.null(css_t) && length(css_t) > 0 && any(vapply(css_t, length, 0L) > 0)) {
    case_active[t] <- 1L
    for (s in seq_along(css_t)) {
      if (length(css_t[[s]]) == 0) next
      vec <- rep(0L, C); vec[t] <- 1L
      case_cs[[paste0(t, "_", s)]] <- vec
    }
  }
}

gene <- sub(".*/", "", ID)
out <- data.frame(
    Gene = gene, locus = gene, N = N, L = L, k = k, c = cc,
    rho_g = rho_g, rho_y = rho_y, h2g = h2g, seed = seed, Line = line,
    method = "case", cell_type = seq_len(k_num), active = as.integer(case_active),
    stringsAsFactors = FALSE
)
write.table(out, file = paste0(out_prefix, ".ct_activity.case_nullV.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cs_cols <- c("Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g",
             "seed", "Line", "method", "cs_id", "cell_type", "active")
if (length(case_cs) > 0) {
  out_cs <- do.call(rbind, lapply(names(case_cs), function(id) {
    data.frame(
      Gene = gene, locus = gene, N = N, L = L, k = k, c = cc,
      rho_g = rho_g, rho_y = rho_y, h2g = h2g, seed = seed, Line = line,
      method = "case", cs_id = id, cell_type = seq_len(k_num),
      active = as.integer(case_cs[[id]]), stringsAsFactors = FALSE
    )
  }))
} else {
  out_cs <- as.data.frame(setNames(replicate(length(cs_cols), character(0),
                                             simplify = FALSE), cs_cols))
}
write.table(out_cs[, cs_cols], file = paste0(out_prefix, ".ct_activity_cs.case_nullV.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cat(sprintf("Done ct_activity CASE nullV: %s line=%s k=%s c=%s M=%d fallback=%s  case_active=%d  n_cs=%d  time=%.1fs\n",
            gene, line, k, cc, M, v_fallback, sum(case_active), length(case_cs), exec_time))
