library(CASE)
library(magrittr)

# Stage 2b-DIAGNOSTIC -- isolate why CASE is miscalibrated at the canonical
# baseline (docs/MASTER.md §9.9 "Why CASE is miscalibrated here").
#
# Fork of run_CASE_calibration_baseline.r. Identical X/Y reconstruction and
# summary-stat conversion. Differences:
#   (1) the Monte Carlo sampler is seeded (the production run is not);
#   (2) `v_mode` picks the residual-correlation input V:
#         corz     = cor(Z) over all SNPs          (production)
#         null     = cor(Z) over SNPs with |z| < 2 in every cell type
#         null_moment = the CASE paper's estimator (Lin et al. 2026, Methods):
#                    uncentred second moment of hatB over the same null SNPs,
#                    V_weak = sum_j hatB_j' hatB_j / |H|, scaled to a correlation
#         true     = simulated residual correlation (rho_y off the diagonal)
#         identity = CASE package default
#   (3) `sig_thres` is either "default" (package screen, 0.10 at N=600) or a
#       numeric p-value passed through as significant_thres;
#   (4) the full M x C PIP matrix and the learned prior are kept, and three
#       per-SNP PIP definitions are written (joint / max / mean over cell types).
#
# Nothing is written into the sim data directory; both outputs go to `outdir`.
#
# Emits: <outdir>/<tag>.pips.tsv     one row per SNP
#        <outdir>/<tag>.summary.tsv  one row for the run

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 16) {
    stop("Usage: Rscript run_CASE_calibration_diagnostic.r ID N L k c rho_g rho_y h2g seed line sweep_tag gene_idx v_mode sig_thres rep outdir")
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
gene_idx  <- as.integer(args[12])
v_mode    <- args[13]
sig_thres <- args[14]
rep_id    <- as.integer(args[15])
outdir    <- args[16]

stopifnot(v_mode %in% c("corz", "null", "null_moment", "true", "identity"))

file_name <- paste(ID, N, L, k, cc, rho_g, rho_y, h2g, seed, sep = "_")
prefix <- paste0(file_name, ".", sweep_tag)

X <- as.matrix(read.table(paste0(prefix, ".X.sim.tsv"), sep = "\t", header = FALSE))
Y <- as.matrix(read.table(paste0(prefix, ".Y.sim.tsv"), sep = "\t", header = FALSE))

# Truth and the reference methods' PIPs, so the output is self-contained.
ref <- read.table(paste0(prefix, ".pip_all.whole.tsv"), sep = "\t", header = TRUE,
                  check.names = FALSE)
ref <- ref[order(ref$SNP_index), c("SNP_index", "is_causal", "scfm", "susie")]

N_num <- nrow(X)
M     <- ncol(X)
C     <- ncol(Y)
stopifnot(nrow(ref) == M, all(ref$SNP_index == seq_len(M) - 1L))

# =============================================================
# Convert genotype/phenotype -> summary statistics (CASE inputs)
# =============================================================
# Unchanged from run_CASE_calibration_baseline.r.
Xs <- scale(X)
Ys <- scale(Y)

hatB <- crossprod(Xs, Ys) / (N_num - 1)          # M x C marginal correlations
hatS <- sqrt((1 - hatB^2) / (N_num - 1))
Z <- hatB / hatS                                  # M x C z-scores
Z[!is.finite(Z)] <- 0

R <- cor(X)
R[!is.finite(R)] <- 0
diag(R) <- 1

# =============================================================
# Residual correlation V
# =============================================================
clean_cor <- function(V) {
    V[!is.finite(V)] <- 0
    diag(V) <- 1
    V
}
null_rows <- which(apply(abs(Z) < 2, 1, all))
v_fallback <- FALSE
if (v_mode == "corz") {
    V <- clean_cor(cor(Z))
} else if (v_mode == "null") {
    if (length(null_rows) >= 50) {
        V <- clean_cor(cor(Z[null_rows, , drop = FALSE]))
    } else {
        V <- clean_cor(cor(Z))
        v_fallback <- TRUE
    }
} else if (v_mode == "null_moment") {
    if (length(null_rows) >= 50) {
        # hatB on CASE's own scale (transform_Z): hatS = 1 / sqrt(N - 1 + Z^2).
        hatB_case <- Z / sqrt(N_num - 1 + Z^2)
        hatB_null <- hatB_case[null_rows, , drop = FALSE]
        V <- clean_cor(cov2cor(crossprod(hatB_null) / nrow(hatB_null)))
    } else {
        V <- clean_cor(cor(Z))
        v_fallback <- TRUE
    }
} else if (v_mode == "true") {
    V <- matrix(as.numeric(rho_y), C, C)
    diag(V) <- 1
} else {
    V <- diag(C)
}
offdiag_mean <- function(V) if (C > 1) mean(V[upper.tri(V)]) else NA_real_

# =============================================================
# Prior-training screen, recomputed the way CASE_train does it
# =============================================================
default_thres <- max(sqrt(6) / sqrt(N_num), 0.05)
thres_used <- if (sig_thres == "default") default_thres else as.numeric(sig_thres)
screen_p <- 2 - 2 * pnorm(abs(Z))
M1 <- sum(apply(screen_p <= thres_used, 1, any))

# =============================================================
# Run CASE
# =============================================================
mc_seed <- 13000L + gene_idx + 100000L * (rep_id - 1L)
set.seed(mc_seed)

start_time <- Sys.time()
if (sig_thres == "default") {
    fit <- CASE(Z = Z, R = R, N = rep(N_num, C), V = V, cs = FALSE, verbose = FALSE)
} else {
    fit <- CASE(Z = Z, R = R, N = rep(N_num, C), V = V, cs = FALSE, verbose = FALSE,
                significant_thres = thres_used)
}
end_time <- Sys.time()
exec_time <- as.numeric(difftime(end_time, start_time, units = "secs"))

pip <- as.matrix(fit$pip)            # M x C (all-zero if CASE finds no signal)
if (nrow(pip) != M) pip <- matrix(0, M, C)
pip <- pmin(pmax(pip, 0), 1)

# Factorial joint per-SNP PIP -- the production definition.
pip_joint <- -expm1(rowSums(log1p(-pip)))
pip_joint[!is.finite(pip_joint)] <- 0
# Lower bound on P(causal in any cell type): exact when every sampled effect
# at the SNP covers the cell type with the largest marginal.
pip_max  <- apply(pip, 1, max)
pip_mean <- rowMeans(pip)

# =============================================================
# Learned prior
# =============================================================
prior_pi <- fit[["pi"]]   # [[ ]] avoids $-partial-matching to fit$pip when pi is absent
has_prior <- length(prior_pi) > 1
n_pat <- if (has_prior) length(prior_pi) - 1L else 0L
p_nonnull <- if (has_prior) 1 - prior_pi[length(prior_pi)] else 0
pat_names <- if (has_prior) names(prior_pi)[seq_len(n_pat)] else character(0)
pat_weights <- if (has_prior) prior_pi[seq_len(n_pat)] else numeric(0)
all_shared <- paste(rep("1", C), collapse = "")
n_active <- if (has_prior) nchar(gsub("0", "", pat_names)) else integer(0)

# =============================================================
# Write outputs
# =============================================================
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tag <- sprintf("%s.%s.%s.rep%d", ID, v_mode, sig_thres, rep_id)

pip_ct <- signif(pip, 6)
colnames(pip_ct) <- paste0("pip_ct", seq_len(C))
df_pips <- data.frame(
    Gene = ID, gene_idx = gene_idx, M = M,
    v_mode = v_mode, sig_thres = sig_thres, rep = rep_id,
    SNP_index = ref$SNP_index, is_causal = ref$is_causal,
    scfm = signif(ref$scfm, 6), susie = signif(ref$susie, 6),
    pip_joint = signif(pip_joint, 6),
    pip_max = signif(pip_max, 6),
    pip_mean = signif(pip_mean, 6),
    pip_ct, stringsAsFactors = FALSE
)
write.table(df_pips, file = file.path(outdir, paste0(tag, ".pips.tsv")),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

causal <- ref$is_causal == 1
df_summary <- data.frame(
    Gene = ID, gene_idx = gene_idx, M = M,
    v_mode = v_mode, sig_thres = sig_thres, rep = rep_id, mc_seed = mc_seed,
    thres_used = thres_used, M1 = M1, pi_in = M1 / M,
    n_null_rows = length(null_rows), v_fallback = v_fallback,
    v_offdiag_mean = offdiag_mean(V),
    v_offdiag_mean_corz = offdiag_mean(clean_cor(cor(Z))),
    v_offdiag_mean_pheno = offdiag_mean(cor(Ys)),
    n_patterns = n_pat, p_nonnull = p_nonnull, expected_causal = M * p_nonnull,
    has_all_shared = all_shared %in% pat_names,
    weight_all_shared = if (all_shared %in% pat_names) pat_weights[[all_shared]] else 0,
    weight_single_ct = sum(pat_weights[n_active == 1]),
    patterns = if (n_pat > 0) paste(pat_names, collapse = ",") else "none",
    pattern_weights = if (n_pat > 0) paste(signif(pat_weights, 4), collapse = ",") else "none",
    n_causal = sum(causal),
    sum_pip_joint = sum(pip_joint), sum_pip_max = sum(pip_max),
    max_colsum_pip = max(colSums(pip)),
    n_joint_gt0.9 = sum(pip_joint > 0.9),
    n_null_joint_gt0.9 = sum(pip_joint > 0.9 & !causal),
    n_max_gt0.9 = sum(pip_max > 0.9),
    n_null_max_gt0.9 = sum(pip_max > 0.9 & !causal),
    n_causal_joint_gt0.5 = sum(pip_joint > 0.5 & causal),
    time_sec = exec_time, stringsAsFactors = FALSE
)
write.table(df_summary, file = file.path(outdir, paste0(tag, ".summary.tsv")),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cat(sprintf("Done CASE diagnostic: %s idx=%d M=%d v_mode=%s (offdiag=%.3f) sig_thres=%s rep=%d  M1=%d  n_patterns=%d  P(non-null)=%.4f  all_shared=%s  sumPIP_joint=%.1f  sumPIP_max=%.1f  n>0.9=%d  time=%.1fs\n",
            ID, gene_idx, M, v_mode, offdiag_mean(V), sig_thres, rep_id, M1, n_pat,
            p_nonnull, all_shared %in% pat_names, sum(pip_joint), sum(pip_max),
            sum(pip_joint > 0.9), exec_time))
