library(mvsusieR)
library(mashr)
library(CASE)
library(magrittr)
source("/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case/case_locked_scoring.R")

# Cell-type-activity campaign for the L-overspecification figure -- R leg
# (mvSuSiE LFSR / CASE per-cell-type-CS activity). Adds the
# sixth panel (cell type power) to the overspec_L supplementary figure.
#
# Forked from sim/_case/run_ctact_mvsusie_case.r. Differences:
#   - reads the ONE X/Y pair the Python leg (sim_pheno_ctact_overspec_L.py)
#     persists per gene (prefix carries L = L_sim, no L_infer);
#   - mvSuSiE is fit once per L_infer arm (same fixed prior, per-effect lfsr
#     <= 0.01 rule, double-alpha fix of 2026-09-30);
#   - CASE is fit ONCE and its activity replicated across arms: CASE() has no
#     effect-count parameter, so it is L_infer-invariant by construction (same
#     design as run_CASE_on_sim_overspec_L.r). Locked scoring 2026-09-28:
#     V = case_null_V, seeded sampler.
# Emits {data_prefix}.ct_activity.r.tsv with the SAME column order as the
# Python leg: Gene locus N L k c rho_g rho_y h2g seed Line L_infer method
# cell_type active.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 11) {
    stop("Usage: Rscript run_ctact_mvsusie_case_overspec_L.r ID N L_sim L_infer_list k c rho_g rho_y h2g seed sweep_tag")
}
ID        <- args[1]
N         <- args[2]
L_sim     <- args[3]
L_list    <- as.integer(strsplit(args[4], ",")[[1]])
k         <- args[5]
cc        <- args[6]
rho_g     <- args[7]
rho_y     <- args[8]
h2g       <- args[9]
seed      <- args[10]
sweep_tag <- args[11]

h2g_f <- gsub(" ", "", gsub(",", "_", gsub("\\[|\\]", "", h2g)))
prefix <- paste0(ID, "_", N, "_", L_sim, "_", k, "_", cc, "_",
                 rho_g, "_", rho_y, "_", h2g_f, "_", seed, ".", sweep_tag)

X <- as.matrix(read.table(paste0(prefix, ".X.sim.tsv"), sep = "\t", header = FALSE))
Y <- as.matrix(read.table(paste0(prefix, ".Y.sim.tsv"), sep = "\t", header = FALSE))

N_num <- nrow(X)
M     <- ncol(X)
C     <- ncol(Y)
k_num <- C
gene  <- sub(".*/", "", ID)

prior_effect_cov <- matrix(0.001, nrow = k_num, ncol = k_num)
diag(prior_effect_cov) <- 1

# ---- mvSuSiE activity at one L_infer ------------------------------------------
mv_activity <- function(L_int) {
  set.seed(as.integer(seed))
  fit <- mvsusie(
    X, Y,
    L = L_int,
    prior_variance = prior_effect_cov,
    standardize = FALSE,
    coverage = 0.9,
    verbosity = 0,
    estimate_residual_variance = TRUE
  )
  mv_active <- rep(0L, k_num)
  cs_list <- fit$sets$cs
  if (length(cs_list) > 0) {
    b1_is_list <- is.list(fit$b1)
    # per-effect lfsr from the within-effect mixture moments; b1 / b2 are
    # already alpha-weighted (2026-09-30 fix), so plain column sums.
    effect_lfsr <- function(l) {
      if (b1_is_list) {
        post_mean   <- colSums(fit$b1[[l]])
        post_second <- colSums(fit$b2[[l]])
      } else {
        post_mean   <- colSums(fit$b1[l, , , drop = TRUE])
        post_second <- colSums(fit$b2[l, , , drop = TRUE])
      }
      post_var <- pmax(post_second - post_mean^2, 1e-20)
      pnorm(0, abs(post_mean), sqrt(post_var))
    }
    cs_names <- names(cs_list)
    if (is.null(cs_names)) cs_names <- paste0("L", seq_along(cs_list))
    for (ci in seq_along(cs_list)) {
      if (length(cs_list[[ci]]) == 0) next
      l_idx <- as.integer(sub("^L", "", cs_names[ci]))
      if (is.na(l_idx)) l_idx <- ci
      vec <- as.integer(effect_lfsr(l_idx) <= 0.01)
      mv_active[vec == 1L] <- 1L
    }
  }
  list(active = mv_active, n_cs = length(cs_list))
}

# ---- CASE activity, fit once -------------------------------------------------
Xs <- scale(X)
Ys <- scale(Y)
hatB <- crossprod(Xs, Ys) / (N_num - 1)
hatS <- sqrt((1 - hatB^2) / (N_num - 1))
Z <- hatB / hatS
Z[!is.finite(Z)] <- 0
R <- cor(X); R[!is.finite(R)] <- 0; diag(R) <- 1
V <- case_null_V(Z, N_num)

set.seed(as.integer(seed))
fit_case <- CASE(Z = Z, R = R, N = rep(N_num, C), V = V, cs = FALSE, verbose = FALSE)
pip <- as.matrix(fit_case$pip)
if (nrow(pip) != M) pip <- matrix(0, M, C)
pip <- pmin(pmax(pip, 0), 1)
cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                               cor.min = 0.5, coverage_thres = 0.90)
case_active <- rep(0L, C)
for (t in seq_len(C)) {
  css_t <- cs_per_ct[[t]]$cs
  if (!is.null(css_t) && length(css_t) > 0 && any(vapply(css_t, length, 0L) > 0)) {
    case_active[t] <- 1L
  }
}
cat(sprintf("CASE fit once: %s  case_active=%d\n", gene, sum(case_active)))

# ---- emit --------------------------------------------------------------------
make_rows <- function(line, L_infer, method, vec) {
  data.frame(
    Gene = gene, locus = gene, N = N, L = L_sim, k = k, c = cc,
    rho_g = rho_g, rho_y = rho_y, h2g = h2g, seed = seed, Line = line,
    L_infer = L_infer, method = method, cell_type = seq_len(k_num),
    active = as.integer(vec), stringsAsFactors = FALSE
  )
}
out <- NULL
for (line in seq_along(L_list)) {
  L_infer <- L_list[line]
  mv <- mv_activity(L_infer)
  cat(sprintf("arm %d L_infer=%d: mv_active=%d (n_cs=%d) case_active=%d\n",
              line, L_infer, sum(mv$active), mv$n_cs, sum(case_active)))
  out <- rbind(out,
               make_rows(line, L_infer, "mv_susie", mv$active),
               make_rows(line, L_infer, "case", case_active))
}
write.table(out, file = paste0(prefix, ".ct_activity.r.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
cat(sprintf("Done ct_activity R (overspec_L): %s rows=%d arms=%s\n",
            gene, nrow(out), paste(L_list, collapse = ",")))
