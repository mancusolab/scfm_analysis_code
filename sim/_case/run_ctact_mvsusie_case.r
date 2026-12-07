library(mvsusieR)
library(mashr)
library(CASE)
library(magrittr)
source("/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case/case_locked_scoring.R")

# LOCKED SCORING since 2026-09-28 (docs/MASTER.md §9.1 decision block):
#   - V is the null-SNP estimate (case_null_V), not cor(Z);
#   - the Monte Carlo sampler is seeded with the replicate seed;
#   - PIP at causal SNPs is the maximum over cell types, not the joint PIP;
#   - CS size is the union of SNPs per signal, not union / n_ct.
# Rules live in sim/_case/case_locked_scoring.R. Header text below that
# describes the joint PIP or union / n_ct is the previous convention.

# Cell-type-FDR extension: per-cell-type activity for mvSuSiE and CASE.
#
# Companion R leg to the Python driver sim_pheno_celltype_membership.py (which
# emits scFM CTI / SuSiE / CAFEH activity). Reads the X/Y matrices that the
# Python leg already persists for this prefix, then:
#   - mvSuSiE: fit with the canonical fixed prior (matrix 0.001 / diag 1, the
#     scFM-matched init used project-wide), compute the PER-EFFECT (= per
#     credible set) per-condition LFSR from the posterior moments, and call a
#     cell type ACTIVE iff any retained CS has lfsr <= 0.01 in that cell type.
#     2026-09-30 (user decision): per-effect lfsr replaces the lead-SNP per-SNP
#     lfsr, and the double-alpha bug is fixed -- mvsusieR's fit$b1 / fit$b2 are
#     ALREADY alpha-weighted (alpha[l, j] * conditional moment; the package
#     recovers the conditional mean as b1 / alpha and reports coef = colSums(b1)),
#     so the within-effect mixture moments are plain sums over SNPs. The old
#     code summed alpha * b1, which diluted the lfsr by the lead PIP (lfsr <= 0.01
#     only when lead PIP >= 0.9). Same formula as
#     real_data/11_sldsc/scripts/run_mvsusie_cs_lfsr.r (fixed the same day).
#   - CASE: fit (summary-stats path identical to run_CASE_on_sim_sweep_shared.r),
#     build native per-cell-type credible sets, and call a cell type ACTIVE iff
#     it has >= 1 credible set (the per-CT-CS rule, same as SuSiE).
# Emits {prefix}.ct_activity.r.tsv (long: method, cell_type 1..k, active 0/1).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 11) {
    stop("Usage: Rscript run_ctact_mvsusie_case.r ID N L k c rho_g rho_y h2g seed line sweep_tag")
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

L_int <- as.integer(L)

# CASE's fit is not bit-reproducible across runs (the 2026-06 campaign was
# unseeded). Seed on the replicate seed so future re-runs reproduce this one.
set.seed(as.integer(seed))

# Reconstruct the Python driver's prefix: h2g is bracket-stripped, commas -> '_',
# spaces removed (see sim_pheno_celltype_membership.py h2g_string_f).
h2g_f <- gsub(" ", "", gsub(",", "_", gsub("\\[|\\]", "", h2g)))
prefix <- paste0(ID, "_", N, "_", L, "_", k, "_", cc, "_",
                 rho_g, "_", rho_y, "_", h2g_f, "_", seed, ".", sweep_tag)

X <- as.matrix(read.table(paste0(prefix, ".X.sim.tsv"), sep = "\t", header = FALSE))
Y <- as.matrix(read.table(paste0(prefix, ".Y.sim.tsv"), sep = "\t", header = FALSE))

N_num <- nrow(X)
M     <- ncol(X)
C     <- ncol(Y)          # number of cell types (== k)
k_num <- C

# =====================================================================
# mvSuSiE: fit + per-CT LFSR-based activity
# =====================================================================
prior_effect_cov <- matrix(0.001, nrow = k_num, ncol = k_num)
diag(prior_effect_cov) <- 1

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
mv_cs <- list()          # per-CS activity vectors (per-CS FDP, MASTER §9.1 2026-09-23)
cs_list <- fit$sets$cs
if (length(cs_list) > 0) {
  alpha <- fit$alpha            # L x J
  n_L   <- nrow(alpha)
  b1_is_list <- is.list(fit$b1)
  n_R <- if (b1_is_list) ncol(fit$b1[[1]]) else dim(fit$b1)[3]

  # Per-effect LFSR for effect l across the n_R conditions, from the
  # within-effect mixture moments. b1 / b2 are already alpha-weighted, so the
  # mixture mean is the plain column sum over SNPs (sum_j alpha[l, j] = 1).
  # lfsr_r = P(effect_r has the opposite sign to its posterior mean).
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
    cs_name  <- cs_names[ci]
    cs_value <- cs_list[[ci]]
    if (length(cs_value) == 0) next
    l_idx <- as.integer(sub("^L", "", cs_name))        # effect index of this CS
    if (is.na(l_idx)) l_idx <- ci
    lfsr_vec <- effect_lfsr(l_idx)
    vec <- as.integer(lfsr_vec <= 0.01)
    mv_active[vec == 1L] <- 1L
    mv_cs[[cs_name]] <- vec
  }
}

# =====================================================================
# CASE: fit + per-CT credible-set activity
# =====================================================================
Xs <- scale(X)
Ys <- scale(Y)
hatB <- crossprod(Xs, Ys) / (N_num - 1)
hatS <- sqrt((1 - hatB^2) / (N_num - 1))
Z <- hatB / hatS
Z[!is.finite(Z)] <- 0
R <- cor(X); R[!is.finite(R)] <- 0; diag(R) <- 1
V <- case_null_V(Z, N_num)     # locked 2026-09-28; was cor(Z)

set.seed(as.integer(seed))   # seed again so the CASE fit does not depend on the mvSuSiE fit
fit_case <- CASE(Z = Z, R = R, N = rep(N_num, C), V = V, cs = FALSE, verbose = FALSE)
pip <- as.matrix(fit_case$pip)
if (nrow(pip) != M) pip <- matrix(0, M, C)
pip <- pmin(pmax(pip, 0), 1)

cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                               cor.min = 0.5, coverage_thres = 0.90)
case_active <- rep(0L, C)
case_cs <- list()        # per-CS: each native per-CT CS activates its one CT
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

# =====================================================================
# Emit long activity table (method x cell type)
# =====================================================================
gene <- sub(".*/", "", ID)
make_rows <- function(method, vec) {
  data.frame(
    Gene = gene, locus = gene, N = N, L = L, k = k, c = cc,
    rho_g = rho_g, rho_y = rho_y, h2g = h2g, seed = seed, Line = line,
    method = method, cell_type = seq_len(k_num), active = as.integer(vec),
    stringsAsFactors = FALSE
  )
}
out <- rbind(make_rows("mv_susie", mv_active),
             make_rows("case", case_active))
write.table(out, file = paste0(prefix, ".ct_activity.r.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# Per-CS table (method x cs_id x cell type) -> per-CS FDP scorer. Column
# order matches ctact_lib.CS_COLS; header always written (empty-safe).
make_cs_rows <- function(method, cs_lst) {
  if (length(cs_lst) == 0) return(NULL)
  do.call(rbind, lapply(names(cs_lst), function(id) {
    data.frame(
      Gene = gene, locus = gene, N = N, L = L, k = k, c = cc,
      rho_g = rho_g, rho_y = rho_y, h2g = h2g, seed = seed, Line = line,
      method = method, cs_id = id, cell_type = seq_len(k_num),
      active = as.integer(cs_lst[[id]]), stringsAsFactors = FALSE
    )
  }))
}
cs_cols <- c("Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y", "h2g",
             "seed", "Line", "method", "cs_id", "cell_type", "active")
out_cs <- rbind(make_cs_rows("mv_susie", mv_cs), make_cs_rows("case", case_cs))
if (is.null(out_cs)) {
  out_cs <- as.data.frame(setNames(replicate(length(cs_cols), character(0),
                                             simplify = FALSE), cs_cols))
}
write.table(out_cs[, cs_cols], file = paste0(prefix, ".ct_activity_cs.r.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cat(sprintf("Done ct_activity R: %s line=%s k=%s  mv_active=%d case_active=%d  n_cs mv=%d case=%d\n",
            gene, line, k, sum(mv_active), sum(case_active),
            length(mv_cs), length(case_cs)))
