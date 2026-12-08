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

# CASE runner for the MIXED-EFFECTS family of sims (summary-stats method).
#
# Adapted fork of run_CASE_on_sim_sweep_shared.r. The all-shared runner only
# handles the ID_N_L_k_c_... prefix and a single (unstratified) coverage. The
# mixed-effects / cts_strength sims differ in two ways:
#
#   1. PREFIX layout (extra structural fields):
#        me  : ID_N_{n_shared}_{n_cts}_{L_true}_{k}_{rho_g}_{rho_y}_{h2g}_{seed}.<tag>
#        cts : ID_N_{n_shared}_{n_cts}_{k}_{rho_g}_{rho_y}_{h2g}_{cts_scale}_{seed}.cts_strength_final
#      L_true = n_shared + n_cts. Built from CLI args (to LOCATE the X/Y/pip
#      files); the metric metadata itself is copied verbatim from pip.tsv so the
#      output schema matches the 4-method files regardless of me-vs-cts naming.
#
#   2. causal_type-STRATIFIED coverage. The per-gene pip.tsv carries a
#      causal_type (shared|CTS) column. Coverage is reported per type, matching
#      sim_pheno_mixed_effects.py:
#        shared = #shared-causals-in-any-CS / n_shared   (fraction recall)
#        CTS    = any(CTS causal in any CS)              (binary 0/1)
#
# Everything else -- the X/Y -> summary-stat conversion, the joint PIP, the
# per-CT credible sets, CS size (union/n_ct) and pooled FDP -- is the SAME
# method-internal machinery as the all-shared runner (regime-agnostic).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
    stop("Usage: Rscript run_CASE_on_sim_mixed_effects.r <me|cts> ...")
}
scenario_kind <- args[1]

if (scenario_kind == "me") {
    # me ID N n_shared n_cts k rho_g rho_y h2g seed line tag
    if (length(args) < 12) {
        stop("Usage (me): Rscript run_CASE_on_sim_mixed_effects.r me ID N n_shared n_cts k rho_g rho_y h2g seed line tag")
    }
    ID        <- args[2]
    N         <- args[3]
    n_shared  <- args[4]
    n_cts     <- args[5]
    k         <- args[6]
    rho_g     <- args[7]
    rho_y     <- args[8]
    h2g       <- args[9]
    seed      <- args[10]
    line      <- args[11]
    sweep_tag <- args[12]
    L_true_field <- as.integer(n_shared) + as.integer(n_cts)
    file_name <- paste(ID, N, n_shared, n_cts, L_true_field, k,
                       rho_g, rho_y, h2g, seed, sep = "_")
} else if (scenario_kind == "cts") {
    # cts ID N n_shared n_cts k rho_g rho_y h2g cts_scale seed line tag
    if (length(args) < 13) {
        stop("Usage (cts): Rscript run_CASE_on_sim_mixed_effects.r cts ID N n_shared n_cts k rho_g rho_y h2g cts_scale seed line tag")
    }
    ID        <- args[2]
    N         <- args[3]
    n_shared  <- args[4]
    n_cts     <- args[5]
    k         <- args[6]
    rho_g     <- args[7]
    rho_y     <- args[8]
    h2g       <- args[9]
    cts_scale <- args[10]
    seed      <- args[11]
    line      <- args[12]
    sweep_tag <- args[13]
    file_name <- paste(ID, N, n_shared, n_cts, k,
                       rho_g, rho_y, h2g, cts_scale, seed, sep = "_")
} else {
    stop(sprintf("Unknown scenario_kind '%s' (expected 'me' or 'cts')", scenario_kind))
}

prefix <- paste0(file_name, ".", sweep_tag)

X_file_path <- paste0(prefix, ".X.sim.tsv")
Y_file_path <- paste0(prefix, ".Y.sim.tsv")

X <- as.matrix(read.table(X_file_path, sep = "\t", header = FALSE))
Y <- as.matrix(read.table(Y_file_path, sep = "\t", header = FALSE))

# Causal SNP indices + causal_type + meta come from the per-gene pip.tsv written
# by the Stage-1 Python (0-based SNP_index; +1 for R's 1-based indexing). The
# meta columns (everything except SNP_index / causal_type / the method PIPs) are
# copied verbatim into the CASE outputs so the schema matches the 4-method files.
true_causal <- read.table(paste0(prefix, ".pip.tsv"), sep = "\t",
                          header = TRUE, check.names = FALSE)
selector_1based <- true_causal$SNP_index + 1
causal_type_vec <- as.character(true_causal$causal_type)

method_cols <- c("scfm", "susie", "cafeh", "mv_susie", "mvsusie")
meta_cols   <- setdiff(colnames(true_causal),
                       c("SNP_index", "causal_type", method_cols))
meta_row    <- true_causal[1, meta_cols, drop = FALSE]

shared_idx <- selector_1based[causal_type_vec == "shared"]
cts_idx    <- selector_1based[causal_type_vec == "CTS"]
n_shared_obs <- length(shared_idx)
n_cts_obs    <- length(cts_idx)
L_true       <- length(selector_1based)

N_num <- nrow(X)
M     <- ncol(X)
C     <- ncol(Y)

# =============================================================
# Convert genotype/phenotype -> summary statistics (CASE inputs)
# =============================================================
# Per-cell-type standardized marginal z-scores, identical convention to the
# all-shared runner:
#   hatB[i, c] = cor(X_i, Y_c);  hatS = sqrt((1 - hatB^2)/(N-1));  Z = hatB/hatS
Xs <- scale(X)
Ys <- scale(Y)

hatB <- crossprod(Xs, Ys) / (N_num - 1)          # M x C marginal correlations
hatS <- sqrt((1 - hatB^2) / (N_num - 1))
Z <- hatB / hatS                                  # M x C z-scores
Z[!is.finite(Z)] <- 0

R <- cor(X)
R[!is.finite(R)] <- 0
diag(R) <- 1

V <- case_null_V(Z, N_num)     # locked 2026-09-28; was cor(Z)

# =============================================================
# Run CASE (summary-stats multi-trait fine-mapping)
# =============================================================
set.seed(as.integer(seed))
start_time <- Sys.time()
fit <- CASE(Z = Z, R = R, N = rep(N_num, C), V = V, cs = FALSE, verbose = FALSE)

pip <- as.matrix(fit$pip)            # M x C (all-zero if CASE finds no signal)
if (nrow(pip) != M) pip <- matrix(0, M, C)
pip <- pmin(pmax(pip, 0), 1)

# Joint per-SNP PIP (mvSuSiE fit$pip analogue), numerically stable.
pip_joint <- -expm1(rowSums(log1p(-pip)))         # length-M vector
pip_joint[!is.finite(pip_joint)] <- 0

# CASE native per-cell-type credible sets at 90% coverage.
cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                               cor.min = 0.5, coverage_thres = 0.90)
end_time <- Sys.time()
exec_time <- as.numeric(difftime(end_time, start_time, units = "secs"))

# Long table of every per-CT CS: (CSIndex within cell type, SNPIndex, cell_type).
cs_rows <- list()
for (cc_i in seq_len(C)) {
    css_c <- cs_per_ct[[cc_i]]$cs
    if (is.null(css_c) || length(css_c) == 0) next
    for (j in seq_along(css_c)) {
        snps <- css_c[[j]]
        if (length(snps) == 0) next
        cs_rows[[length(cs_rows) + 1]] <- data.frame(
            CSIndex = j, SNPIndex = snps, cell_type = cc_i)
    }
}
cs_long <- if (length(cs_rows) > 0) do.call(rbind, cs_rows) else
           data.frame(CSIndex = integer(0), SNPIndex = integer(0),
                      cell_type = integer(0))

# =============================================================
# Metric 1 -- PIP at causal SNPs (factorial joint PIP), tagged causal_type
# =============================================================
pip_case <- case_max_pip(pip)[selector_1based]   # locked 2026-09-28; was pip_joint

# =============================================================
# Metric 2 -- CS size (union-CS / n_ct per CSIndex, pooled; SuSiE convention)
# =============================================================
# Locked 2026-09-28: union of SNPs per signal (was union / n_ct per CSIndex).
cs_size_case <- case_cs_size_per_signal(cs_long, pip, R)

# =============================================================
# Metric 3 -- Coverage, STRATIFIED by causal_type
#   shared = fraction of shared causals in any per-CT CS
#   CTS    = binary: any CTS causal in any per-CT CS
# =============================================================
cs_snps_all <- if (nrow(cs_long) > 0) unique(cs_long$SNPIndex) else integer(0)
acc_shared <- if (n_shared_obs > 0)
    sum(shared_idx %in% cs_snps_all) / n_shared_obs else 0
acc_cts <- if (n_cts_obs > 0)
    as.numeric(any(cts_idx %in% cs_snps_all)) else 0

# =============================================================
# Metric 4 -- FDP (pooled across all per-CT CSs; SuSiE convention)
# =============================================================
n_cs <- 0
n_cs_true <- 0
for (cc_i in seq_len(C)) {
    css_c <- cs_per_ct[[cc_i]]$cs
    if (is.null(css_c)) next
    for (s in css_c) {
        if (length(s) == 0) next
        n_cs <- n_cs + 1
        if (any(s %in% selector_1based)) n_cs_true <- n_cs_true + 1
    }
}
fdp_case <- if (n_cs > 0) (n_cs - n_cs_true) / n_cs else 0

# =============================================================
# Write per-gene CASE metric files (meta copied verbatim from pip.tsv)
# =============================================================
meta_rep <- meta_row[rep(1, L_true), , drop = FALSE]

# PIP -- one row per causal SNP, tagged causal_type
df_pip <- cbind(meta_rep,
                data.frame(SNP_index = true_causal$SNP_index,
                           causal_type = causal_type_vec,
                           case = pip_case))
write.table(df_pip, file = paste0(prefix, ".case.pip.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# CS size -- one row per joint CS: CSIndex, case, meta...
df_cs <- cs_size_case
for (col in colnames(meta_row)) df_cs[[col]] <- meta_row[[col]]
df_cs <- df_cs[, c("CSIndex", "case", colnames(meta_row))]
write.table(df_cs, file = paste0(prefix, ".case.cs.size.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# Coverage -- two rows (shared, CTS): Method, meta..., causal_type, accuracy
df_acc <- cbind(
    data.frame(Method = "case"),
    meta_row[rep(1, 2), , drop = FALSE],
    data.frame(causal_type = c("shared", "CTS"),
               accuracy = c(acc_shared, acc_cts))
)
write.table(df_acc, file = paste0(prefix, ".case.acc.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# FDP -- one row: Method, meta..., n_cs_retained, n_cs_true, fdp
df_fdp <- cbind(
    data.frame(Method = "case"),
    meta_row,
    data.frame(n_cs_retained = n_cs, n_cs_true = n_cs_true, fdp = fdp_case)
)
write.table(df_fdp, file = paste0(prefix, ".case.fdp.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# Raw M x C posterior -- persisted so ALL metrics can be re-derived without
# re-running CASE.
df_pipmat <- data.frame(SNP_index = seq_len(M) - 1L, pip)
colnames(df_pipmat) <- c("SNP_index", paste0("ct", seq_len(C)))
write.table(df_pipmat, file = paste0(prefix, ".case.pip_mat.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cat(sprintf("Done CASE(%s): %s line=%s k=%s C=%d  acc_shared=%.3f acc_cts=%.0f fdp=%.3f n_cs=%d  time=%.1fs\n",
            scenario_kind, prefix, line, k, C, acc_shared, acc_cts, fdp_case, n_cs, exec_time))
