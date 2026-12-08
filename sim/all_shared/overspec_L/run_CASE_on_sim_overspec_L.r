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

# CASE runner for the all-shared sweep simulations (summary-stats method).
#
# Standalone companion to run_mvSuSiE_on_sim_sweep_shared.r. Reads the X/Y
# matrices that sim_pheno_sweep_shared.py already persists, converts the
# individual-level genotype/phenotype into the summary statistics CASE
# requires (per-cell-type marginal z-scores + LD matrix), runs CASE, and
# emits per-gene case.{pip,cs.size,acc,fdp}.tsv files in the same schema as
# the other four methods so they can be concatenated and plotted alongside.
#
# CASE fits one joint model across all cell types and returns an M x C
# posterior, but -- unlike mvSuSiE -- it exposes NO native joint per-SNP
# credible set. Its only native CS path is get_credible_sets run
# column-by-column on the M x C posterior, i.e. PER cell type. So CASE is
# scored like the per-cell-type SuSiE baseline (native per-CT CSs pooled
# across cell types), NOT via a hand-rolled joint CS. This makes CASE
# apple-to-apple with SuSiE and avoids the k-inflating "joint PIP" CS:
#   - PIP at causal SNP:  factorial joint PIP, pip_joint[i] = 1 - prod_c(1 -
#                         pip[i, c]) -- identical in spirit to SuSiE's make_pip
#                         over cell types. (PIP only; NOT used for the CSs.)
#   - Credible sets:      CASE's native per-CT CSs (get_credible_sets per
#                         column of the M x C posterior), at 90% coverage.
#   - CS size:            union-CS / n_ct per CSIndex, pooled across cell
#                         types (the exact SuSiE convention).
#   - Coverage:           fraction of L causal SNPs in ANY per-CT CS.
#   - FDP:                (n_cs - n_cs_true) / n_cs POOLED over all per-CT CSs
#                         (option C2 -- the exact SuSiE FDP computation).
#
# Credible sets are built at 90% coverage to match the other four methods
# (CASE()'s built-in CS builder hardcodes 0.95, so we call get_credible_sets
# directly with coverage_thres = 0.90).
#
# The raw M x C posterior (.case.pip_mat.tsv) is persisted so every metric
# can be re-derived later WITHOUT re-running CASE (which is slow). We do NOT
# persist a separate joint-PIP vector: it existed only to rebuild the joint
# CS, which we no longer compute.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12) {
    stop("Usage: Rscript run_CASE_on_sim_overspec_L.r ID N L_sim L_infer k c rho_g rho_y h2g seed line sweep_tag")
}
ID          <- args[1]
N           <- args[2]
L_sim       <- args[3]
L_infer_all <- args[4]   # comma-separated grid, e.g. "2,3,5,10"
k           <- args[5]
cc        <- args[6]
rho_g     <- args[7]
rho_y     <- args[8]
h2g       <- args[9]
seed      <- args[10]
line      <- args[11]
sweep_tag <- args[12]

L_sim_int   <- as.integer(L_sim)
L_infer_vec <- as.integer(strsplit(L_infer_all, ",")[[1]])

# CASE() takes NO effect-count parameter -- there is nothing to overspecify --
# so its fit is identical across every L_infer arm and it appears on the
# L_infer axis as an L-invariant reference line. We therefore fit CASE ONCE
# per gene and emit the same metrics under each arm's prefix, rather than
# recomputing a deterministic result four times over identical X/Y.
stem     <- paste(ID, N, L_sim, sep = "_")
tail_str <- paste(k, cc, rho_g, rho_y, h2g, seed, sep = "_")

# X/Y are shared across the four L_infer arms; metric files are per-arm.
data_prefix <- paste0(stem, "_", tail_str, ".", sweep_tag)
arm_prefix  <- function(li) paste0(stem, "_Li", li, "_", tail_str, ".", sweep_tag)

# The causal SNPs are a property of the data, so any arm's pip.tsv serves as
# the reference; use the first.
prefix <- arm_prefix(L_infer_vec[1])

X_file_path <- paste0(data_prefix, ".X.sim.tsv")
Y_file_path <- paste0(data_prefix, ".Y.sim.tsv")

X <- as.matrix(read.table(X_file_path, sep = "\t", header = FALSE))
Y <- as.matrix(read.table(Y_file_path, sep = "\t", header = FALSE))

# Causal SNP indices + meta come from the per-gene pip.tsv written by Python
# (0-based SNP_index; +1 for R's 1-based indexing).
true_causal <- read.table(paste0(prefix, ".pip.tsv"), sep = "\t", header = TRUE)
selector_1based <- true_causal$SNP_index + 1
# Denominator is the number of TRUE effects, not the number fit.
L_true <- L_sim_int

N_num <- nrow(X)
M     <- ncol(X)
C     <- ncol(Y)

# =============================================================
# Convert genotype/phenotype -> summary statistics (CASE inputs)
# =============================================================
# Per-cell-type standardized marginal association z-scores, following the
# convention in CASE's own worked example: with column-standardized X and Y,
#   hatB[i, c] = cor(X_i, Y_c) = t(Xs) %*% Ys / (N - 1)
#   hatS[i, c] = sqrt((1 - hatB^2) / (N - 1))
#   Z[i, c]    = hatB / hatS
Xs <- scale(X)
Ys <- scale(Y)

hatB <- crossprod(Xs, Ys) / (N_num - 1)          # M x C marginal correlations
hatS <- sqrt((1 - hatB^2) / (N_num - 1))
Z <- hatB / hatS                                  # M x C z-scores

# Guard against monomorphic / degenerate SNP columns producing NaNs.
Z[!is.finite(Z)] <- 0

# LD matrix from the simulated genotype.
R <- cor(X)
R[!is.finite(R)] <- 0
diag(R) <- 1

# Cross-trait noise correlation V, estimated from the (null-dominated)
# genome-wide z-scores -- the standard summary-stats analogue to mvSuSiE's
# estimate_residual_variance = TRUE. With only L=2 causal SNPs out of ~M,
# cor(Z) is dominated by null SNPs and recovers the residual correlation.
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

# Joint per-SNP PIP: probability the SNP is causal in ANY cell type. This is
# the single-vector posterior CASE shares across cell types -- the mvSuSiE
# analogue of fit$pip. Built numerically-stably via log1p/expm1.
pip_joint <- -expm1(rowSums(log1p(-pip)))         # length-M vector
pip_joint[!is.finite(pip_joint)] <- 0

# CASE's native per-cell-type credible sets: get_credible_sets run
# column-by-column on the M x C posterior. Returns a length-C list, one
# entry per cell type, each with $cs = list of credible sets for that CT.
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
# Metric 1 -- PIP at causal SNPs (factorial joint PIP; unchanged)
# =============================================================
pip_case <- case_max_pip(pip)[selector_1based]   # locked 2026-09-28; was pip_joint

# =============================================================
# Metric 2 -- CS size (union-CS / n_ct per CSIndex, pooled; SuSiE convention)
# =============================================================
# Locked 2026-09-28: union of SNPs per signal (was union / n_ct per CSIndex).
cs_size_case <- case_cs_size_per_signal(cs_long, pip, R)

# =============================================================
# Metric 3 -- Coverage (fraction of causal SNPs in ANY per-CT CS)
# =============================================================
cs_snps_all <- if (nrow(cs_long) > 0) unique(cs_long$SNPIndex) else integer(0)
acc_case <- if (L_true > 0) sum(selector_1based %in% cs_snps_all) / L_true else 0

# =============================================================
# Metric 4 -- FDP (pooled across all per-CT CSs; option C2 == SuSiE)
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
# Write per-gene CASE metric files (one 'case' column / row each),
# replicated across every L_infer arm from the single fit above.
# =============================================================
for (li in L_infer_vec) {
    pfx <- arm_prefix(li)

    # Each arm's own pip.tsv supplies the meta row (identical except L_infer).
    tc_arm <- read.table(paste0(pfx, ".pip.tsv"), sep = "\t", header = TRUE)
    meta <- tc_arm[1, c("Gene", "locus", "N", "L_sim", "L_infer", "k", "c",
                        "rho_g", "rho_y", "h2g", "seed")]

    # PIP -- one row per causal SNP
    df_pip <- data.frame(
        Gene = meta$Gene, locus = meta$locus, N = meta$N,
        L_sim = meta$L_sim, L_infer = meta$L_infer,
        k = meta$k, c = meta$c, rho_g = meta$rho_g, rho_y = meta$rho_y,
        h2g = meta$h2g, seed = meta$seed,
        SNP_index = tc_arm$SNP_index,
        case = pip_case
    )
    write.table(df_pip, file = paste0(pfx, ".case.pip.tsv"),
                sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

    # CS size -- one row per CS
    df_cs <- cs_size_case
    for (col in colnames(meta)) df_cs[[col]] <- meta[[col]]
    df_cs <- df_cs[, c("CSIndex", "case", colnames(meta))]
    write.table(df_cs, file = paste0(pfx, ".case.cs.size.tsv"),
                sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

    # Coverage -- one row
    df_acc <- data.frame(
        Method = "case", Gene = meta$Gene, locus = meta$locus, N = meta$N,
        L_sim = meta$L_sim, L_infer = meta$L_infer,
        k = meta$k, c = meta$c, rho_g = meta$rho_g,
        rho_y = meta$rho_y, h2g = meta$h2g, seed = meta$seed,
        accuracy = acc_case
    )
    write.table(df_acc, file = paste0(pfx, ".case.acc.tsv"),
                sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

    # FDP -- one row
    df_fdp <- data.frame(
        Method = "case", Gene = meta$Gene, locus = meta$locus, N = meta$N,
        L_sim = meta$L_sim, L_infer = meta$L_infer,
        k = meta$k, c = meta$c, rho_g = meta$rho_g,
        rho_y = meta$rho_y, h2g = meta$h2g, seed = meta$seed,
        n_cs_retained = n_cs, n_cs_true = n_cs_true, fdp = fdp_case
    )
    write.table(df_fdp, file = paste0(pfx, ".case.fdp.tsv"),
                sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
}

# Raw M x C posterior -- persisted so ALL metrics (factorial joint PIP, and
# the per-CT CS scoring: CS size, coverage, FDP) can be re-derived later
# without re-running CASE. This supersedes the old joint-PIP vector dump.
df_pipmat <- data.frame(SNP_index = seq_len(M) - 1L, pip)
colnames(df_pipmat) <- c("SNP_index", paste0("ct", seq_len(C)))
write.table(df_pipmat, file = paste0(prefix, ".case.pip_mat.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cat(sprintf("Done CASE: %s line=%s arms=%s k=%s C=%d  acc=%.3f fdp=%.3f n_cs=%d  time=%.1fs\n",
            true_causal$Gene[1], line, L_infer_all, k, C, acc_case, fdp_case, n_cs, exec_time))
