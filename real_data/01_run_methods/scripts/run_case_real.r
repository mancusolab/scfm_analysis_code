suppressMessages({
    library(CASE)
    library(magrittr)
})

# CASE on real OneK1K data, one gene per call (docs/real_data_stage01_case.md).
#
# CASE (Lin et al. 2026) is a summary-statistics method, so this runner first
# turns the individual-level, covariate-residualized matrices that every other
# method reads into per-cell-type marginal z-scores plus an in-sample LD
# matrix, then fits CASE under the scoring locked on 2026-09-28 for the
# simulations (docs/MASTER.md §9.1; sim/_case/case_locked_scoring.R):
#   V   noise correlation from null SNPs (|z| < 2 in every cell type)
#   PIP per SNP = maximum over cell types
#   CS  CASE's native per-cell-type sets (coverage 0.90, cor.min 0.5), merged
#       into gene-level signals when two sets share a SNP or their lead SNPs
#       have |r| >= 0.5 (transitively). One gene-level credible set = the
#       distinct SNPs of one signal.
#
# Inputs, from the legacy per-gene directory <geno_dir>/<ID>/:
#   <ID>.geno.resid.tsv     N x M genotype, residualized on PC1-5 + sex + age
#   <ID>.pheno.resid.m.tsv  N x k expression, residualized per cell type,
#                           all-zero (absent) cell types already dropped
#   <ID>.cell_types.txt     the k cell-type names, in column order
#   <ID>.bim                SNP IDs (column 2), in genotype column order
#
# Outputs, in <outdir>/ (SNPIndex is 0-based, as in the scFM / *.pip.all files):
#   <ID>.case.res.cs.pip.tsv  no header: gene, CSIndex (signal), SNPIndex, pip_max
#                             -> the 4-column layout the Stage 04 / 08 readers
#                                already use for mvSuSiE (csi_col 1, pip_col 3)
#   <ID>.case.pip.all.tsv     SNPIndex, SNPID, pip_all (max over cell types)
#   <ID>.case.pip_mat.tsv     SNPIndex, SNPID, <one column per cell type>
#   <ID>.case.cs_ct.tsv       cell_type, CSIndex_ct, SNPIndex, pip_ct, signal
#   <ID>.case.sumstats.tsv    SNPIndex, SNPID, Z_<cell type> ...
#   <ID>.case.V.tsv           k x k noise-correlation matrix passed to CASE
#   <ID>.case.meta.tsv        N, M, k, n_null, v_fallback, n_cs_ct, n_signals,
#                             runtime_s, seed, status
# The LD matrix R is not written (M x M; recompute from geno.resid on demand).
#
# Usage: Rscript run_case_real.r <ID> <outdir> <seed> [geno_dir]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    stop("Usage: Rscript run_case_real.r <ID> <outdir> <seed> [geno_dir]")
}
ID       <- args[1]
outdir   <- args[2]
seed     <- as.integer(args[3])
geno_dir <- if (length(args) >= 4) args[4] else
            "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"

LOCKED <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case/case_locked_scoring.R"
source(LOCKED)   # case_null_V, case_max_pip, CASE_SIGNAL_LEAD_COR

CS_COVERAGE <- 0.90
CS_COR_MIN  <- 0.5
MIN_SNPS    <- 21    # CASE() returns an all-zero posterior at M <= 20

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
gdir <- file.path(geno_dir, ID)
p    <- function(suffix) file.path(gdir, paste0(ID, suffix))
out  <- function(suffix) file.path(outdir, paste0(ID, ".case.", suffix))

for (f in c(".geno.resid.tsv", ".pheno.resid.m.tsv", ".cell_types.txt", ".bim")) {
    if (!file.exists(p(f))) stop("missing input: ", p(f))
}

# =============================================================
# Load individual-level data
# =============================================================
X   <- as.matrix(read.table(p(".geno.resid.tsv"),    sep = "\t", header = FALSE))
Y   <- as.matrix(read.table(p(".pheno.resid.m.tsv"), sep = "\t", header = FALSE))
cts <- scan(p(".cell_types.txt"), what = character(), quiet = TRUE)
bim <- read.table(p(".bim"), sep = "\t", header = FALSE, stringsAsFactors = FALSE)
snp_id <- bim[[2]]

N <- nrow(X); M <- ncol(X); C <- ncol(Y)
if (nrow(Y) != N)        stop("N mismatch: geno ", N, " vs pheno ", nrow(Y))
if (length(snp_id) != M) stop("M mismatch: geno ", M, " vs bim ", length(snp_id))
if (length(cts) != C)    stop("k mismatch: pheno ", C, " vs cell_types ", length(cts))
colnames(Y) <- cts

# =============================================================
# Individual-level -> summary statistics (locked sim recipe)
# =============================================================
# Per-cell-type marginal association z-scores on column-standardized X and Y
# (the convention of CASE's own worked example):
#   hatB = cor(X_i, Y_c),  hatS = sqrt((1 - hatB^2) / (N - 1)),  Z = hatB / hatS
Xs <- scale(X)
Ys <- scale(Y)
hatB <- crossprod(Xs, Ys) / (N - 1)
hatS <- sqrt((1 - hatB^2) / (N - 1))
Z <- hatB / hatS
Z[!is.finite(Z)] <- 0           # monomorphic / degenerate columns
colnames(Z) <- cts

R <- cor(X)
R[!is.finite(R)] <- 0
diag(R) <- 1

V <- case_null_V(Z, N)
n_null     <- attr(V, "n_null")
v_fallback <- attr(V, "fallback")

sumstats <- data.frame(SNPIndex = seq_len(M) - 1L, SNPID = snp_id,
                       setNames(as.data.frame(Z), paste0("Z_", cts)),
                       check.names = FALSE)
write.table(sumstats, out("sumstats.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(data.frame(cell_type = cts, V, check.names = FALSE) %>%
                setNames(c("cell_type", cts)),
            out("V.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================
# Run CASE
# =============================================================
status <- "ok"
pip <- matrix(0, M, C)
runtime_s <- NA_real_
if (M < MIN_SNPS) {
    status <- "too_few_snps"
} else {
    set.seed(seed)
    t0 <- Sys.time()
    fit <- tryCatch(
        CASE(Z = Z, R = R, N = rep(N, C), V = V, cs = FALSE, verbose = FALSE),
        error = function(e) { status <<- paste0("error: ", conditionMessage(e)); NULL })
    runtime_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (!is.null(fit)) {
        pip <- as.matrix(fit$pip)
        if (nrow(pip) != M || ncol(pip) != C) pip <- matrix(0, M, C)
        pip <- pmin(pmax(pip, 0), 1)
        pip[!is.finite(pip)] <- 0
    }
}
colnames(pip) <- cts
pip_max <- case_max_pip(pip)

# =============================================================
# Credible sets: native per-cell-type sets, merged into signals
# =============================================================
cs_long <- data.frame(cell_type = character(0), CSIndex_ct = integer(0),
                      SNPIndex = integer(0), pip_ct = numeric(0))
if (status == "ok" && any(pip > 0)) {
    cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                                   cor.min = CS_COR_MIN, coverage_thres = CS_COVERAGE)
    rows <- list()
    for (ci in seq_len(C)) {
        css <- cs_per_ct[[ci]]$cs
        if (is.null(css) || length(css) == 0) next
        for (j in seq_along(css)) {
            s <- css[[j]]
            if (length(s) == 0) next
            rows[[length(rows) + 1]] <- data.frame(
                cell_type = cts[ci], CSIndex_ct = j, SNPIndex = s,   # 1-based here
                pip_ct = pip[s, ci], stringsAsFactors = FALSE)
        }
    }
    if (length(rows) > 0) cs_long <- do.call(rbind, rows)
}

# Signal = connected component of per-cell-type sets that share a SNP or whose
# lead SNPs have |r| >= CASE_SIGNAL_LEAD_COR (the case_cs_size_per_signal rule,
# returned here as a membership vector rather than a size).
case_signal_of_set <- function(cs_long, pip, R) {
    key  <- paste(cs_long$cell_type, cs_long$CSIndex_ct, sep = "_")
    sets <- split(cs_long$SNPIndex, key)
    ct_of <- vapply(split(cs_long$cell_type, key), function(x) x[1], "")
    n <- length(sets)
    leads <- vapply(seq_len(n), function(i) {
        s <- sets[[i]]; s[which.max(pip[s, ct_of[i]])]
    }, 0)
    parent <- seq_len(n)
    find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
    if (n > 1) {
        for (i in seq_len(n - 1)) for (j in (i + 1):n) {
            same <- abs(R[leads[i], leads[j]]) >= CASE_SIGNAL_LEAD_COR ||
                    length(intersect(sets[[i]], sets[[j]])) > 0
            if (same) { ri <- find(i); rj <- find(j); if (ri != rj) parent[ri] <- rj }
        }
    }
    root <- vapply(seq_len(n), find, 0)
    signal_id <- match(root, unique(root))          # 1..n_signals, first-seen order
    setNames(signal_id, names(sets))[key]
}

n_cs_ct <- 0L; n_signals <- 0L
cs_gene <- data.frame(gene = character(0), CSIndex = integer(0),
                      SNPIndex = integer(0), pip = numeric(0))
if (nrow(cs_long) > 0) {
    cs_long$signal <- as.integer(case_signal_of_set(cs_long, pip, R))
    n_cs_ct   <- length(unique(paste(cs_long$cell_type, cs_long$CSIndex_ct)))
    n_signals <- length(unique(cs_long$signal))
    # Order signals by their best PIP so CSIndex 1 is the strongest signal.
    sig_best <- tapply(pip_max[cs_long$SNPIndex], cs_long$signal, max)
    remap <- setNames(rank(-sig_best, ties.method = "first"), names(sig_best))
    cs_long$signal <- as.integer(remap[as.character(cs_long$signal)])
    u <- unique(cs_long[, c("signal", "SNPIndex")])
    u$pip <- pip_max[u$SNPIndex]
    u <- u[order(u$signal, -u$pip), ]
    cs_gene <- data.frame(gene = ID, CSIndex = u$signal,
                          SNPIndex = u$SNPIndex - 1L, pip = u$pip)
}

# =============================================================
# Write outputs
# =============================================================
write.table(cs_gene, out("res.cs.pip.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
write.table(data.frame(SNPIndex = seq_len(M) - 1L, SNPID = snp_id, pip_all = pip_max),
            out("pip.all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(SNPIndex = seq_len(M) - 1L, SNPID = snp_id,
                       as.data.frame(pip), check.names = FALSE),
            out("pip_mat.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cs_ct_out <- cs_long
if (nrow(cs_ct_out) > 0) cs_ct_out$SNPIndex <- cs_ct_out$SNPIndex - 1L else
    cs_ct_out$signal <- integer(0)
write.table(cs_ct_out[, c("cell_type", "CSIndex_ct", "SNPIndex", "pip_ct", "signal")],
            out("cs_ct.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene = ID, N = N, M = M, k = C, n_null = n_null,
                       v_fallback = v_fallback, n_cs_ct = n_cs_ct,
                       n_signals = n_signals, runtime_s = round(runtime_s, 1),
                       seed = seed, status = status),
            out("meta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("[%s] N=%d M=%d k=%d n_null=%d fallback=%s CASE %.1fs -> %d per-CT sets, %d signals (%s)\n",
            ID, N, M, C, n_null, v_fallback, runtime_s, n_cs_ct, n_signals, status))
if (status != "ok" && status != "too_few_snps") quit(status = 1)
