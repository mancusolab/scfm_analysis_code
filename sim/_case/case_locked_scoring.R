# Locked CASE scoring for the simulation benchmarks
# (docs/MASTER.md §9.1 decision block 2026-09-28; docs/sim_case_rerun.md).
#
# Sourced by every CASE runner so each rule exists in one place:
#   case_null_V()              noise correlation V from null SNPs
#   case_max_pip()             per-SNP PIP = maximum over cell types
#   case_cs_size_per_signal()  credible-set size = union of SNPs per signal
#
# The same credible-set rule is applied to SuSiE in
# sim/_case/score_cs_size_per_signal.py; keep the two in step.

CASE_NULL_Z_CUTOFF   <- 2     # |z| below this in every cell type = null SNP (mashr default)
CASE_NULL_MIN_SNPS   <- 50    # fewer null SNPs than this -> fall back to cor(Z)
CASE_SIGNAL_LEAD_COR <- 0.5   # lead SNPs at least this correlated = same signal

# V from marginally insignificant SNPs (Lin et al. 2026, Methods): uncentred
# second moment of hatB over H = {j : |z_jc| < cutoff for all c}, scaled to a
# correlation. hatB is on CASE's own scale (transform_Z).
# Returns the C x C matrix with attributes n_null and fallback.
case_null_V <- function(Z, N_num) {
    null_rows <- which(apply(abs(Z) < CASE_NULL_Z_CUTOFF, 1, all))
    fallback <- length(null_rows) < CASE_NULL_MIN_SNPS
    if (!fallback) {
        hatB_case <- Z / sqrt(N_num - 1 + Z^2)
        hatB_null <- hatB_case[null_rows, , drop = FALSE]
        V <- cov2cor(crossprod(hatB_null) / nrow(hatB_null))
    } else {
        V <- cor(Z)
    }
    V[!is.finite(V)] <- 0
    diag(V) <- 1
    attr(V, "n_null") <- length(null_rows)
    attr(V, "fallback") <- fallback
    V
}

# Per-SNP PIP: maximum over cell types of the M x C posterior.
case_max_pip <- function(pip) {
    out <- apply(pip, 1, max)
    out[!is.finite(out)] <- 0
    out
}

# Credible-set size per signal.
#   cs_long: data.frame(CSIndex, SNPIndex [1-based], cell_type), one row per
#            SNP of every per-cell-type credible set
#   pip:     M x C posterior;  R: M x M LD matrix
# Two sets belong to one signal if they share a SNP or if their lead SNPs
# (highest PIP within the set, in that set's cell type) have |r| >= 0.5;
# signals are the connected components. Size = distinct SNPs in the union.
# Returns data.frame(CSIndex = signal id, case = size), in the layout of the
# *.case.cs.size.tsv files. No credible set -> one row with size 0, which the
# plots drop (value > 0), as before.
case_cs_size_per_signal <- function(cs_long, pip, R) {
    if (nrow(cs_long) == 0) return(data.frame(CSIndex = 1L, case = 0))

    key <- paste(cs_long$cell_type, cs_long$CSIndex, sep = "_")
    sets <- split(cs_long$SNPIndex, key)
    ct_of <- vapply(split(cs_long$cell_type, key), function(x) x[1], 0)
    n <- length(sets)
    leads <- vapply(seq_len(n), function(i) {
        s <- sets[[i]]
        s[which.max(pip[s, ct_of[i]])]
    }, 0)

    parent <- seq_len(n)
    find <- function(i) {
        while (parent[i] != i) i <- parent[i]
        i
    }
    if (n > 1) {
        for (i in seq_len(n - 1)) {
            for (j in (i + 1):n) {
                same <- abs(R[leads[i], leads[j]]) >= CASE_SIGNAL_LEAD_COR ||
                        length(intersect(sets[[i]], sets[[j]])) > 0
                if (same) {
                    ri <- find(i); rj <- find(j)
                    if (ri != rj) parent[ri] <- rj
                }
            }
        }
    }
    root <- vapply(seq_len(n), find, 0)
    sizes <- vapply(split(seq_len(n), root),
                    function(m) length(unique(unlist(sets[m]))), 0)
    data.frame(CSIndex = seq_along(sizes), case = as.numeric(sizes))
}
