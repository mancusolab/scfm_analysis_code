# Stage 2c (CASE) -- per-cell-type credible-set counts for overspec_L_final.
#
# Companion to rescore_susie_ct_cs_overspec_L.py. Re-derives, from the M x C
# posterior that run_CASE_on_sim_overspec_L.r persisted (.case.pip_mat.tsv,
# written once per gene under the L_infer = 2 prefix), how many cell types
# formed >= 1 credible set and the total CS count, then
#
#     cs_per_nonempty_ct = n_cs_total / n_ct_nonempty
#
# get_credible_sets is called exactly as in the Stage 2b runner (cor.min =
# 0.5, coverage_thres = 0.90) so n_cs_total reproduces the pooled
# n_cs_retained in .case.fdp.tsv; the script checks and warns if not.
# CASE has no L parameter, so the one result is written under every arm's
# prefix as {arm_prefix}.case.ct_cs.tsv (same replication as Stage 2b).

suppressPackageStartupMessages(library(CASE))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12) {
    stop("Usage: Rscript rescore_case_ct_cs_overspec_L.r ID N L_sim L_infer_all k c rho_g rho_y h2g seed line sweep_tag")
}
ID <- args[1]; N <- args[2]; L_sim <- args[3]; L_infer_all <- args[4]
k <- args[5]; cc <- args[6]; rho_g <- args[7]; rho_y <- args[8]
h2g <- args[9]; seed <- args[10]; line <- args[11]; sweep_tag <- args[12]
L_infer_vec <- as.integer(strsplit(L_infer_all, ",")[[1]])

stem     <- paste(ID, N, L_sim, sep = "_")
tail_str <- paste(k, cc, rho_g, rho_y, h2g, seed, sep = "_")
data_prefix <- paste0(stem, "_", tail_str, ".", sweep_tag)
arm_prefix  <- function(li) paste0(stem, "_Li", li, "_", tail_str, ".", sweep_tag)
ref_prefix  <- arm_prefix(L_infer_vec[1])

X <- as.matrix(read.table(paste0(data_prefix, ".X.sim.tsv"), sep = "\t", header = FALSE))
R <- cor(X); R[!is.finite(R)] <- 0; diag(R) <- 1

pm  <- read.table(paste0(ref_prefix, ".case.pip_mat.tsv"), sep = "\t", header = TRUE)
pip <- as.matrix(pm[, -1, drop = FALSE])
pip <- pmin(pmax(pip, 0), 1)
C   <- ncol(pip)

cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                               cor.min = 0.5, coverage_thres = 0.90)
n_cs_per_ct <- vapply(seq_len(C), function(cc_i) {
    css <- cs_per_ct[[cc_i]]$cs
    if (is.null(css)) return(0L)
    sum(vapply(css, function(s) length(s) > 0, logical(1)))
}, integer(1))

n_cs_total    <- sum(n_cs_per_ct)
n_ct_nonempty <- sum(n_cs_per_ct > 0)
cs_per_nonempty_ct <- if (n_ct_nonempty > 0) n_cs_total / n_ct_nonempty else NA_real_

for (li in L_infer_vec) {
    pfx <- arm_prefix(li)
    fdp_path <- paste0(pfx, ".case.fdp.tsv")
    if (file.exists(fdp_path)) {
        pooled <- read.table(fdp_path, sep = "\t", header = TRUE)$n_cs_retained[1]
        if (pooled != n_cs_total)
            message(sprintf("WARNING %s Li=%d: rescored n_cs_total=%d != Stage 2b n_cs_retained=%d",
                            ID, li, n_cs_total, pooled))
    }
    tc_arm <- read.table(paste0(pfx, ".pip.tsv"), sep = "\t", header = TRUE)
    meta <- tc_arm[1, c("Gene", "locus", "N", "L_sim", "L_infer", "k", "c",
                        "rho_g", "rho_y", "h2g", "seed")]
    df <- data.frame(Method = "case", meta,
                     n_ct_nonempty = n_ct_nonempty, n_cs_total = n_cs_total,
                     cs_per_nonempty_ct = cs_per_nonempty_ct)
    write.table(df, file = paste0(pfx, ".case.ct_cs.tsv"),
                sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
}
cat(sprintf("Done CASE ct_cs: %s per_ct=[%s] n_ct_nonempty=%d n_cs_total=%d cs_per_nonempty_ct=%.3f\n",
            ID, paste(n_cs_per_ct, collapse = ","), n_ct_nonempty, n_cs_total, cs_per_nonempty_ct))
