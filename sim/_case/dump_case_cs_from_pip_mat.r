library(CASE)
library(magrittr)

# Rebuild CASE's per-cell-type credible sets from a persisted M x C posterior
# (PREVIEW, docs/sim_case_rerun.md). No refit: get_credible_sets is
# deterministic given the PIP matrix and LD, so this reproduces the sets the
# runner scored (90% coverage, cor.min = 0.5).
#
# Emits a long table: cell_type (1-based), cs_id (within cell type),
# SNP_index (0-based), pip (that cell type's PIP for the variant).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    stop("Usage: Rscript dump_case_cs_from_pip_mat.r prefix pip_mat_path out_path")
}
prefix   <- args[1]
pip_path <- args[2]
out_path <- args[3]

X <- as.matrix(read.table(paste0(prefix, ".X.sim.tsv"), sep = "\t", header = FALSE))
pm <- read.table(pip_path, sep = "\t", header = TRUE)
pip <- as.matrix(pm[, -1, drop = FALSE])
stopifnot(nrow(pip) == ncol(X))
pip <- pmin(pmax(pip, 0), 1)

R <- cor(X)
R[!is.finite(R)] <- 0
diag(R) <- 1

cs_per_ct <- get_credible_sets(pips = pip, R = R, verbose = FALSE,
                               cor.min = 0.5, coverage_thres = 0.90)

rows <- list()
for (t in seq_len(ncol(pip))) {
    css_t <- cs_per_ct[[t]]$cs
    if (is.null(css_t) || length(css_t) == 0) next
    for (j in seq_along(css_t)) {
        snps <- css_t[[j]]
        if (length(snps) == 0) next
        rows[[length(rows) + 1]] <- data.frame(
            cell_type = t, cs_id = j, SNP_index = snps - 1L, pip = pip[snps, t])
    }
}
out <- if (length(rows) > 0) do.call(rbind, rows) else
       data.frame(cell_type = integer(0), cs_id = integer(0),
                  SNP_index = integer(0), pip = numeric(0))
write.table(out, file = out_path, sep = "\t", row.names = FALSE,
            col.names = TRUE, quote = FALSE)
cat(sprintf("Done CASE CS dump: %s  n_sets=%d\n", basename(out_path),
            nrow(unique(out[, c("cell_type", "cs_id")]))))
