# mvSuSiE on one OneK1K gene: ONE fit writes credible sets, per-SNP PIP and
# per-credible-set lfsr (docs/real_data_resid_fix_rerun.md).
#
# Fit call identical to the real-data mvSuSiE runs (fixed dense prior:
# diagonal 1, off-diagonal 0.001; standardize; coverage 0.9; residual variance
# estimated; tol 0.001).
#
# Per-credible-set lfsr: fit$b1 / fit$b2 are already alpha-weighted, so the
# within-effect posterior moments of effect l in cell type r are
# sum_j b1[l, j, r] and sum_j b2[l, j, r]; lfsr = pnorm(0, |mean|, sd).
# Active cell type: lfsr <= 0.01 (applied by the readers).
#
# Usage: Rscript run_mvsusie_unified.r <ID> <outdir>
#   SCFM_INPUT_ROOT points at the per-gene input tree (default: corrected inputs).
# In:  <root>/<ID>/<ID>.{geno.resid.tsv, pheno.resid.m.tsv, bim, cell_types.txt}
# Out: <outdir>/<ID>.mvsusie.res.cs.pip.tsv   gene, CS, SNP index (1-based), pip; no header;
#                                             empty file when there is no credible set
#      (single-SNP genes: no fit, empty credible-set file, PIP 0)
#      <outdir>/<ID>.mvsusie.pip.all.tsv      SNPIndex (0-based), SNPID, pip_all
#      <outdir>/<ID>.mvsusie.res.cs_lfsr.tsv  gene, CS, one column per cell type
#                                             (written only when there is a credible set)
#      <outdir>/<ID>.mvsusie.done             written last

suppressMessages({
  library(mvsusieR)
  library(mashr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript run_mvsusie_unified.r <ID> <outdir>")
ID <- args[1]
outdir <- args[2]
root <- Sys.getenv("SCFM_INPUT_ROOT",
  "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/00_preprocessing/output/inputs_corrected")
if (grepl("_archive", root) || grepl("_archive", outdir)) stop("archive path given")
gdir <- file.path(root, ID)
out <- function(suffix) file.path(outdir, paste0(ID, ".mvsusie.", suffix))

X <- as.matrix(read.table(file.path(gdir, paste0(ID, ".geno.resid.tsv")), sep = "\t", header = FALSE))
Y <- as.matrix(read.table(file.path(gdir, paste0(ID, ".pheno.resid.m.tsv")), sep = "\t", header = FALSE))
bim <- read.table(file.path(gdir, paste0(ID, ".bim")), sep = "\t", header = FALSE)
cts <- scan(file.path(gdir, paste0(ID, ".cell_types.txt")), what = "", quiet = TRUE)
k <- ncol(Y)
stopifnot(nrow(X) == nrow(Y), ncol(X) == nrow(bim), length(cts) == k)

# Single-SNP window: mvsusieR cannot fit a one-column genotype matrix. No fit
# is run; the gene gets an empty credible-set file and PIP 0.
if (ncol(X) < 2) {
  write.table(data.frame(SNPIndex = 0L, SNPID = bim[[2]], pip_all = 0),
              out("pip.all.tsv"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
  invisible(file.create(out("res.cs.pip.tsv")))
  invisible(file.create(out("done")))
  cat(sprintf("%s: single SNP, no fit; 0 CS, %d cell types\n", ID, k))
  quit(save = "no", status = 0)
}

prior_effect_cov <- matrix(0.001, nrow = k, ncol = k)
diag(prior_effect_cov) <- 1

fit <- mvsusie(X, Y,
               prior_variance = prior_effect_cov,
               standardize = TRUE,
               coverage = 0.9,
               verbosity = 0,
               estimate_residual_variance = TRUE,
               tol = 0.001)

# ---- per-SNP PIP ---------------------------------------------------------
write.table(data.frame(SNPIndex = 0:(length(fit$pip) - 1), SNPID = bim[[2]], pip_all = fit$pip),
            out("pip.all.tsv"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# ---- credible sets -------------------------------------------------------
cs_names <- names(fit$sets$cs)
memb <- do.call(rbind, lapply(cs_names, function(cs) {
  idx <- fit$sets$cs[[cs]]
  data.frame(gene = ID, CS = cs, SNP_index = idx, pip = fit$pip[idx], stringsAsFactors = FALSE)
}))
if (is.null(memb)) {
  invisible(file.create(out("res.cs.pip.tsv")))
} else {
  write.table(memb, out("res.cs.pip.tsv"),
              row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
}

# ---- per-credible-set lfsr ----------------------------------------------
if (length(cs_names) > 0) {
  b1 <- fit$b1
  b2 <- fit$b2
  cs_lfsr <- do.call(rbind, lapply(cs_names, function(cs) {
    l <- as.integer(sub("L", "", cs))
    pm <- if (is.list(b1)) colSums(b1[[l]]) else colSums(b1[l, , ])
    ps <- if (is.list(b2)) colSums(b2[[l]]) else colSums(b2[l, , ])
    pv <- pmax(ps - pm^2, 1e-20)
    lf <- as.data.frame(t(pnorm(0, abs(pm), sqrt(pv))))
    names(lf) <- cts
    cbind(data.frame(gene = ID, CS = cs, stringsAsFactors = FALSE), lf)
  }))
  write.table(cs_lfsr, out("res.cs_lfsr.tsv"),
              row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}

invisible(file.create(out("done")))
cat(sprintf("%s: %d CS, %d cell types, %d CS SNPs\n",
            ID, length(cs_names), k, if (is.null(memb)) 0L else nrow(memb)))
