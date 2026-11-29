#!/usr/bin/env Rscript
# SuSiE on one OneK1K gene: ONE susieR fit per cell type, every per-gene output
# (2026-11-09, docs/real_data_stage01_unified_rerun.md).
#
# Fit: identical to run_susie_with_refine.R (the rerun_2026_04 run):
#   susie(X, y, L = 10, estimate_residual_variance = TRUE,
#         estimate_prior_variance = TRUE, refine = TRUE)
# plus set.seed(1) before each fit.
#
# Outputs in <out_dir>/ (SNPIndex and CSIndex 0-based, as before):
#   <gene>.susie.res.cs.pip.tsv            stacked over cell types, NO header
#       gene CSIndex SNPIndex alpha c_alpha(NA) pip_all pip_cs
#       pip_all = MAX PIP of the SNP across cell types (user decision
#       2026-11-09; was 1 - prod(1 - PIP)); pip_cs = alpha.
#   <gene>.susie.res.cs.size.tsv           gene CSIndex cs_size, no header
#   <gene>.susie.res.cs.celltype<j>.tsv    one cell type, same 7 columns, no
#       header; pip_all = that cell type's PIP. Empty file = no credible set.
#       <j> = 0-based position in <gene>.cell_types.txt.
#   <gene>.susie.res.cs.size.celltype<j>.tsv
#   <gene>.susie.pip.all.tsv               one row per SNP, WITH header
#       SNPIndex SNPID pip_all pip_prod <cell type columns>
#       pip_all  = max PIP across cell types
#       pip_prod = 1 - prod(1 - PIP) across cell types (the old rule)
#       one column per cell type = that cell type's susieR PIP
#   <gene>.susie.done                      written last; marks completion
#
# Usage: Rscript run_susie_unified.R <ENSG> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
ID  <- args[1]
OUT <- args[2]
suppressPackageStartupMessages(library(susieR))

# SCFM_INPUT_ROOT points the fit at another per-gene input tree with the same layout.
DATADIR <- file.path(Sys.getenv("SCFM_INPUT_ROOT",
                                "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"), ID)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
f <- function(suffix) file.path(OUT, paste0(ID, ".susie.", suffix))

if (file.exists(f("done"))) {
  cat(sprintf("%s: outputs exist, skip\n", ID))
  quit(status = 0)
}

X <- as.matrix(read.table(file.path(DATADIR, paste0(ID, ".geno.resid.tsv")), header = FALSE, sep = "\t"))
Y <- as.matrix(read.table(file.path(DATADIR, paste0(ID, ".pheno.resid.m.tsv")), header = FALSE, sep = "\t"))
cell_types <- scan(file.path(DATADIR, paste0(ID, ".cell_types.txt")), what = "", quiet = TRUE)
snpids <- read.table(file.path(DATADIR, paste0(ID, ".bim")), header = FALSE, sep = "\t",
                     stringsAsFactors = FALSE)[[2]]
stopifnot(length(cell_types) == ncol(Y), length(snpids) == ncol(X))

L <- 10
CS_COLS <- c("gene", "CSIndex", "SNPIndex", "alpha", "c_alpha", "pip_all", "pip_cs")
wr <- function(df, path) write.table(df, file = path, sep = "\t", row.names = FALSE,
                                     col.names = FALSE, quote = FALSE)
size_of <- function(cs) {
  s <- aggregate(SNPIndex ~ CSIndex, data = cs, FUN = length)
  data.frame(gene = ID, CSIndex = s$CSIndex, cs_size = s$SNPIndex)
}

cat(sprintf("SuSiE (refine = TRUE, L = %d) for %s: n = %d, p = %d, k = %d, susieR %s\n",
            L, ID, nrow(X), ncol(X), ncol(Y), as.character(packageVersion("susieR"))))
t0 <- Sys.time()

pip_mat <- matrix(NA_real_, nrow = ncol(X), ncol = ncol(Y), dimnames = list(NULL, cell_types))
cs_by_ct <- vector("list", ncol(Y))

for (i in seq_len(ncol(Y))) {
  set.seed(1)
  fit <- susie(X, Y[, i], L = L,
               estimate_residual_variance = TRUE,
               estimate_prior_variance = TRUE,
               refine = TRUE,
               verbose = FALSE)
  pip_mat[, i] <- fit$pip

  rows <- list()
  if (!is.null(fit$sets$cs)) {
    for (cs_name in names(fit$sets$cs)) {
      l <- as.numeric(gsub("L", "", cs_name))
      idx <- fit$sets$cs[[cs_name]]
      rows[[length(rows) + 1]] <- data.frame(
        gene = ID, CSIndex = l - 1, SNPIndex = idx - 1,
        alpha = fit$alpha[l, idx], c_alpha = NA,
        pip_all = fit$pip[idx], pip_cs = fit$alpha[l, idx])
    }
  }
  cs_ct <- if (length(rows) > 0) do.call(rbind, rows)[, CS_COLS] else NULL
  cs_by_ct[[i]] <- cs_ct

  j <- i - 1
  if (is.null(cs_ct)) {
    file.create(f(sprintf("res.cs.celltype%d.tsv", j)))
    file.create(f(sprintf("res.cs.size.celltype%d.tsv", j)))
  } else {
    wr(cs_ct, f(sprintf("res.cs.celltype%d.tsv", j)))
    wr(size_of(cs_ct), f(sprintf("res.cs.size.celltype%d.tsv", j)))
  }
  cat(sprintf("  cell type %d (%s): %d credible sets\n", j, cell_types[i],
              if (is.null(cs_ct)) 0 else length(unique(cs_ct$CSIndex))))
}

pip_max  <- apply(pip_mat, 1, max)
pip_prod <- 1 - apply(1 - pip_mat, 1, prod)

# per-SNP PIP, every SNP
pip_df <- data.frame(SNPIndex = seq_len(ncol(X)) - 1, SNPID = snpids,
                     pip_all = pip_max, pip_prod = pip_prod, pip_mat, check.names = FALSE)
write.table(pip_df, file = f("pip.all.tsv"), sep = "\t", row.names = FALSE,
            col.names = TRUE, quote = FALSE)

# stacked credible sets (cell types in order), pip_all = max PIP across cell types
stacked <- do.call(rbind, cs_by_ct)
if (is.null(stacked)) {
  file.create(f("res.cs.pip.tsv"))
  file.create(f("res.cs.size.tsv"))
} else {
  stacked$pip_all <- pip_max[stacked$SNPIndex + 1]
  wr(stacked[, CS_COLS], f("res.cs.pip.tsv"))
  wr(size_of(stacked), f("res.cs.size.tsv"))
}

cat(sprintf("  max PIP %.4f; stacked credible-set rows %d; %.0f s\n", max(pip_max),
            if (is.null(stacked)) 0 else nrow(stacked),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
file.create(f("done"))
