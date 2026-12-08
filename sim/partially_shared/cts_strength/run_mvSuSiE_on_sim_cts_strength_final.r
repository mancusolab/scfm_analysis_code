library(mvsusieR)
library(mashr)
library(dplyr)

# mvSuSiE Stage 2 for cts_strength_final. Forked from
# sim/run_mvSuSiE_on_sim_sweep_shared.r with:
#   - file prefix includes {n_shared, n_cts, ..., cts_scale, seed} not the
#     sweep_shared {N, L, k, c, ...} layout
#   - meta cols include `cts_scale` (propagated from existing TSVs into the
#     new mv_susie acc/fdp rows)
#
# Reads .X.sim.tsv / .Y.sim.tsv, runs mvSuSiE, and augments
# .{pip,cs.size,acc,fdp}.tsv -> .{pip,cs.size,acc,fdp}.whole.tsv with mv_susie.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12) {
    stop("Usage: Rscript run_mvSuSiE_on_sim_cts_strength_final.r ID N n_shared n_cts k rho_g rho_y h2g cts_scale seed line sweep_tag")
}
ID         <- args[1]
N          <- args[2]
n_shared   <- args[3]
n_cts      <- args[4]
k          <- args[5]
rho_g      <- args[6]
rho_y      <- args[7]
h2g        <- args[8]
cts_scale  <- args[9]
seed       <- args[10]
line       <- args[11]
sweep_tag  <- args[12]

L_true <- as.integer(n_shared) + as.integer(n_cts)

file_name <- paste(ID, N, n_shared, n_cts, k, rho_g, rho_y, h2g,
                   cts_scale, seed, sep = "_")
prefix <- paste0(file_name, ".", sweep_tag)

X_df <- read.table(paste0(prefix, ".X.sim.tsv"), sep = "\t", header = FALSE)
Y_df <- read.table(paste0(prefix, ".Y.sim.tsv"), sep = "\t", header = FALSE)
X <- as.matrix(X_df)
Y <- as.matrix(Y_df)
k_num <- dim(Y_df)[2]

# Match scFM's initial residual-effect prior covariance
prior_effect_cov <- matrix(0.001, nrow = k_num, ncol = k_num)
diag(prior_effect_cov) <- 1

fit <- mvsusie(
  X, Y,
  L = L_true,
  prior_variance = prior_effect_cov,
  standardize = FALSE,
  coverage = 0.9,
  verbosity = 2,
  estimate_residual_variance = TRUE
)

# ----- PIP file -----
true_causal <- read.table(paste0(prefix, ".pip.tsv"), sep = "\t", header = TRUE)
# Python SNP_index is 0-based; +1 for R-style fit$pip indexing
true_causal$mv_susie <- fit$pip[true_causal$SNP_index + 1]
write.table(true_causal,
            file = paste0(prefix, ".pip.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# ----- CS size file -----
cs_size_mvSuSiE <- data.frame(
  CSindex = names(fit$sets$cs),
  cs_size = sapply(fit$sets$cs, length)
)

existing_cs <- read.table(paste0(prefix, ".cs.size.tsv"), sep = "\t",
                          header = TRUE)

if (nrow(cs_size_mvSuSiE) > 0) {
  cs_size_mvSuSiE$CSIndex <- as.integer(gsub("L", "", cs_size_mvSuSiE$CSindex))
  existing_cs <- merge(existing_cs,
                       cs_size_mvSuSiE[, c("CSIndex", "cs_size")],
                       by = "CSIndex", all.x = TRUE)
  existing_cs$cs_size[is.na(existing_cs$cs_size)] <- 0
  names(existing_cs)[names(existing_cs) == "cs_size"] <- "mv_susie"
} else {
  existing_cs$mv_susie <- 0
}

# Move mv_susie next to per-method size cols
existing_cs <- existing_cs %>%
  select(CSIndex, scfm, susie, cafeh, mv_susie, everything())

write.table(existing_cs,
            file = paste0(prefix, ".cs.size.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# ----- accuracy (stratified by causal_type) -----
mvSuSiE_cs_snps <- unlist(fit$sets$cs)
all_causals_1based    <- true_causal$SNP_index + 1
shared_causals_1based <- true_causal$SNP_index[true_causal$causal_type == "shared"] + 1
cts_causals_1based    <- true_causal$SNP_index[true_causal$causal_type == "CTS"]    + 1

acc_shared <- if (length(shared_causals_1based) > 0) {
  length(intersect(mvSuSiE_cs_snps, shared_causals_1based)) / length(shared_causals_1based)
} else {
  0
}
acc_cts <- if (length(cts_causals_1based) > 0) {
  as.numeric(any(cts_causals_1based %in% mvSuSiE_cs_snps))
} else {
  0
}

existing_acc <- read.table(paste0(prefix, ".acc.tsv"), sep = "\t", header = TRUE)
meta_template <- existing_acc[1, c("Gene", "locus", "N", "L", "k", "c",
                                    "rho_g", "rho_y", "h2g", "seed", "cts_scale")]
new_acc_rows <- rbind(
  data.frame(Method = "mv_susie", meta_template,
             causal_type = "shared", accuracy = acc_shared),
  data.frame(Method = "mv_susie", meta_template,
             causal_type = "CTS",    accuracy = acc_cts)
)
existing_acc <- rbind(existing_acc, new_acc_rows)
write.table(existing_acc,
            file = paste0(prefix, ".acc.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# ----- FDP -----
existing_fdp <- read.table(paste0(prefix, ".fdp.tsv"), sep = "\t", header = TRUE)

n_cs_mvsusie <- length(fit$sets$cs)
n_cs_true_mvsusie <- 0
if (n_cs_mvsusie > 0) {
  for (cs_name in names(fit$sets$cs)) {
    cs_snps <- fit$sets$cs[[cs_name]]
    if (any(cs_snps %in% all_causals_1based)) {
      n_cs_true_mvsusie <- n_cs_true_mvsusie + 1
    }
  }
}
fdp_mvsusie <- if (n_cs_mvsusie > 0) (n_cs_mvsusie - n_cs_true_mvsusie) / n_cs_mvsusie else 0

new_fdp_row <- data.frame(
  Method        = "mv_susie",
  Gene          = existing_fdp$Gene[1],
  locus         = existing_fdp$locus[1],
  N             = existing_fdp$N[1],
  L             = existing_fdp$L[1],
  k             = existing_fdp$k[1],
  c             = existing_fdp$c[1],
  rho_g         = existing_fdp$rho_g[1],
  rho_y         = existing_fdp$rho_y[1],
  h2g           = existing_fdp$h2g[1],
  seed          = existing_fdp$seed[1],
  cts_scale     = existing_fdp$cts_scale[1],
  n_cs_retained = n_cs_mvsusie,
  n_cs_true     = n_cs_true_mvsusie,
  fdp           = fdp_mvsusie
)
existing_fdp <- rbind(existing_fdp, new_fdp_row)
write.table(existing_fdp,
            file = paste0(prefix, ".fdp.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
