library(mvsusieR)
library(mashr)
library(dplyr)

# mvSuSiE runner for the mixed_effects simulation (oracle L_infer = L_true).
# Reads X/Y files produced by sim_pheno_mixed_effects.py and augments the
# accompanying pip.tsv / cs.size.tsv / acc.tsv with an mv_susie column.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
    stop("Please provide an ID as an argument.")
}
ID       <- args[1]
N        <- args[2]
n_shared <- args[3]
n_cts    <- args[4]
k        <- args[5]
rho_g    <- args[6]
rho_y    <- args[7]
h2g      <- args[8]
seed     <- args[9]
line     <- args[10]
sweep_tag <- if (length(args) >= 11) args[11] else "mixed_effects"

L_true <- as.integer(n_shared) + as.integer(n_cts)

file_name <- paste(ID,
                   N,
                   n_shared,
                   n_cts,
                   L_true,
                   k,
                   rho_g,
                   rho_y,
                   h2g,
                   seed,
                   sep = "_")

prefix <- paste0(file_name, ".", sweep_tag)

X_file_path <- paste0(prefix, ".X.sim.tsv")
Y_file_path <- paste0(prefix, ".Y.sim.tsv")

X_df <- read.table(X_file_path, sep = "\t", header = FALSE)
Y_df <- read.table(Y_file_path, sep = "\t", header = FALSE)

X <- as.matrix(X_df)
Y <- as.matrix(Y_df)

k_num <- dim(Y_df)[2]

# Match scFM's initial prior on the residual effect covariance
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

# -----------------------------------------------------------
# Augment PIP file with mv_susie column
# -----------------------------------------------------------
true_causal <- read.table(paste0(prefix, ".pip.tsv"),
                          sep = "\t", header = TRUE)
# Python-side SNP_index is 0-based; convert to R 1-based for fit$pip[]
true_causal$mv_susie <- fit$pip[true_causal$SNP_index + 1]
write.table(true_causal,
            file = paste0(prefix, ".pip.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# -----------------------------------------------------------
# Augment CS size file with mv_susie column
# -----------------------------------------------------------
cs_size_mvSuSiE <- data.frame(
  CSindex = names(fit$sets$cs),
  cs_size = sapply(fit$sets$cs, length)
)

existing_cs <- read.table(paste0(prefix, ".cs.size.tsv"),
                          sep = "\t", header = TRUE)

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

# Move mv_susie column right after the per-method size columns so the concat
# scripts can rely on a stable column order.
existing_cs <- existing_cs %>%
  select(CSIndex, scfm, susie, cafeh, mv_susie, everything())

write.table(existing_cs,
            file = paste0(prefix, ".cs.size.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# -----------------------------------------------------------
# Append mv_susie accuracy row
# -----------------------------------------------------------
mvSuSiE_res <- data.frame(
  SNP_index = unlist(fit$sets$cs),
  L = rep(names(fit$sets$cs), lengths(fit$sets$cs))
)

# Compare in 1-based indexing (fit$sets$cs uses 1-based SNP indices,
# true_causal$SNP_index was 0-based before we added 1 above)
shared_causals <- true_causal$SNP_index[true_causal$causal_type == "shared"] + 1
cts_causals    <- true_causal$SNP_index[true_causal$causal_type == "CTS"] + 1

n_shared_int <- as.integer(n_shared)
n_cts_int    <- as.integer(n_cts)

acc_shared <- if (n_shared_int > 0) length(intersect(mvSuSiE_res$SNP_index, shared_causals)) / n_shared_int else 0
acc_cts    <- if (n_cts_int > 0)    as.numeric(length(intersect(mvSuSiE_res$SNP_index, cts_causals)) > 0) else 0

existing_acc <- read.table(paste0(prefix, ".acc.tsv"),
                           sep = "\t", header = TRUE)

base_row <- data.frame(
  Method   = "mv_susie",
  Gene     = existing_acc$Gene[1],
  locus    = existing_acc$locus[1],
  N        = existing_acc$N[1],
  n_shared = existing_acc$n_shared[1],
  n_cts    = existing_acc$n_cts[1],
  L_true   = existing_acc$L_true[1],
  k        = existing_acc$k[1],
  rho_g    = existing_acc$rho_g[1],
  rho_y    = existing_acc$rho_y[1],
  h2g      = existing_acc$h2g[1],
  seed     = existing_acc$seed[1]
)

new_shared <- cbind(base_row, causal_type = "shared", accuracy = acc_shared)
new_cts    <- cbind(base_row, causal_type = "CTS",    accuracy = acc_cts)

existing_acc <- rbind(existing_acc, new_shared, new_cts)
write.table(existing_acc,
            file = paste0(prefix, ".acc.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# -----------------------------------------------------------
# Compute mvSuSiE FDP and append to .fdp.tsv
# -----------------------------------------------------------
all_causals_1based <- true_causal$SNP_index + 1

n_cs_mvsusie <- length(fit$sets$cs)
n_cs_true_mvsusie <- 0
if (n_cs_mvsusie > 0) {
  for (i in seq_along(fit$sets$cs)) {
    cs_snps <- fit$sets$cs[[i]]
    if (any(all_causals_1based %in% cs_snps)) {
      n_cs_true_mvsusie <- n_cs_true_mvsusie + 1
    }
  }
}
fdp_mvsusie <- if (n_cs_mvsusie > 0) (n_cs_mvsusie - n_cs_true_mvsusie) / n_cs_mvsusie else 0

existing_fdp <- read.table(paste0(prefix, ".fdp.tsv"),
                           sep = "\t", header = TRUE)

mv_fdp_row <- data.frame(
  Method        = "mv_susie",
  Gene          = existing_fdp$Gene[1],
  locus         = existing_fdp$locus[1],
  N             = existing_fdp$N[1],
  n_shared      = existing_fdp$n_shared[1],
  n_cts         = existing_fdp$n_cts[1],
  L_true        = existing_fdp$L_true[1],
  k             = existing_fdp$k[1],
  rho_g         = existing_fdp$rho_g[1],
  rho_y         = existing_fdp$rho_y[1],
  h2g           = existing_fdp$h2g[1],
  seed          = existing_fdp$seed[1],
  n_cs_retained = n_cs_mvsusie,
  n_cs_true     = n_cs_true_mvsusie,
  fdp           = fdp_mvsusie
)

existing_fdp <- rbind(existing_fdp, mv_fdp_row)
write.table(existing_fdp,
            file = paste0(prefix, ".fdp.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
