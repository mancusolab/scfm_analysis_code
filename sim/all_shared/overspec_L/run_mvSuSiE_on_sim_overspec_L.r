library(mvsusieR)
library(mashr)
library(dplyr)

# mvSuSiE runner for the L-overspecification sim.
#
# Forked from sim/run_mvSuSiE_on_sim_sweep_shared.r. Two changes, both from
# the L_sim / L_infer split:
#   - mvsusie() is fit at L_infer (the overspecified value).
#   - the coverage denominator is L_sim (the number of effects that exist).
# The X/Y matrices live under a data_prefix that omits L_infer, because all
# four arms of a gene share one simulated dataset (see the Stage 1 driver).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12) {
    stop("Usage: Rscript run_mvSuSiE_on_sim_overspec_L.r ID N L_sim L_infer k c rho_g rho_y h2g seed line sweep_tag")
}
ID        <- args[1]
N         <- args[2]
L_sim     <- args[3]
L_infer   <- args[4]
k         <- args[5]
cc        <- args[6]
rho_g     <- args[7]
rho_y     <- args[8]
h2g       <- args[9]
seed      <- args[10]
line      <- args[11]
sweep_tag <- args[12]

L_sim_int   <- as.integer(L_sim)
L_infer_int <- as.integer(L_infer)

stem <- paste(ID, N, L_sim, sep = "_")
tail_str <- paste(k, cc, rho_g, rho_y, h2g, seed, sep = "_")

# X/Y are shared across the four L_infer arms; metric files are per-arm.
data_prefix <- paste0(stem, "_", tail_str, ".", sweep_tag)
prefix      <- paste0(stem, "_Li", L_infer, "_", tail_str, ".", sweep_tag)

X_file_path <- paste0(data_prefix, ".X.sim.tsv")
Y_file_path <- paste0(data_prefix, ".Y.sim.tsv")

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
  L = L_infer_int,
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

# Move mv_susie column right after the per-method size columns
existing_cs <- existing_cs %>%
  select(CSIndex, scfm, susie, cafeh, mv_susie, everything())

write.table(existing_cs,
            file = paste0(prefix, ".cs.size.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# -----------------------------------------------------------
# Append mv_susie coverage row
# -----------------------------------------------------------
mvSuSiE_res <- data.frame(
  SNP_index = unlist(fit$sets$cs),
  L = rep(names(fit$sets$cs), lengths(fit$sets$cs))
)

# All causal SNP indices (0-based from Python, +1 for R 1-based)
all_causals_1based <- true_causal$SNP_index + 1
# Denominator is the number of TRUE effects, not the number fit.
L_true <- L_sim_int

acc_all <- if (L_true > 0) length(intersect(mvSuSiE_res$SNP_index, all_causals_1based)) / L_true else 0

existing_acc <- read.table(paste0(prefix, ".acc.tsv"),
                           sep = "\t", header = TRUE)

new_acc_row <- data.frame(
  Method   = "mv_susie",
  Gene     = existing_acc$Gene[1],
  locus    = existing_acc$locus[1],
  N        = existing_acc$N[1],
  L_sim    = existing_acc$L_sim[1],
  L_infer  = existing_acc$L_infer[1],
  k        = existing_acc$k[1],
  c        = existing_acc$c[1],
  rho_g    = existing_acc$rho_g[1],
  rho_y    = existing_acc$rho_y[1],
  h2g      = existing_acc$h2g[1],
  seed     = existing_acc$seed[1],
  accuracy = acc_all
)

existing_acc <- rbind(existing_acc, new_acc_row)
write.table(existing_acc,
            file = paste0(prefix, ".acc.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# -----------------------------------------------------------
# Append mv_susie FDP row
# -----------------------------------------------------------
existing_fdp <- read.table(paste0(prefix, ".fdp.tsv"),
                           sep = "\t", header = TRUE)

# Count retained CSs and true CSs for mvSuSiE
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
  L_sim         = existing_fdp$L_sim[1],
  L_infer       = existing_fdp$L_infer[1],
  k             = existing_fdp$k[1],
  c             = existing_fdp$c[1],
  rho_g         = existing_fdp$rho_g[1],
  rho_y         = existing_fdp$rho_y[1],
  h2g           = existing_fdp$h2g[1],
  seed          = existing_fdp$seed[1],
  n_cs_retained = n_cs_mvsusie,
  n_cs_true     = n_cs_true_mvsusie,
  fdp           = fdp_mvsusie
)

existing_fdp <- rbind(existing_fdp, new_fdp_row)
write.table(existing_fdp,
            file = paste0(prefix, ".fdp.whole.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
