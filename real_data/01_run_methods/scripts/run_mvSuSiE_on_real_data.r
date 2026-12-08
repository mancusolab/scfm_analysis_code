library(mvsusieR)
library(mashr)
library(dplyr)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
    stop("Please provide an ID as an argument.")
}
ID <- args[1]
tag <- if (length(args) >= 2) args[2] else ""
tag_infix <- if (nzchar(tag)) paste0(".", tag) else ""

X_file_path <- paste0(ID, ".geno.resid.tsv")
Y_file_path <- paste0(ID, ".pheno.resid.m.tsv")
#Y_file_path <- paste0(ID, ".pheno.resid.tsv")
X_df <- read.table(X_file_path, sep="\t", header=FALSE)
Y_df <- read.table(Y_file_path, sep="\t", header=FALSE)
X <- as.matrix(X_df)

Y <- as.matrix(Y_df)

k <- dim(Y_df)[2]

# prior initialize from scfm
L <- 10
prior_effect_cov <- matrix(0.001, nrow = k, ncol = k)
diag(prior_effect_cov) <- 1

fit = mvsusie(X,Y,prior_variance = prior_effect_cov, standardize=TRUE, coverage = 0.9, verbosity=2, estimate_residual_variance  = TRUE, tol=0.001)


output_file <- paste0(ID, ".mvsusie", tag_infix, ".res.cs.pip.r.tsv")

extract_and_save_multiple <- function(fit, ID, output_file) {
  res_df <- data.frame(
    ID = character(),
    L = character(),
    SNP_index = integer(),
    pip = numeric(),
    stringsAsFactors = FALSE
  )
  
for (cs_name in names(fit$set$cs)) {
    # Get the L value (e.g., "L1", "L2", etc.)
    L_value <- cs_name
    
    # Get the cs_value (e.g., fit$set$cs$L1)
    cs_value <- fit$set$cs[[cs_name]]
    
    # Extract the corresponding pip value using cs_value
    pip_value <- fit$pip[cs_value]
    
    # Add a new row to res_df
    res_df <- rbind(res_df, data.frame(
      ID = ID,
      L = L_value,
      SNP_index = cs_value,
      pip = pip_value
    ))
  }
  write.table(res_df, output_file, row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
  }
  
extract_and_save_multiple(fit, ID, output_file)

# Save PIPs for all SNPs
bim_file <- paste0(ID, ".bim")
bim_data <- read.table(bim_file, sep="\t", header=FALSE)
colnames(bim_data) <- c("chr", "snp_id", "cm", "pos", "a1", "a2")

pip_all_df <- data.frame(
  SNPIndex = 0:(length(fit$pip)-1),  # 0-based indexing to match scFM format
  SNPID = bim_data$snp_id,
  pip_all = fit$pip
)

pip_all_file <- paste0(ID, ".mvsusie", tag_infix, ".pip.all.tsv")
write.table(pip_all_df, pip_all_file, row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# Compute and save lfsr for CS SNPs from posterior moments
if (length(fit$set$cs) > 0) {
  cs_snps <- sort(unique(unlist(fit$set$cs)))
  alpha <- fit$alpha  # L x J
  n_L <- nrow(alpha)
  n_J <- ncol(alpha)

  if (is.list(fit$b1)) {
    n_R <- ncol(fit$b1[[1]])
    lfsr_cs <- matrix(0, nrow = length(cs_snps), ncol = n_R)
    for (i in seq_along(cs_snps)) {
      j <- cs_snps[i]
      post_mean <- rep(0, n_R)
      post_second <- rep(0, n_R)
      for (l in 1:n_L) {
        post_mean <- post_mean + alpha[l, j] * fit$b1[[l]][j, ]
        post_second <- post_second + alpha[l, j] * fit$b2[[l]][j, ]
      }
      post_var <- post_second - post_mean^2
      post_var <- pmax(post_var, 1e-20)
      for (r in 1:n_R) {
        lfsr_cs[i, r] <- pnorm(0, abs(post_mean[r]), sqrt(post_var[r]))
      }
    }
  } else if (length(dim(fit$b1)) == 3) {
    n_R <- dim(fit$b1)[3]
    lfsr_cs <- matrix(0, nrow = length(cs_snps), ncol = n_R)
    for (i in seq_along(cs_snps)) {
      j <- cs_snps[i]
      post_mean <- rep(0, n_R)
      post_second <- rep(0, n_R)
      for (l in 1:n_L) {
        post_mean <- post_mean + alpha[l, j] * fit$b1[l, j, ]
        post_second <- post_second + alpha[l, j] * fit$b2[l, j, ]
      }
      post_var <- post_second - post_mean^2
      post_var <- pmax(post_var, 1e-20)
      for (r in 1:n_R) {
        lfsr_cs[i, r] <- pnorm(0, abs(post_mean[r]), sqrt(post_var[r]))
      }
    }
  } else {
    lfsr_cs <- NULL
  }

  if (!is.null(lfsr_cs)) {
    lfsr_df <- data.frame(ID = ID, SNP_index = cs_snps - 1)
    lfsr_df <- cbind(lfsr_df, as.data.frame(lfsr_cs))
    lfsr_file <- paste0(ID, ".mvsusie", tag_infix, ".res.snp_lfsr.tsv")
    write.table(lfsr_df, lfsr_file, row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
  }
}
