#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
ID <- args[1]
threshold <- ifelse(length(args) > 1, as.numeric(args[2]), 2.0)

library(susieR)

X_df <- read.table(paste0(ID, ".geno.resid.tsv"), header = FALSE, sep = "\t")
Y_df <- read.table(paste0(ID, ".pheno.resid.m.tsv"), header = FALSE, sep = "\t")

X <- as.matrix(X_df)
Y <- as.matrix(Y_df)

L <- 10

cat(sprintf("Running SuSiE with pruning for gene %s (threshold=%g) - cell-type-specific CS\n", ID, threshold))
cat(sprintf("X shape: [%d, %d], Y shape: [%d, %d]\n", nrow(X), ncol(X), nrow(Y), ncol(Y)))

# Process each cell type
for (i in 1:ncol(Y)) {
  y_col <- Y[, i]
  celltype_idx <- i - 1  # 0-indexed for output files
  
  cat(sprintf("Processing cell type %d...\n", celltype_idx))
  
  # Run susie with pruning via refine option
  result <- susie(X, y_col, L = L, 
                  estimate_residual_variance = TRUE, 
                  estimate_prior_variance = TRUE, 
                  refine = TRUE,
                  verbose = FALSE)
  
  # Extract credible sets for this cell type
  cs_result <- list()
  
  if (!is.null(result$sets$cs)) {
    # Process each credible set
    for (cs_idx in names(result$sets$cs)) {
      cs_num <- as.numeric(gsub("L", "", cs_idx))
      snp_indices <- result$sets$cs[[cs_idx]]
      
      for (snp_idx in snp_indices) {
        alpha_val <- result$alpha[cs_num, snp_idx]
        pip_val <- result$pip[snp_idx]
        
        cs_df <- data.frame(
          gene = ID,
          CSIndex = cs_num - 1,  # 0-indexed
          SNPIndex = snp_idx - 1,  # 0-indexed
          alpha = alpha_val,
          c_alpha = NA,
          pip_all = pip_val,
          pip_cs = alpha_val
        )
        cs_result[[length(cs_result) + 1]] <- cs_df
      }
    }
    
    # Combine all CS results for this cell type
    if (length(cs_result) > 0) {
      cs_combined <- do.call(rbind, cs_result)
      
      # Save cell-type-specific CS results
      output_file <- paste0(ID, ".susie.pruned_", threshold, ".res.cs.celltype", celltype_idx, ".tsv")
      write.table(cs_combined, file = output_file,
                  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
      
      # Also save CS sizes for this cell type
      cs_size_df <- aggregate(SNPIndex ~ CSIndex, data = cs_combined, FUN = length)
      colnames(cs_size_df)[2] <- "cs_size"
      cs_size_df$gene <- ID
      cs_size_df <- cs_size_df[, c("gene", "CSIndex", "cs_size")]
      
      size_output_file <- paste0(ID, ".susie.pruned_", threshold, ".res.cs.size.celltype", celltype_idx, ".tsv")
      write.table(cs_size_df, file = size_output_file,
                  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
      
      cat(sprintf("  Cell type %d: %d credible sets, %d total SNPs in CS\n", 
                  celltype_idx, length(unique(cs_combined$CSIndex)), nrow(cs_combined)))
    }
  } else {
    # No CS found for this cell type - create empty file
    # Create truly empty data frame with no rows
    empty_df <- data.frame(gene = character(0), CSIndex = numeric(0), SNPIndex = numeric(0), 
                           alpha = numeric(0), c_alpha = numeric(0), 
                           pip_all = numeric(0), pip_cs = numeric(0),
                           stringsAsFactors = FALSE)
    output_file <- paste0(ID, ".susie.pruned_", threshold, ".res.cs.celltype", celltype_idx, ".tsv")
    write.table(empty_df, file = output_file,
                sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
    
    empty_size_df <- data.frame(gene = character(0), CSIndex = numeric(0), cs_size = numeric(0),
                                stringsAsFactors = FALSE)
    size_output_file <- paste0(ID, ".susie.pruned_", threshold, ".res.cs.size.celltype", celltype_idx, ".tsv")
    write.table(empty_size_df, file = size_output_file,
                sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
    
    cat(sprintf("  Cell type %d: No credible sets found (empty file created)\n", celltype_idx))
  }
}

cat(sprintf("\nCompleted cell-type-specific CS analysis for gene %s\n", ID))