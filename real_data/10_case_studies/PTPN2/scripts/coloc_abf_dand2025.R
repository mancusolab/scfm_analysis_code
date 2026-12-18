# PTPN2 case study: coloc.abf (coloc R package, default priors) between the
# Dand 2025 psoriasis GWAS and the OneK1K PTPN2 eQTL in each cell type.
#
# The single-causal-variant model is used because the GWAS has one independent
# signal in this LD block (Dand 2025 Supplementary Data 1, region 94: one
# signal, rs559406).
#
# Same SNPs and alleles as coloc_dand2025.py: the 1,683 matched SNPs in
# output/dand2025_merged.tsv, GWAS beta = z * se for the counted allele, eQTL
# by least squares on the residualised inputs. The Python posteriors
# (output/dand2025_coloc.tsv) are printed alongside.
#
# Output: PTPN2/output/dand2025_coloc_abf.tsv

suppressPackageStartupMessages({ library(coloc); library(data.table) })

GENE <- "ENSG00000175354"
ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/10_case_studies/PTPN2"
GENO <- file.path("/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype", GENE)
OUT  <- file.path(ROOT, "output")
CTS  <- c("BIN", "BMem", "DC", "MonoC", "MonoNC", "NK", "Plasma", "T4", "T8")
ACTIVE <- c("T4", "T8", "NK", "BMem", "DC")   # scFM active cell types
LEAD <- "chr18_12857002_G_T_b37"              # rs559406
N_GWAS <- 36466 + 458078
S_GWAS <- 36466 / N_GWAS

m   <- fread(file.path(OUT, "dand2025_merged.tsv"))
ids <- fread(file.path(GENO, paste0(GENE, ".scfm.pip.all.tsv")))$SNPID
X   <- as.matrix(fread(file.path(GENO, paste0(GENE, ".geno.resid.tsv")), header = FALSE))
Y   <- as.matrix(fread(file.path(GENO, paste0(GENE, ".pheno.resid.m.tsv")), header = FALSE))
stopifnot(ncol(X) == length(ids), ncol(Y) == length(CTS),
          identical(scan(file.path(GENO, paste0(GENE, ".cell_types.txt")), "", quiet = TRUE), CTS),
          all(m$id %in% ids), !anyDuplicated(m$id))
X <- scale(X[, match(m$id, ids)], center = TRUE, scale = FALSE)
n <- nrow(X)
cat(sprintf("%d SNPs, %d donors, coloc %s\n", ncol(X), n, packageVersion("coloc")))

gwas <- list(beta = setNames(m$z_gwas * sqrt(m$V_gwas), m$id), varbeta = setNames(m$V_gwas, m$id),
             snp = m$id, position = m$pos, type = "cc", s = S_GWAS, N = N_GWAS)

quiet <- function(expr) { sink(nullfile()); on.exit(sink()); suppressWarnings(suppressMessages(expr)) }
res <- rbindlist(lapply(seq_along(CTS), function(j) {
  y <- Y[, j] - mean(Y[, j])
  xtx <- colSums(X^2)
  b <- as.numeric(crossprod(X, y)) / xtx
  v <- (sum(y^2) - b^2 * xtx) / (n - 2) / xtx
  e <- list(beta = setNames(b, m$id), varbeta = setNames(v, m$id), snp = m$id, position = m$pos,
            type = "quant", sdY = sqrt(mean(y^2)), N = n)
  r <- quiet(coloc.abf(gwas, e))
  s <- r$summary
  k <- which(r$results$snp == LEAD)
  data.table(cell_type = CTS[j], scfm_active = CTS[j] %in% ACTIVE, nsnps = s[["nsnps"]],
             p_eqtl_lead = 2 * pt(-abs(b[m$id == LEAD] / sqrt(v[m$id == LEAD])), n - 2),
             PP_H0 = s[["PP.H0.abf"]], PP_H1 = s[["PP.H1.abf"]], PP_H2 = s[["PP.H2.abf"]],
             PP_H3 = s[["PP.H3.abf"]], PP_H4 = s[["PP.H4.abf"]],
             lead_snp_pp = r$results$SNP.PP.H4[k],
             top_snp_pp = r$results$snp[which.max(r$results$SNP.PP.H4)])
}))
fwrite(res, file.path(OUT, "dand2025_coloc_abf.tsv"), sep = "\t")

py <- fread(file.path(OUT, "dand2025_coloc.tsv"))
cmp <- merge(res, py[, .(cell_type, py_H1 = PP_H1, py_H3 = PP_H3, py_H4 = PP_H4)],
             by = "cell_type", sort = FALSE)
cmp[, max_abs_diff := pmax(abs(PP_H1 - py_H1), abs(PP_H3 - py_H3), abs(PP_H4 - py_H4))]
cat("\n== coloc.abf per cell type (py_ = Python re-implementation)\n")
print(cmp[order(-PP_H4), .(cell_type, scfm_active, p_eqtl_lead = signif(p_eqtl_lead, 2),
                           H1 = round(PP_H1, 3), H3 = round(PP_H3, 3), H4 = round(PP_H4, 3),
                           py_H4 = round(py_H4, 3), max_abs_diff = signif(max_abs_diff, 2),
                           lead_snp_pp = round(lead_snp_pp, 3), top_is_lead = top_snp_pp == LEAD)])
