# Point queries of the Stage 07 chromatin bigWigs at the PTPN2 case-study SNP,
# over three assays: dnase (accessibility), h3k4me3 (promoter mark) and
# h3k27ac (active promoter / enhancer mark). hg19 throughout.
#
# Sites:
#   rs559406       chr18:12,857,002  scFM lead variant, PTPN2 intron
#   promoter_peak  chr18:12,884,337  strong H3K27ac peak in every cell type,
#                                    taken as the PTPN2 promoter (positive control)
#   intron_peak    chr18:12,840,000  H3K27ac peak 17 kb from the SNP
#
# Signal = width-weighted mean bigWig score in the window; bg = same over
# chr18:12.65-13.05 Mb; fold = (+-500 bp) / bg. Compare each track to its own bg.
# Also reports, per track, the strongest 200-bp bin within 5 kb of rs559406
# and its distance from the SNP.
#
# Output: PTPN2/output/ptpn2_chromatin_query.tsv (+ printed tables)
suppressPackageStartupMessages({ library(rtracklayer); library(GenomicRanges) })
ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/07_case_studies"
OUT  <- file.path(ROOT, "PTPN2/output/ptpn2_chromatin_query.tsv")
ASSAYS <- list(
  dnase   = c(T4="CD4T.bw", T8="CD8T.bw", NK="NK.bw", BIN="NaiveB.bw", Bcell="Bcell.bw", MonoC="Monocyte.bw"),
  h3k4me3 = c(T4="CD4T.bw", T8="CD8T.bw", NK="NK.bw", Bcell="Bcell.bw", MonoC="Monocyte.bw"),
  h3k27ac = c(T4="CD4T.bw", T8="CD8T.bw", NK="NK.bw", MonoC="Monocyte.bw", MonoNC="MonoNC.bw", DC="DC.bw"))
SNP <- 12857002
SITES <- c(rs559406 = SNP, promoter_peak = 12884337, intron_peak = 12840000)
CHR <- "chr18"; BG <- c(12650000, 13050000)
sig <- function(path, s, e) { x <- import.bw(path, which = GRanges(CHR, IRanges(s, e)))
  if (length(x) == 0) return(NA_real_); weighted.mean(x$score, width(x)) }
rows <- list(); near <- list()
for (assay in names(ASSAYS)) for (ct in names(ASSAYS[[assay]])) {
  p <- file.path(ROOT, "data", assay, ASSAYS[[assay]][[ct]])
  if (!file.exists(p)) { message("missing ", p); next }
  bg <- sig(p, BG[1], BG[2])
  for (nm in names(SITES)) { pos <- SITES[[nm]]; a <- sig(p, pos - 500, pos + 500)
    rows[[length(rows) + 1]] <- data.frame(assay = assay, cell_type = ct, site = nm, pos = pos,
      at_site = sig(p, pos, pos), win500 = a, win2kb = sig(p, pos - 2000, pos + 2000),
      bg_400kb = bg, fold = a / bg) }
  starts <- seq(SNP - 5000, SNP + 4800, by = 200)
  v <- vapply(starts, function(s) sig(p, s, s + 199), numeric(1))
  i <- which.max(v)
  near[[length(near) + 1]] <- data.frame(assay = assay, cell_type = ct,
    best_bin_start = starts[i], dist_from_snp_bp = starts[i] + 100 - SNP,
    best_bin_fold = v[i] / bg)
}
d <- do.call(rbind, rows)
write.table(format(d, digits = 3), OUT, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", OUT, "\n\nfold over background (+-500 bp)\n")
w <- reshape(d[, c("assay", "cell_type", "site", "fold")], idvar = c("assay", "cell_type"),
             timevar = "site", direction = "wide")
names(w) <- sub("fold\\.", "", names(w))
print(format(w, digits = 2), row.names = FALSE)
cat("\nstrongest 200-bp bin within 5 kb of rs559406\n")
print(format(do.call(rbind, near), digits = 2), row.names = FALSE)
