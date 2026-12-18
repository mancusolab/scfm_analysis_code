# PTPN2 locus: H3K27ac tracks per cell type over a gene track, plus a point
# query of the signal at the scFM lead variant rs559406.
#
# bigWigs are the hg19 files in 10_case_studies/data/h3k27ac (see its README):
#   T4, T8, NK, MonoC  ENCODE fold change over control
#   MonoNC, DC         ChIP-Atlas MACS2 signal, different scale
# There is no B-cell or plasma-cell H3K27ac track.
#
# Grey dashed line + red diamond: scFM lead variant rs559406.
#
# Args (optional): window_lo_bp window_hi_bp out_png
# Also writes output/ptpn2_h3k27ac_point_query.tsv (independent of the window).

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggrepel)
  library(rtracklayer)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
IRF7 <- file.path(ROOT, "real_data/10_case_studies/PTPN2")  # case-study folder
DATA_DIR <- file.path(ROOT, "real_data/10_case_studies/data/h3k27ac")
GINFO <- "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/gene_info_grch37_genecode_with_strand.tsv"
ENSG <- "ENSG00000175354"

window_lo <- if (length(args) >= 1) as.numeric(args[1]) else 12650000
window_hi <- if (length(args) >= 2) as.numeric(args[2]) else 13050000
OUT_PNG   <- if (length(args) >= 3) args[3] else
  file.path(IRF7, "output/ptpn2_h3k27ac_tracks.png")

TOP_POS <- 12857002
ct_colors <- c(T4="#8B4789", T8="#4682B4", NK="#228B22",
               MonoC="#FF8C00", MonoNC="#CD853F", DC="#DC143C")
bigwigs <- c(T4 = "CD4T.bw", T8 = "CD8T.bw", NK = "NK.bw",
             MonoC = "Monocyte.bw", MonoNC = "MonoNC.bw", DC = "DC.bw")
CTS <- names(bigwigs)

# ---- point query ----
sites <- c(rs559406_scFM_lead = 12857002, PTPN2_gene_start_annotation = 12929642)
sig <- function(path, s, e) {
  x <- import.bw(path, which = GRanges("chr18", IRanges(s, e)))
  if (length(x) == 0) return(NA_real_)
  weighted.mean(x$score, width(x))
}
pq <- do.call(rbind, lapply(CTS, function(ct) {
  p  <- file.path(DATA_DIR, bigwigs[[ct]])
  bg <- sig(p, 12650000, 13050000)
  do.call(rbind, lapply(names(sites), function(nm) {
    pos <- sites[[nm]]
    w500 <- sig(p, pos - 500, pos + 500)
    data.frame(cell_type = ct, site = nm, pos = pos,
               signal_500bp = w500, signal_2kb = sig(p, pos - 2000, pos + 2000),
               background_12650_13050kb = bg, fold_500bp_over_background = w500 / bg)
  }))
}))
write.table(pq, file.path(IRF7, "output/ptpn2_h3k27ac_point_query.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(reshape(pq[, c("cell_type", "site", "fold_500bp_over_background")],
              idvar = "site", timevar = "cell_type", direction = "wide"),
      digits = 2, row.names = FALSE)

# ---- tracks ----
bw_data <- lapply(setNames(CTS, CTS), function(ct) {
  bw <- import.bw(file.path(DATA_DIR, bigwigs[[ct]]),
                  which = GRanges("chr18", IRanges(window_lo, window_hi)))
  data.frame(start = pmax(start(bw), window_lo), end = pmin(end(bw), window_hi),
             score = bw$score)
})
y_caps <- sapply(bw_data, function(d) as.numeric(quantile(d$score, 0.995, na.rm = TRUE)))

xlim_lo <- window_lo / 1e6; xlim_hi <- window_hi / 1e6
xrange  <- xlim_hi - xlim_lo
x_scale <- scale_x_continuous(limits = c(xlim_lo, xlim_hi),
                              expand = expansion(mult = c(0.005, 0.005)))
vlines <- list(
  geom_vline(xintercept = TOP_POS / 1e6, linetype = "dashed", color = "grey45",
             linewidth = 0.4))

make_track <- function(ct) {
  df <- bw_data[[ct]]; y_cap <- y_caps[[ct]]
  ggplot(df) +
    geom_rect(aes(xmin = start / 1e6, xmax = end / 1e6, ymin = 0,
                  ymax = pmin(score, y_cap)), fill = ct_colors[ct], color = NA) +
    vlines +
    annotate("text", x = xlim_hi, y = y_cap * 0.78, label = ct, hjust = 1.05,
             fontface = "bold", size = 3.4, color = ct_colors[ct]) +
    x_scale +
    scale_y_continuous(limits = c(0, y_cap), expand = c(0, 0), breaks = y_cap,
                       labels = if (y_cap >= 10) sprintf("%.0f", y_cap) else sprintf("%.1f", y_cap)) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
          axis.line.y = element_line(color = "grey60", linewidth = 0.3),
          axis.ticks.y = element_line(color = "grey60", linewidth = 0.3),
          axis.text.y = element_text(size = 7, color = "grey30"),
          plot.margin = margin(t = 4, r = 12, b = 4, l = 12))
}
tracks <- lapply(CTS, make_track)
tracks[[1]] <- tracks[[1]] +
  annotate("text", x = xlim_lo, y = y_caps[[1]] * 0.95, label = "H3K27ac",
           hjust = -0.1, vjust = 1, size = 3.0, fontface = "bold", color = "grey20")

# ---- gene track ----
gi <- read.delim(GINFO, header = FALSE, stringsAsFactors = FALSE,
                 col.names = c("ensg","chrom","symbol","cis_lo","cis_hi",
                               "strand","tss_lo","tss_hi"))
gi <- gi[gi$chrom == "18" & gi$tss_hi >= window_lo & gi$tss_lo <= window_hi, ]
non_coding_pat <- "(^(RP11-|AC[0-9]|AL[0-9]|CTD-|LINC|RNU|MIR|SNOR|VTRNA|HCG[0-9]|Y_RNA))|(P[0-9]+$)|(-AS[0-9]+$)"
gi$is_egene <- gi$ensg == ENSG
gi <- gi[!grepl(non_coding_pat, gi$symbol) | gi$is_egene, ]
gi$x1 <- pmax(gi$tss_lo, window_lo) / 1e6
gi$x2 <- pmin(gi$tss_hi, window_hi) / 1e6
gi <- gi[order(gi$tss_lo), ]
rows <- numeric(0); gi$row <- NA_integer_
for (i in seq_len(nrow(gi))) {
  placed <- FALSE
  for (r in seq_along(rows)) if (gi$x1[i] >= rows[r] + 0.04 * xrange) {
    gi$row[i] <- r; rows[r] <- gi$x2[i]; placed <- TRUE; break
  }
  if (!placed) { rows[length(rows) + 1] <- gi$x2[i]; gi$row[i] <- length(rows) }
}
gi$y <- gi$row * 0.7
y_top <- max(gi$y) + 0.45
# legend: one row above the genes, clear of every gene label
leg_x <- xlim_lo + xrange * 0.02
leg_y <- y_top + 0.45
panel_genes <- ggplot() +
  vlines +
  geom_rect(data = gi, aes(xmin = x1, xmax = x2, ymin = y - 0.13, ymax = y + 0.13,
                           fill = is_egene), color = "black", linewidth = 0.25) +
  geom_segment(data = gi, aes(x = ifelse(strand == "+", x1, x2),
                              xend = ifelse(strand == "+", x2, x1), y = y, yend = y),
               arrow = arrow(length = unit(0.06, "inches"), type = "closed"),
               color = "white", linewidth = 0.4) +
  geom_text_repel(data = gi, aes(x = (x1 + x2) / 2, y = y, label = symbol,
                                 fontface = ifelse(is_egene, "bold", "plain")),
                  size = 3.0, box.padding = 0.45, point.padding = 0.1,
                  max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.6,
                  seed = 42, force = 1.6, min.segment.length = 0) +
  annotate("point", x = TOP_POS / 1e6, y = 0.3, shape = 23, size = 2.6,
           fill = "#FF6B6B", color = "black", stroke = 0.5) +
  annotate("point", x = leg_x, y = leg_y, shape = 23, size = 2.4,
           fill = "#FF6B6B", color = "black", stroke = 0.5) +
  annotate("text", x = leg_x + xrange * 0.012, y = leg_y,
           label = "scFM lead variant (rs559406)", hjust = 0, size = 2.9, color = "grey25") +
  scale_fill_manual(values = c(`TRUE` = "#FF6B6B", `FALSE` = "grey85"), guide = "none") +
  x_scale +
  scale_y_continuous(limits = c(0, y_top + 0.7)) +
  labs(x = "Position on chromosome 18 (Mb)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        plot.margin = margin(t = 0, r = 12, b = 8, l = 12))

combined <- plot_grid(plotlist = c(tracks, list(panel_genes)), ncol = 1,
                      rel_heights = c(rep(1, length(CTS)), 3.2),
                      align = "v", axis = "lr")
final <- ggdraw() + draw_plot(combined) +
  theme(plot.background = element_rect(fill = "white", color = NA))
ggsave(OUT_PNG, final, width = 14, height = 0.75 * length(CTS) + 3.0, dpi = 300, bg = "white")
cat("Wrote", OUT_PNG, "\n")
