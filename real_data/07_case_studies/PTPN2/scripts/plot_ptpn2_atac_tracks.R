# PTPN2 locus: psoriasis GWAS on top, then chromatin accessibility from the
# Calderon 2019 immune ATAC atlas per cell type, resting and stimulated, and a
# gene track.
#
# The atlas is a peak-by-sample count matrix, not a signal track, so each
# called peak is drawn as a bar spanning the peak, with height = mean CPM.
#   filled bar     stimulated cells
#   black outline  resting cells
# All ATAC panels share one y-axis. Dendritic cells have no stimulated samples.
#
# Grey dashed line + red diamond: scFM lead variant rs559406.
#
# Inputs: output/ptpn2_calderon_atac_peaks_50kb.tsv (query_calderon_atac_ptpn2.py),
#         output/dand2025_gwas_plot.tsv (coloc_dand2025.py)
# Args (optional): window_lo_bp window_hi_bp out_png   (window must stay within
#   50 kb of the SNP, the range of the peak table)

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
DIR  <- file.path(ROOT, "real_data/07_case_studies/PTPN2")
GINFO <- "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/gene_info_grch37_genecode_with_strand.tsv"
ENSG <- "ENSG00000175354"
TOP_POS <- 12857002

window_lo <- if (length(args) >= 1) as.numeric(args[1]) else 12820000
window_hi <- if (length(args) >= 2) as.numeric(args[2]) else 12900000
OUT_PNG   <- if (length(args) >= 3) args[3] else
  file.path(DIR, "output/ptpn2_atac_tracks.png")
stopifnot(window_lo >= TOP_POS - 50000, window_hi <= TOP_POS + 50000)

# Atlas cell-type groups -> short codes and colours used elsewhere in the project
ct_map <- c("CD4 T" = "T4", "CD8 T" = "T8", "NK" = "NK", "naive B" = "BIN",
            "B (other)" = "B other", "monocyte" = "Mono", "DC" = "DC")
ct_colors <- c(T4 = "#8B4789", T8 = "#4682B4", NK = "#228B22", BIN = "#FFA500",
               "B other" = "#D4A800", Mono = "#FF8C00", DC = "#DC143C")

pk <- read.delim(file.path(DIR, "output/ptpn2_calderon_atac_peaks_50kb.tsv"),
                 stringsAsFactors = FALSE)
pk <- pk[pk$end >= window_lo & pk$start <= window_hi, ]
pk$ct <- factor(ct_map[pk$cell_type], levels = unname(ct_map))
pk$x1 <- pmax(pk$start, window_lo) / 1e6
pk$x2 <- pmin(pk$end, window_hi) / 1e6
# very narrow peaks would vanish at this scale: give every bar a minimum width
min_w <- (window_hi - window_lo) / 1e6 * 0.004
mid <- (pk$x1 + pk$x2) / 2
half <- pmax((pk$x2 - pk$x1) / 2, min_w / 2)
pk$x1 <- pmax(mid - half, window_lo / 1e6); pk$x2 <- pmin(mid + half, window_hi / 1e6)

gwas <- read.delim(file.path(DIR, "output/dand2025_gwas_plot.tsv"), stringsAsFactors = FALSE)
gwas <- gwas[gwas$pos >= window_lo & gwas$pos <= window_hi & gwas$p > 0, ]
gwas$neglog10p <- -log10(gwas$p)

xlim_lo <- window_lo / 1e6; xlim_hi <- window_hi / 1e6
xrange  <- xlim_hi - xlim_lo
x_scale <- scale_x_continuous(limits = c(xlim_lo, xlim_hi),
                              expand = expansion(mult = c(0.005, 0.005)))
vline <- geom_vline(xintercept = TOP_POS / 1e6, linetype = "dashed",
                    color = "grey45", linewidth = 0.4)
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

# ---- GWAS ----
panel_gwas <- ggplot(gwas, aes(x = pos / 1e6, y = neglog10p)) +
  vline +
  annotate("segment", x = xlim_lo, xend = xlim_hi, y = -log10(5e-8), yend = -log10(5e-8),
           linetype = "dashed", color = "#B22222", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.7, color = "grey25") +
  annotate("label", x = xlim_lo, y = -log10(5e-8) + 2.2, label = "italic(p) == 5 %*% 10^-8",
           parse = TRUE, hjust = 0, size = 2.7, color = "#B22222", fill = "white",
           label.size = 0, label.padding = unit(0.1, "lines")) +
  geom_point(data = gwas[gwas$pos == TOP_POS, ], shape = 23, size = 2.4,
             fill = "#FF6B6B", color = "black", stroke = 0.5) +
  annotate("text", x = xlim_hi, y = max(gwas$neglog10p) * 1.05, label = "Psoriasis GWAS",
           hjust = 1.02, fontface = "bold", size = 3.2, color = "grey15") +
  x_scale +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
  labs(x = NULL, y = expression(-log[10]~italic(p))) +
  theme_classic(base_size = 10) + no_x +
  theme(plot.margin = margin(t = 8, r = 12, b = 2, l = 12))

# ---- ATAC ----
y_max <- max(c(pk$cpm_resting, pk$cpm_stimulated), na.rm = TRUE)
lab_df <- data.frame(ct = factor(levels(pk$ct), levels = levels(pk$ct)),
                     x = xlim_hi, y = y_max * 0.82)
panel_atac <- ggplot(pk) +
  vline +
  geom_rect(data = pk[!is.na(pk$cpm_stimulated), ],
            aes(xmin = x1, xmax = x2, ymin = 0, ymax = cpm_stimulated, fill = ct),
            color = NA, alpha = 0.85) +
  geom_rect(aes(xmin = x1, xmax = x2, ymin = 0, ymax = cpm_resting),
            fill = NA, color = "black", linewidth = 0.3) +
  geom_text(data = lab_df, aes(x = x, y = y, label = ct), color = ct_colors[levels(pk$ct)],
            hjust = 1.05, fontface = "bold", size = 3.2) +
  facet_wrap(~ ct, ncol = 1) +
  scale_fill_manual(values = ct_colors, guide = "none") +
  x_scale +
  scale_y_continuous(limits = c(0, y_max * 1.05), expand = c(0, 0),
                     breaks = pretty(c(0, y_max), n = 3)) +
  labs(x = NULL, y = "Chromatin accessibility (ATAC-seq counts per million)") +
  theme_classic(base_size = 10) + no_x +
  theme(strip.background = element_blank(), strip.text = element_blank(),
        panel.spacing.y = unit(0.35, "lines"),
        plot.margin = margin(t = 2, r = 12, b = 0, l = 12))

# ---- gene track ----
gi <- read.delim(GINFO, header = FALSE, stringsAsFactors = FALSE,
                 col.names = c("ensg","chrom","symbol","cis_lo","cis_hi",
                               "strand","tss_lo","tss_hi"))
gi <- gi[gi$chrom == "18" & gi$tss_hi >= window_lo & gi$tss_lo <= window_hi, ]
gi$is_egene <- gi$ensg == ENSG
gi$x1 <- pmax(gi$tss_lo, window_lo) / 1e6
gi$x2 <- pmin(gi$tss_hi, window_hi) / 1e6
gi$y <- seq_len(nrow(gi)) * 0.7
y_top <- max(gi$y) + 0.45
leg_x <- xlim_lo + xrange * 0.02
leg_y <- y_top + 0.45
key_w <- xrange * 0.012
panel_genes <- ggplot() +
  vline +
  geom_rect(data = gi, aes(xmin = x1, xmax = x2, ymin = y - 0.13, ymax = y + 0.13,
                           fill = is_egene), color = "black", linewidth = 0.25) +
  geom_segment(data = gi, aes(x = ifelse(strand == "+", x1, x2),
                              xend = ifelse(strand == "+", x2, x1), y = y, yend = y),
               arrow = arrow(length = unit(0.06, "inches"), type = "closed"),
               color = "white", linewidth = 0.4) +
  geom_text(data = gi, aes(x = (x1 + x2) / 2 + xrange * 0.1, y = y + 0.32, label = symbol,
                           fontface = ifelse(is_egene, "bold", "plain")), size = 3.0) +
  annotate("point", x = TOP_POS / 1e6, y = 0.3, shape = 23, size = 2.6,
           fill = "#FF6B6B", color = "black", stroke = 0.5) +
  # legend, one row above the genes
  annotate("point", x = leg_x, y = leg_y, shape = 23, size = 2.4,
           fill = "#FF6B6B", color = "black", stroke = 0.5) +
  annotate("text", x = leg_x + xrange * 0.012, y = leg_y,
           label = "scFM lead variant (rs559406)", hjust = 0, size = 2.9, color = "grey25") +
  annotate("rect", xmin = leg_x + xrange * 0.27, xmax = leg_x + xrange * 0.27 + key_w,
           ymin = leg_y - 0.1, ymax = leg_y + 0.1, fill = "grey45", color = NA) +
  annotate("text", x = leg_x + xrange * 0.27 + key_w * 1.5, y = leg_y,
           label = "Stimulated cells", hjust = 0, size = 2.9, color = "grey25") +
  annotate("rect", xmin = leg_x + xrange * 0.60, xmax = leg_x + xrange * 0.60 + key_w,
           ymin = leg_y - 0.1, ymax = leg_y + 0.1, fill = NA, color = "black", linewidth = 0.3) +
  annotate("text", x = leg_x + xrange * 0.60 + key_w * 1.5, y = leg_y,
           label = "Resting cells", hjust = 0, size = 2.9, color = "grey25") +
  scale_fill_manual(values = c(`TRUE` = "#FF6B6B", `FALSE` = "grey85"), guide = "none") +
  x_scale +
  scale_y_continuous(limits = c(0, y_top + 0.7)) +
  labs(x = "Position on chromosome 18 (Mb)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        plot.margin = margin(t = 0, r = 12, b = 8, l = 12))

n_ct <- nlevels(pk$ct)
combined <- plot_grid(panel_gwas, panel_atac, panel_genes, ncol = 1,
                      rel_heights = c(1.6, n_ct * 1.0, 2.4), align = "v", axis = "lr")
final <- ggdraw() + draw_plot(combined) +
  theme(plot.background = element_rect(fill = "white", color = NA))
ggsave(OUT_PNG, final, width = 14, height = 1.0 + (n_ct + 1.6) * 0.8 + 2.4, dpi = 300, bg = "white")
cat("Wrote", OUT_PNG, "\n")
