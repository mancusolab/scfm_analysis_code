# PTPN2 locus: psoriasis GWAS on top, then ENCODE ATAC-seq coverage tracks
# (fold change over control) for resting and stimulated CD4 T, CD8 T, NK and
# naive B cells, and a gene track.
#
# Tracks come from data/encode_atac/*.tsv (fetch_encode_atac_region.sh). They
# are GRCh38 signal shifted by -1 bp onto the GRCh37 axis used everywhere else.
# The two tracks of a cell type (resting, stimulated) share one y-axis, capped
# at the pair's 99.9th percentile in the window; the cap is the only tick.
# Resting tracks are drawn pale, stimulated tracks in full colour.
#
# Grey dashed line + red diamond: scFM lead variant rs559406.
#
# Args (optional): window_lo_bp window_hi_bp out_png   (GRCh37)
# Also writes output/ptpn2_atac_encode_point_query.tsv (independent of the window).

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
DIR  <- file.path(ROOT, "real_data/10_case_studies/PTPN2")
GINFO <- "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/gene_info_grch37_genecode_with_strand.tsv"
ENSG <- "ENSG00000175354"
TOP_POS <- 12857002

window_lo <- if (length(args) >= 1) as.numeric(args[1]) else 12820000
window_hi <- if (length(args) >= 2) as.numeric(args[2]) else 12900000
OUT_PNG   <- if (length(args) >= 3) args[3] else
  file.path(DIR, "output/ptpn2_atac_encode_tracks.png")

ct_colors <- c(T4 = "#8B4789", T8 = "#4682B4", NK = "#228B22", BIN = "#FFA500")
man <- read.delim(file.path(DIR, "data/encode_atac/manifest.tsv"), stringsAsFactors = FALSE)
man <- man[order(match(man$cell_type, names(ct_colors)), match(man$state, c("resting", "stimulated"))), ]
tracks <- lapply(setNames(man$label, man$label), function(l)
  read.delim(file.path(DIR, "data/encode_atac", paste0(l, ".tsv"))))

# ---- point query (GRCh37 coordinates) ----
wmean <- function(d, s, e) {
  k <- d$end_b37 >= s & d$start_b37 <= e
  if (!any(k)) return(0)
  w <- pmin(d$end_b37[k], e) - pmax(d$start_b37[k], s) + 1
  sum(d$score[k] * w) / (e - s + 1)          # bases without an interval count as 0
}
# Windows: the SNP itself; the peak cluster beside it (the Calderon 2019 peak
# interval); the PTPN2 promoter peak as it appears in these tracks.
sites <- list(rs559406_250bp = c(TOP_POS - 250, TOP_POS + 250),
              peak_beside_snp = c(12857024, 12858479),
              promoter_peak = c(12883700, 12884800))
pq <- do.call(rbind, lapply(seq_len(nrow(man)), function(i) {
  d <- tracks[[man$label[i]]]
  bg <- wmean(d, 12650000, 13050000)
  do.call(rbind, lapply(names(sites), function(nm) {
    v <- wmean(d, sites[[nm]][1], sites[[nm]][2])
    data.frame(cell_type = man$cell_type[i], state = man$state[i], site = nm,
               mean_signal = v, background_12650_13050kb = bg, fold_over_background = v / bg)
  }))
}))
write.table(pq, file.path(DIR, "output/ptpn2_atac_encode_point_query.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
w <- reshape(pq[, c("cell_type", "state", "site", "fold_over_background")],
             idvar = c("cell_type", "state"), timevar = "site", direction = "wide")
names(w) <- sub("fold_over_background\\.", "", names(w))
cat("fold over background\n"); print(format(w, digits = 2), row.names = FALSE)

# Summit of the signal within 2 kb of the SNP, and the signal at the SNP base
sm <- do.call(rbind, lapply(seq_len(nrow(man)), function(i) {
  d <- tracks[[man$label[i]]]
  k <- d[d$end_b37 >= TOP_POS - 2000 & d$start_b37 <= TOP_POS + 2000, ]
  j <- which.max(k$score)
  at <- d$score[d$start_b37 <= TOP_POS & d$end_b37 >= TOP_POS]
  data.frame(cell_type = man$cell_type[i], state = man$state[i],
             summit_b37 = round((k$start_b37[j] + k$end_b37[j]) / 2),
             summit_minus_snp_bp = round((k$start_b37[j] + k$end_b37[j]) / 2) - TOP_POS,
             summit_signal = k$score[j], signal_at_snp = if (length(at)) at[1] else 0)
}))
write.table(sm, file.path(DIR, "output/ptpn2_atac_encode_summit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nsummit within 2 kb of rs559406\n"); print(format(sm, digits = 3), row.names = FALSE)

# ---- shared x ----
xlim_lo <- window_lo / 1e6; xlim_hi <- window_hi / 1e6
xrange  <- xlim_hi - xlim_lo
x_scale <- scale_x_continuous(limits = c(xlim_lo, xlim_hi),
                              expand = expansion(mult = c(0.005, 0.005)))
vline <- geom_vline(xintercept = TOP_POS / 1e6, linetype = "dashed",
                    color = "grey45", linewidth = 0.4)
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

# ---- GWAS ----
gwas <- read.delim(file.path(DIR, "output/dand2025_gwas_plot.tsv"), stringsAsFactors = FALSE)
gwas <- gwas[gwas$pos >= window_lo & gwas$pos <= window_hi & gwas$p > 0, ]
gwas$neglog10p <- -log10(gwas$p)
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
  theme(plot.margin = margin(t = 8, r = 12, b = 4, l = 12))

# ---- ATAC tracks ----
clip <- function(d) {
  d <- d[d$end_b37 >= window_lo & d$start_b37 <= window_hi, ]
  d$x1 <- pmax(d$start_b37, window_lo) / 1e6
  d$x2 <- pmin(d$end_b37 + 1, window_hi) / 1e6
  d
}
win <- lapply(tracks, clip)
caps <- sapply(names(ct_colors), function(ct) {
  ls <- man$label[man$cell_type == ct]
  max(sapply(ls, function(l) as.numeric(quantile(win[[l]]$score, 0.999))))
})
make_track <- function(i) {
  l <- man$label[i]; ct <- man$cell_type[i]; st <- man$state[i]
  d <- win[[l]]; cap <- caps[[ct]]
  ggplot(d) +
    geom_rect(aes(xmin = x1, xmax = x2, ymin = 0, ymax = pmin(score, cap)),
              fill = ct_colors[[ct]], color = NA, alpha = if (st == "resting") 0.45 else 1) +
    vline +
    annotate("text", x = xlim_hi, y = cap * 0.78, label = paste(ct, st), hjust = 1.03,
             fontface = "bold", size = 3.1, color = ct_colors[[ct]]) +
    x_scale +
    scale_y_continuous(limits = c(0, cap), expand = c(0, 0), breaks = cap,
                       labels = if (cap >= 10) sprintf("%.0f", cap) else sprintf("%.1f", cap)) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 9) + no_x +
    theme(axis.line.x = element_blank(),
          axis.line.y = element_line(color = "grey60", linewidth = 0.3),
          axis.ticks.y = element_line(color = "grey60", linewidth = 0.3),
          axis.text.y = element_text(size = 7, color = "grey30"),
          plot.margin = margin(t = if (st == "resting") 6 else 1, r = 12, b = 1, l = 12))
}
atac <- lapply(seq_len(nrow(man)), make_track)
atac[[1]] <- atac[[1]] +
  annotate("text", x = xlim_lo, y = caps[[man$cell_type[1]]] * 0.95,
           label = "ATAC-seq, fold change over control", hjust = -0.03, vjust = 1,
           size = 3.0, fontface = "bold", color = "grey20")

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
  annotate("point", x = leg_x, y = y_top + 0.45, shape = 23, size = 2.4,
           fill = "#FF6B6B", color = "black", stroke = 0.5) +
  annotate("text", x = leg_x + xrange * 0.012, y = y_top + 0.45,
           label = "scFM lead variant (rs559406)", hjust = 0, size = 2.9, color = "grey25") +
  scale_fill_manual(values = c(`TRUE` = "#FF6B6B", `FALSE` = "grey85"), guide = "none") +
  x_scale +
  scale_y_continuous(limits = c(0, y_top + 0.7)) +
  labs(x = "Position on chromosome 18 (Mb)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        plot.margin = margin(t = 0, r = 12, b = 8, l = 12))

n_tr <- length(atac)
combined <- plot_grid(plotlist = c(list(panel_gwas), atac, list(panel_genes)), ncol = 1,
                      rel_heights = c(2.0, rep(1, n_tr), 2.6), align = "v", axis = "lr")
final <- ggdraw() + draw_plot(combined) +
  theme(plot.background = element_rect(fill = "white", color = NA))
ggsave(OUT_PNG, final, width = 14, height = 1.6 + n_tr * 0.72 + 2.4, dpi = 300, bg = "white")
cat("Wrote", OUT_PNG, "\n")
