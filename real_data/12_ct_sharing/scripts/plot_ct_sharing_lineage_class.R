# Figure 5 C -- effect sharing by lineage relationship of the two cell types,
# proximal against distal effects (classic axes of ref/Figure5_ref.png).
#
# The 36 cell-type pairs of the Figure 5 matrices are split by the a-priori
# lineage cladogram of panel A (plot_ct_sharing_tss_delta.R):
#   within sublineage                   : T4-T8 (T cells), Plasma-BMem,
#                                         Plasma-BIN, BMem-BIN (B cells),
#                                         MonoC-MonoNC (monocytes); 5 pairs
#   within lineage, between sublineages : both lymphoid or both myeloid, not
#                                         in one sublineage; 11 + 2 = 13 pairs
#   between lineages                    : one lymphoid, one myeloid; 18 pairs
#
# One panel. x: the two distance strata, proximal (distance to TSS < 10 kb) to
# distal (> 50 kb). y: pairwise effect sharing. One colour per class; the point
# is the mean over the pairs of the class, the small dots are the pairs, the
# line joins the two class means.
#
# Test (stats TSV): the pairs are not independent (nine cell types), so each
# class mean is compared with the between-lineage mean under N_PERM random
# assignments of the nine cell types to the leaves of the cladogram.
# p = share of assignments at least as extreme as the observed difference, in
# the observed direction (one-sided). The rows of drop_far_minus_close test the
# panel: does the proximal-to-distal drop differ from that between lineages.
#
# Layout: the panel fills the right end of the top row of Figure 5, beside the
# cladogram (A) and the "All effects" matrix (B) of
# plot_ct_sharing_tss_delta.R --row=top --compact --lineage-panel. Its size is
# what that file leaves of the 17.4 cm page (about 6.7 x 8.1 cm). The x axis
# line is level with the bottom edge of the matrix; the legend sits in the top
# right corner, above the plotting area.
#
# Input : <outdir>/ct_sharing_tss_vs_all_short_long.tsv
#         <outdir>/ct_sharing_tss_vs_all_short_row_top_compact_lp.png  (size only)
# Output: <outdir>/ct_sharing_lineage_class.png        (600 dpi)
#         <outdir>/ct_sharing_lineage_class_long.tsv   (pair, class, values)
#         <outdir>/ct_sharing_lineage_class_stats.tsv
#
# Usage: Rscript plot_ct_sharing_lineage_class.R [outdir]

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

STAGE  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/12_ct_sharing"
args   <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args)) args[1] else file.path(STAGE, "output", "stratified_10k50k")
STEM   <- file.path(OUTDIR, "ct_sharing_lineage_class")

CTS     <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC")
LINEAGE    <- setNames(rep(c("lymphoid", "myeloid"), c(6, 3)), CTS)
SUBLINEAGE <- setNames(c("T", "T", "NK", "B", "B", "B", "Mono", "Mono", "DC"), CTS)
CLASSES <- c("Within sublineage", "Within lineage,\nbetween sublineages", "Between lineages")
# Dark to light with relatedness; not a method colour and not a sharing-class colour.
CLASS_COL <- setNames(c("#4B2E83", "#A38FCB", "#6E6E6E"), CLASSES)
N_PERM <- 20000
STRATA  <- c(r_close = "< 10 kb", r_far = "> 50 kb")

d <- read.delim(paste0(OUTDIR, "/ct_sharing_tss_vs_all_short_long.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(d) == 36, setequal(c(d$ct_i, d$ct_j), CTS))
d$drop_far_minus_close <- d$r_far - d$r_close

# Class of every pair when cell type `leaf[k]` sits on leaf k of the cladogram.
pair_class <- function(leaf = CTS) {
  i <- match(d$ct_i, leaf); j <- match(d$ct_j, leaf)
  ifelse(SUBLINEAGE[i] == SUBLINEAGE[j], 1L, ifelse(LINEAGE[i] == LINEAGE[j], 2L, 3L))
}
d$class <- factor(CLASSES[pair_class()], levels = CLASSES)
stopifnot(identical(as.integer(table(d$class)), c(5L, 13L, 18L)))

# ------------------------------------------------------------------- stats
METRICS <- c("r_all", "r_close", "r_far", "drop_far_minus_close",
             "delta_close_minus_all", "delta_far_minus_all")
set.seed(1)
perm_class <- replicate(N_PERM, pair_class(sample(CTS)))        # 36 x N_PERM
obs_class  <- pair_class()
stats <- do.call(rbind, lapply(METRICS, function(m) do.call(rbind, lapply(1:2, function(k) {
  gap  <- function(cl) mean(d[[m]][cl == k]) - mean(d[[m]][cl == 3L])
  obs  <- gap(obs_class)
  null <- apply(perm_class, 2, gap)
  p    <- if (obs >= 0) mean(null >= obs - 1e-12) else mean(null <= obs + 1e-12)
  data.frame(metric = m, class = sub("\n", " ", CLASSES[k]), n_pairs = sum(obs_class == k),
             mean_class = mean(d[[m]][obs_class == k]), mean_between = mean(d[[m]][obs_class == 3L]),
             class_minus_between = obs, n_perm = N_PERM, p_perm_one_sided = p)
}))))
write.table(format(stats, digits = 4), paste0(STEM, "_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
out_long <- d[, c("ct_i", "ct_j", "class", METRICS)]
out_long$class <- sub("\n", " ", out_long$class)
write.table(out_long, paste0(STEM, "_long.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(stats)

# -------------------------------------------------------------------- plot
s <- do.call(rbind, lapply(names(STRATA), function(m) do.call(rbind, lapply(CLASSES, function(cl) {
  v <- d[[m]][d$class == cl]
  h <- qt(0.975, length(v) - 1) * sd(v) / sqrt(length(v))
  data.frame(stratum = STRATA[[m]], class = cl, mean = mean(v), lo = mean(v) - h, hi = mean(v) + h)
}))))
s$stratum <- factor(s$stratum, levels = STRATA)
s$class   <- factor(s$class, levels = CLASSES)
print(s)

# Text sizes of Figure 5 --compact: labels 7 pt, letter 11 pt bold.
pairs_long <- do.call(rbind, lapply(names(STRATA), function(m)
  data.frame(stratum = STRATA[[m]], class = d$class, value = d[[m]])))
pairs_long$stratum <- factor(pairs_long$stratum, levels = STRATA)
YLIM <- c(floor(min(pairs_long$value) * 10) / 10, 1.0)
set.seed(1)
dodge <- position_dodge(width = 0.55)
p <- ggplot(s, aes(x = stratum, y = mean, colour = class, group = class)) +
  geom_point(data = pairs_long, aes(y = value), size = 1.1, alpha = 0.6, stroke = 0,
             position = position_jitterdodge(jitter.width = 0.22, jitter.height = 0, dodge.width = 0.55),
             show.legend = FALSE) +
  geom_line(position = dodge, linewidth = 0.45) +
  geom_point(position = dodge, size = 1.9) +
  scale_colour_manual(values = CLASS_COL, labels = function(x) sub("\n", " ", x), name = NULL) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  scale_y_continuous(limits = YLIM, breaks = seq(YLIM[1], 1.0, 0.1)) +
  labs(x = "Distance to TSS", y = "Fine-mapped effect sharing") +
  theme_classic(base_size = 7) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size = 7), legend.key.height = unit(0.4, "cm"), legend.key.width = unit(0.5, "cm"), legend.text.align = 0,
        legend.position = "right", legend.direction = "vertical",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(4, 5, 2, 2))

set_null_device("png")
# Page width and row height in pixels at 600 dpi, from the file this panel sits beside.
con <- file(paste0(OUTDIR, "/ct_sharing_tss_vs_all_short_row_top_compact_lp.png"), "rb")
invisible(readBin(con, "raw", 16)); top_px <- readBin(con, "integer", 2, size = 4, endian = "big"); close(con)
PAGE_PX <- round(17.4 / 2.54 * 600)
W_CM <- (PAGE_PX - top_px[1]) / 600 * 2.54; H_CM <- top_px[2] / 600 * 2.54
AXIS_CM <- 1.0 + 1.2                       # bottom edge of the matrix above the bottom of its file (column labels, key row)
leg <- get_legend(p)
leg_w <- grid::convertWidth(sum(leg$widths), "cm", valueOnly = TRUE)
leg_h <- grid::convertHeight(sum(leg$heights), "cm", valueOnly = TRUE)
g <- ggplotGrob(p + theme(legend.position = "none"))
panel_b <- g$layout$b[g$layout$name == "panel"]
below_cm <- sum(grid::convertHeight(g$heights[(panel_b + 1):length(g$heights)], "cm", valueOnly = TRUE))
plot_y   <- AXIS_CM - below_cm             # so the axis line lands on AXIS_CM
plot_top <- H_CM - 0.05 - leg_h - 0.1      # the legend takes the top right corner
stopifnot(plot_y >= 0, leg_w <= W_CM - 0.5)
fig <- ggdraw() +
  draw_grob(g, x = 0.05 / W_CM, y = plot_y / H_CM, width = 1 - 0.05 / W_CM, height = (plot_top - plot_y) / H_CM) +
  draw_grob(leg, x = 1 - (leg_w + 0.05) / W_CM, y = 1 - (leg_h + 0.05) / H_CM,
            width = leg_w / W_CM, height = leg_h / H_CM) +
  draw_label("C", x = 0.03 / W_CM, y = 1 - 0.24 / H_CM, hjust = 0, vjust = 0.5, size = 11, fontface = "bold")
# exact pixel size, so the file tiles with its neighbour
ggsave(paste0(STEM, ".png"), fig, width = PAGE_PX - top_px[1], height = top_px[2], units = "px", dpi = 600, bg = "white")
cat("wrote", paste0(STEM, ".png"), "\n")
