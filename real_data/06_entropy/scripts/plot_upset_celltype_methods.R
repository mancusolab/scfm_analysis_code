# Supplementary upset plots of cell-type membership for SuSiE and mvSuSiE.
# Same drawing as Figure 6B (plot_upset_celltype.R, ggplot2 + patchwork, top 30
# exclusive membership patterns), with the bars in each method's own colour.
# plot_upset_celltype.R is left untouched so the promoted Figure 6B cannot drift;
# keep the two upset blocks in step if the 6B style changes.
# Inputs (build_membership_susie_mvsusie.py):
#   output/membership_susie.tsv    one row per SuSiE signal (per-cell-type sets
#                                  merged when they share a SNP)
#   output/membership_mvsusie.tsv  one row per mvSuSiE credible set
#                                  (active = lfsr <= 0.01)
# Output:
#   output/upset_celltype_susie_mvsusie.png  A = SuSiE, B = mvSuSiE
#                                            (chronological method order),
#                                            17.4 x 19 cm @ 600 dpi.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
  library(patchwork)
})

V2_ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
ROOT    <- file.path(V2_ROOT, "real_data", "06_entropy")
OUT_PNG <- file.path(ROOT, "output", "upset_celltype_susie_mvsusie.png")
source(file.path(V2_ROOT, "sim", "_style", "method_palette.R"))

# Fixed CT order and palette: must match plot_upset_celltype.R
CT_ORDER <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN",
              "MonoC", "MonoNC", "DC")
ct_colors <- c(
  T4     = "#8B4789",
  T8     = "#4682B4",
  NK     = "#228B22",
  Plasma = "#98FB98",
  BMem   = "#FFD700",
  BIN    = "#FFA500",
  MonoC  = "#FF8C00",
  MonoNC = "#CD853F",
  DC     = "#DC143C"
)

N_INTERSECT <- 30
TITLE_PT <- 8; TICK_PT <- 7; NUM_PT <- 6.5

make_upset <- function(in_tsv, bar_fill, y_title, sets_title) {
  memb <- read.delim(in_tsv, stringsAsFactors = FALSE)
  upset_df <- memb[, paste0("m_", CT_ORDER)]
  colnames(upset_df) <- CT_ORDER
  cat(sprintf("Loaded %d units from %s (%d with no active cell type, dropped)\n",
              nrow(memb), in_tsv, sum(rowSums(upset_df) == 0)))

  set_sizes    <- colSums(upset_df)
  ordered_sets <- names(sort(set_sizes, decreasing = FALSE))
  sets_palette <- ct_colors[ordered_sets]

  combos <- plyr::count(upset_df[, ordered_sets])
  combos <- combos[rowSums(combos[, ordered_sets]) > 0, ]
  cat(sprintf("  %d distinct patterns; top %d cover %d of %d units\n",
              nrow(combos), N_INTERSECT,
              sum(head(sort(combos$freq, decreasing = TRUE), N_INTERSECT)),
              sum(combos$freq)))
  combos <- combos[order(combos$freq, decreasing = TRUE), ]
  combos <- head(combos, N_INTERSECT)
  combos$x <- seq_len(nrow(combos))

  x_lim <- c(0.4, nrow(combos) + 0.6)
  row_levels <- ordered_sets
  long <- do.call(rbind, lapply(ordered_sets, function(s)
    data.frame(x = combos$x, set = s, member = combos[[s]] == 1)))
  long$set <- factor(long$set, levels = row_levels)
  segs <- long %>% filter(member) %>% group_by(x) %>%
    summarise(ymin = min(as.integer(set)), ymax = max(as.integer(set)),
              .groups = "drop")
  stripes <- data.frame(y = seq_along(row_levels)) %>% filter(y %% 2 == 1)

  p_main <- ggplot(combos, aes(x = x, y = freq)) +
    geom_col(width = 0.6, fill = bar_fill) +
    geom_text(aes(label = freq), angle = 90, hjust = -0.15, vjust = 0.5,
              size = NUM_PT / .pt, colour = bar_fill) +
    scale_x_continuous(limits = x_lim, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
    labs(x = NULL, y = y_title) +
    theme_classic(base_size = TITLE_PT) +
    theme(axis.text.y = element_text(size = TICK_PT),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(2, 2, 0, 2))

  p_matrix <- ggplot(long, aes(x = x, y = as.integer(set))) +
    geom_rect(data = stripes, inherit.aes = FALSE,
              aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
              fill = "grey95") +
    geom_point(data = filter(long, !member), colour = "grey88", size = 1.3) +
    geom_segment(data = segs, inherit.aes = FALSE,
                 aes(x = x, xend = x, y = ymin, yend = ymax),
                 colour = "#404040", linewidth = 0.45) +
    geom_point(data = filter(long, member), colour = "#404040", size = 1.5) +
    scale_x_continuous(limits = x_lim, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(row_levels), labels = row_levels,
                       limits = c(0.5, length(row_levels) + 0.5),
                       expand = c(0, 0)) +
    theme_void(base_size = TITLE_PT) +
    theme(axis.text.y = element_text(size = TICK_PT, colour = "black",
                                     hjust = 0.5, margin = margin(r = 3, l = 3)),
          plot.margin = margin(0, 2, 2, 2))

  sets_df <- data.frame(set = factor(ordered_sets, levels = row_levels),
                        n = as.numeric(set_sizes[ordered_sets]))
  p_sets <- ggplot(sets_df, aes(x = n, y = as.integer(set), fill = set)) +
    geom_col(orientation = "y", width = 0.5) +
    scale_fill_manual(values = sets_palette, guide = "none") +
    scale_x_reverse(expand = expansion(mult = c(0.05, 0))) +
    scale_y_continuous(limits = c(0.5, length(row_levels) + 0.5),
                       expand = c(0, 0)) +
    labs(x = sets_title, y = NULL) +
    theme_classic(base_size = TITLE_PT) +
    theme(axis.text.x = element_text(size = TICK_PT),
          axis.line.y = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.margin = margin(0, 0, 2, 2))

  (plot_spacer() + p_main + p_sets + p_matrix) +
    plot_layout(ncol = 2, widths = c(0.21, 0.79), heights = c(0.60, 0.40))
}

p_susie <- make_upset(file.path(ROOT, "output", "membership_susie.tsv"),
                      method_colors[["susie"]],
                      "Number of SuSiE fine-mapped signals",
                      "Signals per cell type")
p_mvsusie <- make_upset(file.path(ROOT, "output", "membership_mvsusie.tsv"),
                        method_colors[["mv_susie"]],
                        "Number of mvSuSiE credible sets",
                        "Credible sets per cell type")

fig <- ggdraw() +
  draw_plot(p_susie,   x = 0, y = 0.5, width = 1, height = 0.5) +
  draw_plot(p_mvsusie, x = 0, y = 0,   width = 1, height = 0.5) +
  draw_label("A", x = 0.008, y = 0.995, hjust = 0, vjust = 1,
             fontface = "bold", size = 11) +
  draw_label("B", x = 0.008, y = 0.495, hjust = 0, vjust = 1,
             fontface = "bold", size = 11) +
  theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave(OUT_PNG, fig, width = 17.4, height = 19, units = "cm",
       dpi = 600, bg = "white")
cat("Wrote", OUT_PNG, "\n")
