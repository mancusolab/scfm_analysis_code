# Figure 6 — scFM cell-type sharing: sharing-class bar (A) + upset (B).
# Inputs:
#   output/effect_celltype_membership.tsv  one row per CS-pass effect
#                                          (m_<CT> for the 9 OneK1K CTs).
# Output:
#   output/ct_sharing_class_upset.png    one figure at 17.4 x 8.5 cm (Cell Press
#                                        full width, MASTER 9.2.2):
#                                        A = effects by sharing class,
#                                        B = upset of per-effect cell-type
#                                        membership (scFM only; top 30
#                                        exclusive patterns).
# Effects per cell type by method is Figure 4 D
# (06_method_comparison/scripts/plot_fig4_DE.R).
# Style: theme_classic, OneK1K CT palette, scFM #FF6B6B = upset main bar
# color (canonical method palette), no titles/subtitles/captions.
# Sharing-class colours (panel A): shared dusty pink #D89090, partial orange
# #F4A261, cell-type specific steel blue #5F89B1; shared and cell-type specific
# stay apart under red-green colour-vision deficiency, and the scale is kept
# clear of the method palette (sim/_style/method_palette.R).
# Text at print size: axis titles 8 pt, ticks and cell type names 7 pt,
# bar counts 6.5 pt, panel letters 11 pt.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
  library(patchwork)
})

ROOT      <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy"
IN_TSV    <- file.path(ROOT, "output", "effect_celltype_membership.tsv")
OUT_FIG   <- file.path(ROOT, "output", "ct_sharing_class_upset.png")


# Fixed CT order — must match compute_membership.py
CT_ORDER <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN",
              "MonoC", "MonoNC", "DC")

# OneK1K canonical CT palette (legacy upset).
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

memb <- read.delim(IN_TSV, stringsAsFactors = FALSE)
cat(sprintf("Loaded %d effects from %s\n", nrow(memb), IN_TSV))

m_cols <- paste0("m_", CT_ORDER)
upset_df <- memb[, m_cols]
colnames(upset_df) <- CT_ORDER

# ---- Main upset plot ----
# Set order: ascending by size (rows are drawn bottom-to-top, so the largest
# set ends up at the top of the rows panel).
set_sizes    <- colSums(upset_df)
ordered_sets <- names(sort(set_sizes, decreasing = FALSE))
sets_palette <- ct_colors[ordered_sets]

# Upset drawn with ggplot2 + patchwork at print size. Exclusive membership
# patterns, top 30 by count, ties in plyr::count order (matches UpSetR's
# Counter). Bar counts are vertical so 3-digit counts do not collide.
N_INTERSECT <- 30
combos <- plyr::count(upset_df[, ordered_sets])
combos <- combos[rowSums(combos[, ordered_sets]) > 0, ]
combos <- combos[order(combos$freq, decreasing = TRUE), ]
combos <- head(combos, N_INTERSECT)
combos$x <- seq_len(nrow(combos))

TITLE_PT <- 8; TICK_PT <- 7; NUM_PT <- 6.5
x_lim <- c(0.4, nrow(combos) + 0.6)
row_levels <- ordered_sets   # bottom-to-top: the largest set is the top row
long <- do.call(rbind, lapply(ordered_sets, function(s)
  data.frame(x = combos$x, set = s, member = combos[[s]] == 1)))
long$set <- factor(long$set, levels = row_levels)
segs <- long %>% filter(member) %>% group_by(x) %>%
  summarise(ymin = min(as.integer(set)), ymax = max(as.integer(set)),
            .groups = "drop")
stripes <- data.frame(y = seq_along(row_levels)) %>% filter(y %% 2 == 1)

p_main <- ggplot(combos, aes(x = x, y = freq)) +
  geom_col(width = 0.6, fill = "#FF6B6B") +
  geom_text(aes(label = freq), angle = 90, hjust = -0.15, vjust = 0.5,
            size = NUM_PT / .pt, colour = "#FF6B6B") +
  scale_x_continuous(limits = x_lim, expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Number of fine-mapped effects") +
  theme_classic(base_size = TITLE_PT) +
  theme(axis.text.y = element_text(size = TICK_PT),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(12, 2, 0, 2))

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

# Set-size bars: no per-bar counts.
sets_df <- data.frame(set = factor(ordered_sets, levels = row_levels),
                      n = as.numeric(set_sizes[ordered_sets]))
p_sets <- ggplot(sets_df, aes(x = n, y = as.integer(set), fill = set)) +
  geom_col(orientation = "y", width = 0.5) +
  scale_fill_manual(values = sets_palette, guide = "none") +
  scale_x_reverse(breaks = c(0, 1500, 3000),
                  expand = expansion(mult = c(0.05, 0))) +
  scale_y_continuous(limits = c(0.5, length(row_levels) + 0.5),
                     expand = c(0, 0)) +
  labs(x = "Effects per cell type", y = NULL) +
  theme_classic(base_size = TITLE_PT) +
  theme(axis.text.x = element_text(size = TICK_PT),
        axis.line.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.margin = margin(0, 0, 2, 2))

upset_plot <- (plot_spacer() + p_main + p_sets + p_matrix) +
  plot_layout(ncol = 2, widths = c(0.21, 0.79), heights = c(0.60, 0.40))

# ---- Panel A: effects by sharing class ----
sharing_lvls <- c("shared", "partial", "CTS")
sc_counts <- memb %>%
  count(sharing_class) %>%
  mutate(sharing_class = factor(sharing_class, levels = sharing_lvls)) %>%
  arrange(sharing_class)

panel_share <- ggplot(sc_counts, aes(x = sharing_class, y = n,
                                     fill = sharing_class)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_text(aes(label = n), vjust = -0.4, size = NUM_PT / .pt) +
  scale_fill_manual(values = c(CTS     = "#5F89B1",
                               partial = "#F4A261",
                               shared  = "#D89090",
                               none    = "grey60"),
                    guide = "none") +
  scale_x_discrete(labels = c(shared  = "shared",
                              partial = "partial",
                              CTS     = "cell-type\nspecific")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Sharing class", y = "Number of fine-mapped effects") +
  theme_classic(base_size = TITLE_PT) +
  theme(axis.text = element_text(size = TICK_PT),
        plot.margin = margin(12, 8, 2, 2))

# ---- Combine A | B ----
fig <- plot_grid(panel_share, upset_plot, ncol = 2,
                 rel_widths = c(0.30, 0.70),
                 labels = c("A", "B"), label_size = 11,
                 label_fontface = "bold",
                 label_x = 0, label_y = 1, hjust = 0, vjust = 1) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(1, 1, 1, 1))

ggsave(OUT_FIG, fig, width = 17.4, height = 8.5, units = "cm",
       dpi = 600, bg = "white")
cat("Wrote", OUT_FIG, "\n\n")

# ---- Console summaries ----
cat("=== sharing_class counts ===\n")
print(sc_counts)
cat(sprintf("\nTotal effects: %d  (CTS=%d, partial=%d, shared=%d, none=%d)\n",
            nrow(memb),
            sum(memb$sharing_class == "CTS"),
            sum(memb$sharing_class == "partial"),
            sum(memb$sharing_class == "shared"),
            sum(memb$sharing_class == "none")))
