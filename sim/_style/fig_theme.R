# Canonical ggplot2 theme + color scale for manuscript main figures.
# Option A2 canon: theme_classic(16) + black panel border + brand palette.
# Depends on method_palette.R being source()'d first.

library(ggplot2)

fig_theme <- function(base_size = 16, title_size = 18) {
  theme_classic(base_size = base_size) +
    theme(
      panel.border = element_rect(color = "black", fill = NA),
      plot.title   = element_text(size = title_size, hjust = 0.5),
      aspect.ratio = 1
    )
}

fig_scale_color <- function() {
  scale_color_manual(values = method_colors, labels = method_labels)
}

fig_scale_fill <- function() {
  scale_fill_manual(values = method_colors, labels = method_labels)
}
