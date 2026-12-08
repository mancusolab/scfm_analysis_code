#!/usr/bin/env Rscript
# Share of scFM eGenes in each cell-type sharing pattern between their first
# two effects (identical / nested / partial overlap / disjoint).
#
# Input:  output/effect_pair_sharing/effect_pair_sharing_summary.tsv
#         (from classify_effect_pair_sharing.py; the two nested directions
#         are summed here)
# Output: output/effect_pair_sharing/effect_pair_sharing_percent.png
#         17.4 x 7 cm @ 600 dpi (Cell Press full width)
#
# Style: theme_classic, category names and colours of the schematic
# ref/effect_sharing_categories.png, no title/subtitle/caption.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
ROOT <- normalizePath(file.path(dirname(script), ".."))
DIR  <- file.path(ROOT, "output", "effect_pair_sharing")

TITLE_PT <- 8
TICK_PT  <- 7
NUM_PT   <- 7

labels <- c(identical = "Identical", nested = "Nested",
            partial_overlap = "Partially distinct", disjoint = "Disjoint")
pattern_colors <- c(Identical = "#5588AB", Nested = "#529E8C",
                    `Partially distinct` = "#DBA65C", Disjoint = "#BD7073")

d <- read.delim(file.path(DIR, "effect_pair_sharing_summary.tsv")) %>%
  mutate(pattern = sub("^nested_.*", "nested", sharing_pattern)) %>%
  group_by(pattern) %>%
  summarise(n = sum(n_genes), .groups = "drop") %>%
  mutate(percent = 100 * n / sum(n),
         pattern = factor(labels[pattern], levels = labels)) %>%
  arrange(pattern)

p <- ggplot(d, aes(x = pattern, y = percent, fill = pattern)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = pattern_colors, guide = "none") +
  geom_text(aes(label = sprintf("%.1f%%", percent)), vjust = -0.5,
            size = NUM_PT / .pt) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "eGenes with multiple effects (%)") +
  theme_classic(base_size = TITLE_PT) +
  theme(axis.text = element_text(size = TICK_PT, colour = "black"),
        plot.background = element_rect(fill = "white", colour = NA))

out <- file.path(DIR, "effect_pair_sharing_percent.png")
ggsave(out, p, width = 17.4, height = 7, units = "cm", dpi = 600)
print(as.data.frame(d))
cat("wrote", out, "\n")
