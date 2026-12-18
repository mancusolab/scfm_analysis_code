# Supplementary figure: cell-type-specific scFM effects per cell type.
# Input:
#   output/effect_celltype_membership.tsv  one row per scFM effect; the
#                                          cell-type-specific effects are the
#                                          rows with sharing_class == "CTS",
#                                          assigned to dominant_celltype.
# Output:
#   output/characterizing_CT_sharing.png   8.5 x 7 cm @ 600 dpi (Cell Press
#                                          one column, MASTER 9.2.2)
# Style: theme_classic; OneK1K cell type palette, cell types ordered by count;
# no title/subtitle/caption.
# Text at print size: axis titles 8 pt, ticks 7 pt, bar counts 6.5 pt.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

ROOT    <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy"
IN_TSV  <- file.path(ROOT, "output", "effect_celltype_membership.tsv")
OUT_FIG <- file.path(ROOT, "output", "characterizing_CT_sharing.png")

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
TITLE_PT <- 8; TICK_PT <- 7; NUM_PT <- 6.5

memb <- read.delim(IN_TSV, stringsAsFactors = FALSE)
cat(sprintf("Loaded %d effects from %s\n", nrow(memb), IN_TSV))

cts <- memb %>%
  filter(sharing_class == "CTS") %>%
  count(dominant_celltype, name = "n") %>%
  rename(cell_type = dominant_celltype)
stopifnot(all(cts$cell_type %in% CT_ORDER))
cts <- data.frame(cell_type = CT_ORDER) %>%
  left_join(cts, by = "cell_type") %>%
  mutate(n = ifelse(is.na(n), 0, n)) %>%
  arrange(desc(n)) %>%
  mutate(cell_type = factor(cell_type, levels = cell_type))

panel_cts <- ggplot(cts, aes(x = cell_type, y = n, fill = cell_type)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = n), vjust = -0.4, size = NUM_PT / .pt) +
  scale_fill_manual(values = ct_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = "Cell type", y = "Number of cell-type specific effects") +
  theme_classic(base_size = TITLE_PT) +
  theme(axis.text = element_text(size = TICK_PT, colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.margin = margin(6, 4, 2, 4),
        plot.background = element_rect(fill = "white", colour = NA))

ggsave(OUT_FIG, panel_cts, width = 8.5, height = 7, units = "cm", dpi = 600,
       bg = "white")
cat("Wrote", OUT_FIG, "\n")
print(cts)
cat(sprintf("Cell-type specific effects: %d of %d\n", sum(cts$n), nrow(memb)))
