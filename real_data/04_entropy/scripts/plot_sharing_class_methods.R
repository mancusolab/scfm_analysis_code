# Sharing-class bar for one method, drawn as Figure 6 panel A
# (plot_upset_celltype.R): units by sharing class.
#
# Usage: Rscript plot_sharing_class_methods.R <mvsusie>
# Input:
#   output/membership_<method>.tsv   one row per unit, column sharing_class
#                                    (build_membership_susie_mvsusie.py)
# Outputs:
#   output/ct_sharing_class_<method>.png          8.5 x 7 cm (Cell Press one
#                                                 column, MASTER 9.2.2)
#   output/sharing_class_counts_<method>.tsv      method, sharing_class,
#                                                 n_units, fraction_of_active
# mvSuSiE: unit = credible set, active cell type = lfsr <= 0.01. Sets with no
# active cell type have no bar; they are in the counts table as "none".
# Style: theme_classic, Figure 6A class colours (shared #D89090, partial
# #F4A261, cell-type specific #5F89B1), no title/subtitle/caption.
# Text at print size: axis titles 8 pt, ticks 7 pt, bar counts 6.5 pt.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !args[1] %in% c("mvsusie"))
  stop("Usage: plot_sharing_class_methods.R <mvsusie>")
method <- args[1]

ROOT    <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_entropy"
IN_TSV  <- file.path(ROOT, "output", sprintf("membership_%s.tsv", method))
OUT_FIG <- file.path(ROOT, "output", sprintf("ct_sharing_class_%s.png", method))
OUT_TSV <- file.path(ROOT, "output", sprintf("sharing_class_counts_%s.tsv", method))

TITLE_PT <- 8; TICK_PT <- 7; NUM_PT <- 6.5
sharing_lvls <- c("shared", "partial", "CTS")
METHOD_LABEL <- c(mvsusie = "mvSuSiE")   # named on the y axis

memb <- read.delim(IN_TSV, stringsAsFactors = FALSE)
cat(sprintf("Loaded %d units from %s\n", nrow(memb), IN_TSV))

counts <- memb %>%
  count(sharing_class, name = "n_units") %>%
  mutate(method = method,
         fraction_of_active = ifelse(
           sharing_class == "none", NA,
           n_units / sum(n_units[sharing_class != "none"]))) %>%
  arrange(match(sharing_class, c(sharing_lvls, "none"))) %>%
  select(method, sharing_class, n_units, fraction_of_active)
write.table(counts, OUT_TSV, sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(counts))

bars <- counts %>%
  filter(sharing_class %in% sharing_lvls) %>%
  mutate(sharing_class = factor(sharing_class, levels = sharing_lvls))

p <- ggplot(bars, aes(x = sharing_class, y = n_units, fill = sharing_class)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_text(aes(label = n_units), vjust = -0.4, size = NUM_PT / .pt) +
  scale_fill_manual(values = c(CTS     = "#5F89B1",
                               partial = "#F4A261",
                               shared  = "#D89090"),
                    guide = "none") +
  scale_x_discrete(labels = c(shared  = "shared",
                              partial = "partial",
                              CTS     = "cell-type\nspecific")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Sharing class",
       y = sprintf("Number of %s fine-mapped effects", METHOD_LABEL[[method]])) +
  theme_classic(base_size = TITLE_PT) +
  theme(axis.text = element_text(size = TICK_PT),
        plot.margin = margin(6, 8, 2, 2))

ggsave(OUT_FIG, p, width = 8.5, height = 7, units = "cm", dpi = 600,
       bg = "white")
cat("Wrote", OUT_FIG, "\nWrote", OUT_TSV, "\n")
