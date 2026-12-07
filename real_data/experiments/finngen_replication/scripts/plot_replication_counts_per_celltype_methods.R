#!/usr/bin/env Rscript
# Stacked bar plot of the number of credible sets replicated and not replicated
# in FinnGen for SuSiE, mvSuSiE and scFM, one panel per OneK1K cell type, over
# the credible sets each method calls active in that cell type (SuSiE: the sets
# found in that cell type). Solid segment = replicated, light segment = not
# replicated; the count is printed in each segment. Fill colour = method;
# colours and the chronological method order come from
# sim/_style/method_palette.R. The y axis is free per panel because the number
# of sets differs about tenfold between cell types.
# Rendered at print size for the Cell Press full-page width (MASTER 9.2.2):
# 17.4 x 10.5 cm, base_size 10 (axis titles 10 pt, ticks, legend and counts
# 7-8 pt).
# real_data/08_method_comparison/scripts/plot_fig4.R sources this file with
# FIG4_PANELS_ONLY set and takes the plot `p` as Figure 4 F (counts at 6 pt and written vertically, wider bars);
# nothing is written in that case.
# Input : output/replication/{susie,mvsusie,scfm}_replication_by_celltype.tsv
# Output: output/replication/replication_counts_per_celltype_methods.png

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

V2_ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
ROOT    <- file.path(V2_ROOT, "real_data", "experiments", "finngen_replication", "output", "replication")
OUT_PNG <- file.path(ROOT, "replication_counts_per_celltype_methods.png")

source(file.path(V2_ROOT, "sim", "_style", "method_palette.R"))
panel_methods <- case_levels[case_levels %in% c("susie", "mv_susie", "scfm")]
method_file   <- c(susie = "susie", mv_susie = "mvsusie", scfm = "scfm")

# Cell type codes as used across the codebase (T4, T8, NK, ...).
CT_ORDER_X <- c("T4", "T8", "NK", "BIN", "BMem", "MonoC", "MonoNC", "DC")
STATUS     <- c("Not replicated", "Replicated")   # stack order, top to bottom

df <- bind_rows(lapply(panel_methods, function(m) {
  read.delim(file.path(ROOT, paste0(method_file[[m]], "_replication_by_celltype.tsv")),
             stringsAsFactors = FALSE) %>% mutate(method = m)
})) %>%
  filter(group == "active") %>%
  transmute(method    = factor(method, levels = panel_methods),
            cell_type = factor(cell_type, levels = CT_ORDER_X),
            Replicated = n_replicated,
            `Not replicated` = n_scored - n_replicated) %>%
  pivot_longer(c(Replicated, `Not replicated`), names_to = "status", values_to = "n") %>%
  mutate(status = factor(status, levels = STATUS))
stopifnot(!any(is.na(df$cell_type)),
          nrow(df) == 2 * length(CT_ORDER_X) * length(panel_methods))

p <- ggplot(df, aes(x = method, y = n, fill = method, alpha = status)) +
  geom_col(width = if (exists("FIG4_PANELS_ONLY")) 0.92 else 0.8, position = "stack") +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5),
            size = (if (exists("FIG4_PANELS_ONLY")) 6 else 7) / .pt,
            angle = if (exists("FIG4_PANELS_ONLY")) 90 else 0, alpha = 1, color = "black") +
  facet_wrap(~ cell_type, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = method_colors[panel_methods],
                    labels = method_labels[panel_methods], name = NULL) +
  scale_alpha_manual(values = c("Replicated" = 1, "Not replicated" = 0.35),
                     breaks = rev(STATUS), name = NULL,
                     guide = guide_legend(override.aes = list(fill = "grey30"))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Lead SNP replication in FinnGen") +
  theme_classic(base_size = 10) +
  theme(legend.position = "top",
        legend.box = "horizontal",
        legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 8),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0.15, "cm"),
        strip.background = element_blank(),
        strip.text = element_text(size = 9, color = "black"),
        axis.text.y = element_text(size = 8, color = "black"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        plot.margin = margin(t = 4, r = 4, b = 2, l = 4))

if (!exists("FIG4_PANELS_ONLY")) {
  ggsave(OUT_PNG, p, width = 17.4, height = 10.5, units = "cm", dpi = 600, bg = "white")
  cat("Wrote", OUT_PNG, "\n")
}
