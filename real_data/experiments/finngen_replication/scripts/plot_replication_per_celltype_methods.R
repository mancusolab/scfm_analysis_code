#!/usr/bin/env Rscript
# Bar plot of the credible set replication rate in FinnGen for SuSiE, mvSuSiE
# and scFM side by side, per OneK1K cell type, over the credible sets each
# method calls active in that cell type (SuSiE: the sets found in that cell
# type). Fill colour = method; colours and the chronological method order come
# from sim/_style/method_palette.R. Error bars: 95% Wilson interval. Dashed
# line: rate expected by chance (p < 0.05 and matching direction = 0.025).
# Rendered at print size for the Cell Press full-page width (MASTER 9.2.2):
# 17.4 x 9.3 cm, base_size 10 (axis titles 10 pt, ticks and legend 8 pt).
# Input : output/replication/{susie,mvsusie,scfm}_replication_by_celltype.tsv
# Output: output/replication/replication_per_celltype_methods.png

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

V2_ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
ROOT    <- file.path(V2_ROOT, "real_data", "experiments", "finngen_replication", "output", "replication")
OUT_PNG <- file.path(ROOT, "replication_per_celltype_methods.png")

source(file.path(V2_ROOT, "sim", "_style", "method_palette.R"))
panel_methods <- case_levels[case_levels %in% c("susie", "mv_susie", "scfm")]
method_file   <- c(susie = "susie", mv_susie = "mvsusie", scfm = "scfm")

# Cell type codes as used across the codebase (T4, T8, NK, ...).
CT_ORDER_X <- c("T4", "T8", "NK", "BIN", "BMem", "MonoC", "MonoNC", "DC")

df <- bind_rows(lapply(panel_methods, function(m) {
  read.delim(file.path(ROOT, paste0(method_file[[m]], "_replication_by_celltype.tsv")),
             stringsAsFactors = FALSE) %>% mutate(method = m)
})) %>%
  filter(group == "active") %>%
  mutate(method = factor(method, levels = panel_methods),
         name   = factor(cell_type, levels = CT_ORDER_X))
stopifnot(!any(is.na(df$name)), nrow(df) == length(CT_ORDER_X) * length(panel_methods))

dodge <- position_dodge(width = 0.85)
p <- ggplot(df, aes(x = name, y = replication_rate, fill = method)) +
  geom_col(width = 0.8, color = "black", linewidth = 0.2, position = dodge) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.25, linewidth = 0.3,
                position = dodge) +
  geom_hline(yintercept = 0.025, linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = method_colors[panel_methods],
                    labels = method_labels[panel_methods], name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Cell type", y = "Fraction of credible sets\nreplicated in FinnGen") +
  theme_classic(base_size = 10) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.98, 0.98),
        legend.justification = c("right", "top"),
        legend.direction = "horizontal",
        legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 8),
        axis.text = element_text(size = 8, color = "black"),
        plot.margin = margin(t = 4, r = 4, b = 2, l = 4))

ggsave(OUT_PNG, p, width = 17.4, height = 9.3, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT_PNG, "\n")
