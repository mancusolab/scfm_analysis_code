# Average maximum PIP per eGene — standalone panel (advisor feedback 2026-10-04):
# proposed replacement of Figure 4B "Freq. PIP > 0.9". Figure 4 itself is not
# touched. Reads max_pip_summary.csv from aggregate_max_pip_per_egene.py.
# Bar = mean over the method's eGenes of the per-gene maximum PIP; error bar =
# 95% interval. Styled as the panels of plot_3panel_comparison.R.
# METHODS (env, comma-separated) picks the series: default the main-figure set
# scfm,mv_susie,susie; add case for the supplementary (CASE) version.
# TAG (env) reads max_pip_summary_<TAG>.csv (e.g. TAG=consensus4: the 2,479
# eGenes common to all four methods, 2026-10-06) and appends _<TAG> to the PNG name.
# IN_DIR / OUT_DIR / OUT_NAME overridable from the environment.

library(ggplot2)

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
method_colors["case"] <- "#E69F00"
method_labels["case"] <- "CASE"
keep_methods <- strsplit(Sys.getenv("METHODS", "scfm,mv_susie,susie"), ",")[[1]]

IN_DIR   <- Sys.getenv("IN_DIR",  "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/output")
OUT_DIR  <- Sys.getenv("OUT_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/real_data")
TAG      <- Sys.getenv("TAG", "")
SUFFIX   <- if (nzchar(TAG)) paste0("_", TAG) else ""
OUT_NAME <- Sys.getenv("OUT_NAME", paste0("methods_panelB_avg_max_pip", SUFFIX, ".png"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

df <- read.csv(file.path(IN_DIR, paste0("max_pip_summary", SUFFIX, ".csv")))
df$method <- ifelse(df$method == "mvsusie", "mv_susie", df$method)   # aggregator name -> palette name
df <- df[df$method %in% keep_methods, ]
stopifnot(nrow(df) == length(keep_methods))
df$method <- factor(df$method, levels = keep_methods)

p <- ggplot(df, aes(x = method, y = avg_max_pip, fill = method)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.25, linewidth = 0.6) +
  geom_text(aes(y = upper, label = sprintf("%.3f", avg_max_pip)), vjust = -0.8, size = 4) +
  scale_fill_manual(values = method_colors[keep_methods], labels = method_labels[keep_methods],
                    name = "Method") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(x = NULL, y = "Average maximum PIP per eGene") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(0, 0, 0, 0),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin  = margin(t = 18, r = 6, b = 6, l = 6)
  )

ggsave(file.path(OUT_DIR, OUT_NAME), p, width = 5.5, height = 5.5, dpi = 600, bg = "white")
cat("Wrote", file.path(OUT_DIR, OUT_NAME), "\n")
print(df[, c("method", "n_egenes", "avg_max_pip", "lower", "upper")])
