# Five-method real-data comparison (2026-10-10, user request): SuSiE, CAFEH,
# mvSuSiE, CASE, scFM on OneK1K.
#   A  number of eGenes per method (>= 1 non-empty credible set)
#   B  distribution of the number of credible sets per eGene, 1..10, log10 y
# Inputs from aggregate_5methods_egenes_cscount.py. Method order and colours
# come from sim/_style/method_palette.R (case_levels / case_colors, chronological
# per MASTER §9.2 Decision 2026-10-09); nothing is hard-coded here. No in-figure
# title; full method names via the shared labels. Standalone draft, not promoted.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))

IN_DIR  <- Sys.getenv("IN_DIR",  "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/output/five_methods")
OUT     <- Sys.getenv("OUT",     file.path(IN_DIR, "figures", "methods_5methods_egenes_cscount.png"))
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)

normalize_method <- function(x) ifelse(x == "mvsusie", "mv_susie", x)
prep <- function(df) {
  df$method <- factor(normalize_method(df$method), levels = case_levels)
  stopifnot(!anyNA(df$method))
  df
}
egene <- prep(read.csv(file.path(IN_DIR, "egene_summary_5methods.csv")))
cs    <- prep(read.csv(file.path(IN_DIR, "cs_count_per_egene_5methods_summary.csv")))

base_theme <- theme_classic(base_size = 14) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box.margin = margin(0, 0, 0, 0),
        plot.margin = margin(t = 14, r = 8, b = 6, l = 8))

# --- A: eGenes per method ----------------------------------------------------
pA <- ggplot(egene, aes(x = method, y = egene_count, fill = method)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = format(egene_count, big.mark = ",")), vjust = -0.6, size = 4) +
  scale_fill_manual(values = case_colors, labels = case_labels, name = "Method", drop = FALSE) +
  scale_x_discrete(labels = case_labels) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Number of eGenes") +
  base_theme

# --- B: credible sets per eGene ----------------------------------------------
# log10 y so the heavy tail stays legible next to n_cs = 1 (thousands). A count
# of 1 has no bar height on a log axis; the value labels carry those bins.
pB <- ggplot(cs, aes(x = factor(n_cs, levels = 1:10), y = n_genes, fill = method)) +
  geom_col(position = position_dodge(width = 0.82), width = 0.78,
           color = "black", linewidth = 0.15) +
  geom_text(aes(label = ifelse(n_genes > 0, n_genes, "")),
            position = position_dodge(width = 0.82), vjust = -0.4, size = 1.9) +
  scale_fill_manual(values = case_colors, labels = case_labels, name = "Method", drop = FALSE) +
  scale_y_log10(breaks = c(1, 10, 100, 1000),
                labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE),
                expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Number of credible sets per eGene", y = "Number of eGenes") +
  base_theme

# PANEL=A writes panel A alone (eGenes per method; the x-axis names the methods,
# so no legend) -- the standalone supplementary figure the advisor asked for on
# 2026-10-18 (meetings/feedback_2026-10-18.md F3). Default: the A + B figure.
if (Sys.getenv("PANEL", "AB") == "A") {
  out_a <- Sys.getenv("OUT_A", file.path(dirname(OUT), "methods_5methods_egenes.png"))
  # Smaller base font and a 12 cm canvas so "CAFEH" / "mvSuSiE" do not touch.
  pa <- pA + theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.margin = margin(t = 6, r = 6, b = 4, l = 6))
  ggsave(out_a, pa, width = 12, height = 8, units = "cm", dpi = 600, bg = "white")
  cat("Wrote", out_a, "\n")
  quit(save = "no")
}

legend <- get_legend(pB)
strip  <- function(p) p + theme(legend.position = "none")
panels <- plot_grid(strip(pA), strip(pB), ncol = 2, rel_widths = c(1, 2.1),
                    align = "h", axis = "tb",
                    labels = c("A", "B"), label_size = 18, label_fontface = "bold",
                    label_x = -0.005, label_y = 1, hjust = 0, vjust = 1.3)
fig <- plot_grid(panels, legend, ncol = 1, rel_heights = c(1, 0.08))
fig <- ggdraw() + draw_plot(fig) + theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(OUT, fig, width = 15, height = 5.5, dpi = 300)
cat("Wrote", OUT, "\n")
print(egene)
print(aggregate(n_genes ~ method, cs, sum))
