# Supplementary figure: scFM credible-set variants by SIGNED distance to the
# transcription start site (50 bins of 20 kb, -500 kb to +500 kb).
# Standalone version of panel B of plot_2panel_OR_TSS_scfm_signed.R (the July
# "4b" draft), redrawn on the unified 2026-11 scFM run so it matches Figure 5B.
# Binning is the same as summarize_tss_bins_cs_scfm_signed.py: scFM
# credible-set member variants, no PIP threshold, fraction over the variants
# inside the window.
# Rendered natively at the Cell Press single-column width (8.5 cm), so the
# font sizes below are the printed sizes. No title, no panel letter.
# IN_TSV / OUT_CSV / OUT overridable from the environment.

suppressPackageStartupMessages(library(ggplot2))

ROOT <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
source(file.path(ROOT, "sim/_style/method_palette.R"))

DRAFT   <- file.path(ROOT, "real_data/08_method_comparison/output/unified_2026_11")
IN_TSV  <- Sys.getenv("IN_TSV",  file.path(DRAFT, "06_tss_distance/all_cs_pip_with_tss_distance_permethod.tsv"))
OUT_CSV <- Sys.getenv("OUT_CSV", file.path(DRAFT, "06_tss_distance/tss_distance_bins50_summary_scfm_signed.csv"))
OUT     <- Sys.getenv("OUT",     file.path(DRAFT, "figures/scfm_tss_distance_signed.png"))

NBINS <- 50; LO_KB <- -500; HI_KB <- 500

d <- read.delim(IN_TSV, stringsAsFactors = FALSE)
d <- d[d$method == "scfm", ]
stopifnot(nrow(d) > 0)
edges    <- seq(LO_KB, HI_KB, length.out = NBINS + 1) * 1000   # bp
in_range <- d$distance_to_tss >= edges[1] & d$distance_to_tss < edges[NBINS + 1]
idx      <- findInterval(d$distance_to_tss[in_range], edges)   # [lo, hi) bins
n        <- tabulate(idx, nbins = NBINS)

bins <- data.frame(bin_idx    = seq_len(NBINS),
                   bin_lo_kb  = edges[-(NBINS + 1)] / 1000,
                   bin_hi_kb  = edges[-1] / 1000)
bins$bin_mid_kb <- (bins$bin_lo_kb + bins$bin_hi_kb) / 2
bins$n          <- n
bins$fraction   <- n / sum(n)
write.csv(bins, OUT_CSV, row.names = FALSE)

p <- ggplot(bins, aes(x = bin_mid_kb, y = fraction)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_line(colour = case_colors[["scfm"]], linewidth = 0.6) +
  geom_point(colour = case_colors[["scfm"]], size = 0.5) +
  scale_x_continuous(limits = c(LO_KB, HI_KB), breaks = seq(LO_KB, HI_KB, by = 100),
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Distance to transcription start site (kb)",
       y = "Fraction of fine-mapped variants") +
  theme_classic(base_size = 8) +
  theme(axis.title = element_text(size = 8),
        axis.text  = element_text(size = 6, colour = "black"),
        axis.line  = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        plot.margin = margin(t = 6, r = 8, b = 4, l = 6))

ggsave(OUT, p, width = 8.5, height = 6.5, units = "cm", dpi = 600, bg = "white")
cat("Wrote", OUT_CSV, "\nWrote", OUT, "\n")
cat(sprintf("scFM credible-set variants: %d in window, %d outside (dropped)\n",
            sum(n), sum(!in_range)))
cat(sprintf("upstream %.1f%% / downstream %.1f%%; within 20 kb of the TSS %.1f%%\n",
            100 * sum(n[bins$bin_mid_kb < 0]) / sum(n),
            100 * sum(n[bins$bin_mid_kb > 0]) / sum(n),
            100 * sum(n[abs(bins$bin_mid_kb) <= 10]) / sum(n)))
