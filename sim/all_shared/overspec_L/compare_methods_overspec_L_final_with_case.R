# 5-method (scFM / mvSuSiE / CAFEH / per-cell-type SuSiE + CASE) figure for the
# L-overspecification sim: L_sim = 2 held fixed, L_infer swept over {2,3,5,10}.
# Five panels since 2026-10-19: PIP, CS size, Coverage, FDR, credible sets per
# gene (all five methods; SuSiE / CASE counted per merged signal), 2 x 3 grid.
# Sixth panel: cell type power from the `ctact_overspecL`
# campaign (results/sim_all_shared/celltype_power_by_L_infer.tsv, written by
# score_celltype_power_supp.py overspec_L L_infer), filling the former blank
# bottom-right slot.
#
# Canonical 2x2 layout (PIP / CS size / Coverage / FDP) per MASTER.md §9.1,
# rendered by the shared builders in panel_helpers_with_case.R.
#
# The ONE thing this script must do beyond a normal sweep: the aggregates are
# headerless and the shared builders name columns positionally, so the layouts
# below are re-bound in the global environment to carry the L_sim / L_infer
# pair in place of the single `L` column every other sweep writes. The shared
# _style files are NOT modified.

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
source(file.path(STYLE_DIR, "fig_theme.R"))
source(file.path(STYLE_DIR, "panel_helpers.R"))
source(file.path(STYLE_DIR, "panel_helpers_with_case.R"))

# --- positional column layouts for this sim (override the shared defaults) ---
.meta <- c("Gene", "locus", "N", "L_sim", "L_infer", "k", "c",
           "rho_g", "rho_y", "h2g", "seed")

.pip_cols     <- c(.meta, "SNP_index", "scfm", "susie", "cafeh", "mv_susie")
.cs_size_cols <- c("CSIndex", "scfm", "susie", "cafeh", "mv_susie", .meta)
.acc_cols     <- c("Method", .meta, "accuracy")
.fdp_cols     <- c("Method", .meta, "n_cs_retained", "n_cs_true", "fdp")

.case_pip_cols <- c(.meta, "SNP_index", "value")
.case_cs_cols  <- c("CSIndex", "value", .meta)
.case_acc_cols <- c("Method", .meta, "accuracy")
.case_fdp_cols <- c("Method", .meta, "n_cs_retained", "n_cs_true", "fdp")

# Stage 2c side-metric (rescore_{susie,case}_ct_cs_overspec_L.*): per-gene
# count of cell types that formed >= 1 CS, total CS count, and their ratio.
.ct_cs_cols <- c("Method", .meta, "n_ct_nonempty", "n_cs_total",
                 "cs_per_nonempty_ct")

output_dir  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/sim_all_shared"
sweep_tag   <- "overspec_L_final"
panel_dir   <- file.path(output_dir, paste0(sweep_tag, "_with_case_panels"))
x_var       <- "L_infer"
x_label     <- "Assumed number of\ncausal effects"   # two lines so it fits an 8 cm panel; was "L_infer" (code identifier; no-abbreviations rule, 2026-10-19)
x_transform <- identity

p1 <- plot_pip_panel_case(output_dir,         sweep_tag, x_var, x_label, x_transform)
p2 <- plot_cs_size_panel_case(output_dir,     sweep_tag, x_var, x_label, x_transform)
p3 <- plot_calibration_panel_case(output_dir, sweep_tag, x_var, x_label, x_transform)
p4 <- plot_fdp_panel_case(output_dir,         sweep_tag, x_var, x_label, x_transform)

# Shared y window for the credible-set-count panel: wide enough for CAFEH's
# upper error bar and SuSiE's points near 1.
cs_count_ylim   <- c(0.75, 3.5)
cs_count_breaks <- 1:3

# --- Panel 5: credible sets per gene, all five methods ------------------------
#
# Replaces the former pair of panels -- "joint credible
# sets per gene" (scFM / mvSuSiE / CAFEH) and "credible sets per cell type"
# (SuSiE / CASE) -- with ONE count that is comparable across all five methods.
#
# Under the locked scoring (MASTER section 9.1, 2026-09-28) the per-cell-type
# sets of SuSiE and CASE are merged into signals (sets sharing a variant, or
# whose lead variants have |r| >= 0.5, are one signal). The number of signals a
# gene reports is therefore the same kind of quantity as the one-set-per-effect
# count of scFM / mvSuSiE / CAFEH:
#   scFM / mvSuSiE / CAFEH : n_cs_retained in the fdp aggregate;
#   SuSiE : rows per replicate in {tag}_allgenes_sim_results_susie_cs_size_signal.tsv
#           (rescore_susie_cafeh.py, size_union > 0);
#   CASE  : rows per replicate in {tag}_allgenes_sim_results_case_cs_size.tsv (one
#           row per merged signal from case_cs_size_per_signal(); value > 0).
# Replicates that report no signal count as 0 through the fdp universe. The
# dashed reference at L_sim = 2 is the true number of effects: a method that
# fills its extra L_infer slots climbs above it, one that leaves them empty
# stays flat. The old per-cell-type side files (ct_cs / case_ct_cs) are no
# longer read.
plot_cs_per_gene_panel <- function(output_dir, sweep_tag, x_var, x_label,
                                   l_sim = 2) {
  rep_key <- c("Gene", "L_infer", "seed")
  agg <- function(fname, cols, header = FALSE) {
    d <- read.delim(file.path(output_dir, paste0(sweep_tag, "_allgenes_sim_results_", fname, ".tsv")),
                    header = header, stringsAsFactors = FALSE, check.names = FALSE)
    if (!header) colnames(d) <- cols
    d
  }
  fdp  <- agg("fdp", .fdp_cols)
  cfdp <- agg("case_fdp", .case_fdp_cols)

  joint <- fdp %>%
    filter(Method %in% c("scfm", "mv_susie", "cafeh")) %>%
    transmute(method = Method, xcol = .data[[x_var]], value = n_cs_retained)

  signals_per_rep <- function(d, size_col) {
    d %>% filter(.data[[size_col]] > 0) %>% count(Gene, L_infer, seed, name = "n_sig")
  }
  fill_zero <- function(universe, counts, method_name) {
    universe %>%
      select(all_of(unique(c(rep_key, x_var)))) %>%
      left_join(counts, by = rep_key) %>%
      mutate(n_sig = coalesce(n_sig, 0L)) %>%
      transmute(method = method_name, xcol = .data[[x_var]], value = n_sig)
  }
  susie <- fill_zero(filter(fdp, Method == "susie"),
                     signals_per_rep(agg("susie_cs_size_signal", NULL, header = TRUE), "size_union"),
                     "susie")
  case  <- fill_zero(cfdp,
                     signals_per_rep(agg("case_cs_size", .case_cs_cols), "value"),
                     "case")

  comb <- bind_rows(joint, susie, case) %>%
    mutate(method = factor(method, levels = case_levels))
  n_rep <- nrow(filter(fdp, Method == "scfm"))
  stopifnot(all(table(comb$method) == n_rep))   # every method: one value per replicate

  .panel_case(.summarise_case(comb, "xcol", "value"),
              y_label = "Credible sets per gene",
              x_label = x_label,
              hline   = l_sim) +
    scale_y_continuous(breaks = cs_count_breaks) +
    coord_cartesian(ylim = cs_count_ylim)
}

p5 <- plot_cs_per_gene_panel(output_dir, sweep_tag, x_var, x_label)

# --- Panel 6: cell type power (all five methods) -------------------------------
# Figure 2 definition (MASTER section 9.1, 2026-06-27): all-shared => every cell
# type is causal; power = active cell types / k per replicate, no-call = 0.
# Independent replicate set (seed 25300 + IDX, section 9.7), one dataset per
# gene with all four L_infer arms fit on it; CASE fit once and replicated
# (no effect-count parameter), so its line is flat by construction, as in
# panels 1-5.
results_dir <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_all_shared"
p6 <- plot_ct_power_panel_case(results_dir, x_var, x_label, x_transform)

# --- 6-panel combiner (2 rows x 3 cols) ----------------------------------------
# Follows the section 9.9 calibration-baseline precedent for a >4-panel figure
# rather than the 2 x 2 combine_4panel in _style (which is hard-wired to four).
# Legend is taken from p1 so it carries all five methods. Row 1: PIP, CS size,
# CS coverage; row 2: CS FDR, credible sets per gene, cell type power.
strip_legend <- function(p) p + theme(legend.position = "none")
legend <- get_legend(
  p1 + theme(legend.position   = "bottom",
             legend.direction  = "horizontal",
             legend.box.margin = margin(0, 0, 0, 0))
)
plots_combined <- plot_grid(
  strip_legend(p1), strip_legend(p2), strip_legend(p3),
  strip_legend(p4), strip_legend(p5), strip_legend(p6),   # six panels since 2026-11-04
  nrow = 2, ncol = 3, align = "hv"            # 2 x 3 landscape
)
final_plot <- plot_grid(plots_combined, legend, ncol = 1, rel_heights = c(1, 0.10))
final_plot <- ggdraw() + draw_plot(final_plot) +
  theme(plot.background = element_rect(fill = "white", color = NA))

out_path <- file.path(output_dir, paste0("sim_", sweep_tag, "_with_case.png"))
# 24 x 16 cm: at the Cell Press full-page width (17.4 cm) base_size 13 ticks print
# at ~7.5 pt (MASTER section 9.2.2).
ggsave(out_path, final_plot, width = 24, height = 16, units = "cm", dpi = 600)

dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
for (pp in list(list(p1, "panel1_pip.png"), list(p2, "panel2_cs_size.png"),
                list(p3, "panel3_coverage.png"), list(p4, "panel4_fdp.png"),
                list(p5, "panel5_cs_per_gene.png"), list(p6, "panel6_ct_power.png"))) {
  ggsave(file.path(panel_dir, pp[[2]]), pp[[1]],
         width = 8, height = 8, units = "cm", dpi = 300)
}
cat("Wrote", out_path, "\n")
