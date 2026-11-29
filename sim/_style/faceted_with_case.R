# CASE-aware faceted 2x2 builder for the mixed-effects / cts_strength sweep
# figures (PIP + Coverage faceted by causal_type: Shared | Cell-type-specific).
#
# Parallel to the per-sim 4-method scripts, adds CASE (summary-stats multi-trait)
# as a 5th method. Reads the canonical 4-method aggregates AND the *_case_*
# aggregates from concat_CASE_<tag>.sh, binds them, and renders the same layout
# with an extended palette. Separate output: sim_<tag>_with_case.png.
#
# Caller must have sourced method_palette.R and fig_theme.R first.
#
# meta_kind:
#   "me"  -> meta cols Gene,locus,N,n_shared,n_cts,L_true,k,rho_g,rho_y,h2g,seed
#   "cts" -> meta cols Gene,locus,N,L,k,c,rho_g,rho_y,h2g,seed,cts_scale

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
source("/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style/locked_scoring.R")  # locked scoring 2026-09-28 (MASTER §9.1)

# Extended palette (canonical 4 + CASE orange, colorblind-safe).
# case_levels / case_colors / case_labels come from method_palette.R
# (chronological order SuSiE, CAFEH, mvSuSiE, CASE, scFM; 2026-10-09).
fig_scale_color_case <- function() scale_color_manual(values = case_colors,
                                                      labels = case_labels)

.meta_cols_for <- function(meta_kind) {
  if (meta_kind == "me") {
    c("Gene", "locus", "N", "n_shared", "n_cts", "L_true", "k",
      "rho_g", "rho_y", "h2g", "seed")
  } else if (meta_kind == "cts") {
    c("Gene", "locus", "N", "L", "k", "c", "rho_g", "rho_y",
      "h2g", "seed", "cts_scale")
  } else {
    stop(sprintf("Unknown meta_kind '%s'", meta_kind))
  }
}

.read_tsv <- function(path, col_names) {
  df <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  colnames(df) <- col_names
  df
}

.ct_factor <- function(x) factor(x, levels = c("shared", "CTS"),
                                 labels = c("Shared", "Cell-type-specific"))

.summ <- function(df, group_cols, value_col) {
  df %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      mean  = mean(.data[[value_col]], na.rm = TRUE),
      se    = sd(.data[[value_col]], na.rm = TRUE) / sqrt(n()),
      lower = mean - 1.96 * se,
      upper = mean + 1.96 * se,
      .groups = "drop"
    )
}

# Render the 5-method faceted figure. Returns the output path.
render_sweep_faceted_with_case <- function(output_dir, base_tag, meta_kind,
                                           x_var, x_label, out_name,
                                           width_cm = 22, height_cm = 16,
                                           base_size = 13,
                                           return_summaries = FALSE) {
  meta <- .meta_cols_for(meta_kind)
  methods4 <- c("scfm", "susie", "cafeh", "mv_susie")

  pip_cols      <- c(meta, "SNP_index", "causal_type", methods4)
  cs_cols       <- c("CSIndex", methods4, meta)
  acc_cols      <- c("Method", meta, "causal_type", "accuracy")
  fdp_cols      <- c("Method", meta, "n_cs_retained", "n_cs_true", "fdp")
  case_pip_cols <- c(meta, "SNP_index", "causal_type", "case")
  case_cs_cols  <- c("CSIndex", "case", meta)
  case_acc_cols <- c("Method", meta, "causal_type", "accuracy")
  case_fdp_cols <- c("Method", meta, "n_cs_retained", "n_cs_true", "fdp")

  agg  <- function(metric) file.path(output_dir,
            paste0(base_tag, "_allgenes_sim_results_", metric, ".tsv"))
  cagg <- function(metric) file.path(output_dir,
            paste0(base_tag, "_allgenes_sim_results_case_", metric, ".tsv"))

  dodge <- position_dodge(width = 0.5)

  ## --- PIP (faceted by causal_type) ---
  base <- .read_tsv(agg("pip"), pip_cols) %>%
    pivot_longer(all_of(methods4), names_to = "method", values_to = "value") %>%
    locked_pip(output_dir, base_tag)       # SuSiE max PIP, CAFEH get_pip()
  case <- .read_tsv(cagg("pip"), case_pip_cols) %>%
    transmute(across(all_of(c(x_var, "causal_type"))),
              method = "case", value = case)
  pip <- bind_rows(base[, c(x_var, "causal_type", "method", "value")], case) %>%
    mutate(method = factor(method, levels = case_levels),
           causal_type = .ct_factor(causal_type))
  p1 <- ggplot(.summ(pip, c(x_var, "causal_type", "method"), "value"),
               aes(x = factor(.data[[x_var]]), y = mean, color = method, group = method)) +
    geom_point(size = 5, shape = 18, position = dodge) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, position = dodge) +
    facet_wrap(~ causal_type, nrow = 1) +
    fig_scale_color_case() + fig_theme(base_size = base_size) +
    labs(title = NULL, x = x_label, y = "PIP", color = "Method") + ylim(0, 1) +
    theme(strip.background = element_rect(fill = "grey92", color = NA))

  ## --- CS size (flat) ---
  base <- .read_tsv(agg("cs_size"), cs_cols) %>%
    pivot_longer(all_of(methods4), names_to = "method", values_to = "value") %>%
    locked_cs_size(output_dir, base_tag)   # SuSiE union per signal
  case <- .read_tsv(cagg("cs_size"), case_cs_cols) %>%
    transmute(across(all_of(x_var)), method = "case", value = case)
  cs <- bind_rows(base[, c(x_var, "method", "value")], case) %>%
    filter(value > 0) %>%
    mutate(method = factor(method, levels = case_levels))
  p2 <- ggplot(.summ(cs, c(x_var, "method"), "value"),
               aes(x = factor(.data[[x_var]]), y = mean, color = method, group = method)) +
    geom_point(size = 5, shape = 18, position = dodge) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, position = dodge) +
    fig_scale_color_case() + fig_theme(base_size = base_size) +
    labs(title = NULL, x = x_label, y = "CS size", color = "Method")

  ## --- Coverage (faceted by causal_type) ---
  base <- .read_tsv(agg("acc"), acc_cols) %>%
    transmute(across(all_of(c(x_var, "causal_type"))), method = Method, value = accuracy)
  case <- .read_tsv(cagg("acc"), case_acc_cols) %>%
    transmute(across(all_of(c(x_var, "causal_type"))), method = Method, value = accuracy)
  cov <- bind_rows(base, case) %>%
    mutate(method = factor(method, levels = case_levels),
           causal_type = .ct_factor(causal_type))
  p3 <- ggplot(.summ(cov, c(x_var, "causal_type", "method"), "value"),
               aes(x = factor(.data[[x_var]]), y = mean, color = method, group = method)) +
    geom_point(size = 5, shape = 18, position = dodge) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, position = dodge) +
    facet_wrap(~ causal_type, nrow = 1) +
    fig_scale_color_case() + fig_theme(base_size = base_size) +
    labs(title = NULL, x = x_label, y = "CS coverage", color = "Method") + ylim(0, 1) +  # Figure 2/3 vocabulary (advisor feedback 2026-11-03)
    theme(strip.background = element_rect(fill = "grey92", color = NA))

  ## --- FDP (flat) ---
  base <- .read_tsv(agg("fdp"), fdp_cols) %>%
    transmute(across(all_of(x_var)), method = Method, value = fdp)
  case <- .read_tsv(cagg("fdp"), case_fdp_cols) %>%
    transmute(across(all_of(x_var)), method = Method, value = fdp)
  fdp <- bind_rows(base, case) %>%
    mutate(method = factor(method, levels = case_levels))
  p4 <- ggplot(.summ(fdp, c(x_var, "method"), "value"),
               aes(x = factor(.data[[x_var]]), y = mean, color = method, group = method)) +
    geom_point(size = 5, shape = 18, position = dodge) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, position = dodge) +
    geom_hline(yintercept = 0.10, linetype = "dashed", color = "grey50") +
    fig_scale_color_case() + fig_theme(base_size = base_size) +
    labs(title = NULL, x = x_label, y = "CS FDR", color = "Method") + ylim(0, 1)  # Figure 2/3 vocabulary (advisor feedback 2026-11-03)

  ## --- supplementary-table export (2026-11-01): hand back the four summary
  ## data frames the panels were drawn from and skip rendering. Used by
  ## supp_tables/scripts/export_sim_summaries.R so the tables carry the figure
  ## numbers exactly; default FALSE leaves every existing caller unchanged.
  if (isTRUE(return_summaries)) {
    return(list(pip = .summ(pip, c(x_var, "causal_type", "method"), "value"),
                cs  = .summ(cs,  c(x_var, "method"), "value"),
                cov = .summ(cov, c(x_var, "causal_type", "method"), "value"),
                fdp = .summ(fdp, c(x_var, "method"), "value")))
  }

  ## --- combine (shared bottom legend; mixed geoms -> cowplot) ---
  legend <- get_legend(p1 + theme(legend.position = "bottom",
                                  legend.direction = "horizontal",
                                  legend.box.margin = margin(0, 0, 0, 0)))
  plots_combined <- plot_grid(
    p1 + theme(legend.position = "none"),
    p2 + theme(legend.position = "none"),
    p3 + theme(legend.position = "none"),
    p4 + theme(legend.position = "none"),
    nrow = 2, ncol = 2, rel_widths = c(1.7, 1), align = "hv", axis = "tblr")
  final_plot <- plot_grid(plots_combined, legend, ncol = 1, rel_heights = c(1, 0.1))
  final_plot <- ggdraw() + draw_plot(final_plot) +
    theme(plot.background = element_rect(fill = "white", color = NA))

  out_path <- file.path(output_dir, out_name)
  ggsave(filename = out_path, plot = final_plot,
         width = width_cm, height = height_cm, units = "cm", dpi = 600)
  cat("Wrote", out_path, "\n")
  invisible(out_path)
}
