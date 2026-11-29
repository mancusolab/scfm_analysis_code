# Locked scoring overrides for the simulation figures
# (docs/MASTER.md §9.1 decision block 2026-09-28).
#
# The 4-method aggregates (<tag>_allgenes_sim_results_{pip,cs_size}.tsv) carry
# the previous definitions for SuSiE and CAFEH: factorial joint PIP, and SuSiE
# credible-set size as union / n_ct. These helpers swap in the locked ones,
# produced by sim/_case/rescore_susie_cafeh.py and merged by
# sim/_case/concat_rescore_susie_cafeh.sh:
#
#   <tag>_allgenes_sim_results_pip_defs.tsv              susie_max, cafeh_native
#   <tag>_allgenes_sim_results_susie_cs_size_signal.tsv  size_union
#
# scFM and mvSuSiE rows pass through untouched. CASE is not handled here: its
# aggregates already hold the locked scoring (sim/_case/case_locked_scoring.R).
#
# Both functions take the long table a plot script builds from the 4-method
# aggregate (meta columns + `method` + `value`) and return it with the SuSiE
# and CAFEH rows replaced. They stop if a locked table is missing or does not
# cover the same replicates, so a figure cannot fall back to the previous
# scoring unnoticed.

.locked_read <- function(output_dir, sweep_tag, what) {
  path <- file.path(output_dir,
                    paste0(sweep_tag, "_allgenes_sim_results_", what, ".tsv"))
  if (!file.exists(path)) {
    stop("locked scoring table missing: ", path,
         " (run sim/_case/run_rescore_susie_cafeh.sh and its concat)")
  }
  read.delim(path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}

.locked_match_types <- function(add, like) {
  for (col in intersect(names(add), names(like))) {
    if (!identical(class(add[[col]]), class(like[[col]]))) {
      add[[col]] <- methods::as(add[[col]], class(like[[col]])[1])
    }
  }
  add
}

# SuSiE -> maximum over cell types; CAFEH -> its own get_pip().
locked_pip <- function(base_long, output_dir, sweep_tag) {
  defs <- .locked_read(output_dir, sweep_tag, "pip_defs")
  common <- intersect(setdiff(names(base_long), c("method", "value")), names(defs))
  n_prev <- sum(base_long$method == "susie")
  if (nrow(defs) != n_prev) {
    stop(sprintf("%s: pip_defs has %d rows but the 4-method aggregate has %d SuSiE rows",
                 sweep_tag, nrow(defs), n_prev))
  }
  keep <- base_long[!base_long$method %in% c("susie", "cafeh"),
                    c(common, "method", "value")]
  susie <- defs[, common, drop = FALSE]
  susie$method <- "susie"
  susie$value <- defs$susie_max
  cafeh <- defs[, common, drop = FALSE]
  cafeh$method <- "cafeh"
  cafeh$value <- defs$cafeh_native
  add <- .locked_match_types(rbind(susie, cafeh), keep)
  dplyr::bind_rows(keep, add)
}

# SuSiE -> union of SNPs per signal. One row per signal; replicates where
# SuSiE forms no credible set contribute no row (as `value > 0` did before).
locked_cs_size <- function(base_long, output_dir, sweep_tag) {
  sig <- .locked_read(output_dir, sweep_tag, "susie_cs_size_signal")
  common <- intersect(setdiff(names(base_long), c("method", "value")), names(sig))
  keep <- base_long[base_long$method != "susie", c(common, "method", "value")]
  add <- sig[, common, drop = FALSE]
  add$method <- "susie"
  add$value <- sig$size_union
  add <- .locked_match_types(add, keep)
  dplyr::bind_rows(keep, add)
}

# SuSiE and CASE credible-set FDR -> per SIGNAL (user decision 2026-09-30; MASTER
# §9.1 row "Credible-set FDR, SuSiE and CASE"). A signal is false when none of
# its per-cell-type sets holds a causal variant; value = false signals / signals,
# 0 when the replicate reports nothing. scFM / mvSuSiE / CAFEH rows pass through
# (already one set per signal). Input: the raw per-replicate FDR table built by
# the plot script from the 4-method + CASE aggregates (columns `Method`, the
# meta columns, `n_cs_retained`, `n_cs_true`, `fdp`). Output: long table with
# the meta columns + `method` + `value`. Needs
#   <tag>_allgenes_sim_results_cs_size_signal.tsv   (has_causal per signal)
# from sim/_case/score_cs_size_per_signal.py, merged by
# sim/_case/score_case_rerun_preview_extras.py cs_size <tag>. Mirrors
# sim/all_shared/sweep_k/compare_methods_sweep_k_final_with_case_preview.R
# (Figure 2), with the meta columns generic instead of `k`.
locked_cs_fdr <- function(fdp_raw, output_dir, sweep_tag) {
  sig <- .locked_read(output_dir, sweep_tag, "cs_size_signal")
  if (!"has_causal" %in% names(sig)) {
    stop(sweep_tag, ": cs_size_signal table has no has_causal column (pre-2026-09-30 scorer)")
  }
  per_ct <- c("susie", "case")
  if (!all(per_ct %in% unique(sig$method))) {
    stop(sweep_tag, ": cs_size_signal lacks rows for ", paste(setdiff(per_ct, unique(sig$method)), collapse = ", "))
  }
  meta <- setdiff(names(fdp_raw), c("Method", "n_cs_retained", "n_cs_true", "fdp"))
  keep <- fdp_raw[!fdp_raw$Method %in% per_ct, c(meta, "Method", "fdp")]
  names(keep)[names(keep) == "Method"] <- "method"
  names(keep)[names(keep) == "fdp"] <- "value"
  # Replicates = one row per (meta) in the SuSiE rows of the 4-method aggregate.
  runs <- unique(fdp_raw[fdp_raw$Method == "susie", meta, drop = FALSE])
  n_case <- sum(fdp_raw$Method == "case")
  if (nrow(runs) != n_case) {
    stop(sprintf("%s: %d SuSiE replicates but %d CASE FDR rows", sweep_tag, nrow(runs), n_case))
  }
  sig$Gene <- as.character(sig$Gene)
  runs$Gene <- as.character(runs$Gene)
  extra <- dplyr::anti_join(unique(sig[, c("Gene", "seed")]), runs, by = c("Gene", "seed"))
  if (nrow(extra) > 0) {
    stop(sprintf("%s: %d (Gene, seed) in cs_size_signal are not replicates of the FDR aggregate", sweep_tag, nrow(extra)))
  }
  per_rep <- sig %>%
    dplyr::group_by(Gene, seed, method) %>%
    dplyr::summarise(value = mean(has_causal == 0), .groups = "drop")
  add <- tidyr::crossing(runs, method = per_ct) %>%
    dplyr::left_join(per_rep, by = c("Gene", "seed", "method")) %>%
    dplyr::mutate(value = ifelse(is.na(value), 0, value)) %>%
    as.data.frame()
  add <- .locked_match_types(add, keep)
  dplyr::bind_rows(keep, add)
}
