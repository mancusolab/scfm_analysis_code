# Figure 6D (from 2026-09-21) -- effect-sharing correlation by lead-SNP distance
# to TSS, shown as the closest stratum plus successive cell-wise differences.
# Advisor feedback 2026-09-21 (docs/meetings/feedback_2026-09-21.md).
#
# Three lower-triangle matrices side by side, 10 kb / 50 kb strata (the split
# used before the 2026-09-16 switch to the jaxQTL 5 kb / 100 kb bins):
#   left  = r_effect for distance to TSS < 10 kb
#   mid   = r_effect(10-50 kb) - r_effect(< 10 kb)      cell by cell
#   right = r_effect(> 50 kb)  - r_effect(< 10 kb)       cell by cell
# Both differences are taken against the FIRST (closest) matrix (user decision
# 2026-09-21, revising the first cut, which had right = far minus medium), so
# the two difference panels are the total fading from < 10 kb, not successive
# steps. Farther minus nearer, so sharing that fades with distance reads as
# negative (blue). What changed against the earlier 6D / Stage 12b panels:
#   * NO upper-right expression residual triangle (advisor: uninformative; it
#     is near-invariant across strata). Upper triangle and diagonal are empty.
#   * the value is printed in every cell (reference ref/heatmap_diff.png).
#   * the a-priori lineage cladogram of 6D (plot_ct_sharing_heatmap.R) hangs
#     off the left panel's row labels; rows / columns stay FIXED to the 6D
#     lineage order and thin rules mark the three lineage blocks.
# Two colour scales: white -> red pinned to [0.4, 1] for the left panel (as the
# Stage 12b panels), and ONE RdBu scale symmetric about 0 shared by the two
# difference panels (limits from the union of their off-diagonals).
#
# The three matrices live in ONE coordinate system (tile units, coord_fixed),
# so the tree, the labels and the panels cannot drift apart; nothing here is a
# facet or an aligned grob.
#
# Input : <outdir>/ct_sharing_stratified_long.tsv   (stratum ct_i ct_j r_effect ... masked)
#         <outdir>/strata_def.tsv                   (must be 10 kb / 50 kb)
#         output/ct_sharing_lineage_stats.tsv       (display_order)
# Output: <outdir>/ct_sharing_tss_delta.png
#         <outdir>/ct_sharing_tss_delta_long.tsv
#         <outdir>/ct_sharing_tss_delta_stats.tsv
#
# --raw (2026-09-23, user request): same layout, but the three panels are the
# RAW effect-sharing matrices of the three strata (< 10 kb | 10-50 kb | > 50 kb),
# all on the one white -> red scale pinned to [0.4, 1], one key. No difference
# panels. Output: <outdir>/ct_sharing_tss_strata.png / _long.tsv / _stats.tsv.
#
# --vs-all (2026-11-05, user request): same layout, every difference taken
# against ALL effects instead of against the closest stratum:
#   left  = r_effect over all effects (the run's pooled matrix,
#           ct_sharing_stratified_pooled.tsv)         white -> sand orange, [0.4, 1]
#   mid   = r_effect(closest stratum)  - r_effect(all effects)
#   right = r_effect(farthest stratum) - r_effect(all effects)
# The two difference panels share ONE scale symmetric about 0: coral = more
# sharing than over all effects (positive), teal = less (negative); a
# one-colour ramp per panel cannot carry a sign, and the far panel has both.
# Colours (user, 2026-12-02): the coral and teal of the other main figures,
# with deeper ends so small differences stay visible, warm for positive and
# cool for negative; sand orange for the all-effects matrix is the third
# colour of the same family (the "partial" class colour of Figure 6A, deepened).
# The middle stratum is not drawn. Any close / medium cutoffs are accepted (the
# request was 10 kb / 100 kb, output/stratified_10k100k); the headers come from
# strata_def.tsv. Output: <outdir>/ct_sharing_tss_vs_all.png / _long.tsv / _stats.tsv.

#
# --print (2026-12-01, user; with --vs-all): the figure at the full journal
# width, 17.4 cm, with the text sizes of Figure 6 (titles 8 pt, labels 7 pt,
# in-plot numbers 6.5 pt). The value is printed in the cells of the "All
# effects" panel only; the two difference panels carry colour alone (their
# values are in the _long.tsv) and are drawn with smaller tiles
# (--del-scale=S, tile edge relative to the first panel, default 0.68), bottom
# aligned with it. --no-leading-zero prints .94 for 0.94. The output stem gets
# the suffix _print.
#
# --panel=all|close|far (2026-12-02, user; with --vs-all): ONE matrix per file,
# so the figure is three separate PNGs. all = the white -> sand orange "All effects"
# matrix with the lineage cladogram on its left (11.4 cm wide); close / far =
# one difference matrix each, row labels but no cladogram (8.4 cm wide). The
# two difference files keep the ONE shared scale symmetric about 0, so their
# colours compare. Every file has its own key and the value in every cell;
# tiles are the same size in all three (0.75 cm) and the text is larger than in
# the three-in-a-row layouts (headers 9 pt, labels 8 pt, cladogram 7 pt,
# values 7 pt, 6.5 pt in the difference files). The output stem gets the suffix _panel_<name>; no _long / _stats
# tables are written (they are those of the run without --panel).
#
# --row=top|bottom (2026-12-02, user; with --vs-all; layout of
# ref/heatmap_ref.png): the figure as TWO files, each 17.4 cm wide, to be
# stacked. top = the lineage cladogram as its own panel (leaf labels on the
# tree) beside the "All effects" matrix, whose key sits in the empty upper
# triangle. bottom = the two difference matrices side by side, an arrow
# "further from TSS" between their headers and ONE key under both. The matrix
# of the top file and the right matrix of the bottom file share their x
# position. Text sizes of the other main figures (Figures 4 and 6): titles
# 8 pt, labels and key ticks 7 pt, the value in every cell 6.5 pt. The output
# stem gets the suffix _row_<name>; no _long / _stats tables are written.
#
# --compact (2026-12-03, user; with --row): the two files stack to the size of
# Figure 4 (17.4 x 14.6 cm). Tiles are 0.60 cm instead of 0.80 cm, the spare
# width goes between the two slots, each difference matrix carries its key in
# its empty upper triangle (no key row), and the files carry the panel letters
# (top: A; bottom: B, C; 11 pt bold as in Figures 4 and 6) on the header line. The output stem
# gets the suffix _compact. The difference headers take three lines, values
# print without the leading zero (.94, -.15) so a signed value fits its tile,
# and the key titles are 7 pt. stack_fig5.py joins the two files.
#
# --lineage-panel (2026-12-04, user; with --row --compact; layout of
# ref/main_fig5_ref.jpeg): the top row leaves its right end to the lineage-class
# panel of plot_ct_sharing_lineage_class.R. top = a narrow cladogram (A) whose
# leaves point at the row labels of the "All effects" matrix (B) directly
# beside it (the cladogram carries no leaf labels of its own; each leaf ends
# in the cell type's icon, real_data/10_case_studies/PTPN2/output/celltype_icons/,
# after Yazar et al. 2022 Science Fig. 1D), in a file
# 10.7 cm wide; the lineage-class panel (C) fills the row to 17.4 cm, so the
# three panels are about 1 : 2 : 2; the key of the matrix sits under its column
# labels, in a key row that makes the file 1.2 cm taller. bottom = the two difference
# matrices under ONE letter (D); between them, centred on the page, the arrow
# "further from TSS" at mid-height of the matrices and under it their ONE
# shared key. The output stem gets the suffix _lp;
# stack_fig5.py --lineage-class joins the three files.
#
# --circles (2026-12-04, user; with --lineage-panel; the "circle" method of
# corrplot / ggcorrplot): every cell is a white tile with a thin grey outline
# holding a circle. The circle's colour is the cell's colour on the panel's
# scale and its AREA is the cell's position on that scale: (value - low end) /
# (high end - low end) in the "All effects" matrix, |difference| / largest
# |difference| in the difference matrices. Values print in dark grey. The
# output stem gets the suffix _circ; stack_fig5.py --lineage-class --circles.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

ROOT  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
STAGE <- file.path(ROOT, "real_data", "12_ct_sharing")

args   <- commandArgs(trailingOnly = TRUE)
RAW    <- "--raw" %in% args
VS_ALL <- "--vs-all" %in% args
stopifnot(!(RAW && VS_ALL))
# --min-pair-genes=N (2026-11-05, user decision; any mode): a cell-type pair is
# kept only if at least N genes support it in EVERY matrix the figure uses (the
# strata behind the panels, plus the all-effects matrix with --vs-all). A pair
# that fails is blanked in all panels; a cell type with no pair left loses its
# row, its column and its leaf of the cladogram. With N = 200 on the 10 kb /
# 50 kb run this removes plasma cells and nothing else (their eight pairs have
# 162-196 genes beyond 50 kb; the smallest other pair has 249). The output stem
# gets the suffix _min<N>, so the nine-cell-type render stays on disk.
MIN_PAIR <- sub("^--min-pair-genes=", "", grep("^--min-pair-genes=", args, value = TRUE))
MIN_PAIR <- if (length(MIN_PAIR)) as.integer(MIN_PAIR) else 0L
stopifnot(length(MIN_PAIR) == 1, is.finite(MIN_PAIR), MIN_PAIR >= 0)
# --short-labels (2026-11-16, user): cell types carry their short codes (T4,
# T8, NK, ...) as in Figures 6 B / C, 8 and 9, instead of the full English
# names. The output stem gets the suffix _short.
SHORT  <- "--short-labels" %in% args
PRINT  <- "--print" %in% args
stopifnot(!PRINT || VS_ALL)
NOZERO <- "--no-leading-zero" %in% args
DEL_SCALE <- sub("^--del-scale=", "", grep("^--del-scale=", args, value = TRUE))
DEL_SCALE <- if (length(DEL_SCALE)) as.numeric(DEL_SCALE) else 0.68
stopifnot(length(DEL_SCALE) == 1, is.finite(DEL_SCALE), DEL_SCALE > 0, DEL_SCALE <= 1)
SINGLE <- sub("^--panel=", "", grep("^--panel=", args, value = TRUE))
stopifnot(length(SINGLE) <= 1,
          !length(SINGLE) || (VS_ALL && !PRINT && SINGLE %in% c("all", "close", "far")))
SINGLE_NAME <- if (length(SINGLE)) SINGLE else NA_character_
SINGLE <- if (length(SINGLE)) c(all = "all", close = "d_close", far = "d_far")[[SINGLE]] else NA_character_
IS_SINGLE <- !is.na(SINGLE)
ROW <- sub("^--row=", "", grep("^--row=", args, value = TRUE))
stopifnot(length(ROW) <= 1,
          !length(ROW) || (VS_ALL && !PRINT && !IS_SINGLE && ROW %in% c("top", "bottom")))
IS_ROW <- length(ROW) == 1
IS_TOP <- IS_ROW && ROW == "top"
COMPACT <- "--compact" %in% args
stopifnot(!COMPACT || IS_ROW)
LP <- "--lineage-panel" %in% args
stopifnot(!LP || COMPACT)
CIRC <- "--circles" %in% args
stopifnot(!CIRC || LP)
CM     <- PRINT || IS_SINGLE || IS_ROW     # layout fixed in cm, text in pt
args   <- args[!grepl("^--", args)]
OUTDIR <- if (length(args) >= 1) args[1] else file.path(STAGE, "output", "stratified_10k50k")
REFST  <- file.path(STAGE, "output", "ct_sharing_lineage_stats.tsv")

IN     <- file.path(OUTDIR, "ct_sharing_stratified_long.tsv")
STEM   <- if (RAW) "ct_sharing_tss_strata" else if (VS_ALL) "ct_sharing_tss_vs_all" else "ct_sharing_tss_delta"
if (MIN_PAIR > 0) STEM <- sprintf("%s_min%d", STEM, MIN_PAIR)
if (SHORT) STEM <- paste0(STEM, "_short")
if (PRINT) STEM <- paste0(STEM, "_print")
if (IS_SINGLE) STEM <- paste0(STEM, "_panel_", SINGLE_NAME)
if (IS_ROW) STEM <- paste0(STEM, "_row_", ROW)
if (COMPACT) STEM <- paste0(STEM, "_compact")
if (LP) STEM <- paste0(STEM, "_lp")
if (CIRC) STEM <- paste0(STEM, "_circ")
OUT    <- file.path(OUTDIR, paste0(STEM, ".png"))
LONG   <- file.path(OUTDIR, paste0(STEM, "_long.tsv"))
STATS  <- file.path(OUTDIR, paste0(STEM, "_stats.tsv"))

# Full English cell-type names (plot_ct_sharing_heatmap.R:41-51).
ct_labels <- c(
  T4      = "CD4 T cell",
  T8      = "CD8 T cell",
  NK      = "Natural killer cell",
  Plasma  = "Plasma cell",
  BMem    = "Memory B cell",
  BIN     = "Naive B cell",
  MonoC   = "Classical monocyte",
  MonoNC  = "Non-classical monocyte",
  DC      = "Dendritic cell"
)
if (SHORT) ct_labels <- setNames(names(ct_labels), names(ct_labels))

STRATA <- c("close", "medium", "far")
sdef <- read.delim(file.path(OUTDIR, "strata_def.tsv"), stringsAsFactors = FALSE,
                   encoding = "UTF-8")
stopifnot(identical(sdef$stratum, STRATA),
          VS_ALL || (sdef$hi[sdef$stratum == "close"] == 10000 &&
                     sdef$hi[sdef$stratum == "medium"] == 50000))
lab <- setNames(sdef$label, sdef$stratum)
if (RAW) {
  PANELS <- STRATA
  PANEL_LABEL <- setNames(paste("Distance to TSS", lab[STRATA]), STRATA)
} else if (VS_ALL) {
  PANELS <- c("all", "d_close", "d_far")
  PANEL_LABEL <- c(
    all     = "All effects",
    d_close = sprintf("Difference between distance to TSS %s\nand all effects", lab[["close"]]),
    d_far   = sprintf("Difference between distance to TSS %s\nand all effects", lab[["far"]])
  )
  if (PRINT || COMPACT) PANEL_LABEL[c("d_close", "d_far")] <-
    sprintf("Difference between\ndistance to TSS %s\nand all effects", lab[c("close", "far")])
  # --lineage-panel (Figure 5D): the distance cutoffs are given in the caption
  if (LP) PANEL_LABEL[c("d_close", "d_far")] <-
    c("Proximal effects versus all effects", "Distal effects versus all effects")
} else {
  PANELS <- c("close", "d_mid", "d_far")
  PANEL_LABEL <- c(
    close = paste("Distance to TSS", lab[["close"]]),
    d_mid = sprintf("Change from %s to %s", lab[["close"]], lab[["medium"]]),
    d_far = sprintf("Change from %s to %s", lab[["close"]], lab[["far"]])
  )
}
RAW_PANELS <- if (RAW) STRATA else PANELS[1]   # panels drawn on the effect scale
DEL_PANELS <- setdiff(PANELS, RAW_PANELS)      # difference panels

# ---------------------------------------------------------------- load
d   <- read.delim(IN, stringsAsFactors = FALSE)
cts <- intersect(names(ct_labels), union(d$ct_i, d$ct_j))
k   <- length(cts)

as_matrix <- function(df, col) {
  M <- matrix(NA_real_, k, k, dimnames = list(cts, cts))
  for (r in seq_len(nrow(df))) {
    i <- df$ct_i[r]; j <- df$ct_j[r]
    if (i %in% cts && j %in% cts) { M[i, j] <- df[[col]][r]; M[j, i] <- df[[col]][r] }
  }
  M
}
R <- lapply(setNames(STRATA, STRATA), function(s) {
  ds <- d[d$stratum == s, ]
  M  <- as_matrix(ds, "r_effect")
  M[as_matrix(transform(ds, masked = as.numeric(as.logical(masked))), "masked") == 1] <- NA_real_
  M
})
# All effects = the pooled matrix of the same run (the effects the strata partition).
pooled <- if (VS_ALL) read.delim(file.path(OUTDIR, "ct_sharing_stratified_pooled.tsv"),
                                 stringsAsFactors = FALSE)
R_all  <- if (VS_ALL) as_matrix(pooled, "value")

# ---- minimum gene support per pair (--min-pair-genes) -------------------------
cts_all <- cts
dropped <- character(0)
n_thin  <- 0L
if (MIN_PAIR > 0) {
  used <- if (VS_ALL) c("close", "far") else STRATA      # strata behind the panels
  N <- lapply(used, function(s) as_matrix(d[d$stratum == s, ], "n_genes"))
  if (VS_ALL) N <- c(N, list(as_matrix(pooled, "n_genes")))
  thin <- Reduce(`|`, lapply(N, function(n) !is.finite(n) | n < MIN_PAIR))
  diag(thin) <- FALSE
  R <- lapply(R, function(m) { m[thin] <- NA_real_; m })
  if (VS_ALL) R_all[thin] <- NA_real_
  dropped <- cts[sapply(cts, function(ct) all(thin[ct, setdiff(cts, ct)]))]
  cts <- setdiff(cts, dropped)
  k   <- length(cts)
  R   <- lapply(R, function(m) m[cts, cts])
  if (VS_ALL) R_all <- R_all[cts, cts]
  n_thin <- sum(thin[cts, cts][lower.tri(diag(k))])      # blanked pairs among the kept cell types
  cat(sprintf("--min-pair-genes=%d: dropped cell types: %s; %d further pairs blanked\n",
              MIN_PAIR, if (length(dropped)) paste(dropped, collapse = " ") else "none", n_thin))
}

# A difference is defined only where both strata are (masked -> NA propagates).
M <- if (RAW) R else if (VS_ALL) {
  list(all = R_all, d_close = R$close - R_all, d_far = R$far - R_all)
} else list(close = R$close,
            d_mid = R$medium - R$close,
            d_far = R$far    - R$close)

# --------------------------------------------------- fixed 6D row order
LINEAGE_ORDER <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC")
st6   <- read.delim(REFST, stringsAsFactors = FALSE)
ord_f <- strsplit(st6$value[st6$quantity == "display_order"], " ")[[1]]
stopifnot(setequal(ord_f, cts_all), identical(ord_f, intersect(LINEAGE_ORDER, cts_all)))
cts_o <- ord_f[ord_f %in% cts]
# Lineage blocks end after these rows (T / NK | B | myeloid).
BLOCK_END <- match(c("NK", "BIN"), cts_o)

# -------------------------------------------------------------- scales
EFF_RAMP_DIV <- c("#2166AC", "#F7F7F7", "#B2182B")   # RdBu
EFF_RAMP_SEQ <- c("#F7F7F7", "#B2182B")              # white -> red
if (VS_ALL) {
  EFF_RAMP_DIV <- c("#1FA89E", "#F7F7F7", "#E8474C")   # teal (less) - white - coral (more)
  EFF_RAMP_SEQ <- c("#F7F7F7", "#E8893A")              # white -> sand orange
}
# --lineage-panel: no scale near the scFM coral or the mvSuSiE teal
if (LP) {
  EFF_RAMP_DIV <- c("#4973A8", "#F7F7F7", "#DF8F79")   # blue (less) - white - salmon (more)
  EFF_RAMP_SEQ <- c("#FAEFD9", "#D9B62B")              # cream -> gold
}
NA_FILL      <- "grey88"
MASK_FILL    <- "white"                              # n_genes < MIN_N

offdiag <- function(M) M[lower.tri(M)]

scale_for <- function(v, seq_ramp, div_ramp, force_div = FALSE) {
  v <- v[is.finite(v)]
  if (!force_div && min(v) >= 0) list(ramp = seq_ramp, lo = min(v), hi = max(v))
  else { m <- max(abs(v)); list(ramp = div_ramp, lo = -m, hi = m) }
}

ramp_hex <- function(v, sc) {
  f <- colorRamp(sc$ramp, space = "Lab")
  t <- pmin(pmax((v - sc$lo) / (sc$hi - sc$lo), 0), 1)
  out <- rep(NA_FILL, length(v))
  ok <- is.finite(t)
  if (any(ok)) {
    rgbv <- f(t[ok])
    out[ok] <- rgb(rgbv[, 1], rgbv[, 2], rgbv[, 3], maxColorValue = 255)
  }
  out
}

# Left panel: pinned to [0.4, 1] exactly as the Stage 12b panels
# (plot_ct_sharing_stratified.R, user decision 2026-09-12).
# In --raw mode all three strata share this one pinned scale.
eff_vals <- unlist(lapply(RAW_PANELS, function(p) offdiag(M[[p]])))
eff_sc  <- scale_for(eff_vals, EFF_RAMP_SEQ, EFF_RAMP_DIV)
eff_obs <- c(eff_sc$lo, eff_sc$hi)
EFF_LIMITS <- c(0.4, 1)
stopifnot(identical(eff_sc$ramp, EFF_RAMP_SEQ), eff_obs[1] >= EFF_LIMITS[1])
eff_sc$lo <- EFF_LIMITS[1]; eff_sc$hi <- EFF_LIMITS[2]
eff_sc$breaks <- seq(0.4, 1, by = 0.2)
n_clipped <- sum(eff_vals > EFF_LIMITS[2], na.rm = TRUE)
# Difference panels: one scale, symmetric about 0, shared by both.
del_sc <- if (RAW) NULL else
  scale_for(unlist(lapply(DEL_PANELS, function(p) offdiag(M[[p]]))), EFF_RAMP_SEQ, EFF_RAMP_DIV,
            force_div = TRUE)

# --panel: draw one matrix; the scales above still come from all of them.
if (IS_SINGLE) PANELS <- SINGLE
if (IS_ROW) PANELS <- if (IS_TOP) "all" else c("d_close", "d_far")
HAS_TREE <- if (IS_ROW) IS_TOP else (!IS_SINGLE || SINGLE == "all")

# ---------------------------------------------------------- long grid
# One coordinate system in tile units. Panel p sits at x offset p * (k + GAP);
# row index counts from the TOP, so the lower-left triangle is row > col.
# Panel p has its left edge at XL[p] and tiles of edge PS[p]; all panels share
# the bottom edge y = 0.5. Outside --print every tile has edge 1.
GAP  <- 1.5
if (PRINT) {
  PS <- setNames(c(1, rep(DEL_SCALE, length(PANELS) - 1)), PANELS)
  CM_TREE <- c(0, 1.4, 1.85, 2.65, 3.0)    # cladogram levels, cm
  CM_LABW <- 1.15; CM_LABGAP <- 0.08; CM_EDGE <- 0.05; CM_RIGHT <- 0.12
  CM_GAP  <- c(0.2, 0.35)                  # the last column of a panel is empty, so the gaps are small
  TILE_CM <- (17.4 - CM_EDGE - max(CM_TREE) - CM_LABW - CM_LABGAP -
              sum(CM_GAP) - CM_RIGHT) / (k * sum(PS))
  GAP <- CM_GAP / TILE_CM
} else if (IS_SINGLE) {
  PS <- setNames(1, PANELS)
  CM_TREE_FULL <- c(0, 1.4, 1.85, 2.65, 3.0)
  CM_TREE <- if (HAS_TREE) CM_TREE_FULL else rep(0, 5)
  CM_LABW <- 1.4; CM_LABGAP <- 0.08; CM_EDGE <- 0.05; CM_RIGHT <- 0.12
  # the "all" file is 11.4 cm wide; the difference files use the same tile
  TILE_CM <- (11.4 - CM_EDGE - max(CM_TREE_FULL) - CM_LABW - CM_LABGAP - CM_RIGHT) / k
  GAP <- 0
} else if (IS_ROW) {
  PS <- setNames(rep(1, length(PANELS)), PANELS)
  CM_TREE <- c(0, 1.5, 3.0, 4.5, 5.3)
  CM_LABW <- 1.15; CM_LABGAP <- 0.08; CM_EDGE <- 0.05; CM_RIGHT <- 0.2
  CM_MID  <- 0.5                           # between the left slot and the right slot's row labels
  # two slots of k tiles, each with room for row labels on its left
  TILE_CM <- (17.4 - CM_EDGE - 2 * (CM_LABW + CM_LABGAP) - CM_MID - CM_RIGHT) / (2 * k)
  if (COMPACT) {                           # smaller tiles; the spare width goes between the slots
    TILE_CM <- 0.60
    CM_MID  <- 17.4 - CM_EDGE - 2 * (CM_LABW + CM_LABGAP) - CM_RIGHT - 2 * k * TILE_CM
  }
  if (LP && IS_TOP) {                      # narrow cladogram, its leaves at the matrix's row labels
    CM_TREE <- c(0, 1.45, 2.2, 2.95, 3.2)
    LP_TREE_END <- 0.55 + max(CM_TREE)     # root stub and tree; cm from the left edge
    LP_ICON_CM <- 0.46                     # icon edge; the icons sit between the leaves and the row labels
    CM_MID  <- LP_TREE_END + 0.1 + LP_ICON_CM + 0.08 - (CM_EDGE + CM_LABW + CM_LABGAP) - k * TILE_CM
  }
  SLOT <- c(0.5, 0.5 + k + (CM_MID + CM_LABW + CM_LABGAP) / TILE_CM)
} else {
  PS <- setNames(rep(1, length(PANELS)), PANELS)
  TILE_CM <- 1.15                          # target tile edge on the canvas
}
u  <- function(cm) cm / TILE_CM            # cm -> tile units
XL <- setNames(0.5 + cumsum(c(0, head(k * PS + GAP, -1))), PANELS)
if (IS_ROW) XL <- setNames(if (IS_TOP) SLOT[2] else SLOT, PANELS)
# Text (pt) and line sizes.
# --panel: a signed difference is one character wider than a sharing value
PT_VAL  <- if (PRINT || IS_ROW) 6.5 else if (IS_SINGLE) (if (HAS_TREE) 7 else 6.5) else 2.9 * .pt
PT_TREE <- if (PRINT) 6.5 else if (IS_ROW) 7 else if (IS_SINGLE) 7 else 3.3 * .pt
PT_LAB  <- if (PRINT || IS_ROW) 7   else if (IS_SINGLE) 8 else 3.4 * .pt
PT_HEAD <- if (PRINT || IS_ROW) 8   else if (IS_SINGLE) 9 else 4.2 * .pt
PT_KEY  <- if (COMPACT) 7 else if (PRINT || IS_ROW) 8   else if (IS_SINGLE) 9 else 11
PT_TICK <- if (IS_SINGLE) 8 else 7         # key tick labels, cm layouts
LINE_CM <- if (IS_SINGLE) 0.38 else 0.34   # header line height, cm layouts
LW      <- if (PRINT || IS_ROW) 0.6 else if (IS_SINGLE) 0.7 else 1   # line width multiplier

# White text on dark fills, near-black otherwise (relative luminance).
text_col <- function(hex) {
  rgbv <- col2rgb(hex) / 255
  ifelse(0.2126 * rgbv[1, ] + 0.7152 * rgbv[2, ] + 0.0722 * rgbv[3, ] < 0.45, "white", "grey10")
}
# True minus sign; a value that rounds to zero prints unsigned.
MINUS <- intToUtf8(8722)
fmt <- function(v) {
  out <- sub("-", MINUS, sprintf("%.2f", ifelse(abs(v) < 0.005, 0, v)), fixed = TRUE)
  if (NOZERO || COMPACT) sub(paste0("^(", MINUS, "?)0\\."), "\\1.", out) else out
}

build_grid <- function(p) {
  g <- expand.grid(col = seq_len(k), row = seq_len(k))
  g <- g[g$row > g$col, ]
  g$value  <- mapply(function(rr, cc) M[[p]][cts_o[rr], cts_o[cc]], g$row, g$col)
  g$masked <- !is.finite(g$value)
  g$hex    <- ramp_hex(g$value, if (p %in% RAW_PANELS) eff_sc else del_sc)
  g$hex[g$masked] <- MASK_FILL
  g$txt    <- ifelse(g$masked, "", fmt(g$value))
  if (PRINT && !(p %in% RAW_PANELS)) g$txt <- ""
  g$txtcol <- text_col(g$hex)
  if (CIRC) {
    sc <- if (p %in% RAW_PANELS) eff_sc else del_sc
    frac <- if (p %in% RAW_PANELS) (g$value - sc$lo) / (sc$hi - sc$lo) else abs(g$value) / sc$hi
    # geom_point, shape 16: diameter in mm = 0.75 * size
    g$psize  <- 0.94 * TILE_CM * 10 * sqrt(pmin(pmax(frac, 0), 1)) / 0.75
    g$txtcol <- "grey10"
  }
  g$w <- PS[[p]]
  g$x <- XL[[p]] + (g$col - 0.5) * PS[[p]]
  g$y <- 0.5 + (k - g$row + 0.5) * PS[[p]]
  g$panel <- p
  g
}
grid <- do.call(rbind, lapply(PANELS, build_grid))
mk   <- grid[grid$masked, ]

# Rules around the lineage blocks, inside the triangle: a horizontal under the
# last row of a block and a vertical right of its last column.
rules <- do.call(rbind, lapply(PANELS, function(p) do.call(rbind, lapply(BLOCK_END, function(b) {
  data.frame(x    = XL[[p]] + c(0, b) * PS[[p]],
             xend = XL[[p]] + c(b, b) * PS[[p]],
             y    = 0.5 + c(k - b, k - b) * PS[[p]],
             yend = c(0.5 + (k - b) * PS[[p]], 0.5))
}))))
if (LP) rules <- rules[0, ]                 # --lineage-panel: no block rules; the cladogram shows the lineages

# Column labels at 45 degrees. --vs-all (user, 2026-11-05): the END of each
# label is centred under its column. The older layouts keep their audited
# placement, which puts the label end under the column's right edge.
COL_DX    <- if (VS_ALL) 0 else 0.25
COL_VJUST <- if (VS_ALL) 0.5 else 1
LAB_GAP <- if (CM) u(CM_LABGAP) else 0.2
col_lab <- do.call(rbind, lapply(PANELS, function(p)
  data.frame(x = XL[[p]] + (seq_len(k) - 0.5) * PS[[p]] + COL_DX, y = 0.5 - LAB_GAP,
             label = unname(ct_labels[cts_o]))))
# Row labels: left of the first panel; --row: left of every matrix.
row_lab <- do.call(rbind, lapply(if (IS_ROW) PANELS else PANELS[1], function(p)
  data.frame(x = XL[[p]] - LAB_GAP, y = 0.5 + (k - seq_len(k) + 0.5) * PS[[p]],
             label = unname(ct_labels[cts_o]))))
# Headers: above each panel. --print: every header is centred in the same band
# above its own panel (line height 0.34 cm at 8 pt).
HEAD_N  <- lengths(strsplit(unname(PANEL_LABEL[PANELS]), "\n", fixed = TRUE))
HEAD_UP <- if (CM) u(0.12 + LINE_CM * HEAD_N / 2) else rep(0.7, length(PANELS))
head_lab <- data.frame(x = if (IS_SINGLE && !HAS_TREE) NA_real_ else XL[PANELS] + k * PS[PANELS] / 2, y = 0.5 + k * PS[PANELS] + HEAD_UP,
                       label = unname(PANEL_LABEL[PANELS]))
head_lab$hjust <- 0.5
if (IS_ROW) { head_lab$x <- XL[PANELS]; head_lab$hjust <- 0 }   # --row: headers start at the matrix's left edge

# ------------------------------------------------------- lineage cladogram
# The a-priori annotation tree of 6D (plot_ct_sharing_heatmap.R:191-249; OneK1K
# / Yazar et al. 2022 Science Fig. 1D, ref/cell_lineage.png). Nothing about the
# sharing matrix enters. Here it sits LEFT of the row labels of the left panel:
# tree | labels | tiles.
lineage_tree <- list(label = NA, h = 4, kids = list(
  list(label = "Lymphoid", h = 3, kids = list(
    list(label = "Sub-lymphoid", h = 2, kids = list(
      list(label = "T cells", h = 1, kids = list("T4", "T8")),
      "NK")),
    list(label = "B cells", h = 1, kids = list("Plasma", "BMem", "BIN")))),
  list(label = "Myeloid", h = 2, kids = list(
    list(label = "Monocytes", h = 1, kids = list("MonoC", "MonoNC")),
    "DC"))))
tree_leaves <- function(n) if (is.character(n)) n else unlist(lapply(n$kids, tree_leaves))
# Cell types dropped by --min-pair-genes lose their leaf; a clade left with one
# child collapses into it.
tree_prune <- function(n) {
  if (is.character(n)) return(if (n %in% cts_o) n else NULL)
  kids <- Filter(Negate(is.null), lapply(n$kids, tree_prune))
  if (!length(kids)) return(NULL)
  if (length(kids) == 1) return(kids[[1]])
  n$kids <- kids
  n
}
lineage_tree <- tree_prune(lineage_tree)
stopifnot(identical(tree_leaves(lineage_tree), cts_o))

LABW    <- if (CM) u(CM_LABW) else if (SHORT) 1.7 else 4.4   # row-label width, tile units
TREE_X0 <- 0.5 - LAB_GAP - LABW            # leaves start left of the row labels
TREE_HX <- if (CM) u(CM_TREE) else c(0, 1.5, 2.8, 4.1, 4.9)  # x offset of level h = 0..4, tile units
TREE_DX <- if (CM) u(0.06) else 0.14    # node label offset from its node
# --row: the cladogram is its own panel in the left slot, root at the left edge.
if (IS_ROW) {
  X_LEFT  <- 0.5 - u(CM_LABW + CM_LABGAP + CM_EDGE)
  TREE_X0 <- X_LEFT + u(0.55) + max(TREE_HX)
}
tree_seg <- list(); tree_lab <- list()
tree_walk <- function(n) {
  if (is.character(n)) { y <- k + 1 - match(n, cts_o)
                         return(list(x = TREE_X0, y = y, lo = y, hi = y)) }
  ch <- lapply(n$kids, tree_walk)
  xs <- TREE_X0 - TREE_HX[n$h + 1]
  ys <- vapply(ch, function(kid) kid$y, 0)
  for (kid in ch) tree_seg[[length(tree_seg) + 1]] <<-
    data.frame(x = kid$x, xend = xs, y = kid$y, yend = kid$y)
  tree_seg[[length(tree_seg) + 1]] <<-
    data.frame(x = xs, xend = xs, y = min(ys), yend = max(ys))
  # Label placement as in 6D: inside the clade's open gap; a node with more than
  # two children (B cells) is labelled above its first branch.
  lab_y <- if (length(ch) > 2) ch[[1]]$hi + 0.35 else (ch[[1]]$lo + ch[[2]]$hi) / 2
  if (!is.na(n$label)) tree_lab[[length(tree_lab) + 1]] <<-
    data.frame(x = xs + TREE_DX, y = lab_y, label = n$label)
  list(x = xs, y = (min(ys) + max(ys)) / 2,
       lo = min(vapply(ch, function(kid) kid$lo, 0)),
       hi = max(vapply(ch, function(kid) kid$hi, 0)))
}
invisible(tree_walk(lineage_tree))
tree_seg <- do.call(rbind, tree_seg)
tree_lab <- do.call(rbind, tree_lab)
if (IS_TOP) {
  root_x <- TREE_X0 - max(TREE_HX)
  root_y <- mean(range(tree_seg$y[tree_seg$x == root_x & tree_seg$xend == root_x],
                       tree_seg$yend[tree_seg$x == root_x & tree_seg$xend == root_x]))
  tree_seg <- rbind(tree_seg, data.frame(x = root_x - u(0.4), xend = root_x, y = root_y, yend = root_y))
  leaf_lab <- data.frame(x = TREE_X0 + u(0.15), y = k + 1 - seq_len(k), label = unname(ct_labels[cts_o]))
  if (LP) leaf_lab <- leaf_lab[0, ]        # the matrix's row labels name the leaves
  head_lab <- rbind(head_lab, data.frame(x = X_LEFT + u(0.15), y = head_lab$y[1],
                                         label = "Immune cell lineage", hjust = 0))
}

# ------------------------------------------------------------- heatmap
PL   <- PANELS[length(PANELS)]
XLIM <- c(TREE_X0 - max(TREE_HX) - (if (CM) u(CM_EDGE) else 0.4),
          XL[[PL]] + k * PS[[PL]] + (if (CM) u(CM_RIGHT) else 0.3))
# room for the 45-degree column labels / headers
if (IS_ROW) XLIM <- c(X_LEFT, SLOT[2] + k + u(CM_RIGHT))
# --row=bottom: an arrow from the close matrix's header to the far one's,
# shaded from the "more sharing" colour to the "less sharing" colour.
if (IS_ROW && !IS_TOP) {
  # the close header is about 6.3 cm wide; the arrow fills the rest of the gap
  ax <- c(XL[[1]] + u(6.55), XL[[2]] - u(0.62)); ay <- head_lab$y[1] - u(0.12)
  # --compact: three-line headers are narrower, and the arrow stops left of the "C"
  if (COMPACT) ax <- c(XL[[1]] + u(3.9), SLOT[2] - u(CM_LABW + CM_LABGAP) - u(0.75))
  # --lineage-panel: centred on the page, at mid-height of the matrices
  if (LP) { ax <- mean(XLIM) + u(c(-1.8, 1.38)); ay <- 0.5 + k / 2 }
  an <- 80; aw <- diff(ax) / an
  arrow_strip <- data.frame(x = ax[1] + (seq_len(an) - 0.5) * aw, y = ay, w = aw, h = u(0.13),
                            hex = ramp_hex(seq(0.6 * del_sc$hi, 0.6 * del_sc$lo, length.out = an), del_sc))
  arrow_head <- data.frame(x = ax[2] + c(0, 0, u(0.42)), y = ay + c(-u(0.17), u(0.17), 0))
  arrow_text <- data.frame(x = mean(ax) + u(0.2), y = ay + u(0.3), label = "further from TSS")
}
# --panel, difference files: the two-line header is as wide as the file, so it
# is centred on the file, not on the matrix.
if (IS_SINGLE && !HAS_TREE) head_lab$x <- mean(XLIM)
YLIM <- if (CM) c(0.5 - u(if (IS_SINGLE) 1.15 else 1.0), 0.5 + max(k * PS + u(0.2 + LINE_CM * HEAD_N))) else
  c(0.5 - (if (SHORT) 1.5 else 3.1), k + 0.5 + 1.3)
LP_KEY_CM <- 1.2                           # --lineage-panel, top: key row under the column labels
if (LP && IS_TOP) YLIM[1] <- YLIM[1] - u(LP_KEY_CM)
# --compact: panel letters on the header line, at the left edge of each panel
# (left of the row labels); the cladogram header moves right to clear the "A".
if (COMPACT) {
  letter_lab <- data.frame(
    x = if (IS_TOP) XLIM[1] + u(0.03) else c(XLIM[1] + u(0.03), SLOT[2] - u(CM_LABW + CM_LABGAP)),
    y = YLIM[2] - u(0.24), label = if (IS_TOP) "A" else c("B", "C"))
  if (LP) letter_lab <- if (IS_TOP) data.frame(
    x = c(XLIM[1] + u(0.03), SLOT[2] - u(0.55)), y = YLIM[2] - u(0.24), label = c("A", "B"))
    else data.frame(x = XLIM[1] + u(0.03), y = YLIM[2] - u(0.24), label = "D")
  if (IS_TOP) head_lab$x[head_lab$label == "Immune cell lineage"] <- X_LEFT + u(0.6)
}

heat <- ggplot(grid, aes(x, y)) +
  (if (CIRC) list(
    geom_tile(aes(width = w, height = w), fill = "white", color = "grey85", linewidth = 0.3 * LW),
    geom_point(aes(colour = hex, size = psize), shape = 16),
    scale_size_identity())
   else geom_tile(aes(fill = hex, width = w, height = w), color = "white", linewidth = 0.4 * LW)) +
  geom_segment(data = mk, aes(x = x - w / 2, xend = x + w / 2, y = y - w / 2, yend = y + w / 2),
               color = "grey75", linewidth = 0.3 * LW, inherit.aes = FALSE) +
  geom_text(aes(label = txt, color = txtcol), size = PT_VAL / .pt) +
  scale_fill_identity() +
  scale_color_identity() +
  geom_segment(data = rules, aes(x = x, xend = xend, y = y, yend = yend),
               inherit.aes = FALSE, color = "black", linewidth = 0.5 * LW, lineend = "square") +
  (if (HAS_TREE) list(
    geom_segment(data = tree_seg, aes(x = x, xend = xend, y = y, yend = yend),
                 inherit.aes = FALSE, color = "grey25", linewidth = 0.5 * LW, lineend = "square"),
    geom_text(data = tree_lab, aes(x = x, y = y, label = label),
              inherit.aes = FALSE, hjust = 0, vjust = 0.5, size = PT_TREE / .pt, color = "grey25"))) +
  geom_text(data = row_lab, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = 0.5, size = PT_LAB / .pt, color = "grey10") +
  geom_text(data = col_lab, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = COL_VJUST, angle = 45, size = PT_LAB / .pt, color = "grey10") +
  (if (IS_TOP) geom_text(data = leaf_lab, aes(x = x, y = y, label = label),
                         inherit.aes = FALSE, hjust = 0, vjust = 0.5, size = PT_LAB / .pt, color = "grey10")) +
  (if (IS_ROW && !IS_TOP) list(
    geom_tile(data = arrow_strip, aes(x = x, y = y, width = w, height = h, fill = hex), inherit.aes = FALSE),
    geom_polygon(data = arrow_head, aes(x = x, y = y), inherit.aes = FALSE,
                 fill = arrow_strip$hex[nrow(arrow_strip)]),
    geom_text(data = arrow_text, aes(x = x, y = y, label = label),
              inherit.aes = FALSE, size = PT_LAB / .pt, color = "grey40"))) +
  geom_text(data = head_lab, aes(x = x, y = y, label = label, hjust = hjust),
            inherit.aes = FALSE, vjust = 0.5, size = PT_HEAD / .pt, lineheight = if (CM) 0.95 else 1.2, color = "black") +
  (if (COMPACT) geom_text(data = letter_lab, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                          hjust = 0, vjust = 0.5, size = 11 / .pt, fontface = "bold")) +
  coord_fixed(xlim = XLIM, ylim = YLIM, expand = FALSE, clip = "off") +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

# ------------------------------------------------------------ legends
# Hand-built colorbars (scale_fill_identity() carries no guide), as in 6D.
colorbar <- function(sc, title) {
  bar <- data.frame(v = seq(sc$lo, sc$hi, length.out = 256))
  bar$hex <- ramp_hex(bar$v, sc)
  brk <- if (!is.null(sc$breaks)) sc$breaks else pretty(c(sc$lo, sc$hi), n = 4)
  brk <- brk[brk >= sc$lo & brk <= sc$hi]
  ggplot(bar, aes(x = v, y = 1, fill = hex)) +
    geom_tile() +
    scale_fill_identity() +
    scale_x_continuous(breaks = brk, expand = c(0, 0),
                       labels = if (IS_SINGLE || IS_ROW) function(b) sub("-", MINUS, format(b), fixed = TRUE) else waiver()) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = title, y = NULL) +
    theme_classic(base_size = PT_KEY) +
    theme(
      axis.title.x = element_text(size = PT_KEY, margin = margin(t = if (CM) 2 else 3)),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line    = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4 * LW),
      plot.margin  = margin(2, 8, 2, 8)
    ) +
    (if (CM) theme(axis.text.x = element_text(size = PT_TICK),
                      axis.ticks.length = unit(1.5, "pt")) else theme())
}
key_of <- function(sc, title) plot_grid(NULL, colorbar(sc, title), NULL,
                                        ncol = 1, rel_heights = if (CM) c(0.05, 1.3, 0.1) else c(0.3, 1.3, 0.5))
# Keys sit under what they describe: the raw key under the left panel, the
# difference key centred under the two difference panels. Widths in tile units.
KEY_W   <- if (CM) u(3.4) else 6.5
if (IS_ROW) {
  # bottom: one key under both matrices, centred on the file. top: no key row
  # (the key is drawn inside the matrix's empty upper triangle, below).
  KEY_W <- u(6)
  legends <- plot_grid(NULL, key_of(del_sc, "Difference from all effects"), NULL, nrow = 1,
                       rel_widths = c((diff(XLIM) - KEY_W) / 2, KEY_W, (diff(XLIM) - KEY_W) / 2))
} else if (IS_SINGLE) {
  # One key, centred under the one matrix.
  mid <- XL[[SINGLE]] + k / 2
  legends <- plot_grid(
    NULL, if (SINGLE == "all") key_of(eff_sc, "Fine-mapped effect sharing")
          else key_of(del_sc, "Difference from all effects"), NULL,
    nrow = 1,
    rel_widths = c(mid - KEY_W / 2 - XLIM[1], KEY_W, XLIM[2] - (mid + KEY_W / 2)))
} else if (RAW) {
  # One key, centred under the middle panel.
  mid <- XL[["medium"]] + k / 2
  legends <- plot_grid(
    NULL, key_of(eff_sc, "Fine-mapped effect sharing"), NULL,
    nrow = 1,
    rel_widths = c(mid - KEY_W / 2 - XLIM[1], KEY_W, XLIM[2] - (mid + KEY_W / 2)))
} else {
  raw_mid <- XL[[RAW_PANELS]] + k * PS[[RAW_PANELS]] / 2
  del_mid <- mean(XL[DEL_PANELS] + k * PS[DEL_PANELS] / 2)
  legends <- plot_grid(
    NULL, key_of(eff_sc, "Fine-mapped effect sharing"),
    NULL, key_of(del_sc, if (VS_ALL) "Difference from all effects"
                         else "Change in fine-mapped effect sharing"),
    NULL,
    nrow = 1,
    rel_widths = c(raw_mid - KEY_W / 2 - XLIM[1], KEY_W,
                   (del_mid - KEY_W / 2) - (raw_mid + KEY_W / 2), KEY_W,
                   XLIM[2] - (del_mid + KEY_W / 2)))
}

# ------------------------------------------------------------ render
W_CM   <- diff(XLIM) * TILE_CM
H_HEAT <- diff(YLIM) * TILE_CM
H_KEY  <- if (CM) (if (IS_SINGLE) 1.4 else 1.25) else 2.3
fig <- plot_grid(heat, legends, ncol = 1, rel_heights = c(H_HEAT, H_KEY))
if (IS_TOP) {
  H_KEY <- 0
  kw <- 3.4; kh <- 1.15                    # key box, cm
  kx <- (XL[[1]] + (if (COMPACT) 0.69 else 0.66) * k - XLIM[1]) * TILE_CM
  ky <- (0.5 + k - (if (COMPACT) 1.75 else 2.55) - YLIM[1]) * TILE_CM
  if (COMPACT) kw <- 3.0
  if (LP) {                                # under the column labels, centred on the tiles
    kx <- (XL[[1]] + (k - 1) / 2 - XLIM[1]) * TILE_CM
    ky <- kh / 2 + 0.03
  }
  fig <- ggdraw(heat) + draw_plot(colorbar(eff_sc, "Fine-mapped effect sharing"),
                                  x = (kx - kw / 2) / W_CM, y = (ky - kh / 2) / H_HEAT,
                                  width = kw / W_CM, height = kh / H_HEAT)
}
if (LP && IS_TOP) {
  ICON_DIR <- file.path(ROOT, "real_data", "10_case_studies", "PTPN2", "output", "celltype_icons")
  ix <- (TREE_X0 - XLIM[1]) * TILE_CM + 0.1 + LP_ICON_CM / 2      # icon centre, cm
  for (i in seq_len(k)) {
    img <- png::readPNG(file.path(ICON_DIR, paste0(cts_o[i], ".png")))
    sc  <- LP_ICON_CM / max(dim(img)[1:2])                         # longest side = LP_ICON_CM
    iw  <- dim(img)[2] * sc; ih <- dim(img)[1] * sc
    iy  <- (k + 1 - i - YLIM[1]) * TILE_CM
    fig <- fig + draw_grob(grid::rasterGrob(img, interpolate = TRUE),
                           x = (ix - iw / 2) / W_CM, y = (iy - ih / 2) / H_HEAT,
                           width = iw / W_CM, height = ih / H_HEAT)
  }
}
if (COMPACT && !IS_TOP) {
  # one key per difference matrix, in its empty upper triangle (same scale in both)
  H_KEY <- 0
  kw <- 3.0; kh <- 1.15
  ky <- (0.5 + k - 1.75 - YLIM[1]) * TILE_CM
  fig <- ggdraw(heat)
  # --lineage-panel: ONE key for both matrices, centred on the page under the arrow
  if (LP) ky <- (0.5 + k / 2 - 1.4 - YLIM[1]) * TILE_CM
  for (p in if (LP) PANELS[1] else PANELS) {
    kx <- if (LP) W_CM / 2 else (XL[[p]] + 0.69 * k - XLIM[1]) * TILE_CM
    fig <- fig + draw_plot(colorbar(del_sc, "Difference from all effects"),
                           x = (kx - kw / 2) / W_CM, y = (ky - kh / 2) / H_HEAT,
                           width = kw / W_CM, height = kh / H_HEAT)
  }
}
# Panel letter: the Figure 6D layouts only. The --vs-all figure carries none
# (user, 2026-11-05).
if (!VS_ALL) fig <- ggdraw(fig) + draw_label("D", x = 0.008, y = 0.985, hjust = 0, vjust = 1,
                                             fontface = "bold", size = 18)
ggsave(OUT, fig, width = W_CM, height = H_HEAT + H_KEY, units = "cm", dpi = 600, bg = "white")
cat(sprintf("wrote %s (%.1f x %.1f cm)\n", OUT, W_CM, H_HEAT + H_KEY))
if (IS_SINGLE || IS_ROW) quit(save = "no")           # tables: those of the run without --panel

# ---------------------------------------------------- values behind the PNG
pairs <- which(lower.tri(matrix(0, k, k)), arr.ind = TRUE)
long <- data.frame(
  ct_i      = cts_o[pairs[, "col"]],
  ct_j      = cts_o[pairs[, "row"]],
  r_close   = mapply(function(i, j) R$close[cts_o[i], cts_o[j]],  pairs[, "row"], pairs[, "col"]),
  r_medium  = mapply(function(i, j) R$medium[cts_o[i], cts_o[j]], pairs[, "row"], pairs[, "col"]),
  r_far     = mapply(function(i, j) R$far[cts_o[i], cts_o[j]],    pairs[, "row"], pairs[, "col"]),
  stringsAsFactors = FALSE)
if (VS_ALL) {
  long$r_all <- mapply(function(i, j) M$all[cts_o[i], cts_o[j]], pairs[, "row"], pairs[, "col"])
  long$delta_close_minus_all <- long$r_close - long$r_all
  long$delta_far_minus_all   <- long$r_far - long$r_all
} else if (!RAW) {
  long$delta_medium_minus_close <- long$r_medium - long$r_close
  long$delta_far_minus_close    <- long$r_far - long$r_close
}
write.table(long, LONG, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", LONG, "\n")

# -------------------------------------------------- numbers for the prose
# Never rendered into the PNG (MASTER.md 9.2.1).
rows <- list()
add <- function(q, v) rows[[length(rows) + 1]] <<- data.frame(quantity = q, value = as.character(v),
                                                              stringsAsFactors = FALSE)
for (s in STRATA) add(sprintf("%s_mean_offdiag_r", s), sprintf("%.4f", mean(offdiag(R[[s]]), na.rm = TRUE)))
if (VS_ALL) add("all_mean_offdiag_r", sprintf("%.4f", mean(offdiag(M$all), na.rm = TRUE)))
for (p in DEL_PANELS) {
  a <- offdiag(M[[p]]); a <- a[is.finite(a)]
  add(sprintf("%s_n_cells", p), length(a))
  add(sprintf("%s_mean", p), sprintf("%.4f", mean(a)))
  add(sprintf("%s_min", p), sprintf("%.4f", min(a)))
  add(sprintf("%s_max", p), sprintf("%.4f", max(a)))
  add(sprintf("%s_n_negative", p), sum(a < 0))
  add(sprintf("%s_frac_negative", p), sprintf("%.4f", mean(a < 0)))
}
add("scale_effect_observed", sprintf("%.4f .. %.4f", eff_obs[1], eff_obs[2]))
add("scale_effect", sprintf("%.4f .. %.4f", eff_sc$lo, eff_sc$hi))
add("n_effect_cells_clipped_above_1", n_clipped)
if (!RAW) add("scale_delta", sprintf("%.4f .. %.4f", del_sc$lo, del_sc$hi))
if (MIN_PAIR > 0) {
  add("min_pair_genes", MIN_PAIR)
  add("cell_types_dropped", if (length(dropped)) paste(dropped, collapse = " ") else "none")
  add("pairs_blanked_among_kept", n_thin)
}
add("display_order_used", paste(cts_o, collapse = " "))
stats <- do.call(rbind, rows)
write.table(stats, STATS, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", STATS, "\n\n")
print(stats, right = FALSE)
