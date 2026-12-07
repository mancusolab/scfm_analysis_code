# Figure 5D -- cell-type sharing of scFM primary credible sets recovers lineage.
#
# One 9x9 matrix split by the diagonal:
#   lower-left  triangle = effect-sharing correlation  (primary CS, effect 1)
#   upper-right triangle = residual/expression correlation (scFM prior.resid_var)
# Rows/columns are FIXED a priori to hematopoietic lineage order (T4, T8, NK,
# Plasma, Memory B, Naive B, classical monocyte, non-classical monocyte, DC;
# decision 2026-09-12) and the same order is applied to both triangles so they
# are directly comparable. Hierarchical clustering of the effect matrix is still
# computed -- for the cutree(k = 3) partition and cophenetic statistics written
# to the stats file -- but it no longer supplies the display order. The claim
# the caption makes is that the unsupervised 3-block partition coincides with
# the lineage blocks (`cutree_k3_matches_lineage_blocks` in the stats TSV).
#
# A lineage cladogram is drawn to the LEFT of the rows, against the
# effect-sharing (lower-left) triangle it annotates; row labels sit on the
# right (advisor feedback 2026-09-16). It is the A-PRIORI annotation tree of the OneK1K cell types
# (Yazar et al. 2022 Science Fig. 1D; ref/cell_lineage.png), NOT a clustering
# of the sharing matrix: topology only, no branch lengths, no data enter it.
#
# Input : real_data/12_ct_sharing/output/ct_panelD.tsv  (ct_i ct_j r_effect r_resid n_genes)
# Output: real_data/12_ct_sharing/output/ct_sharing_lineage.png
#         real_data/12_ct_sharing/output/ct_sharing_lineage_stats.tsv
#
# Dependency note: system R 4.3.1 has no ggdendro / dendextend / ComplexHeatmap
# / Matrix, so the dendrogram is drawn by hand from stats::hclust and the
# dissimilarity is 1 - R (which needs no PSD guarantee -- the aggregator's
# "use Matrix::nearPD before hclust" note does not apply).

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

ROOT  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
STAGE <- file.path(ROOT, "real_data", "12_ct_sharing")

# Optional argv: <output_dir>. Defaults to the canonical Stage-12 output dir.
# (Overridable so the layout can be smoke-tested on a scratch copy.)
args   <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args) >= 1) args[1] else file.path(STAGE, "output")

IN    <- file.path(OUTDIR, "ct_panelD.tsv")
OUT   <- file.path(OUTDIR, "ct_sharing_lineage.png")
STATS <- file.path(OUTDIR, "ct_sharing_lineage_stats.tsv")
EIGEN <- file.path(OUTDIR, "ct_sharing_eigen.tsv")

source(file.path(ROOT, "sim", "_style", "fig_theme.R"))

# Full English cell-type names -- no abbreviations on a manuscript figure.
# Map copied from real_data/11_sldsc/scripts/plot_ct16_dotplot.R:33-43.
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

# Fixed display order: hematopoietic lineage, lymphoid -> myeloid. This is also
# the aggregator's canonical order (docs/real_data_stage12_ct_sharing.md s7,
# compute_membership.py:31). Shared with plot_ct_sharing_tss_delta.R via the
# `display_order` row of the stats TSV.
LINEAGE_ORDER <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC")

# ---------------------------------------------------------------- load
d <- read.delim(IN, stringsAsFactors = FALSE)
cts <- intersect(names(ct_labels), union(d$ct_i, d$ct_j))
k <- length(cts)

as_matrix <- function(df, col) {
  M <- matrix(NA_real_, k, k, dimnames = list(cts, cts))
  for (r in seq_len(nrow(df))) {
    i <- df$ct_i[r]; j <- df$ct_j[r]
    if (i %in% cts && j %in% cts) { M[i, j] <- df[[col]][r]; M[j, i] <- df[[col]][r] }
  }
  M
}

R_eff   <- as_matrix(d, "r_effect")
R_res   <- as_matrix(d, "r_resid")
N_genes <- as_matrix(d, "n_genes")

stopifnot(all(is.finite(R_eff)), all(is.finite(R_res)))

# ------------------------------------------------- hierarchical clustering
# 1 - R is a valid dissimilarity whether or not R is PSD.
# The clustering feeds the cutree / cophenetic statistics only; the display
# order is the fixed lineage order.
clust <- function(R) hclust(as.dist(1 - R), method = "average")
hc_eff <- clust(R_eff)
hc_res <- clust(R_res)
cts_o  <- intersect(LINEAGE_ORDER, cts)
stopifnot(setequal(cts_o, cts))

# ------------------------------------------------------------ split matrix
# Row index counts from the TOP of the plot, so the visually LOWER-LEFT
# triangle is the one where the row's rank exceeds the column's rank.
grid <- expand.grid(col = seq_len(k), row = seq_len(k))
grid$ct_x <- cts_o[grid$col]
grid$ct_y <- cts_o[grid$row]
grid$value <- mapply(function(rr, cc) {
  if (rr == cc) NA_real_
  else if (rr > cc) R_eff[cts_o[rr], cts_o[cc]]   # lower-left  = effect
  else              R_res[cts_o[rr], cts_o[cc]]   # upper-right = residual
}, grid$row, grid$col)


# Continuous tile coordinates (row 1 at the top) so the lineage cladogram can
# be drawn in the same data units, outside the panel.
grid$x <- grid$col
grid$y <- k + 1 - grid$row

# Two DISTINCT ramps, one per triangle, so the legend title alone identifies
# which triangle is which -- no positional words baked into the figure
# (MASTER.md 9.2.1 forbids in-figure descriptive text; legend labels are
# allowed).
#
# EACH TRIANGLE IS SCALED TO ITS OWN OBSERVED RANGE, and that is not optional:
# on the real data the two quantities occupy disjoint intervals -- effect
# sharing spans [0.54, 0.96] while the expression residual correlation spans
# [0.02, 0.21]. Forced onto one shared [-1, 1] scale the effect triangle
# renders uniformly saturated and the residual triangle uniformly blank, and
# the panel shows nothing. The consequence is that block INTENSITY is not
# comparable across the diagonal; the comparison the panel supports is
# structural (is the block pattern the same?), which is the actual question.
# The two colorbars carry their own numbers, so the ranges are declared.
#
# Both quantities are strictly positive here (a large shared component -- the
# uncentered second moment's mode 1 -- sits under everything), so a
# zero-centred diverging ramp would waste half its range. The ramp is chosen
# adaptively: two-stop light-to-saturated when the data is one-signed,
# symmetric three-stop only if it actually crosses zero.
EFF_RAMP_DIV <- c("#2166AC", "#F7F7F7", "#B2182B")   # RdBu  (blue-white-red)
RES_RAMP_DIV <- c("#762A83", "#F7F7F7", "#1B7837")   # PRGn  (purple-white-green)
# Effect sharing is ONE white -> red sequential ramp (user decision
# 2026-09-15). The lineage-binned hue encoding tried on 2026-09-12 (both
# lymphoid white..purple, both myeloid white..orange, across white..grey,
# after Yazar et al. 2022 Fig. 2C) is retired: lineage is already asserted
# by the fixed row order, and one hue keeps block intensity comparable
# everywhere in the triangle.
EFF_RAMP_SEQ <- c("#F7F7F7", "#B2182B")              # white -> red
RES_RAMP_SEQ <- c("#F7F7F7", "#1B7837")              # white -> green
NA_FILL      <- "grey88"

# Scale limits come from the OFF-DIAGONAL only: the diagonal is a structural 1
# in both matrices and would otherwise swallow the whole range.
scale_for <- function(v, seq_ramp, div_ramp) {
  v <- v[is.finite(v)]
  if (min(v) >= 0) list(ramp = seq_ramp, lo = min(v), hi = max(v))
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

is_eff <- grid$row > grid$col
is_res <- grid$row < grid$col
eff_sc <- scale_for(grid$value[is_eff], EFF_RAMP_SEQ, EFF_RAMP_DIV)
res_sc <- scale_for(grid$value[is_res], RES_RAMP_SEQ, RES_RAMP_DIV)

# Effect-sharing limits are pinned to round numbers (user request 2026-09-12)
# rather than the observed [0.536, 0.956]; the data must still lie inside them
# so nothing is clipped. White (middle stop) therefore sits at 0.75. The
# residual triangle keeps its observed range (section 9.10: own scale per
# triangle).
EFF_LIMITS <- c(0.5, 1)
stopifnot(eff_sc$lo >= EFF_LIMITS[1], eff_sc$hi <= EFF_LIMITS[2])
eff_sc$lo <- EFF_LIMITS[1]; eff_sc$hi <- EFF_LIMITS[2]
eff_sc$breaks <- seq(EFF_LIMITS[1], EFF_LIMITS[2], by = 0.1)

grid$hex <- NA_character_
grid$hex[is_eff] <- ramp_hex(grid$value[is_eff], eff_sc)
grid$hex[is_res] <- ramp_hex(grid$value[is_res], res_sc)
grid$hex[is.na(grid$value)] <- NA_FILL

# ------------------------------------------------------- lineage cladogram
# A-priori annotation tree of the nine cell types, after the OneK1K lineage
# diagram (Yazar et al. 2022 Science Fig. 1D; ref/cell_lineage.png):
#   PBMC -> Myeloid  -> DC, Monocyte -> {classical, non-classical}
#        -> Lymphoid -> B cells -> {plasma, memory B, naive B}
#                    -> Sub-lymphoid -> NK, T cells -> {CD4, CD8}
# Advisor feedback 2026-09-16 (user: draw the tree from the lineage
# annotation, not from the data). `h` is the node's level above the leaves;
# nothing about the sharing matrix enters, so the tree makes no claim about
# which blocks the DATA join first (that split is unresolved: doc section 8b).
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
# The tree must read top-to-bottom in exactly the display order.
stopifnot(identical(tree_leaves(lineage_tree), cts_o))

# The tree hangs off the LEFT edge, i.e. the effect-sharing triangle: lineage
# annotates the fine-mapped effect sharing, not the expression residual
# (advisor feedback 2026-09-16). It grows leftwards; row labels move right.
TREE_X0 <- 0.5 - 0.15                      # leaves start just left of the tiles
TREE_HX <- c(0, 1.5, 2.8, 4.1, 4.9)        # x offset of level h = 0..4, tile units
TREE_CM <- 7.5                             # left margin reserved for the tree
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
  # Label sits inside the clade, left-aligned against the node's bar (the
  # clade opens rightwards), centred in the OPEN gap between the first child's
  # lowest leaf and the second child's highest leaf, so it clears every line
  # by at least half a tile minus the text height (visual audit 2026-09-16).
  # A node with more than two children (B cells) has no open gap that reads as
  # its own -- a label between two of three sibling branches looks like it
  # belongs to that pair -- so it goes ABOVE the first branch, outside the clade
  # (user request 2026-09-16).
  lab_y <- if (length(ch) > 2) ch[[1]]$hi + 0.35 else (ch[[1]]$lo + ch[[2]]$hi) / 2
  if (!is.na(n$label)) tree_lab[[length(tree_lab) + 1]] <<-
    data.frame(x = xs + 0.14, y = lab_y, label = n$label)
  list(x = xs, y = (min(ys) + max(ys)) / 2,
       lo = min(vapply(ch, function(kid) kid$lo, 0)),
       hi = max(vapply(ch, function(kid) kid$hi, 0)))
}
invisible(tree_walk(lineage_tree))
tree_seg <- do.call(rbind, tree_seg)
tree_lab <- do.call(rbind, tree_lab)

heat <- ggplot(grid, aes(x, y)) +
  geom_tile(aes(fill = hex), color = "white", linewidth = 0.4) +
  scale_fill_identity() +
  geom_segment(data = tree_seg, aes(x = x, xend = xend, y = y, yend = yend),
               inherit.aes = FALSE, color = "grey25", linewidth = 0.5,
               lineend = "square") +
  geom_text(data = tree_lab, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 0.5, size = 3.3,
            color = "grey25") +
  scale_x_continuous(breaks = seq_len(k), labels = unname(ct_labels[cts_o]), name = NULL) +
  scale_y_continuous(breaks = seq_len(k), labels = rev(unname(ct_labels[cts_o])), name = NULL,
                     position = "right") +
  # The cladogram lives outside the panel (clip off) in the left margin, so
  # the axis lines stop at the tiles.
  coord_fixed(xlim = c(0.5, k + 0.5), ylim = c(0.5, k + 0.5), expand = FALSE,
              clip = "off") +
  fig_theme(base_size = 12) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.ticks      = element_blank(),
    plot.margin     = margin(t = 2, r = 2, b = 2, l = 2 + TREE_CM * 72.27 / 2.54, unit = "pt")
  )

# ------------------------------------------------------------ legends
# Hand-built colorbars, one per ramp. scale_fill_identity() carries no guide,
# so the two keys are drawn as narrow raster strips and assembled with cowplot.
colorbar <- function(sc, title) {
  bar <- data.frame(v = seq(sc$lo, sc$hi, length.out = 256))
  bar$hex <- ramp_hex(bar$v, sc)
  brk <- if (!is.null(sc$breaks)) sc$breaks else pretty(c(sc$lo, sc$hi), n = 3)
  brk <- brk[brk >= sc$lo & brk <= sc$hi]
  ggplot(bar, aes(x = v, y = 1, fill = hex)) +
    geom_tile() +
    scale_fill_identity() +
    scale_x_continuous(breaks = brk, expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = title, y = NULL) +
    theme_classic(base_size = 11) +
    theme(
      axis.title.x = element_text(size = 11, margin = margin(t = 3)),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line    = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      plot.margin  = margin(2, 8, 2, 8)
    )
}


# Spacers keep the two keys off the canvas edges and off each other -- at full
# width their end tick labels collide. Both keys are one strip tall.
key_of <- function(sc, title) plot_grid(NULL, colorbar(sc, title), NULL,
                                        ncol = 1, rel_heights = c(0.5, 1.3, 0.5))
legends <- plot_grid(
  NULL, key_of(eff_sc, "Fine-mapped effect sharing"),
  NULL, key_of(res_sc, "Expression residual correlation"),
  NULL,
  nrow = 1, rel_widths = c(7.0, 6.2, 1.2, 6.2, 19 + TREE_CM - 20.6))  # cm; keys sit under the tiles

# ------------------------------------------------- no DATA-DRIVEN dendrogram
# The tree beside the rows is the a-priori lineage cladogram built above. NO
# DATA-DRIVEN DENDROGRAM IS DRAWN, and since 2026-09-12 the clustering does not
# supply the row / column order either (rows are fixed to LINEAGE_ORDER). The
# tree's DEEP SPLIT (which two of the three blocks join first) is not supported
# by the data: bootstrap over genes gives 57/43 on the primary CS and flips to
# 36/64 on all CS-pass effects, and it flips across linkage methods too. See
# docs/real_data_stage12_ct_sharing.md section 8b and
# scripts/bootstrap_dendrogram_support.py.
#
# The three-block partition itself IS supported (78.1% bootstrap) and is
# reported via cutree(k = 3) in the stats file, where it is checked against
# the a-priori lineage blocks.

fig <- plot_grid(heat, legends, ncol = 1, rel_heights = c(9, 1.7))
fig <- ggdraw(fig) + draw_label("D", x = 0.012, y = 0.985,
                                hjust = 0, vjust = 1,
                                fontface = "bold", size = 18)

ggsave(OUT, fig, width = 19 + TREE_CM, height = 19.5, units = "cm", dpi = 600, bg = "white")
cat("wrote", OUT, "\n")

# -------------------------------------------------- numbers for the prose
# Never rendered into the PNG (MASTER.md 9.2.1: no in-figure descriptive text).
offdiag <- function(M) M[lower.tri(M)]
coph <- function(hc) as.vector(cophenetic(hc))

grp <- cutree(hc_eff, k = 3)
stats <- data.frame(
  quantity = c(
    "spearman_offdiag_effect_vs_resid",
    "pearson_offdiag_effect_vs_resid",
    "cophenetic_corr_effect_vs_resid_dendrogram",
    "cutree_k3_clusters",
    "n_genes_min_offdiag",
    "n_genes_median_offdiag",
    "n_genes_max_offdiag"),
  value = c(
    sprintf("%.4f", cor(offdiag(R_eff), offdiag(R_res), method = "spearman")),
    sprintf("%.4f", cor(offdiag(R_eff), offdiag(R_res), method = "pearson")),
    sprintf("%.4f", cor(coph(hc_eff), coph(hc_res), method = "pearson")),
    paste(sprintf("%s=%d", names(grp), grp), collapse = "; "),
    sprintf("%d", as.integer(min(offdiag(N_genes)))),
    sprintf("%d", as.integer(median(offdiag(N_genes)))),
    sprintf("%d", as.integer(max(offdiag(N_genes))))),
  stringsAsFactors = FALSE)

if (file.exists(EIGEN)) {
  e <- read.delim(EIGEN, stringsAsFactors = FALSE)
  for (m in 1:3) {
    em <- e[e$mode == m, ]
    if (!nrow(em)) next
    stats <- rbind(stats, data.frame(
      quantity = sprintf("sharing_mode%d_var_explained", m),
      value    = sprintf("%.4f", em$var_explained[1]), stringsAsFactors = FALSE))
    stats <- rbind(stats, data.frame(
      quantity = sprintf("sharing_mode%d_loadings", m),
      value    = paste(sprintf("%s:%+.2f", em$cell_type, em$loading), collapse = " "),
      stringsAsFactors = FALSE))
  }
}

# Lineage blocks the display order asserts; does the unsupervised partition
# coincide with them? (Partition equality, label-free.)
lineage_blocks <- list(c("T4", "T8", "NK"), c("Plasma", "BMem", "BIN"),
                       c("MonoC", "MonoNC", "DC"))
part_of <- function(g) sort(vapply(split(names(g), g),
                                   function(x) paste(sort(x), collapse = ","), ""))
part_lin <- sort(vapply(lineage_blocks, function(x) paste(sort(x), collapse = ","), ""))
k3_match <- identical(unname(part_of(grp)), unname(part_lin))

stats <- rbind(stats,
  data.frame(quantity = "cutree_k3_matches_lineage_blocks",
             value    = ifelse(k3_match, "TRUE", "FALSE"), stringsAsFactors = FALSE),
  data.frame(quantity = "hclust_order_effect",
             value    = paste(cts[hc_eff$order], collapse = " "), stringsAsFactors = FALSE),
  data.frame(quantity = "display_order",
             value    = paste(cts_o, collapse = " "), stringsAsFactors = FALSE))

write.table(stats, STATS, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", STATS, "\n\n")
print(stats, right = FALSE)
