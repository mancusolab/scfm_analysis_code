# PTPN2 locus figure: Dand 2025 psoriasis GWAS Manhattan stacked on the
# per-cell-type marginal PTPN2 eQTL Manhattans and a gene track.
#
# Grey dashed line + diamond: scFM lead variant rs559406, which is also the
# psoriasis GWAS lead SNP. In the marginal tracks the diamond is red in the
# scFM effect cell types and grey in the others; the legend shows the open
# diamond shape only.
# No title / subtitle / caption in the figure.
#
# Args (optional): window_lo_bp window_hi_bp out_png mode
#   "NA" keeps a default. mode = "ld" colours points by r2 with the scFM lead
#   variant (from the residualised OneK1K genotypes) instead of by cell type.
#   mode = "abc" writes the multi-panel figure: the locus plot as panel A and,
#   underneath it, panel B = posterior inclusion probability of the lead
#   variant under SuSiE (maximum across cell types), mvSuSiE and scFM;
#   panel C = scFM p_i against mvSuSiE lfsr per cell type, the PNG written by
#   plot_ptpn2_active_celltypes.py (run that first).
#   mode = "bar" writes the one-panel manuscript figure (layout of
#   ref/rainbow_bar.png): the locus plot with, right of the nine marginal
#   association tracks and aligned to them, one horizontal bar per cell type
#   for scFM p_i (the share of the effect in that cell type) and the scFM
#   active-cell-type cutoff 1 / (2k); a black asterisk right of a bar marks a
#   cell type that passes the cutoff. No panel B or C, no panel letter.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)

ROOT  <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2"
IRF7  <- file.path(ROOT, "real_data/07_case_studies/PTPN2")  # case-study folder
ENSG  <- "ENSG00000175354"
TOP_SNP <- "chr18_12857002_G_T_b37"  # rs559406

MARG_TSV <- file.path(IRF7, "output/locus_ptpn2_marginal.tsv")
GWAS_TSV <- file.path(IRF7, "output/dand2025_gwas_plot.tsv")
ACT_TSV  <- file.path(ROOT, "real_data/01_run_methods/output/scfm",
                      paste0(ENSG, ".active_cell_types.tsv"))
GINFO    <- "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/data/gene_info_grch37_genecode_with_strand.tsv"

CT_ORDER <- c("T4","T8","NK","Plasma","BMem","BIN","MonoC","MonoNC","DC")
ct_colors <- c(T4="#8B4789", T8="#4682B4", NK="#228B22",
               Plasma="#98FB98", BMem="#FFD700", BIN="#FFA500",
               MonoC="#FF8C00", MonoNC="#CD853F", DC="#DC143C")

# ---- data ----
marg <- read.delim(MARG_TSV, stringsAsFactors = FALSE)
gwas <- read.delim(GWAS_TSV, stringsAsFactors = FALSE)
gwas <- gwas[!is.na(gwas$p) & gwas$p > 0, ]
gwas$neglog10p <- -log10(gwas$p)

num_arg <- function(i, default) {
  v <- if (length(args) >= i) suppressWarnings(as.numeric(args[i])) else NA
  if (is.na(v)) default else v
}
window_lo <- num_arg(1, min(marg$pos))
window_hi <- num_arg(2, max(marg$pos))
LD_MODE   <- length(args) >= 4 && args[4] == "ld"
ABC_MODE  <- length(args) >= 4 && args[4] == "abc"
BAR_MODE  <- length(args) >= 4 && args[4] == "bar"
BIG       <- ABC_MODE || BAR_MODE          # manuscript text scale and label layout
OUT_PNG   <- if (length(args) >= 3 && args[3] != "NA") args[3] else
  file.path(IRF7, if (LD_MODE) "output/ptpn2_gwas_eqtl_locuszoom_ld.png" else
                  if (ABC_MODE) "output/ptpn2_locus_panelABC.png" else
                  if (BAR_MODE) "output/ptpn2_locus_scfm_bar.png" else
                    "output/ptpn2_gwas_eqtl_locuszoom.png")

# ---- LD with the scFM lead variant (LD mode only) ----
ld_levels <- c("0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1")
ld_cols   <- c("0-0.2" = "#357EBD", "0.2-0.4" = "#46B8DA", "0.4-0.6" = "#5CB85C",
               "0.6-0.8" = "#EEA236", "0.8-1" = "#D43F3A")
if (LD_MODE) {
  GENO_TSV <- file.path("/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype",
                        ENSG, paste0(ENSG, ".geno.resid.tsv"))
  idmap <- unique(marg[, c("snp_idx", "snp_id", "pos")])
  idmap <- idmap[order(idmap$snp_idx), ]
  geno <- matrix(scan(GENO_TSV, quiet = TRUE), ncol = nrow(idmap), byrow = TRUE)
  stopifnot(all(idmap$snp_idx == seq_len(nrow(idmap)) - 1))
  idmap$r2 <- as.numeric(cor(geno[, match(TOP_SNP, idmap$snp_id)], geno))^2
  rm(geno)
  bin <- function(r2) factor(as.character(cut(r2, c(0, 0.2, 0.4, 0.6, 0.8, 1),
                                              labels = ld_levels, include.lowest = TRUE)),
                             levels = ld_levels)
  marg$r2 <- idmap$r2[match(marg$snp_id, idmap$snp_id)]
  gwas$r2 <- idmap$r2[match(gwas$pos, idmap$pos)]
  marg$ld_bin <- bin(marg$r2); gwas$ld_bin <- bin(gwas$r2)
  # draw high-r2 points last so they stay visible
  marg <- marg[order(marg$r2, na.last = FALSE), ]
  gwas <- gwas[order(gwas$r2, na.last = FALSE), ]
  cat(sprintf("LD mode: r2 with %s for %d eQTL SNPs; %d of %d GWAS SNPs matched\n",
              TOP_SNP, nrow(idmap), sum(!is.na(gwas$r2)), nrow(gwas)))
}

marg <- marg[marg$pos >= window_lo & marg$pos <= window_hi, ]
gwas <- gwas[gwas$pos >= window_lo & gwas$pos <= window_hi, ]
chrom   <- marg$chrom[1]
top_pos <- as.numeric(strsplit(TOP_SNP, "_")[[1]][2])
cat(sprintf("window %.3f-%.3f Mb; %d GWAS SNPs; %d eQTL SNPs per cell type\n",
            window_lo / 1e6, window_hi / 1e6, nrow(gwas),
            length(unique(marg$snp_id))))

cts_present <- intersect(CT_ORDER, unique(marg$cell_type))
marg$cell_type <- factor(marg$cell_type, levels = cts_present)

act <- read.delim(ACT_TSV, stringsAsFactors = FALSE)
act <- act[act$top_pip_snp == TOP_SNP, , drop = FALSE]
if (nrow(act) != 1) stop("expected one scFM credible set led by ", TOP_SNP)
m_active <- vapply(cts_present, function(ct) as.integer(act[[paste0("m_", ct)]]) == 1,
                   logical(1))
cat("scFM active cell types:", paste(cts_present[m_active], collapse = ", "), "\n")

# ---- text scale ----
# abc and bar modes are manuscript figures: 14 in wide, printed at 17.4 cm,
# so base 16 prints at about 8 pt with 6 pt ticks. Other modes keep base 11.
BS     <- if (BIG) 16 else 11
TS     <- BS / 11                         # multiplier for geom_text sizes
LEG    <- if (BIG) 3.6 else 2.9      # legend text size (before TS)
# the larger abc legend text needs the lead-variant label on two lines
lead_lab <- if (BIG) "scFM lead variant\n(rs559406)" else "scFM lead variant (rs559406)"
# bar mode: the margin holds the track names only; the bars and the legend are
# in their own column, BAR_W wide relative to the locus column.
BAR_W  <- 0.26
MARGIN <- if (BAR_MODE) 0.27 else if (ABC_MODE) 0.34 else 0.28    # right margin, fraction of the window
y_breaks <- if (BIG) function(l) pretty(c(0, l[2] / 1.2), n = 2) else waiver()

# ---- shared x geometry (right margin holds labels and the legend) ----
xrange  <- (window_hi - window_lo) / 1e6
xlim_lo <- window_lo / 1e6
xlim_hi <- window_hi / 1e6 + xrange * MARGIN
shape_x <- window_hi / 1e6 + xrange * 0.025
text_x  <- window_hi / 1e6 + xrange * (if (BIG) 0.075 else 0.055)
# cell type name and its star: star first (default) or name first (abc mode)
name_x  <- if (BIG) shape_x else text_x
# abc mode: the star follows each name, so its x is the name's start plus the
# name's printed width (inches -> x units; the panel is about 13 in wide).
name_width <- function(lab) vapply(lab, function(z) grid::convertWidth(
  grid::grobWidth(grid::textGrob(z, gp = grid::gpar(fontsize = 3.2 * TS * .pt,
                                                    fontface = "bold"))),
  "in", valueOnly = TRUE), numeric(1))
PANEL_IN <- if (BAR_MODE) 13 / (1 + BAR_W) else 13   # panel width, inches
star_x_for <- function(lab) if (BIG)
  shape_x + (name_width(lab) + 0.16) * (1 + MARGIN) * xrange / PANEL_IN else
  rep(shape_x, length(lab))
x_breaks <- if (BIG) function(l) {
  b <- pretty(c(window_lo, window_hi) / 1e6, n = 5)
  b[b >= window_lo / 1e6 & b <= window_hi / 1e6]
} else waiver()
x_scale <- scale_x_continuous(limits = c(xlim_lo, xlim_hi), breaks = x_breaks,
                              expand = expansion(mult = c(0.005, 0)))
lead_vline <- geom_vline(xintercept = top_pos / 1e6, linetype = "dashed",
                         color = "grey45", linewidth = 0.4)
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
# Row labels (and stars) sit at this fraction of the y range above each row's
# baseline, so each name reads against its own track, not the one above.
LAB_FRAC <- 0.30

# ---- row 1: GWAS ----
gw_top <- gwas[gwas$pos == top_pos, , drop = FALSE]
gw_ymax <- max(gwas$neglog10p)
panel_gwas <- ggplot(gwas, aes(x = pos / 1e6, y = neglog10p)) +
  lead_vline +
  # genome-wide significance, p = 5e-8, drawn over the data window only
  annotate("segment", x = window_lo / 1e6, xend = window_hi / 1e6,
           y = -log10(5e-8), yend = -log10(5e-8),
           linetype = "dashed", color = "#B22222", linewidth = 0.4) +
  annotate("text", x = window_lo / 1e6, y = -log10(5e-8),
           label = "italic(p) == 5 %*% 10^-8", parse = TRUE,
           hjust = 0, vjust = -0.35, size = 2.7 * TS, color = "#B22222") +
  (if (LD_MODE) geom_point(aes(color = ld_bin), size = 0.6, alpha = 0.8)
   else geom_point(size = 0.6, alpha = 0.7, color = "grey25")) +
  (if (LD_MODE) scale_color_manual(values = ld_cols, na.value = "grey78",
                                   guide = "none", drop = FALSE) else NULL) +
  geom_point(data = gw_top, shape = 23, size = 2.2, fill = "#FF6B6B",
             color = "black", stroke = 0.5) +
  annotate("text", x = shape_x, y = gw_ymax * LAB_FRAC,
           label = "Psoriasis GWAS", hjust = 0, fontface = "bold", size = 3.2 * TS,
           color = "grey15") +
  x_scale +
  scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(0.02, 0.20))) +
  labs(x = NULL, y = expression(-log[10]~italic(p))) +
  theme_classic(base_size = BS) + no_x +
  theme(plot.margin = margin(t = if (ABC_MODE) 30 else 8, r = 8, b = 2, l = 8))

# ---- rows 2-10: marginal eQTL per cell type ----
top_snp_marg <- marg[marg$snp_id == TOP_SNP, ]
ymax_global  <- max(marg$neglog10p, na.rm = TRUE)
ct_label_df <- data.frame(
  cell_type = factor(cts_present, levels = cts_present),
  y_label   = ymax_global * LAB_FRAC,
  label     = cts_present
)
star_df <- data.frame(
  cell_type = factor(cts_present[m_active], levels = cts_present),
  x = star_x_for(cts_present[m_active]),
  y = rep(ymax_global * LAB_FRAC, sum(m_active))
)
panel_eqtl <- ggplot(marg, aes(x = pos / 1e6, y = neglog10p)) +
  lead_vline +
  (if (LD_MODE) geom_point(aes(color = ld_bin), size = 0.6, alpha = 0.8)
   else geom_point(aes(color = cell_type), size = 0.6, alpha = 0.7)) +
  # lead variant: red in the scFM effect cell types, grey in the others
  geom_point(data = top_snp_marg, aes(x = pos / 1e6, y = neglog10p),
             shape = 23, size = 2.2, color = "black", stroke = 0.5,
             fill = ifelse(m_active[as.character(top_snp_marg$cell_type)],
                           "#FF6B6B", "#c8c6bd"),
             inherit.aes = FALSE) +
  geom_text(data = ct_label_df,
            aes(x = name_x, y = y_label, label = label),
            color = ct_colors[cts_present],
            hjust = 0, fontface = "bold", size = 3.2 * TS, inherit.aes = FALSE,
            show.legend = FALSE) +
  # bar mode marks the scFM effect cell types on the bars instead
  (if (!BAR_MODE) geom_text(data = star_df, aes(x = x, y = y), label = "★",
            color = "#FF6B6B", size = 6.5 * TS, hjust = 0, fontface = "bold",
            inherit.aes = FALSE, show.legend = FALSE)) +
  facet_wrap(~ cell_type, ncol = 1, scales = "fixed") +
  (if (LD_MODE) scale_color_manual(values = ld_cols, na.value = "grey78",
                                   guide = "none", drop = FALSE)
   else scale_color_manual(values = ct_colors[cts_present], guide = "none")) +
  x_scale +
  scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(0.02, 0.20))) +
  labs(x = NULL, y = expression(-log[10]~italic(p))) +
  theme_classic(base_size = BS) + no_x +
  theme(strip.background = element_blank(), strip.text = element_blank(),
        panel.spacing.y = unit(0.25, "lines"),
        plot.margin = margin(t = 2, r = 8, b = 0, l = 8))

# ---- row 11: gene track ----
gi <- read.delim(GINFO, header = FALSE, stringsAsFactors = FALSE,
                 col.names = c("ensg","chrom","symbol","cis_lo",
                               "cis_hi","strand","tss_lo","tss_hi"))
gi_w <- gi[gi$chrom == as.character(chrom) &
           gi$tss_hi >= window_lo & gi$tss_lo <= window_hi, ]
non_coding_pat <- "(^(RP11-|AC[0-9]|AL[0-9]|CTD-|LINC|RNU|MIR|SNOR|VTRNA|HCG[0-9]|Y_RNA))|(P[0-9]+$)|(-AS[0-9]+$)"
gi_w$is_clutter <- grepl(non_coding_pat, gi_w$symbol)
gi_w$is_egene   <- gi_w$ensg == ENSG
gi_keep <- subset(gi_w, !is_clutter | is_egene)
gi_keep$dist <- abs((gi_keep$tss_lo + gi_keep$tss_hi) / 2 - top_pos)
gi_keep <- gi_keep[order(gi_keep$dist), , drop = FALSE]
gi_keep <- gi_keep[(seq_len(nrow(gi_keep)) <= 10) | gi_keep$is_egene, , drop = FALSE]
gi_keep$x1 <- pmax(gi_keep$tss_lo, window_lo) / 1e6
gi_keep$x2 <- pmin(gi_keep$tss_hi, window_hi) / 1e6

row_gap <- 0.04 * xrange
rows <- numeric(0)
gi_keep <- gi_keep[order(gi_keep$tss_lo), , drop = FALSE]
gi_keep$row <- NA_integer_
for (i in seq_len(nrow(gi_keep))) {
  placed <- FALSE
  for (r in seq_along(rows)) {
    if (gi_keep$x1[i] >= rows[r] + row_gap) {
      gi_keep$row[i] <- r; rows[r] <- gi_keep$x2[i]; placed <- TRUE; break
    }
  }
  if (!placed) {
    rows[length(rows) + 1] <- gi_keep$x2[i]
    gi_keep$row[i] <- length(rows)
  }
}
gi_keep$y <- gi_keep$row * 0.7
y_top  <- max(gi_keep$y) + 0.45
n_leg  <- if (LD_MODE) 5 else 2
y_step <- min(0.95, (y_top - 0.3) / (n_leg - 0.8))

# LD colour key (LD mode): a header row and two rows of colour squares.
ld_key <- list()
if (LD_MODE) {
  y_top0 <- max(gi_keep$y) + 0.45
  ys <- y_top0 - (2:4) * min(0.95, (y_top0 - 0.3) / 4.2)
  key <- data.frame(
    lab = c(ld_levels, "no data"),
    col = c(unname(ld_cols), "grey78"),
    x   = shape_x + xrange * c(0.008, 0.085, 0.162, 0.008, 0.085, 0.162),
    y   = rep(ys[2:3], each = 3),
    stringsAsFactors = FALSE)
  ld_key <- list(
    annotate("text", x = shape_x, y = ys[1],
             label = "italic(r)^2 ~ 'with scFM lead variant'", parse = TRUE,
             hjust = 0, size = 2.9, color = "grey25"),
    annotate("point", x = key$x, y = key$y, shape = 22, size = 2.6,
             fill = key$col, color = "grey30", stroke = 0.3),
    annotate("text", x = key$x + xrange * 0.014, y = key$y, label = key$lab,
             hjust = 0, size = 2.6, color = "grey25"))
}

# Legend rows in the right margin: star, diamond.
leg_y <- y_top - (0:(n_leg - 1)) * y_step
panel_genes <- ggplot() +
  lead_vline +
  geom_rect(data = gi_keep,
            aes(xmin = x1, xmax = x2, ymin = y - 0.13, ymax = y + 0.13,
                fill = is_egene),
            color = "black", linewidth = 0.25) +
  geom_segment(data = gi_keep,
               aes(x = ifelse(strand == "+", x1, x2),
                   xend = ifelse(strand == "+", x2, x1), y = y, yend = y),
               arrow = arrow(length = unit(0.06, "inches"), type = "closed"),
               color = "white", linewidth = 0.4) +
  # gene name above its box, kept inside the data window
  geom_text(data = gi_keep,
            aes(x = pmin(pmax((x1 + x2) / 2, window_lo / 1e6 + (if (BAR_MODE) 0.065 else 0.03) * xrange),
                         window_hi / 1e6 - 0.03 * xrange),
                y = y + 0.19, label = symbol,
                fontface = ifelse(is_egene, "bold", "plain")),
            size = 3.0 * TS, color = "black", vjust = 0) +
  annotate("point", x = top_pos / 1e6, y = 0.35, shape = 23, size = 2.6,
           fill = "#FF6B6B", color = "black", stroke = 0.5) +
  # legend (bar mode: drawn under the bars instead)
  (if (!BAR_MODE) list(
    annotate("text", x = shape_x, y = leg_y[1], label = "★",
             color = "#FF6B6B", size = 6.5 * TS, hjust = 0, fontface = "bold"),
    annotate("text", x = text_x, y = leg_y[1], label = "scFM effect cell type",
             hjust = 0, size = LEG * TS, color = "grey25"),
    annotate("point", x = shape_x + xrange * 0.008, y = leg_y[2], shape = 23,
             size = if (BIG) 3.4 else 2.4, fill = "white", color = "black", stroke = 0.5),
    annotate("text", x = text_x, y = leg_y[2], label = lead_lab,
             hjust = 0, size = LEG * TS, color = "grey25"))) +
  scale_fill_manual(values = c(`TRUE` = "#FF6B6B", `FALSE` = "grey85"),
                    guide = "none") +
  x_scale +
  scale_y_continuous(limits = c(0, max(gi_keep$y) + 0.6)) +
  ld_key +
  labs(x = sprintf("Position on chromosome %s (Mb)", chrom), y = NULL) +
  theme_classic(base_size = BS) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        plot.margin = margin(t = 0, r = 8, b = 8, l = 8))

# ---- compose ----
n_ct <- length(cts_present)
REL_H <- c(if (BIG) 2.4 else 1.5, n_ct * 1.0, if (LD_MODE) 3.2 else if (BIG) 2.8 else 2.4)
if (!BAR_MODE) combined <- plot_grid(panel_gwas, panel_eqtl, panel_genes, ncol = 1,
                                     rel_heights = REL_H, align = "v", axis = "lr")
fig_h <- 1.0 + (n_ct + 1.5) * 0.78 + if (LD_MODE) 3.3 else if (ABC_MODE) 3.7 else 2.6

# ---- bar mode: scFM p_i per cell type, right of the marginal tracks ----
if (BAR_MODE) {
  source(file.path(ROOT, "sim/_style/method_palette.R"))
  # p_i: share of the effect led by the lead variant in each cell type
  ld <- read.delim(file.path(ROOT, "real_data/01_run_methods/output/scfm",
                             paste0(ENSG, ".entropy.tsv")),
                   stringsAsFactors = FALSE)
  ld <- ld[ld$top_pip_snp == TOP_SNP, ]
  stopifnot(length(unique(ld$effect)) == 1, all(cts_present %in% ld$cell_type))
  P_CUT <- 1 / (2 * length(CT_ORDER))      # scFM active if p_i >= 1 / (2k)
  bar_df <- data.frame(cell_type = factor(cts_present, levels = cts_present),
                       p_i = ld$p_i[match(cts_present, ld$cell_type)])
  bar_df$active <- bar_df$p_i >= P_CUT
  stopifnot(identical(unname(bar_df$active), unname(m_active)))   # bars agree with the stars
  cat("scFM p_i:", paste(sprintf("%s %.3f", cts_present, bar_df$p_i), collapse = ", "), "\n")
  cut_lab <- data.frame(cell_type = factor(cts_present[1], levels = cts_present),
                        x = P_CUT, y = 1.66)
  panel_bar <- ggplot(bar_df, aes(x = p_i, y = 1)) +
    geom_col(aes(fill = active), orientation = "y", width = 0.5) +
    geom_vline(xintercept = P_CUT, linetype = "dashed", color = "grey35", linewidth = 0.4) +
    # black asterisk right of each bar that passes the cutoff
    geom_text(data = bar_df[bar_df$active, ], label = "*", hjust = -0.5, vjust = 0.78,
              size = 6.5 * TS, color = "black") +
    geom_text(data = cut_lab, aes(x = x, y = y), label = "scFM cutoff", hjust = -0.08,
              vjust = 0.5, size = 2.9 * TS, fontface = "italic", color = "grey35") +
    facet_wrap(~ cell_type, ncol = 1, scales = "fixed") +
    scale_fill_manual(values = c(`TRUE` = unname(method_colors["scfm"]), `FALSE` = "#c8c6bd"),
                      guide = "none") +
    scale_x_continuous(breaks = c(0, 0.2, 0.4), labels = c("0", "0.2", "0.4"),
                       expand = expansion(mult = c(0, 0.13))) +
    # bar centred at the height of the track names
    scale_y_continuous(limits = c(0.6, 1.85), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = BS) +
    theme(strip.background = element_blank(), strip.text = element_blank(),
          panel.spacing.y = unit(0.25, "lines"),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(t = 2, r = 14, b = 0, l = 8))
  bar_head <- ggdraw() +
    draw_label(expression(bold("scFM") ~ bolditalic(p)[bolditalic(i)]), x = 0.5, y = 0.22,
               hjust = 0.5, vjust = 0, size = 3.2 * TS * .pt, colour = "grey15")
  bar_leg <- ggplot() +
    annotate("text", x = 0.06, y = 0.72, label = "*", color = "black",
             size = 6.5 * TS, hjust = 0.5, vjust = 0.78) +
    annotate("text", x = 0.16, y = 0.72, label = "scFM effect cell type",
             hjust = 0, size = LEG * TS, color = "grey25") +
    annotate("point", x = 0.06, y = 0.42, shape = 23, size = 3.4, fill = "white",
             color = "black", stroke = 0.5) +
    annotate("text", x = 0.16, y = 0.42, label = lead_lab, hjust = 0, lineheight = 0.95,
             size = LEG * TS, color = "grey25") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void()
  # The three locus rows share their left and right edges; the bar panels then
  # take the top and bottom edges of the nine marginal tracks.
  left <- align_plots(panel_gwas, panel_eqtl, panel_genes, align = "v", axis = "lr")
  mid  <- align_plots(left[[2]], panel_bar, align = "h", axis = "tb")
  REL_W <- c(1, BAR_W)
  combined <- plot_grid(
    plot_grid(left[[1]], bar_head, nrow = 1, rel_widths = REL_W),
    plot_grid(mid[[1]],  mid[[2]], nrow = 1, rel_widths = REL_W),
    plot_grid(left[[3]], bar_leg,  nrow = 1, rel_widths = REL_W),
    ncol = 1, rel_heights = REL_H)
  fig_h <- 1.0 + (n_ct + 1.5) * 0.62 + 2.7
}

# ---- panel B (abc mode): PIP of the lead variant under each method ----
if (ABC_MODE) {
  source(file.path(ROOT, "sim/_style/method_palette.R"))
  RUN <- file.path(ROOT, "real_data/01_run_methods/output")
  lead_row <- function(path) {
    d <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    d <- d[d$SNPID == TOP_SNP, , drop = FALSE]
    if (nrow(d) != 1) stop("lead variant not found once in ", path)
    d
  }
  su <- lead_row(file.path(RUN, "susie", paste0(ENSG, ".susie.pip.all.tsv")))
  # SuSiE real-data PIP = maximum across the per-cell-type fits.
  stopifnot(isTRUE(all.equal(su$pip_all, max(unlist(su[, CT_ORDER])))))
  mv <- lead_row(file.path(RUN, "mvsusie", paste0(ENSG, ".mvsusie.pip.all.tsv")))
  sc <- lead_row(file.path(RUN, "scfm",
                           paste0(ENSG, ".scfm.checknull.pip.all.tsv")))
  # Credible-set membership of the lead variant under each method.
  cs_idx <- function(path, col) {
    if (!file.exists(path) || file.size(path) == 0) return(integer(0))
    d <- read.delim(path, header = is.character(col), stringsAsFactors = FALSE)
    d[[col]]
  }
  in_cs <- c(
    susie = any(vapply(0:8, function(j) su$SNPIndex %in% cs_idx(
      file.path(RUN, "susie",
                sprintf("%s.susie.res.cs.celltype%d.tsv", ENSG, j)), "SNPIndex"),
      logical(1))),
    mv_susie = mv$SNPIndex %in% cs_idx(   # 0-based index, no header
      file.path(RUN, "mvsusie", paste0(ENSG, ".mvsusie.res.cs.pip.tsv")), 3L),
    scfm = sc$SNPIndex %in% cs_idx(
      file.path(RUN, "scfm", paste0(ENSG, ".check_null.cs.tsv")), "SNPIndex"))
  b_levels <- intersect(method_levels, c("susie", "mv_susie", "scfm"))
  pip_df <- data.frame(
    method = factor(b_levels, levels = b_levels),
    pip    = c(susie = su$pip_all, mv_susie = mv$pip_all, scfm = sc$pip_all)[b_levels],
    in_cs  = in_cs[b_levels])
  pip_df$fill <- ifelse(pip_df$in_cs, method_colors[b_levels], "white")
  cat("panel B:", paste(sprintf("%s PIP %.4f, in credible set %s",
                                method_labels[b_levels], pip_df$pip, pip_df$in_cs),
                        collapse = "; "), "\n")
  # Lollipop: stick + diamond; filled = in a credible set, open = not.
  key <- data.frame(x = 0.62, y = c(1.27, 1.14), fill = c("grey35", "white"),
                    lab = c("In a credible set", "Not in a credible set"))
  panel_b <- ggplot(pip_df, aes(x = as.numeric(method), y = pip)) +
    geom_segment(aes(xend = as.numeric(method), y = 0, yend = pip, color = method),
                 linewidth = 1.1) +
    geom_point(aes(color = method, fill = fill), shape = 23, size = 5, stroke = 1.2) +
    geom_text(aes(label = sprintf("%.3f", pip), color = method),
              hjust = 0, nudge_x = 0.13, size = 3.6 * TS, fontface = "bold") +
    geom_point(data = key, aes(x = x, y = y, fill = fill), shape = 23, size = 3.8,
               color = "grey35", stroke = 0.8) +
    geom_text(data = key, aes(x = x + 0.15, y = y, label = lab), hjust = 0,
              size = LEG * TS, color = "grey25") +
    scale_color_manual(values = method_colors[b_levels], guide = "none") +
    scale_fill_identity() +
    scale_x_continuous(breaks = seq_along(b_levels), labels = method_labels[b_levels],
                       limits = c(0.5, length(b_levels) + 0.6)) +
    scale_y_continuous(limits = c(0, 1.32), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "PIP") +
    theme_classic(base_size = BS) +
    theme(axis.text.x = element_text(color = "black", size = BS),
          plot.margin = margin(t = 14, r = 8, b = 8, l = 8))
  # Panel C: scFM p_i vs mvSuSiE lfsr per cell type, rendered by
  # plot_ptpn2_active_celltypes.py (matplotlib) and placed here as an image.
  PANEL_C <- file.path(IRF7, "output/ptpn2_active_celltypes_panelC.png")
  if (!file.exists(PANEL_C)) stop("run plot_ptpn2_active_celltypes.py first: ", PANEL_C)
  panel_c <- ggdraw() + draw_image(PANEL_C)
  B_H <- 5.4
  # Put panel B's x-axis at the same height as panel C's lower x-axis.
  # Panel C's axis is at PANEL_C_AXIS_FRAC of its image (BOTTOM in the Python
  # script); the image is centred in its slot at its own aspect ratio.
  PANEL_C_AXIS_FRAC <- 0.22
  REL_W  <- c(1, 0.1, 1.9)
  c_dim  <- dim(png::readPNG(PANEL_C))                 # rows, columns
  c_slot <- 14 * REL_W[3] / sum(REL_W)                 # slot width, inches
  c_h    <- min(B_H, c_slot * c_dim[1] / c_dim[2])     # drawn image height
  axis_target <- (B_H - c_h) / 2 + PANEL_C_AXIS_FRAC * c_h
  gb <- ggplotGrob(panel_b)
  below <- (max(gb$layout$b[gb$layout$name == "panel"]) + 1):length(gb$heights)
  pdf(NULL)
  below_in <- sum(grid::convertHeight(gb$heights[below], "in", valueOnly = TRUE))
  invisible(dev.off())
  panel_b <- panel_b +
    theme(plot.margin = margin(t = 14, r = 8, l = 8,
                               b = 8 + (axis_target - below_in) * 72.27))
  cat(sprintf("panel B/C x-axis %.2f in above the bottom of the row\n", axis_target))
  bottom_row <- plot_grid(panel_b, NULL, panel_c, nrow = 1,
                          rel_widths = REL_W, labels = c("B", "", "C"),
                          label_size = 22)
  combined <- plot_grid(combined, bottom_row, ncol = 1,
                        rel_heights = c(fig_h, B_H), labels = c("A", ""),
                        label_size = 22)
  fig_h <- fig_h + B_H
}

final <- ggdraw() + draw_plot(combined) +
  theme(plot.background = element_rect(fill = "white", color = NA))
ggsave(OUT_PNG, final, width = 14, height = fig_h, dpi = 300, bg = "white")
cat("Wrote", OUT_PNG, "\n")
