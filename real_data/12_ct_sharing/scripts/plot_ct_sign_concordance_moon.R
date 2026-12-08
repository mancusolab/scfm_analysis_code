# Stage 12c -- pairwise sign concordance of scFM effects, triangular moon chart.
#
# One moon per pair of cell types, lower triangle of the 9 x 9 layout, cell
# types in the lineage order of Figure 5.
#   lit part of the moon (yellow)  = fraction of effects with the same direction
#                                  in the two cell types
#   shadow (dark grey)           = fraction with opposite directions
#   number under the moon        = percent with the same direction
# All moons are the same size. The lit AREA equals the concordant fraction
# exactly (half disc plus or minus a half ellipse). Cell types are named on the
# left (rows) and along the bottom (columns), as in the Figure 5 heatmap; the
# number of effects per pair is in the input table.
#
# Input : output/sign_concordance/ct_sign_concordance.tsv
# Output: output/sign_concordance/ct_sign_concordance_moon[_either].png
#
# Usage: Rscript plot_ct_sign_concordance_moon.R [--either]
#   default  : pairs counted over effects active in BOTH cell types
#   --either : effects active in at least one of the two (sensitivity)

suppressPackageStartupMessages(library(ggplot2))

STAGE <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/12_ct_sharing"
DIR   <- file.path(STAGE, "output/sign_concordance")
TAG   <- if ("--either" %in% commandArgs(trailingOnly = TRUE)) "either" else "both"

ORDER <- c("T4", "T8", "NK", "Plasma", "BMem", "BIN", "MonoC", "MonoNC", "DC")
COL_SAME <- "#E9C46A"   # saffron yellow, same family as the sand orange of Figure 5
COL_OPP  <- "#333333"
R_MOON <- 0.34                 # moon radius, in cell units
DY <- 1                        # row pitch = column pitch: square grid, square canvas
W_CM <- 11.4

d <- read.delim(file.path(DIR, "ct_sign_concordance.tsv"))
d$n    <- d[[paste0("n_", TAG)]]
d$frac <- d[[paste0("frac_", TAG)]]
d <- d[!is.na(d$n), ]
k <- length(ORDER)
# ct_i is the earlier cell type -> column; ct_j the later -> row.
d$x <- match(d$ct_i, ORDER)
d$y <- -DY * match(d$ct_j, ORDER)
d$r <- R_MOON

circle <- function(x, y, r, id) {
  t <- seq(0, 2 * pi, length.out = 121)
  data.frame(id = id, px = x + r * cos(t), py = y + r * sin(t))
}
# Lit part: left limb (top -> left -> bottom) closed by the terminator, a half
# ellipse of semi-axis r * (2f - 1); area = pi r^2 f.
lit <- function(x, y, r, f, id) {
  a <- seq(pi / 2, 3 * pi / 2, length.out = 61)
  b <- seq(-pi / 2, pi / 2, length.out = 61)
  data.frame(id = id,
             px = x + c(r * cos(a), r * (2 * f - 1) * cos(b)),
             py = y + c(r * sin(a), r * sin(b)))
}
ids <- seq_len(nrow(d))
disc <- do.call(rbind, lapply(ids, function(i) circle(d$x[i], d$y[i], d$r[i], i)))
moon <- do.call(rbind, lapply(ids, function(i) lit(d$x[i], d$y[i], d$r[i], d$frac[i], i)))

# Row names on the left (T8 ... DC), column names along the bottom (T4 ... MonoNC).
lab_row <- data.frame(x = 0.45, y = -DY * (2:k), label = ORDER[-1])
lab_col <- data.frame(x = 1:(k - 1), y = -DY * k - R_MOON - 0.55, label = ORDER[-k])

# ---- key, in the empty upper-right triangle -------------------------------
kx <- 5.2; ky <- -DY * 1.6
sw <- 0.2
swatch <- rbind(circle(kx + sw, ky, sw, 1), circle(kx + sw, ky - 0.62, sw, 2))
swatch$fill <- rep(c(COL_SAME, COL_OPP), each = 121)

X_LO <- -0.75; X_HI <- k - 1 + 0.5; Y_LO <- -DY * k - R_MOON - 0.85; Y_HI <- Y_LO + (X_HI - X_LO)
TXT <- 7 / .pt
fig <- ggplot() +
  geom_polygon(data = disc, aes(px, py, group = id), fill = COL_OPP) +
  geom_polygon(data = moon, aes(px, py, group = id), fill = COL_SAME) +
  geom_polygon(data = disc, aes(px, py, group = id), fill = NA, colour = COL_OPP, linewidth = 0.2) +
  geom_text(data = d, aes(x, y - r - 0.14, label = sprintf("%.0f", 100 * frac)),
            size = 6.5 / .pt, colour = "grey20") +
  geom_text(data = lab_row, aes(x, y, label = label), hjust = 1, size = 7 / .pt) +
  geom_text(data = lab_col, aes(x, y, label = label), size = 7 / .pt) +
  geom_polygon(data = swatch, aes(px, py, group = id, fill = fill)) +
  scale_fill_identity() +
  annotate("text", x = kx + 2 * sw + 0.15, y = c(ky, ky - 0.62), hjust = 0, size = TXT,
           label = c("Sign concordance (%)", "Sign discordant")) +
  coord_fixed(xlim = c(X_LO, X_HI), ylim = c(Y_LO, Y_HI), expand = FALSE) +
  theme_void() +
  theme(plot.margin = margin(1, 1, 1, 1, "mm"))

H_CM <- W_CM
out <- file.path(DIR, sprintf("ct_sign_concordance_moon%s.png",
                              if (TAG == "either") "_either" else ""))
ggsave(out, fig, width = W_CM, height = H_CM, units = "cm", dpi = 600, bg = "white")
cat(sprintf("%s: %d pairs, concordance %.3f-%.3f, n %d-%d\n-> %s\n",
            TAG, nrow(d), min(d$frac), max(d$frac), min(d$n), max(d$n), out))
