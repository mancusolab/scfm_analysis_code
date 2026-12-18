# Shared builder for the eGene-overlap Venn (Figure 4A). Sourced by
# plot_egenes_venn_4methods.R (standalone PNG) and
# 06_method_comparison/scripts/plot_fig4_ABC.R (combined A/B/C row).
# Requires sim/_style/method_palette.R to be sourced first (case_levels,
# case_colors, case_labels).

suppressPackageStartupMessages({
  library(VennDiagram)
  library(grid)
  library(futile.logger)
})

# Area of the lens shared by two circles (radii r1, r2, centres d apart).
lens_area <- function(d, r1, r2) {
  if (d >= r1 + r2) return(0)
  if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
  a1 <- acos((d^2 + r1^2 - r2^2) / (2 * d * r1))
  a2 <- acos((d^2 + r2^2 - r1^2) / (2 * d * r2))
  r1^2 * (a1 - sin(2 * a1) / 2) + r2^2 * (a2 - sin(2 * a2) / 2)
}

# Centres of three circles (radii r, set totals n) laid out so the seven region
# AREAS follow the seven region counts (same idea as venneuler: least squares
# on the region areas). Start: each pair of centres at the distance that gives
# that pair's overlap exactly; then the triangle is refined on all seven
# regions. Circle 1 ends up top-left, 2 top-right, 3 bottom. Returns the
# centres and the fitted region sizes in set-count units (attribute "fitted").
euler3_centres <- function(r, n, counts) {
  unit_area <- pi * max(r)^2 / max(n)          # drawing area of one element
  pair_n <- c(counts[3] + counts[7], counts[5] + counts[7], counts[6] + counts[7])
  ij <- list(c(1, 2), c(1, 3), c(2, 3))
  d <- mapply(function(p, m) uniroot(function(x) lens_area(x, r[p[1]], r[p[2]]) - m * unit_area,
                                     c(abs(r[p[1]] - r[p[2]]) + 1e-9, r[p[1]] + r[p[2]]),
                                     tol = 1e-10)$root, ij, pair_n)
  centres <- function(d) {                      # d = d12, d13, d23
    x3 <- (d[2]^2 - d[3]^2 + d[1]^2) / (2 * d[1])
    cbind(x = c(0, d[1], x3), y = c(0, 0, -sqrt(max(d[2]^2 - x3^2, 0))))
  }
  lim <- max(r) * 2.2
  g <- expand.grid(x = seq(-lim, lim, length.out = 700), y = seq(-lim, lim, length.out = 700))
  cell <- (2 * lim / 699)^2
  fitted <- function(d) {
    xy <- centres(d)
    inside <- sapply(1:3, function(i) (g$x - xy[i, 1])^2 + (g$y - xy[i, 2])^2 < r[i]^2)
    tabulate(inside[, 1] + 2 * inside[, 2] + 4 * inside[, 3], nbins = 7) * cell / unit_area
  }
  ok  <- function(d) all(d > 0) && d[1] < d[2] + d[3] && d[2] < d[1] + d[3] && d[3] < d[1] + d[2]
  fit <- optim(d, function(d) if (ok(d)) sum((fitted(d) - counts)^2) else 1e12,
               control = list(reltol = 1e-10, maxit = 2000))
  xy <- centres(fit$par)
  xy <- sweep(xy, 2, colMeans(xy))
  structure(xy, fitted = fitted(fit$par))
}

# Three-set Venn drawn to scale. Circle AREAS are proportional to the set
# totals (radius = sqrt(total / largest total)). scale_overlaps = TRUE (since
# 2026-11-18): the seven regions are to scale as well, centres from
# euler3_centres(); a count that does not fit inside its region is written
# outside the diagram with a leader line. scale_overlaps = FALSE: centres on
# the usual triangle, the seven regions schematic, every count inside.
# Inside counts sit at the point of the region farthest from every circle
# outline. sets: named list of 3 vectors in drawing order top-left, top-right,
# bottom; the names are the set labels.
venn3_proportional <- function(sets, cols, cat_cex, cex, lwd, scale_overlaps = TRUE) {
  stopifnot(length(sets) == 3)
  n   <- lengths(sets)
  r   <- sqrt(n / max(n))

  all_genes <- Reduce(union, sets)
  memb   <- sapply(sets, function(s) all_genes %in% s)
  counts <- tabulate(memb[, 1] + 2 * memb[, 2] + 4 * memb[, 3], nbins = 7)

  if (scale_overlaps) {
    xy <- euler3_centres(r, n, counts)
    cx <- xy[, 1]; cy <- xy[, 2]
    cat("Venn regions, count vs drawn area (in eGenes):\n")
    print(data.frame(region = c("1", "2", "1&2", "3", "1&3", "2&3", "1&2&3"),
                     count = counts, drawn = round(attr(xy, "fitted"))), row.names = FALSE)
  } else {
    ang <- c(150, 30, 270) * pi / 180
    cx  <- 0.62 * cos(ang); cy <- 0.62 * sin(ang)
  }

  g <- expand.grid(x = seq(min(cx - r), max(cx + r), length.out = 600),
                   y = seq(min(cy - r), max(cy + r), length.out = 600))
  edge   <- sapply(1:3, function(i) sqrt((g$x - cx[i])^2 + (g$y - cy[i])^2) - r[i])
  region <- (edge[, 1] < 0) + 2 * (edge[, 2] < 0) + 4 * (edge[, 3] < 0)
  clear  <- apply(abs(edge), 1, min)
  stopifnot(all(1:7 %in% region))  # every region must exist in the drawing
  at <- sapply(1:7, function(k) { i <- which(region == k); i[which.max(clear[i])] })
  ax <- g$x[at]; ay <- g$y[at]

  # Counts whose region is too thin for the number go outside, pushed away from
  # the middle of the diagram until clear of every outline.
  mid    <- c(mean(g$x[region > 0]), mean(g$y[region > 0]))
  inside <- !scale_overlaps | clear[at] >= 0.16
  lx <- ax; ly <- ay; hj <- rep(0.5, 7); vj <- rep(0.5, 7)
  for (k in which(!inside)) {
    u <- c(ax[k], ay[k]) - mid; u <- u / sqrt(sum(u^2))
    s <- 0
    repeat {
      p <- c(ax[k], ay[k]) + s * u
      if (all(sqrt((p[1] - cx)^2 + (p[2] - cy)^2) - r > 0.07)) break
      s <- s + 0.005
    }
    lx[k] <- p[1]; ly[k] <- p[2]
    hj[k] <- 0.5 - 0.5 * u[1]; vj[k] <- 0.5 - 0.5 * u[2]
  }

  nat <- function(v) unit(v, "native")
  gap <- unit(2.5, "pt")
  cat_gp <- function(i) gpar(cex = cat_cex, fontface = "bold", fontfamily = "sans", col = cols[i])
  # Square native scale with room for the set labels above and below.
  xr <- range(cx - r, cx + r); yr <- range(cy - r, cy + r)
  w  <- (if (scale_overlaps) 1.30 else 1.14) * max(diff(xr), diff(yr))
  xs <- mean(xr) + c(-w, w) / 2; ys <- mean(yr) + c(-w, w) / 2
  set_labels <- if (scale_overlaps) {
    # The circles nearly coincide, so the set labels go to the free corners.
    gList(
      textGrob(names(sets)[1], nat(xs[1]), nat(ys[2]), hjust = 0, vjust = 1, gp = cat_gp(1)),
      textGrob(names(sets)[2], nat(xs[2]), nat(ys[2]), hjust = 1, vjust = 1, gp = cat_gp(2)),
      textGrob(names(sets)[3], nat(mean(xs)), nat(ys[1]), vjust = 0, gp = cat_gp(3)))
  } else {
    top <- max(cy[1:2] + r[1:2])  # both upper labels on one baseline
    gList(
      textGrob(names(sets)[1], nat(cx[1] - 0.25 * r[1]), nat(top) + gap, vjust = 0, gp = cat_gp(1)),
      textGrob(names(sets)[2], nat(cx[2] + 0.25 * r[2]), nat(top) + gap, vjust = 0, gp = cat_gp(2)),
      textGrob(names(sets)[3], nat(cx[3]), nat(cy[3] - r[3]) - gap, vjust = 1, gp = cat_gp(3)))
  }
  out <- which(!inside)
  kids <- gList(
    do.call(gList, lapply(1:3, function(i)
      circleGrob(nat(cx[i]), nat(cy[i]), nat(r[i]),
                 gp = gpar(fill = cols[i], alpha = 0.45, col = "white", lwd = lwd)))),
    if (length(out)) segmentsGrob(nat(ax[out]), nat(ay[out]),
                                  nat(lx[out] - 0.15 * (lx[out] - ax[out])),
                                  nat(ly[out] - 0.15 * (ly[out] - ay[out])),
                                  gp = gpar(col = "grey30", lwd = 0.5)),
    textGrob(format(counts, big.mark = ",", trim = TRUE), nat(lx), nat(ly), hjust = hj, vjust = vj,
             gp = gpar(cex = cex, fontfamily = "sans")),
    set_labels)
  gTree(children = kids, vp = viewport(xscale = xs, yscale = ys))
}

# methods: canonical method keys (3 or 4 of susie / mv_susie / case / scfm).
# Returns list(grob = gTree, sets = named list of eGene vectors). Sets are
# placed in the canonical chronological order, and each set label carries the
# method's eGene total, e.g. "scFM (3,139)". cat_cex / cex are relative to the
# fontsize of the viewport the grob is drawn in. proportional = TRUE (3 sets
# only) sizes each circle by its method's eGene total and, with scale_overlaps,
# each of the seven regions by its count, see venn3_proportional().
egene_venn <- function(egene_dir, methods = c("susie", "mv_susie", "scfm"),
                       cat_cex = NULL, cex = 1.1, lwd = 2, proportional = FALSE,
                       scale_overlaps = TRUE) {
  stopifnot(all(methods %in% case_levels), length(methods) %in% 3:4,
            !proportional || length(methods) == 3)
  methods <- case_levels[case_levels %in% methods]
  # VennDiagram places four sets as outer-left, outer-right, inner-left,
  # inner-right; reorder so the labels still read left to right chronologically.
  if (length(methods) == 4) methods <- methods[c(1, 4, 2, 3)]

  file_stem <- c(susie = "susie", mv_susie = "mvsusie", case = "case", scfm = "scfm")
  sets <- lapply(methods, function(m)
    readLines(file.path(egene_dir, sprintf("egenes_%s.txt", file_stem[[m]])), warn = FALSE))
  names(sets) <- sprintf("%s (%s)", case_labels[methods],
                         format(lengths(sets), big.mark = ",", trim = TRUE))

  # Label geometry: the totals make the set labels ~2x longer, so they sit
  # nearer the top centre (3 sets) / further out and smaller (4 sets) to stay
  # clear of each other.
  geom <- if (length(sets) == 3) {
    list(cat.pos = c(-22, 22, 180), cat.dist = c(0.055, 0.055, 0.035),
         cat.cex = if (is.null(cat_cex)) 1.4 else cat_cex)
  } else {
    list(cat.pos = c(-10, 10, 0, 0), cat.dist = c(0.25, 0.25, 0.12, 0.12),
         cat.cex = if (is.null(cat_cex)) 1.15 else cat_cex)
  }

  cols <- unname(case_colors[methods])
  if (proportional)
    return(list(grob = venn3_proportional(sets, cols, geom$cat.cex, cex, lwd, scale_overlaps),
                sets = sets))

  flog.threshold(ERROR, name = "VennDiagramLogger")
  # margin = 0: venn.diagram()'s own margin only pads the top-left, which
  # pushes the diagram off-centre; callers centre the grob in a padded viewport.
  gl <- do.call(venn.diagram, c(list(
    x          = sets,
    filename   = NULL,
    fill       = cols,
    alpha      = 0.45,
    col        = "white", lwd = lwd,
    cat.col    = cols,
    cat.fontface = "bold", cat.fontfamily = "sans",
    cex        = cex, fontface = "plain", fontfamily = "sans",
    margin     = 0,
    disable.logging = TRUE
  ), geom))
  # Region counts get the same thousands separator as the set totals.
  for (i in seq_along(gl)) {
    g <- gl[[i]]
    if (inherits(g, "text") && grepl("^[0-9]+$", g$label))
      gl[[i]]$label <- format(as.integer(g$label), big.mark = ",")
  }
  list(grob = gTree(children = gl), sets = sets)
}
