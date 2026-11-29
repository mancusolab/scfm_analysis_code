# eGene-overlap Venn diagram — Figure 4 panel A (lettered A since 2026-11-04,
# was E). Main figure: SuSiE / mvSuSiE / scFM (CASE is supplementary, advisor
# 2026-09-30; CAFEH dropped from real data 2026-07-16, MASTER §1).
# METHODS=susie,mv_susie,case,scfm renders the 4-method CASE-era draft.
# EGENE_DIR / OUT_DIR / OUT_NAME / PANEL_LETTER overridable from the environment.
# Reads the per-method eGene lists (uniform ">=1 non-empty CS" rule). Each set
# label carries the method's eGene total, e.g. "scFM (3,139)". No in-figure title.

STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
source("/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_egenes/scripts/venn_helpers.R")

EGENE_DIR <- Sys.getenv("EGENE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_egenes/output")
OUT_DIR   <- Sys.getenv("OUT_DIR",   "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/real_data")
# Sets are placed in the canonical chronological order by egene_venn().
methods <- strsplit(Sys.getenv("METHODS", "susie,mv_susie,scfm"), ",")[[1]]
OUT <- file.path(OUT_DIR, Sys.getenv("OUT_NAME",
  if ("case" %in% methods) "eGenes_venn_4methods_case.png" else "eGenes_venn_3methods.png"))
PANEL_LETTER <- Sys.getenv("PANEL_LETTER", "A")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

v <- egene_venn(EGENE_DIR, methods)
cat(paste(names(v$sets), collapse = "  "), "\n")
cat(sprintf("%d-way intersection: %d\n", length(v$sets), length(Reduce(intersect, v$sets))))

# Venn centred in a padded viewport; panel letter on the full page, top-left.
png(OUT, width = 2400, height = 2400, res = 300)
grid.newpage()
pushViewport(viewport(x = 0.5, y = 0.47, width = 0.80, height = 0.80))
grid.draw(v$grob)
popViewport()
grid.text(PANEL_LETTER, x = 0.03, y = 0.985, just = c(0, 1),
          gp = gpar(fontsize = 12 * 2.2, fontface = "bold"))
invisible(dev.off())

cat("Wrote", OUT, "\n")
