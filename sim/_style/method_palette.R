# Canonical method color + label mapping for manuscript main figures.
# Option A2 canon (see docs/design_system.md).
# Source this before any plotting script that compares the four methods.

# Method ORDER is chronological (advisor decision 2026-10-09, MASTER §9.2):
# SuSiE, CAFEH, mvSuSiE, CASE, scFM. Every comparison figure takes its order
# from these two vectors; never hard-code a method order in a plotting script.
method_levels <- c("susie", "cafeh", "mv_susie", "scfm")
case_levels   <- c("susie", "cafeh", "mv_susie", "case", "scfm")

method_colors <- c(
  scfm     = "#FF6B6B",
  mv_susie = "#4ECDC4",
  cafeh    = "#96CEB4",
  susie    = "#45B7D1"
)

method_labels <- c(
  scfm     = "scFM",
  mv_susie = "mvSuSiE",
  cafeh    = "CAFEH",
  susie    = "SuSiE"
)

# 5-method extension (canonical 4 + CASE orange, colorblind-safe). Named, so
# order is irrelevant here; display order comes from case_levels above.
case_colors <- c(method_colors, case = "#E69F00")
case_labels <- c(method_labels, case = "CASE")
