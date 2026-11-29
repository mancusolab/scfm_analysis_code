# Credible-set enrichment by credible-set rank (first / later / all) for
# scFM / mvSuSiE / SuSiE — advisor's test of 2026-10-06 (are mvSuSiE's extra
# credible sets false positives?). Reads cs_rank_OR.tsv from enrich_cs_rank.py:
# Mantel-Haenszel odds ratio pooled over genes, 95% interval. Forest layout of
# plot_enrichment_OR.R, one column per stratum. IN_F / OUT overridable.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
keep_methods <- c("scfm", "mv_susie", "susie")

IN_F <- Sys.getenv("IN_F", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment/output/cs_rank/cs_rank_OR.tsv")
OUT  <- Sys.getenv("OUT",  "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/real_data/enrichment/enrichment_OR_cs_rank_3methods.png")
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)

df <- read.delim(IN_F, stringsAsFactors = FALSE) %>%
  mutate(method = ifelse(method == "mvsusie", "mv_susie", method)) %>%
  filter(method %in% keep_methods, is.finite(OR)) %>%
  mutate(method  = factor(method, levels = keep_methods),
         stratum = factor(stratum, levels = c("first", "later", "all"),
                          labels = c("First credible set", "Second and later credible sets", "All credible sets")))
anno_order <- df %>% filter(stratum == "All credible sets") %>% group_by(anno) %>%
  summarise(m = mean(OR, na.rm = TRUE)) %>% arrange(m) %>% pull(anno)
df$anno <- factor(df$anno, levels = anno_order)

p <- ggplot(df, aes(x = OR, y = anno, color = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.3, linewidth = 0.6,
                 position = position_dodge(width = 0.7)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.7)) +
  facet_wrap(~ stratum, nrow = 1) +
  scale_color_manual(values = method_colors[keep_methods], labels = method_labels[keep_methods], name = "Method") +
  scale_x_log10() +
  labs(x = "Odds ratio of annotation among credible-set variants (95% interval, log scale)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(OUT, p, width = 14, height = 7, dpi = 600, bg = "white")
cat("Wrote", OUT, "\n")
print(df %>% filter(anno %in% c("Coding_UCSC", "Enhancer_Andersson", "Promoter_UCSC")) %>%
        select(anno, stratum, method, n_genes, n_cs_snps, OR, lower, upper) %>% arrange(anno, stratum, method))
