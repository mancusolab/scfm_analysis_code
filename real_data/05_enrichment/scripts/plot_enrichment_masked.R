# Figure 5A regression on the 2,560 common eGenes with three responses per
# method: the PIP as used in Figure 5A, PIP masked to credible sets, and 0/1
# credible-set membership (enrich_cs_masked.py; user 2026-10-06). Forest layout
# of plot_enrichment_OR.R, one column per response. IN_F / OUT overridable.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
STYLE_DIR <- "/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_style"
source(file.path(STYLE_DIR, "method_palette.R"))
keep_methods <- c("scfm", "mv_susie", "susie")
IN_F <- Sys.getenv("IN_F", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/05_enrichment/output/cs_rank/masked_meta.tsv")
OUT  <- Sys.getenv("OUT",  "/project2/nmancuso_8/users/crui/scfm_analysis_v2/output/real_data/enrichment/enrichment_OR_pip_masked_3methods.png")
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
df <- read.delim(IN_F, stringsAsFactors = FALSE) %>%
  mutate(method = ifelse(method == "mvsusie", "mv_susie", method)) %>%
  filter(method %in% keep_methods, is.finite(meta_or)) %>%
  mutate(method = factor(method, levels = keep_methods),
         response = factor(response, levels = c("pip", "masked_first", "masked_later", "masked", "binary"),
                           labels = c("PIP of every variant (as Figure 5A)", "PIP within the first credible set",
                                      "PIP within second and later sets", "PIP within all credible sets",
                                      "Credible-set membership (0 / 1)")))
anno_order <- df %>% filter(response == levels(response)[1], method == "scfm") %>% arrange(meta_or) %>% pull(anno)
df$anno <- factor(df$anno, levels = anno_order)
p <- ggplot(df, aes(x = meta_or, y = anno, color = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.3, linewidth = 0.6, position = position_dodge(width = 0.7)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.7)) +
  facet_wrap(~ response, nrow = 1) +
  scale_color_manual(values = method_colors[keep_methods], labels = method_labels[keep_methods], name = "Method") +
  scale_x_log10() +
  labs(x = "Odds ratio (95% interval, log scale)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(OUT, p, width = 20, height = 7, dpi = 600, bg = "white")
cat("Wrote", OUT, "\n")
print(df %>% filter(anno %in% c("Coding_UCSC", "TSS_Hoffman", "Enhancer_Andersson")) %>%
        select(anno, response, method, n_genes, meta_or, ci_lower, ci_upper) %>% arrange(anno, response, method))
