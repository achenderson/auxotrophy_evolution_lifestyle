# S16b_margin_null_figure.R
# Supplementary Figure S18: co-auxotrophy per amino acid pair against the independence
# null and the margin-preserving null, side by side on the same axes.
# Reads S16's output. Run from scripts/:  AUXO_THRESHOLD=85 Rscript S16b_margin_null_figure.R
suppressPackageStartupMessages({ library(tidyverse); library(ggrepel); library(patchwork) })
source("paths.R")
p <- read_tsv(file.path(OUT_TABLES, "coauxo_margin_null_pairs.tsv"), show_col_types = FALSE) %>%
  filter(group == "global") %>%
  mutate(type = if_else(grepl("Serine", pair), "pairs with serine", "other pairs"),
         lab = if_else(pair %in% c("Valine-Isoleucine", "Tyrosine-Phenylalanine", "Leucine-Isoleucine", "Valine-Leucine"),
                       pair, NA_character_))
s <- read_tsv(file.path(OUT_TABLES, "coauxo_margin_null_summary.tsv"), show_col_types = FALSE) %>% filter(group == "global")
lim <- c(0, max(p$observed, p$expected_margin, p$expected_independence) * 1.03)
panel <- function(xvar, ttl, sub_) {
  ggplot(p, aes(.data[[xvar]], observed)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.4, linetype = "dashed") +
    geom_point(aes(colour = type, shape = type), size = 1.9, alpha = 0.85) +
    geom_text_repel(aes(label = lab), size = 2.7, colour = "#52514e", min.segment.length = 0, na.rm = TRUE,
                    max.overlaps = Inf, box.padding = 0.5, seed = 1) +
    scale_colour_manual(values = c("other pairs" = "#2a78d6", "pairs with serine" = "#eb6834"), name = NULL) +
    scale_shape_manual(values = c("other pairs" = 16, "pairs with serine" = 17), name = NULL) +
    coord_fixed(xlim = lim, ylim = lim) + theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 9.5), plot.subtitle = element_text(colour = "#52514e", size = 8),
          axis.title = element_text(colour = "#52514e", size = 8.5)) +
    labs(title = ttl, subtitle = sub_, x = "expected co-auxotrophy frequency", y = "observed co-auxotrophy frequency")
}
fig <- panel("expected_independence", "a  Independence", sprintf("slope %.2f; %d of 120 pairs above expected", s$slope_independence, s$pairs_above_independence)) +
  panel("expected_margin", "b  Burden and amino acid totals held fixed", sprintf("slope %.2f; %d of 120 pairs above expected", s$slope_margin, s$pairs_above_margin)) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(OUT_FIGS, "figS_coauxo_margin_null.pdf"), fig, width = 8, height = 4.6, device = cairo_pdf)
ggsave(file.path(OUT_FIGS, "figS_coauxo_margin_null.png"), fig, width = 8, height = 4.6, dpi = 200, device = ragg::agg_png)
