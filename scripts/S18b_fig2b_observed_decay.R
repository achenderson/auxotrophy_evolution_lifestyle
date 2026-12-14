# S18b_fig2b_observed_decay.R
#
# Figure 2b: observed correlation in auxotrophy state between genome pairs
# against tree distance, with the fitted decay curve, for example amino acids.
# All 16 amino acids are in the SI figure from S18_observed_decay.R. The
# published version of the panel is drawn by S22_revised_main_figures.R.
#
# Reads results/<TAG>/tables/observed_decay.tsv (script S18). Run from scripts/:
#   Rscript S18b_fig2b_observed_decay.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(svglite)
})
source("paths.R")

HIGHLIGHT <- c("L.Serine" = "#2E4D6F", "L.Histidine" = "#A57EA0", "L.Tryptophan" = "#B38711")
H <- FULL_TREE_HEIGHT    # tree units -> substitutions per site

res <- read_tsv(file.path(OUT_TABLES, "observed_decay.tsv"), show_col_types = FALSE) %>%
  filter(AminoAcid %in% names(HIGHLIGHT)) %>%
  mutate(x = mean_dist * H)
lab <- function(a) sub("^L\\.", "", a)
res <- res %>% mutate(panel = factor(lab(AminoAcid), levels = lab(names(HIGHLIGHT))))

curves <- res %>% distinct(AminoAcid, panel, alpha, half_life) %>%
  crossing(x = seq(0, max(res$x), length.out = 300)) %>%
  mutate(rho = exp(-alpha * x / H))
hl <- res %>% distinct(AminoAcid, panel, half_life) %>% mutate(x = half_life * H)

p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_hline(yintercept = 0.5, colour = "grey55", linetype = "dashed", linewidth = 0.35) +
  geom_line(data = curves, aes(x, rho, colour = AminoAcid), linewidth = 1) +
  geom_point(data = hl, aes(x, 0.5, colour = AminoAcid), size = 2.4) +
  geom_errorbar(data = res, aes(x, ymin = phi_lo, ymax = phi_hi), width = 0,
                colour = "black", linewidth = 0.45) +
  geom_point(data = res, aes(x, phi_obs), size = 1.6, colour = "black") +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = HIGHLIGHT, guide = "none") +
  scale_y_continuous(breaks = seq(-0.2, 1, 0.2)) +
  coord_cartesian(ylim = c(-0.2, 1)) +
  labs(x = "Distance between genomes (substitutions per site)",
       y = "Correlation in auxotrophy state") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", size = 11))

ggsave(file.path(OUT_FIGS, "fig2b_observed_decay.pdf"), p, width = 7.5, height = 2.9)
ggsave(file.path(OUT_FIGS, "fig2b_observed_decay.png"), p, width = 7.5, height = 2.9, dpi = 200)
ggsave(file.path(OUT_FIGS, "fig2b_observed_decay.svg"), p, width = 7.5, height = 2.9,
       device = svglite::svglite)
cat("Wrote fig2b_observed_decay.pdf/png/svg to", OUT_FIGS, "\n")
