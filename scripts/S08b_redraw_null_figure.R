# S08b_redraw_null_figure.R
#
# Redraws Supplementary Figure S8 from the saved permutation results of
# S08_null_permutation.R (no refitting), with half-lives in substitutions per
# site (as in Figure 2) and without the panel title.
#
# Inputs: results/<TAG>/models/null_permutation_halflives.rds,
#         results/<TAG>/tables/null_permutation_summary.tsv
# Run from scripts/:  Rscript S08b_redraw_null_figure.R

suppressPackageStartupMessages({ library(tidyverse) })
source("paths.R")
H <- FULL_TREE_HEIGHT   # rescaled tree units -> substitutions per site

responses_ordered <- c("L.Glutamine", "L.Serine", "L.Asparagine", "L.Lysine", "L.Cysteine",
                       "L.Tyrosine", "L.Arginine", "L.Leucine", "L.Threonine", "L.Valine",
                       "L.Phenylalanine", "L.Histidine", "L.Isoleucine", "L.Proline",
                       "L.Methionine", "L.Tryptophan")
auxo_colors <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711")

perm <- readRDS(file.path(OUT_MODELS, "null_permutation_halflives.rds")) %>%
  mutate(AminoAcid = factor(as.character(AminoAcid), levels = rev(responses_ordered)),
         hl = perm_hl * H)
obs <- read_tsv(file.path(OUT_TABLES, "null_permutation_summary.tsv"), show_col_types = FALSE) %>%
  mutate(AminoAcid = factor(AminoAcid, levels = rev(responses_ordered)),
         hl = half_life_obs * H)
stopifnot(nrow(obs) == 16, !anyNA(perm$AminoAcid), !anyNA(obs$AminoAcid))

p <- ggplot(perm, aes(y = AminoAcid)) +
  geom_boxplot(aes(x = hl), fill = "grey80", colour = "grey50",
               width = 0.6, outlier.size = 0.5, outlier.alpha = 0.4) +
  geom_point(data = obs, aes(x = hl, colour = AminoAcid), size = 3, shape = 18) +
  scale_colour_manual(values = auxo_colors, guide = "none") +
  scale_y_discrete(labels = function(x) sub("^L\\.", "", x)) +
  labs(x = "Phylogenetic half-life (substitutions per site)", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

ggsave(file.path(OUT_FIGS, "supp_null_permutation_halflives.pdf"), p,
       width = 7, height = 6, device = cairo_pdf)
cat("Wrote", file.path(OUT_FIGS, "supp_null_permutation_halflives.pdf"), "\n")
