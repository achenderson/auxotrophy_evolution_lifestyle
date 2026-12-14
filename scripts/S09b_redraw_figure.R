# S09b_redraw_figure.R: redraw Supplementary Figure S12 from saved S09 tables, no refitting.
# The figure code is copied from S09_cog_beyond_genome_size.R section 4; keep them in sync.
suppressPackageStartupMessages({library(tidyverse)})
source("paths.R")
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan")
part1_df <- read_tsv(file.path(OUT_MODELS, "cog_vs_genome_size_per_aa.tsv"), show_col_types = FALSE)
summ     <- read_tsv(file.path(OUT_MODELS, "cog_vs_genome_size_summary.tsv"), show_col_types = FALSE)
k_cog    <- 16L
# ---------------------------------------------------------------------------
# 4. Figure (presentation change: shows the asymmetry; see header)
# ---------------------------------------------------------------------------
BLOCK_COG <- "COG composition"
BLOCK_GS  <- "log genome size"
COND_LEV  <- c("alone", "conditioned on the other block")

PANEL_A <- "a  COG composition: alone vs. given genome size (partial R\u00b2_lik)"
PANEL_B <- "b  Genome size: alone vs. given COG composition (partial R\u00b2_lik)"
PANEL_C <- "c  COGs conditioned on genome size, and genome size conditioned on COGs (\u0394AIC, penalises free parameters)"
PANELS  <- c(PANEL_A, PANEL_B, PANEL_C)

r2_long <- bind_rows(
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_A, block = BLOCK_COG,
         cond = COND_LEV[1], value = part1_df$R2_cog_alone),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_A, block = BLOCK_COG,
         cond = COND_LEV[2], value = part1_df$R2_cog_given_gs),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_B, block = BLOCK_GS,
         cond = COND_LEV[1], value = part1_df$R2_gs_alone),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_B, block = BLOCK_GS,
         cond = COND_LEV[2], value = part1_df$R2_gs_given_cog),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_C, block = BLOCK_COG,
         cond = COND_LEV[2], value = part1_df$dAIC_cog_given_gs),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_C, block = BLOCK_GS,
         cond = COND_LEV[2], value = part1_df$dAIC_gs_given_cog)
) %>%
  mutate(fillkey   = paste(block, cond, sep = " | "),
         panel     = factor(panel, levels = PANELS),
         AminoAcid = factor(AminoAcid, levels = responses_ordered))

FILL_LEV <- c(paste(BLOCK_COG, COND_LEV, sep = " | "), paste(BLOCK_GS, COND_LEV, sep = " | "))
fill_vals <- setNames(c("#2E4D6F", "#9DB4CC", "grey35", "grey75"), FILL_LEV)
fill_labs <- c("COGs alone", "COGs | genome size", "Genome size alone", "Genome size | COGs")

# common y-axis on a and b
r2_max <- max(r2_long$value[r2_long$panel != PANEL_C], na.rm = TRUE)
pin_df <- tibble(AminoAcid = factor(responses_ordered[1], levels = responses_ordered),
                 panel = factor(c(PANEL_A, PANEL_B), levels = PANELS),
                 fillkey = FILL_LEV[1], value = r2_max * 1.02)

ann_df <- tibble(
  panel = factor(PANELS, levels = PANELS),
  label = c(
    sprintf("mean alone %.3f  ->  given GS %.3f   (%.0f%% retained)",
            summ$mean_R2_cog_alone, summ$mean_R2_cog_given_gs, 100 * summ$cog_retained_ratio_of_means),
    sprintf("mean alone %.3f  ->  given COGs %.3f   (%.0f%% retained)",
            summ$mean_R2_gs_alone, summ$mean_R2_gs_given_cog, 100 * summ$gs_retained_ratio_of_means),
    sprintf("mean \u0394AIC: COGs | GS %.0f   |   GS | COGs %.0f   (COG block %d df, GS 1 df)",
            mean(part1_df$dAIC_cog_given_gs), mean(part1_df$dAIC_gs_given_cog), k_cog)
  )
)

p <- ggplot(r2_long, aes(x = AminoAcid, y = value, fill = fillkey)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_blank(data = pin_df) +
  geom_text(data = ann_df, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.02, vjust = 1.6, size = 3.1, colour = "grey25") +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = fill_vals, breaks = FILL_LEV, labels = fill_labs) +
  scale_x_discrete(labels = function(x) gsub("L\\.", "", x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x        = element_text(angle = 45, hjust = 1),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0),
        legend.title       = element_blank(),
        legend.position    = "top") +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = NULL, y = NULL)

ggsave(file.path(OUT_FIGS, "supp_cog_beyond_genome_size.pdf"),
       plot = p, device = cairo_pdf, width = 9, height = 9.5)
cat(sprintf("\nFigure: %s\n", file.path(OUT_FIGS, "supp_cog_beyond_genome_size.pdf")))

