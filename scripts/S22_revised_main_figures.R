# S22_revised_main_figures.R
#
# Publication panels for all main-text data figures (Figures 1b-c, 2b-c, 3, 4, 5),
# drawn from saved results (no model fitting) with one shared style:
#   - every panel is saved at its final printed size (mm), for a 180 mm-wide page
#   - Arial throughout: 7 pt tick labels, legend text and in-plot labels;
#     8 pt axis titles and facet strips; 10 pt panel tags
#   - one amino-acid order (global prevalence, all 16,398 high-quality genomes,
#     rarest first) and one colour palette
# Schematics (Figures 1a and 2a) are not drawn here; they stay in the Inkscape files.
#
# Panels:
#   Figure 2b  observed vs modelled correlation (from S18 output)
#   Figure 2c  half-lives in substitutions per site; lysine and glutamine outlined
#              with a grey dashed line (upper bounds; Supplementary Discussion 4)
#   Figure 3   a = environment odds ratios with black 95% CIs
#              and faint stems; b = R2 partition, rotated, right of a
#   Figure 4   multi-start coefficients; 4b uses the 4,562-genome subset
#   Figure 5   phylum label Bacillota (GTDB Firmicutes_A); 5c prevalence axis
#              "MAGs auxotrophic (%)"
#
# Inputs (c85): cohorts/c85/all_high_quality.tsv; results/c85/tables/
#   prevalence_mag_vs_isolate.tsv, observed_decay.tsv, halflife.tsv,
#   coauxo_doubles_by_group.tsv, coauxo_triples_by_group.tsv,
#   table_s8b_enrichment_profiles.tsv; results/c85/models/
#   phyloglm_environment_predicts_auxos.tsv, r2_fulldata.tsv, r2_jackknife_ci.tsv,
#   univariate_cog_results.rds, phyloglm_importance_df_no_cog_E.rds,
#   cog_bin_results_pp.rds, cog_bin_intercepts_pp.rds
# Output: figures/c85/publication/  (SVG + PDF per panel and per assembled figure;
#   PNG previews in figures/c85/publication/png_preview/)
#
# Run from scripts/:  Rscript S22_revised_main_figures.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
  library(svglite)
  library(ggrepel)
})
source("paths.R")

OUT <- file.path(OUT_FIGS, "publication")
PREV <- file.path(OUT, "png_preview")
dir.create(PREV, showWarnings = FALSE, recursive = TRUE)
H <- FULL_TREE_HEIGHT   # rescaled tree units -> substitutions per site

# ---------------------------------------------------------------------------
# Shared style
# ---------------------------------------------------------------------------
FONT <- "Arial"
PT_SMALL <- 7     # tick labels, legend text, in-plot labels
PT_TITLE <- 8     # axis titles, facet strips
PT_TAG   <- 10    # panel tags
TXT <- PT_SMALL / .pt   # geom_text size equivalent to 7 pt

theme_pub <- function() {
  theme_minimal(base_size = PT_TITLE, base_family = FONT) +
    theme(axis.text = element_text(size = PT_SMALL, colour = "grey25"),
          axis.title = element_text(size = PT_TITLE, colour = "black"),
          strip.text = element_text(size = PT_TITLE, colour = "black"),
          legend.text = element_text(size = PT_SMALL),
          legend.title = element_text(size = PT_SMALL),
          plot.title = element_text(size = PT_TITLE, hjust = 0.5),
          plot.tag = element_text(size = PT_TAG, family = FONT),
          panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
          panel.grid.minor = element_blank(),
          legend.key.size = unit(3, "mm"),
          plot.margin = margin(2, 2, 2, 2, "mm"))
}

mm <- function(x) x / 25.4
save_all <- function(p, name, w_mm, h_mm) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = mm(w_mm), height = mm(h_mm),
         device = cairo_pdf)
  ggsave(file.path(OUT, paste0(name, ".svg")), p, width = mm(w_mm), height = mm(h_mm),
         device = svglite::svglite, fix_text_size = FALSE)
  ggsave(file.path(PREV, paste0(name, ".png")), p, width = mm(w_mm), height = mm(h_mm),
         dpi = 300, bg = "white", device = ragg::agg_png)
  sizes[[name]] <<- c(w_mm, h_mm)
}
sizes <- list()
tags <- plot_annotation(tag_levels = "a", tag_suffix = ")")

# Global prevalence order, rarest first (all 16,398 high-quality genomes)
all_hq <- read_tsv(file.path(COHORT_DIR, "all_high_quality.tsv"), show_col_types = FALSE)
aa_cols <- grep("^L\\.", names(all_hq), value = TRUE)
aa_order <- all_hq %>%
  summarise(across(all_of(aa_cols), ~ mean(.x == 0, na.rm = TRUE))) %>%
  pivot_longer(everything()) %>% arrange(value) %>% pull(name)
stopifnot(length(aa_order) == 16)

aa_colors <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711")
abbr <- c(L.Glutamine = "Gln", L.Serine = "Ser", L.Asparagine = "Asn", L.Lysine = "Lys",
          L.Cysteine = "Cys", L.Tyrosine = "Tyr", L.Arginine = "Arg", L.Leucine = "Leu",
          L.Threonine = "Thr", L.Valine = "Val", L.Phenylalanine = "Phe",
          L.Histidine = "His", L.Isoleucine = "Ile", L.Proline = "Pro",
          L.Methionine = "Met", L.Tryptophan = "Trp")
env_cols <- c(animal = "#854B56", aquatic = "#2E4D6F", soil = "#B38711", plant = "#637E4A")
env_lab  <- c(animal = "Animal-associated", aquatic = "Aquatic", plant = "Plant-associated",
              soil = "Soil")
BLUE <- "#2E4D6F"; RED <- "#B3573B"

# ===========================================================================
# Figure 1b: auxotrophy frequency by environment (all high-quality genomes)
# ===========================================================================
env_freq <- all_hq %>%
  filter(broadclass %in% names(env_cols)) %>%
  group_by(broadclass) %>%
  summarise(across(all_of(aa_cols), ~ mean(.x == 0, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(all_of(aa_cols), names_to = "AminoAcid", values_to = "freq") %>%
  mutate(AminoAcid = factor(AminoAcid, levels = aa_order),
         broadclass = factor(broadclass, levels = c("animal", "aquatic", "soil", "plant")))

p1b <- ggplot(env_freq, aes(AminoAcid, freq, fill = broadclass)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = env_cols,
                    labels = c(animal = "Animal", aquatic = "Aquatic", soil = "Soil",
                               plant = "Plant"), name = NULL) +
  scale_x_discrete(labels = abbr) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Auxotrophy frequency") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank(), legend.position = "top",
        legend.margin = margin(0, 0, 0, 0))
save_all(p1b, "fig1b_env_frequency", 115, 65)

# ===========================================================================
# Figure 1c: MAGs vs other genomes
# ===========================================================================
mvi <- read_tsv(file.path(OUT_TABLES, "prevalence_mag_vs_isolate.tsv"), show_col_types = FALSE)
stopifnot(setequal(mvi$AminoAcid, aa_order))
p1c <- ggplot(mvi, aes(isolate, MAG, colour = AminoAcid)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.35) +
  geom_point(size = 1.2) +
  geom_text_repel(aes(label = abbr[AminoAcid]), size = TXT, family = FONT,
                  box.padding = 0.15, point.padding = 0.1, min.segment.length = 0.3,
                  segment.colour = "grey75", segment.size = 0.2, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = aa_colors, guide = "none") +
  coord_fixed(xlim = c(0, 0.45), ylim = c(0, 0.45), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 0.4, 0.1)) +
  scale_y_continuous(breaks = seq(0, 0.4, 0.1)) +
  labs(x = "Proportion auxotrophic in non-MAGs", y = "Proportion auxotrophic in MAGs") +
  theme_pub()
save_all(p1c, "fig1c_mag_vs_nonmag", 62, 65)

# ===========================================================================
# Figure 2b: observed vs modelled correlation, three example amino acids
# ===========================================================================
EX <- c("L.Serine", "L.Tryptophan", "L.Leucine")   # short, medium, long half-life; all fit well
od <- read_tsv(file.path(OUT_TABLES, "observed_decay.tsv"), show_col_types = FALSE) %>%
  filter(AminoAcid %in% EX) %>%
  mutate(x = mean_dist * H, panel = factor(sub("^L\\.", "", AminoAcid), levels = sub("^L\\.", "", EX)))
curves <- od %>% distinct(AminoAcid, panel, alpha) %>%
  crossing(x = seq(0, max(od$x), length.out = 300)) %>% mutate(rho = exp(-alpha * x / H))
hl_pts <- od %>% distinct(AminoAcid, panel, half_life) %>% mutate(x = half_life * H)
p2b <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
  geom_hline(yintercept = 0.5, colour = "grey55", linetype = "dashed", linewidth = 0.3) +
  geom_line(data = curves, aes(x, rho, colour = AminoAcid), linewidth = 0.7) +
  geom_errorbar(data = od, aes(x, ymin = phi_lo, ymax = phi_hi), width = 0, linewidth = 0.3) +
  geom_point(data = od, aes(x, phi_obs), size = 0.9) +
  # half-life: dotted drop line to the x axis plus a larger, outlined point
  geom_segment(data = hl_pts, aes(x = x, xend = x, y = -0.3, yend = 0.5, colour = AminoAcid),
               linetype = "dotted", linewidth = 0.5) +
  geom_point(data = hl_pts, aes(x, 0.5, fill = AminoAcid), shape = 21, colour = "white",
             stroke = 0.4, size = 2.8) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = aa_colors, guide = "none") +
  scale_fill_manual(values = aa_colors, guide = "none") +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = c(-0.1, 4.2), ylim = c(-0.3, 1.15), expand = FALSE) +
  labs(x = "Distance between genomes (substitutions per site)",
       y = "Correlation in auxotrophy state") +
  theme_pub() +
  theme(panel.grid.major.x = element_blank(),   # fewer gridlines
        panel.spacing.x = unit(5, "mm"))
save_all(p2b, "fig2b_observed_decay", 180, 58)

# ===========================================================================
# Figure 2c: half-lives
# ===========================================================================
UPPER_BOUND <- c("L.Lysine", "L.Glutamine")   # poor fit of observed decay (SD4)
hl <- read_tsv(file.path(OUT_TABLES, "halflife.tsv"), show_col_types = FALSE) %>%
  mutate(AminoAcid = as.character(AminoAcid), hl_sub = half_life * H,
         upper = AminoAcid %in% UPPER_BOUND)
stopifnot(setequal(hl$AminoAcid, aa_order))
p2c <- ggplot(hl, aes(y = AminoAcid, x = hl_sub, fill = AminoAcid)) +
  geom_col(data = filter(hl, !upper), width = 0.7) +
  geom_col(data = filter(hl, upper), colour = "grey40", width = 0.7,
           linewidth = 0.4, linetype = "66") +
  scale_fill_manual(values = aa_colors, guide = "none") +
  scale_y_discrete(limits = rev(aa_order), labels = abbr) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Phylogenetic half-life\n(substitutions per site)", y = NULL) +
  theme_pub() + theme(panel.grid.major.y = element_blank())
save_all(p2c, "fig2c_halflife_bars", 60, 75)
cat("Half-lives (substitutions per site):\n")
print(hl %>% transmute(AminoAcid, hl_sub = round(hl_sub, 3)) %>% arrange(hl_sub), n = Inf)

# ===========================================================================
# Figure 3a: environment odds ratios relative to the grand mean
# ===========================================================================
phylo <- read_tsv(file.path(OUT_MODELS, "phyloglm_environment_predicts_auxos.tsv"),
                  show_col_types = FALSE) %>%
  filter(predictor %in% names(env_cols)) %>%
  # response coded 0 = auxotrophic, so the odds of auxotrophy use -estimate (as in 03)
  mutate(odds_ratio = exp(-estimate),
         odds_lo = exp(-(estimate + 1.96 * s_e)),
         odds_hi = exp(-(estimate - 1.96 * s_e)),
         sig = p_adj < 0.05,
         response = factor(response, levels = aa_order),
         predictor = factor(predictor, levels = c("animal", "aquatic", "plant", "soil")))
stopifnot(nrow(phylo) == 63, !anyNA(phylo$predictor), !anyNA(phylo$response))

p3a <- ggplot(phylo, aes(x = response)) +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_segment(aes(xend = response, y = 1, yend = odds_ratio, colour = predictor),
               linewidth = 1.2, alpha = 0.18) +
  geom_linerange(aes(ymin = odds_lo, ymax = odds_hi), colour = "black", linewidth = 0.45) +
  geom_point(aes(y = odds_ratio, fill = predictor, size = sig),
             shape = 21, colour = "black", stroke = 0.25) +
  facet_wrap(~ predictor, ncol = 1, labeller = as_labeller(env_lab)) +
  scale_y_log10(breaks = c(0.05, 0.1, 0.2, 0.5, 1, 2, 5)) +
  scale_x_discrete(labels = abbr) +
  scale_colour_manual(values = env_cols, guide = "none") +
  scale_fill_manual(values = env_cols, guide = "none") +
  scale_size_manual(values = c(`FALSE` = 0.9, `TRUE` = 2), guide = "none") +
  labs(x = NULL, y = "Odds ratio relative to grand mean") +
  theme_pub() +
  theme(panel.grid.major.x = element_blank(), strip.text = element_text(hjust = 0),
        axis.text.x = element_text(angle = 45, hjust = 1))

# ===========================================================================
# Figure 3b: R2 partition (jackknife mean +/- SE)
# ===========================================================================
r2 <- read_tsv(file.path(OUT_MODELS, "r2_fulldata.tsv"), show_col_types = FALSE) %>%
  transmute(AminoAcid, Total = R2_total_raw, Env = R2_env_unique_raw)
jk <- read_tsv(file.path(OUT_MODELS, "r2_jackknife_ci.tsv"), show_col_types = FALSE)
r2 <- r2 %>%
  left_join(jk %>% filter(component == "R2_total") %>%
              transmute(AminoAcid, lo_t = mean - se, hi_t = mean + se), by = "AminoAcid") %>%
  left_join(jk %>% filter(component == "R2_env") %>%
              transmute(AminoAcid, lo_e = mean - se, hi_e = mean + se), by = "AminoAcid")
stopifnot(nrow(r2) == 16, !anyNA(r2$lo_t), !anyNA(r2$lo_e))

p3b <- ggplot(r2, aes(y = AminoAcid)) +
  geom_col(aes(x = Total), fill = "grey80", width = 0.8) +
  geom_col(aes(x = Env, fill = AminoAcid), width = 0.8) +
  geom_errorbar(aes(xmin = lo_t, xmax = hi_t), width = 0.3, colour = "grey35", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo_e, xmax = hi_e, colour = AminoAcid), width = 0.3, linewidth = 0.4) +
  scale_fill_manual(values = aa_colors, guide = "none") +
  scale_colour_manual(values = aa_colors, guide = "none") +
  scale_y_discrete(limits = rev(aa_order), labels = abbr) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = expression(R[lik]^2), y = NULL) +
  theme_pub() + theme(panel.grid.major.y = element_blank())

save_all(p3a, "fig3a_env_odds_ratios", 125, 150)
save_all(p3b, "fig3b_r2_partition", 55, 150)
save_all((p3a | p3b) + plot_layout(widths = c(2.6, 1)) + tags, "Figure3", 180, 150)

# ===========================================================================
# Figure 4a: univariate COG heatmap
# ===========================================================================
cog_names <- c(cog_O = "Posttrans. Modification", cog_U = "Intracellular Traffic",
               cog_N = "Motility", cog_M = "Cell Wall", cog_T = "Signal Transduction",
               cog_V = "Defense", cog_D = "Cell Cycle", cog_L = "Replication/Repair",
               cog_K = "Transcription", cog_J = "Translation",
               cog_Q = "Secondary Metabolites", cog_P = "Inorganic Ion T+M",
               cog_I = "Lipid T+M", cog_H = "Coenzyme T+M", cog_F = "Nucleotide T+M",
               cog_E = "Amino Acid T+M", cog_G = "Carbohydrate T+M",
               cog_C = "Energy Production")
cog_group <- c(setNames(rep("Cellular Processes and\nInformation Storage", 10), names(cog_names)[1:10]),
               setNames(rep("Metabolism", 8), names(cog_names)[11:18]))
uni <- readRDS(file.path(OUT_MODELS, "univariate_cog_results.rds")) %>%
  mutate(Response = factor(as.character(Response), levels = aa_order),
         cog = factor(cog_names[Predictor], levels = cog_names),
         grp = factor(cog_group[Predictor], levels = unique(cog_group)),
         ns = P_adj >= 0.05)
stopifnot(nrow(uni) == 288, !anyNA(uni$cog), !anyNA(uni$Response))
LIM <- 1
stopifnot(max(abs(uni$LogOdds)) <= LIM)
heat_fill <- scale_fill_gradient2(low = BLUE, mid = "white", high = RED, midpoint = 0,
                                  limits = c(-LIM, LIM), guide = "none")
p4a_main <- ggplot(uni, aes(Response, fct_rev(cog))) +
  geom_tile(aes(fill = LogOdds), colour = "white", linewidth = 0.2) +
  # non-significant cells (BH-adjusted P >= 0.05): small, faint cross so it marks
  # the cell without drawing the eye
  geom_text(data = filter(uni, ns), label = "X", colour = "grey70", size = 5 / .pt,
            family = FONT) +
  heat_fill +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_x_discrete(labels = abbr, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 270, size = PT_SMALL),
        panel.spacing.y = unit(2, "mm"))
# colour key with the direction explained on either side
key_df <- tibble(x = seq(-LIM, LIM, length.out = 101))
p4a_key <- ggplot(key_df, aes(x, 0, fill = x)) +
  geom_tile(height = 1) + heat_fill +
  annotate("text", x = -LIM * 1.2, y = 0, hjust = 1, size = TXT, family = FONT,
           label = "Function negatively\nassociated with auxotrophy") +
  annotate("text", x = LIM * 1.2, y = 0, hjust = 0, size = TXT, family = FONT,
           label = "Function positively\nassociated with auxotrophy") +
  scale_x_continuous(breaks = c(-1, 0, 1), labels = c("-1", "0", "+1"),
                     limits = c(-3.4, 3.4), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Log-odds coefficient", y = NULL) +
  theme_void(base_family = FONT) +
  theme(axis.text.x = element_text(size = PT_SMALL, colour = "grey25", margin = margin(t = 1)),
        axis.title.x = element_text(size = PT_TITLE, margin = margin(t = 2)))
p4a <- p4a_main / p4a_key + plot_layout(heights = c(1, 0.07))

# ===========================================================================
# Figure 4b: dAIC of environment and pooled COGs
# ===========================================================================
imp <- readRDS(file.path(OUT_MODELS, "phyloglm_importance_df_no_cog_E.rds")) %>%
  filter(Predictor %in% c("BROADCLASS_ONLY", "ALL_COGS_POOLED")) %>%
  mutate(Component = factor(if_else(Predictor == "BROADCLASS_ONLY", "Environment", "COG content"),
                            levels = c("COG content", "Environment")),
         Response = factor(Response, levels = rev(aa_order)))
stopifnot(nrow(imp) == 32)
p4b <- ggplot(imp, aes(DeltaAIC, Response, fill = Component)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = c(Environment = "#637E4A", `COG content` = "#69476A"),
                    breaks = c("Environment", "COG content"), name = NULL) +
  scale_y_discrete(labels = abbr) +
  labs(x = "\u0394AIC", y = NULL) +   # plain text so the symbol is set in Arial, not a symbol font
  theme_pub() +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0))

# ===========================================================================
# Figure 4c: COG fraction change by auxotrophy-count bin
# ===========================================================================
bins4 <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13-14")
ints <- readRDS(file.path(OUT_MODELS, "cog_bin_intercepts_pp.rds"))
shifts <- readRDS(file.path(OUT_MODELS, "cog_bin_results_pp.rds")) %>%
  mutate(Bin = sub("sum_auxos_bin", "", Term)) %>%
  left_join(ints %>% dplyr::select(COG_ID, intercept), by = "COG_ID") %>%
  mutate(rel = Estimate / intercept * 100, rel_se = StdErr / intercept * 100)
stopifnot(nrow(shifts) == 126, !anyNA(shifts$rel))
# panels ordered by the change in the highest bin, largest increase first
cog_order4 <- shifts %>% group_by(COG_ID) %>%
  summarise(top = rel[Bin == "13-14"], .groups = "drop") %>% arrange(desc(top)) %>% pull(COG_ID)
shifts <- bind_rows(shifts, tibble(COG_ID = unique(shifts$COG_ID), Bin = "0", rel = 0,
                                   rel_se = NA_real_, is_significant = TRUE)) %>%
  mutate(Bin = factor(Bin, levels = bins4),
         cog = factor(cog_names[COG_ID], levels = cog_names[cog_order4]),
         dir = if_else(rel >= 0, "up", "down"))
stopifnot(!anyNA(shifts$cog))
p4c <- ggplot(shifts, aes(Bin, rel, fill = dir, alpha = is_significant)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.25) +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = rel - rel_se, ymax = rel + rel_se), width = 0.3,
                linewidth = 0.25, colour = "grey20", alpha = 0.6, na.rm = TRUE) +
  facet_wrap(~ cog, ncol = 6, scales = "free_y", labeller = label_wrap_gen(width = 16)) +
  scale_fill_manual(values = c(up = "#CEAA38", down = "#854B56"), guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.25), guide = "none") +
  labs(x = "Auxotrophy count bin", y = "Change in COG fraction relative to\nprototrophic genomes (%)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid.major.x = element_blank(), strip.text = element_text(size = PT_SMALL),
        strip.clip = "off")

save_all(p4a, "fig4a_cog_heatmap", 125, 100)
save_all(p4b, "fig4b_aic", 55, 100)
save_all(p4c, "fig4c_cog_shifts", 180, 105)
# custom tags: the colour key (2nd plot) and 5c's side panels get no letter
fig4 <- ((p4a | p4b) + plot_layout(widths = c(2.3, 1))) / free(p4c) +   # free(): no y-axis alignment with 4a
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = list(c("a)", "", "b)", "c)")))
save_all(fig4, "Figure4", 180, 205)

# ===========================================================================
# Figure 5a, 5b: observed vs expected co-auxotrophy
# ===========================================================================
phyla_cols <- c(Proteobacteria = "#637E4A", Bacillota = "#CB7456", Bacteroidota = "#5B859E")
read_coauxo <- function(f) read_tsv(file.path(OUT_TABLES, f), show_col_types = FALSE) %>%
  mutate(group = recode(group, Firmicutes_A = "Bacillota"))
dbl <- read_coauxo("coauxo_doubles_by_group.tsv")
tri <- read_coauxo("coauxo_triples_by_group.tsv")
panel_coauxo <- function(d, lim, title, legend) {
  pts <- d %>% filter(group %in% names(phyla_cols)) %>%
    mutate(group = factor(group, levels = names(phyla_cols)))
  glob <- d %>% filter(set == "env", group == "global")
  stopifnot(nrow(glob) > 0, n_distinct(pts$group) == 3)
  ggplot() +
    geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = 0.35, linetype = "dashed") +
    geom_point(data = pts, aes(expected, observed, colour = group), alpha = 0.6, size = 0.6,
               stroke = 0) +
    geom_smooth(data = glob, aes(expected, observed), method = "lm", formula = y ~ x,
                se = FALSE, colour = "grey60", linewidth = 0.7, fullrange = TRUE) +
    coord_cartesian(xlim = c(0, lim), ylim = c(0, lim)) +   # zoom only: all points stay in the fit
    scale_colour_manual(values = phyla_cols, name = "Phylum",
                        guide = if (legend) guide_legend(override.aes = list(size = 1.8, alpha = 1)) else "none") +
    labs(title = title, x = "Expected frequency", y = "Observed frequency") +
    theme_pub()
}
p5a <- panel_coauxo(dbl, 0.3, "Double auxotrophy", FALSE)
p5b <- panel_coauxo(tri, 0.1, "Triple auxotrophy", TRUE)

# ===========================================================================
# Figure 5c: enrichment heatmap | enrichment range | prevalence (from S02)
# ===========================================================================
bins5 <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13+")
s8b <- read_tsv(file.path(OUT_TABLES, "table_s8b_enrichment_profiles.tsv"), show_col_types = FALSE) %>%
  transmute(AA = paste0("L.", `Amino acid`), bin = factor(Bin, levels = bins5),
            log2e = `Log2 enrichment`, global = `Global prev.`)
stopifnot(all(s8b$AA %in% aa_order), !anyNA(s8b$bin))
heat <- expand_grid(AA = aa_order, bin = factor(bins5, levels = bins5)) %>%
  left_join(s8b %>% dplyr::select(AA, bin, log2e), by = c("AA", "bin")) %>%
  mutate(AA = factor(AA, levels = rev(aa_order)), capped = pmax(pmin(log2e, 2), -4))
cross <- s8b %>% arrange(AA, bin) %>% group_by(AA) %>%
  summarise(bin = bin[which(log2e >= 0)[1]], .groups = "drop") %>%
  mutate(AA = factor(AA, levels = rev(aa_order)))
rng <- s8b %>% arrange(AA, bin) %>% group_by(AA) %>%
  summarise(lo = first(log2e), hi = last(log2e), .groups = "drop") %>%
  mutate(AA = factor(AA, levels = rev(aa_order)))
prev <- s8b %>% distinct(AA, global) %>% mutate(AA = factor(AA, levels = rev(aa_order)))
stopifnot(nrow(cross) == 16, !anyNA(cross$bin), nrow(prev) == 16)

p5c_heat <- ggplot(heat, aes(bin, AA, fill = capped)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = cross, aes(bin, AA), inherit.aes = FALSE, shape = 25,
             fill = "white", colour = "grey15", size = 1.6, stroke = 0.35) +
  scale_fill_gradientn(colours = c(BLUE, "white", RED),
                       values = rescale(c(-4, 0, 2)), limits = c(-4, 2), na.value = "grey75",
                       name = "Probability ratio",
                       breaks = log2(c(0.0625, 0.25, 1, 4)),
                       labels = c("1/16", "1/4", "global", "4"),
                       guide = guide_colourbar(barwidth = unit(30, "mm"), barheight = unit(2.5, "mm"),
                                               title.vjust = 0.9)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = abbr, expand = c(0, 0)) +
  labs(x = "Other auxotrophies", y = NULL) +
  theme_pub() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")
p5c_rng <- ggplot(rng, aes(y = AA)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_segment(aes(x = lo, xend = hi, yend = AA), colour = "grey35", linewidth = 0.5) +
  geom_point(aes(x = lo), shape = 21, fill = BLUE, colour = "white", size = 1.7, stroke = 0.3) +
  geom_point(aes(x = hi), shape = 21, fill = RED, colour = "white", size = 1.7, stroke = 0.3) +
  labs(x = expression(atop("Enrichment range", "(" * log[2] * ", bin 0 to highest)")), y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
p5c_prev <- ggplot(prev, aes(y = AA, x = global, fill = as.character(AA))) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = aa_colors, guide = "none") +
  scale_x_continuous(labels = function(x) x * 100, limits = c(0, 0.5),
                     breaks = c(0, 0.25, 0.5), expand = c(0, 0)) +
  labs(x = "MAGs\nauxotrophic (%)", y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
p5c <- p5c_heat + p5c_rng + p5c_prev + plot_layout(widths = c(5, 2, 1))

save_all(p5a, "fig5a_doubles", 75, 70)
save_all(p5b, "fig5b_triples", 100, 70)
save_all(p5c, "fig5c_burden_heatmap", 180, 115)
fig5 <- ((p5a | p5b) + plot_layout(widths = c(1, 1.33))) / p5c +
  plot_layout(heights = c(1, 1.65)) +
  plot_annotation(tag_levels = list(c("a)", "b)", "c)", "", "")))
save_all(fig5, "Figure5", 180, 190)

cat("\nPanel sizes (mm, width x height):\n")
for (n in names(sizes)) cat(sprintf("  %-24s %3.0f x %3.0f\n", n, sizes[[n]][1], sizes[[n]][2]))
cat("Amino-acid order:", paste(abbr[aa_order], collapse = " "), "\n")
cat("Wrote", OUT, "\n")
