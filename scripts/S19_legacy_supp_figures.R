# S19_legacy_supp_figures.R
#
# Draws supplementary figures from the cohorts and result tables. No model is
# refitted here; every number comes from a cohort file or from a table written
# by an earlier script.
#
#   Fig S1   dAIC phyloglm vs GLM per amino acid        results/models/aic_env_only.tsv (03)
#   Fig S2   environment log-odds, GLM vs phyloglm      results/models/{glm,phyloglm}_environment_predicts_auxos.tsv (03)
#   Fig S4   auxotrophy count, MAGs vs isolates         cohorts/all_high_quality.tsv
#   Fig S5   auxotrophy count vs contig count (MAGs)    cohorts/mags.tsv + data/FINAL_high_qual_auxos_and_env.tsv
#   Fig S6   prevalence, MAGs vs isolates at >= 98%     cohorts/all_high_quality.tsv
#   Fig S7   phylo correction benefit vs half-life      aic_env_only.tsv + tables/halflife.tsv (02)
#   Fig S8   change in environment dAIC given COGs      results/models/aic_env_comparison.tsv (04)
#   Fig S11  half-life vs shift in predicted probability tables/fig3a_predicted_probabilities.tsv (03)
#   Fig S21  MPD of prototrophs vs auxotrophs           cohorts/mags_tree.tsv + tree
#
# Sign: phyloglm/GLM coefficients are fitted on the prototrophy scale (1 =
# prototroph); Fig S2 negates them so that positive = more auxotrophy.
#
# Run from scripts/:  AUXO_THRESHOLD=85 Rscript S19_legacy_supp_figures.R

suppressPackageStartupMessages({
  library(tidyverse); library(ape); library(ggrepel)
})
source("fit_helpers.R")
source("paths.R")

aa_order <- c("L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
              "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
              "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
              "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan")
short <- function(x) sub("^L\\.", "", x)
auxo_colors <- c(
  "L.Glutamine" = "#5B859E", "L.Serine" = "#2E4D6F", "L.Asparagine" = "#465D55",
  "L.Lysine" = "#637E4A", "L.Cysteine" = "#235D46", "L.Tyrosine" = "#9E7C62",
  "L.Arginine" = "#CB7456", "L.Leucine" = "#B3573B", "L.Threonine" = "#CF8683",
  "L.Valine" = "#995556", "L.Phenylalanine" = "#854B56", "L.Histidine" = "#A57EA0",
  "L.Isoleucine" = "#69476A", "L.Proline" = "#9C7C50", "L.Methionine" = "#CEAA38",
  "L.Tryptophan" = "#B38711")
env_colors <- c(animal = "#8E4A5A", aquatic = "#2E4D6F", plant = "#3F7F5F", soil = "#B38711")
NAVY <- "#2E4D6F"
theme_s <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT_FIGS, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(OUT_FIGS, paste0(name, ".png")), p, width = w, height = h, dpi = 120)
}
log_lines <- character(0)
note <- function(...) { m <- sprintf(...); cat(m, "\n"); log_lines <<- c(log_lines, m) }

aic  <- read_tsv(file.path(OUT_MODELS, "aic_env_only.tsv"), show_col_types = FALSE)
hl   <- read_tsv(file.path(OUT_TABLES, "halflife.tsv"), show_col_types = FALSE)
stopifnot(setequal(aic$Response, aa_order), setequal(hl$AminoAcid, aa_order))

# ---- Fig S1 -------------------------------------------------------------------
s1 <- aic %>% mutate(AA = factor(Response, levels = aa_order))
p1 <- ggplot(s1, aes(AA, DeltaAIC_phylo_vs_glm)) +
  geom_col(fill = NAVY, width = 0.75) +
  geom_hline(yintercept = 0, colour = "grey40") +
  scale_x_discrete(labels = short) +
  labs(x = NULL, y = expression(Delta*"AIC = AIC(phyloglm) " - " AIC(GLM)")) +
  theme_s + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p1, "supp_delta_aic_phylo_vs_glm", 7.5, 4.2)
note("S1: dAIC(phylo - GLM) range %.0f to %.0f; all negative: %s",
     min(s1$DeltaAIC_phylo_vs_glm), max(s1$DeltaAIC_phylo_vs_glm), all(s1$DeltaAIC_phylo_vs_glm < 0))

# ---- Fig S2 -------------------------------------------------------------------
glm_c <- read_tsv(file.path(OUT_MODELS, "glm_environment_predicts_auxos.tsv"), show_col_types = FALSE)
phy_c <- read_tsv(file.path(OUT_MODELS, "phyloglm_environment_predicts_auxos.tsv"), show_col_types = FALSE)
s2 <- inner_join(glm_c %>% select(response, predictor, glm = estimate),
                 phy_c %>% select(response, predictor, phylo = estimate),
                 by = c("response", "predictor")) %>%
  filter(predictor != "(Intercept)") %>%
  mutate(glm = -glm, phylo = -phylo,               # auxotrophy scale
         shift = phylo - glm,
         lab = ifelse(abs(shift) > 0.3, paste0(short(response), ", ", predictor), ""))
stopifnot(nrow(s2) > 0)
p2 <- ggplot(s2, aes(glm, phylo, colour = predictor)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(size = 2) +
  geom_text_repel(aes(label = lab), size = 2.5, show.legend = FALSE, max.overlaps = 30,
                  min.segment.length = 0.2) +
  scale_colour_manual(values = env_colors) +
  coord_equal() +
  labs(x = "Log-odds of auxotrophy, GLM", y = "Log-odds of auxotrophy, phyloglm",
       colour = "Environment") +
  theme_s
save_fig(p2, "supp_logodds_scatter_phylo_vs_glm", 7, 6.5)
note("S2: %d environment-amino acid coefficients; r(GLM, phylo) = %.3f; |shift| > 0.3: %d",
     nrow(s2), cor(s2$glm, s2$phylo), sum(abs(s2$shift) > 0.3))

# ---- Fig S4 -------------------------------------------------------------------
ahq <- read_tsv(file.path(COHORT_DIR, "all_high_quality.tsv"), show_col_types = FALSE) %>%
  mutate(type = ifelse(metagenome == "YES", "MAG", "Isolate"))
stopifnot(all(ahq$metagenome %in% c("YES", "NO")))
n_type <- count(ahq, type)
wt <- wilcox.test(sum_auxos ~ type, data = ahq)
s4 <- ahq %>% mutate(type = factor(type, levels = c("Isolate", "MAG"),
  labels = paste0(c("Isolates", "MAGs"), "\n(n = ",
                  format(n_type$n[match(c("Isolate", "MAG"), n_type$type)], big.mark = ","), ")")))
p4 <- ggplot(s4, aes(type, sum_auxos, fill = type)) +
  geom_boxplot(outlier.size = 0.6, width = 0.55) +
  scale_fill_manual(values = c("#9E7C62", NAVY), guide = "none") +
  labs(x = NULL, y = "Auxotrophies per genome (of 16)") +
  theme_s
save_fig(p4, "supp_mag_vs_isolate_boxplot", 4.5, 5)
med <- ahq %>% group_by(type) %>% summarise(median = median(sum_auxos), mean = mean(sum_auxos))
note("S4: isolates n = %d (median %.0f, mean %.2f); MAGs n = %d (median %.0f, mean %.2f); Wilcoxon P = %.2g",
     n_type$n[n_type$type == "Isolate"], med$median[med$type == "Isolate"], med$mean[med$type == "Isolate"],
     n_type$n[n_type$type == "MAG"], med$median[med$type == "MAG"], med$mean[med$type == "MAG"], wt$p.value)

# ---- Fig S5 -------------------------------------------------------------------
contigs <- read_tsv("../data/FINAL_high_qual_auxos_and_env.tsv", show_col_types = FALSE,
                    col_select = c(GCF, ncbi_contig_count)) %>% distinct() %>%
  mutate(ncbi_contig_count = suppressWarnings(as.numeric(ncbi_contig_count)))   # "none" -> NA
mags <- read_tsv(file.path(COHORT_DIR, "mags.tsv"), show_col_types = FALSE) %>%
  left_join(contigs, by = "GCF")
stopifnot(nrow(mags) == nrow(distinct(mags, GCF)))
s5 <- mags %>% filter(!is.na(ncbi_contig_count)) %>%
  mutate(bin = cut(ncbi_contig_count, c(0, 1, 10, 50, 100, 500, Inf),
                   labels = c("1", "2-10", "11-50", "51-100", "101-500", "500+"))) %>%
  group_by(bin) %>% summarise(n = n(), mean = mean(sum_auxos), se = sd(sum_auxos) / sqrt(n()),
                              .groups = "drop")
p5 <- ggplot(s5, aes(bin, mean)) +
  geom_col(fill = NAVY, width = 0.75) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_text(aes(y = mean + se, label = format(n, big.mark = ",")), vjust = -0.5, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Number of contigs", y = "Mean auxotrophies per MAG") +
  theme_s
save_fig(p5, "supp_contig_count", 6, 4.2)
rho5 <- with(mags %>% filter(!is.na(ncbi_contig_count)),
             cor.test(ncbi_contig_count, sum_auxos, method = "spearman", exact = FALSE))
note("S5: %d of %d MAGs with contig count; Spearman rho(contigs, burden) = %.3f (P = %.2g); per bin: %s",
     sum(s5$n), nrow(mags), rho5$estimate, rho5$p.value,
     paste(sprintf("%s n=%d mean=%.2f", s5$bin, s5$n, s5$mean), collapse = "; "))

# ---- Fig S6 -------------------------------------------------------------------
hq98 <- ahq %>% filter(Completeness >= 98)
n98 <- count(hq98, type)
s6 <- hq98 %>% group_by(type) %>%
  summarise(across(all_of(aa_order), ~ 100 * mean(. == 0)), .groups = "drop") %>%
  pivot_longer(-type, names_to = "AA", values_to = "pct") %>%
  pivot_wider(names_from = type, values_from = pct)
lim6 <- c(0, max(c(s6$MAG, s6$Isolate)) * 1.05)
p6 <- ggplot(s6, aes(Isolate, MAG, colour = AA)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 2.5) +
  geom_text_repel(aes(label = short(AA)), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = auxo_colors, guide = "none") +
  coord_equal(xlim = lim6, ylim = lim6) +
  labs(x = "Auxotrophy frequency in isolates (%)", y = "Auxotrophy frequency in MAGs (%)") +
  theme_s
save_fig(p6, "supp_high_qual_mag_vs_isolate", 5.5, 5.5)
note("S6: >=98%% completeness: MAGs n = %d, isolates n = %d; MAG > isolate for %d of 16 amino acids",
     n98$n[n98$type == "MAG"], n98$n[n98$type == "Isolate"], sum(s6$MAG > s6$Isolate))

# ---- Fig S7 -------------------------------------------------------------------
s7 <- aic %>% select(AminoAcid = Response, DeltaAIC_phylo_vs_glm) %>%
  left_join(hl %>% select(AminoAcid, half_life), by = "AminoAcid") %>%
  mutate(benefit = -DeltaAIC_phylo_vs_glm)
ct7 <- cor.test(s7$half_life, s7$benefit)
p7 <- ggplot(s7, aes(half_life, benefit)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = NAVY, fill = "grey85") +
  geom_point(aes(colour = AminoAcid), size = 2.5) +
  geom_text_repel(aes(label = short(AminoAcid)), size = 3) +
  scale_colour_manual(values = auxo_colors, guide = "none") +
  labs(x = expression("Phylogenetic half-life (" * t[1/2] * ")"),
       y = expression(Delta*"AIC = AIC(GLM) " - " AIC(phyloglm)")) +
  theme_s
save_fig(p7, "supp_phylo_correction_vs_halflife", 6, 4.8)
note("S7: Pearson r(half-life, AIC benefit) = %.3f (P = %.2g)", ct7$estimate, ct7$p.value)

# ---- Fig S8 -------------------------------------------------------------------
cmp <- read_tsv(file.path(OUT_MODELS, "aic_env_comparison.tsv"), show_col_types = FALSE) %>%
  mutate(AA = factor(Response, levels = aa_order))
stopifnot(nrow(cmp) == 16)
p8 <- ggplot(cmp, aes(AA, ddAIC_env)) +
  geom_col(fill = "#B3573B", width = 0.75) +
  geom_hline(yintercept = 0, colour = "grey40") +
  scale_x_discrete(labels = short) +
  labs(x = NULL, y = expression(Delta*"AIC environment: given COGs " - " alone")) +
  theme_s + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p8, "supp_env_aic_ddelta", 7.5, 4.2)
note("S8: n = %d MAGs; env dAIC alone %.0f-%.0f, given COGs %.1f to %.1f; change %.0f to %.0f; all negative: %s",
     cmp$n[1], min(cmp$dAIC_env_only), max(cmp$dAIC_env_only), min(cmp$dAIC_env_given_cog),
     max(cmp$dAIC_env_given_cog), min(cmp$ddAIC_env), max(cmp$ddAIC_env), all(cmp$ddAIC_env < 0))

# ---- Fig S11 ------------------------------------------------------------------
pp <- read_tsv(file.path(OUT_TABLES, "fig3a_predicted_probabilities.tsv"), show_col_types = FALSE)
s11 <- pp %>% group_by(AminoAcid = Response) %>%
  summarise(shift = mean(Phylo_Corrected - Uncorrected_GLM), .groups = "drop") %>%
  left_join(hl %>% select(AminoAcid, half_life), by = "AminoAcid")
stopifnot(nrow(s11) == 16)
ct11 <- cor.test(s11$half_life, s11$shift)
p11 <- ggplot(s11, aes(half_life, shift)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = NAVY, fill = "grey85") +
  geom_point(aes(colour = AminoAcid), size = 2.5) +
  geom_text_repel(aes(label = short(AminoAcid)), size = 3) +
  scale_colour_manual(values = auxo_colors, guide = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = expression("Phylogenetic half-life (" * t[1/2] * ")"),
       y = "Mean shift in predicted probability\n(phyloglm - GLM)") +
  theme_s
save_fig(p11, "Supp_Fig_K_Phylo_Correction_Correlation", 6, 4.8)
note("S11: Pearson r(half-life, mean shift) = %.3f (P = %.2g); shift range %.1f to %.1f pp",
     ct11$estimate, ct11$p.value, 100 * min(s11$shift), 100 * max(s11$shift))

# ---- Fig S21 ------------------------------------------------------------------
mt <- read_tsv(file.path(COHORT_DIR, "mags_tree.tsv"), show_col_types = FALSE)
tree <- rescale_tree_as_submitted(read.tree(file.path(COHORT_DIR, "tree_mags_tree.nwk")))
stopifnot(setequal(tree$tip.label, mt$GCF))
D <- cophenetic(tree)
D <- D[mt$GCF, mt$GCF]
mpd <- function(idx) { m <- D[idx, idx]; mean(m[upper.tri(m)]) }
s21 <- map_dfr(aa_order, function(a) {
  aux <- mt[[a]] == 0
  tibble(AminoAcid = a, Auxotrophic = mpd(which(aux)), Prototrophic = mpd(which(!aux)))
})
rm(D); invisible(gc())
s21l <- s21 %>% pivot_longer(-AminoAcid, names_to = "group", values_to = "mpd") %>%
  mutate(AminoAcid = factor(AminoAcid, levels = rev(aa_order)))
p21 <- ggplot(s21l, aes(mpd, AminoAcid, colour = group, shape = group)) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = c(Auxotrophic = "#B3573B", Prototrophic = NAVY)) +
  scale_shape_manual(values = c(Auxotrophic = 17, Prototrophic = 16)) +
  scale_y_discrete(labels = short) +
  labs(x = "Mean phylogenetic distance (unit-height tree)", y = NULL, colour = NULL, shape = NULL) +
  theme_s + theme(legend.position = "top")
save_fig(p21, "supp_mpd_prototrophs_vs_auxotrophs", 5.5, 5.5)
write_tsv(s21, file.path(OUT_TABLES, "S19_mpd_prototroph_auxotroph.tsv"))
note("S21: n = %d MAGs; prototroph MPD < auxotroph MPD for %d of 16", nrow(mt),
     sum(s21$Prototrophic < s21$Auxotrophic))

writeLines(log_lines, file.path(OUT_TABLES, "S19_legacy_supp_figures_summary.txt"))
