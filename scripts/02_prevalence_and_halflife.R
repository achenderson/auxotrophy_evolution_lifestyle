# 02_prevalence_and_halflife.R
#
# Figure 1  raw auxotrophy prevalence, no models
# Figure 2  phylogenetic half-life per amino acid
#
# COHORTS (read from cohorts/)
#   Figure 1  all_high_quality   16,398   MAGs and isolates together
#   Figure 2  mags_tree           6,754   MAGs present in the phylogeny
#
# btol: the half-life models use the phyloglm() default of 10, not the 50 used
# by the environment models in script 03. The diagnostics below record whether
# any model is constrained by it.
#
# Run from the scripts/ directory:
#   Rscript 02_prevalence_and_halflife.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
})
source("fit_helpers.R")
source("paths.R")   # COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS for this threshold

BTOL_HL    <- 10          # package default


RESPONSES <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

# ===========================================================================
# FIGURE 1 -- raw prevalence
# ===========================================================================
cat("=== Figure 1: raw prevalence ===\n")

all_hq    <- read_tsv(file.path(COHORT_DIR, "all_high_quality.tsv"), show_col_types = FALSE)
mags      <- read_tsv(file.path(COHORT_DIR, "mags.tsv"),             show_col_types = FALSE)
mags_tree <- read_tsv(file.path(COHORT_DIR, "mags_tree.tsv"),        show_col_types = FALSE)
mags_env  <- read_tsv(file.path(COHORT_DIR, "mags_tree_env.tsv"),    show_col_types = FALSE)

cat(sprintf("  all_high_quality %6d\n  mags %18d\n  mags_tree %13d\n  mags_tree_env %9d\n",
            nrow(all_hq), nrow(mags), nrow(mags_tree), nrow(mags_env)))

# Prevalence = fraction of genomes coded 0 (auxotrophic) for that amino acid.
prevalence_of <- function(d, label) {
  d %>%
    summarise(across(all_of(RESPONSES), ~ mean(.x == 0, na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "AminoAcid", values_to = "prevalence") %>%
    mutate(cohort = label, n = nrow(d))
}

# One table giving prevalence in every cohort, so that any prevalence quoted in
# the manuscript can be traced to the exact set it came from.
prev_all <- bind_rows(
  prevalence_of(all_hq,    "all_high_quality"),
  prevalence_of(mags,      "mags"),
  prevalence_of(mags_tree, "mags_tree"),
  prevalence_of(mags_env,  "mags_tree_env")
) %>%
  mutate(AminoAcid = factor(AminoAcid, levels = RESPONSES))

prev_wide <- prev_all %>%
  mutate(pct = round(100 * prevalence, 2)) %>%
  dplyr::select(AminoAcid, cohort, pct) %>%
  pivot_wider(names_from = cohort, values_from = pct) %>%
  arrange(AminoAcid)

write_tsv(prev_all,  file.path(OUT_TABLES, "prevalence_by_cohort_long.tsv"))
write_tsv(prev_wide, file.path(OUT_TABLES, "prevalence_by_cohort.tsv"))

cat("\nPrevalence (%) by cohort:\n")
print(as.data.frame(prev_wide), row.names = FALSE)

# MAG vs isolate, within the high-quality set (Figure 1 scatter)
mag_vs_iso <- all_hq %>%
  group_by(metagenome) %>%
  summarise(across(all_of(RESPONSES), ~ mean(.x == 0, na.rm = TRUE)),
            n = n(), .groups = "drop") %>%
  pivot_longer(all_of(RESPONSES), names_to = "AminoAcid", values_to = "prevalence") %>%
  dplyr::select(-n) %>%
  pivot_wider(names_from = metagenome, values_from = prevalence) %>%
  rename(isolate = `NO`, MAG = `YES`) %>%
  mutate(AminoAcid = factor(AminoAcid, levels = RESPONSES),
         difference = MAG - isolate) %>%
  arrange(AminoAcid)

write_tsv(mag_vs_iso, file.path(OUT_TABLES, "prevalence_mag_vs_isolate.tsv"))
cat("\nMAG vs isolate prevalence:\n")
print(as.data.frame(mag_vs_iso %>% mutate(across(where(is.numeric), ~ round(100 * .x, 2)))),
      row.names = FALSE)

# --- Prevalence by completeness band -------------------------------------
# This is what reconciles Figure 1 with Supplementary Figure S6. Figure 1 uses
# the whole high-quality set (completeness >= 85%); S6 restricts to >= 98%.
# Prevalence in MAGs falls steeply with completeness, so the two figures quote
# different numbers for the same amino acid and both are correct. Isolates are
# almost all >= 98% already, so they barely move -- which is why the MAG/isolate
# ratio narrows at the stringent threshold without closing.
BANDS <- tibble(
  band  = c("85-90", "90-95", "95-98", ">=98"),
  lower = c(85, 90, 95, 98),
  upper = c(90, 95, 98, Inf)
)

prev_by_completeness <- all_hq %>%
  mutate(Completeness = as.numeric(Completeness),
         genome_type  = if_else(metagenome == "YES", "MAG", "isolate")) %>%
  filter(!is.na(Completeness)) %>%
  mutate(band = cut(Completeness,
                    breaks = c(BANDS$lower, Inf),
                    labels = BANDS$band, right = FALSE)) %>%
  filter(!is.na(band)) %>%
  group_by(genome_type, band) %>%
  summarise(n = n(),
            mean_burden = mean(sum_auxos, na.rm = TRUE),
            across(all_of(RESPONSES), ~ mean(.x == 0, na.rm = TRUE)),
            .groups = "drop") %>%
  pivot_longer(all_of(RESPONSES), names_to = "AminoAcid", values_to = "prevalence") %>%
  mutate(AminoAcid = factor(AminoAcid, levels = RESPONSES))

write_tsv(prev_by_completeness,
          file.path(OUT_TABLES, "prevalence_by_completeness.tsv"))

cat("\nCompleteness gradient (reconciles Figure 1 with Figure S6):\n")
prev_by_completeness %>%
  dplyr::select(genome_type, band, n, mean_burden, AminoAcid, prevalence) %>%
  filter(AminoAcid == "L.Tryptophan") %>%
  mutate(Trp_pct = round(100 * prevalence, 1),
         mean_burden = round(mean_burden, 2)) %>%
  dplyr::select(genome_type, band, n, Trp_pct, mean_burden) %>%
  as.data.frame() %>% print(row.names = FALSE)

# The two thresholds actually quoted in the manuscript, side by side. Note the
# two subsets are NESTED, not disjoint: >=98 is contained in >=85.
hq_typed <- all_hq %>%
  mutate(Completeness = as.numeric(Completeness),
         genome_type  = if_else(metagenome == "YES", "MAG", "isolate")) %>%
  filter(!is.na(Completeness))

summarise_threshold <- function(d, label) {
  d %>%
    group_by(genome_type) %>%
    summarise(n = n(),
              mean_burden = mean(sum_auxos, na.rm = TRUE),
              across(all_of(RESPONSES), ~ mean(.x == 0, na.rm = TRUE)),
              .groups = "drop") %>%
    mutate(threshold = label)
}

threshold_summary <- bind_rows(
    summarise_threshold(hq_typed,                              ">=85 (Fig 1)"),
    summarise_threshold(filter(hq_typed, Completeness >= 98),  ">=98 (Fig S6)")
  ) %>%
  pivot_longer(all_of(RESPONSES), names_to = "AminoAcid", values_to = "prevalence") %>%
  mutate(AminoAcid = factor(AminoAcid, levels = RESPONSES)) %>%
  dplyr::select(threshold, genome_type, n, mean_burden, AminoAcid, prevalence)

write_tsv(threshold_summary,
          file.path(OUT_TABLES, "prevalence_by_threshold.tsv"))

cat("\nThe two thresholds quoted in the manuscript:\n")
threshold_summary %>%
  filter(AminoAcid == "L.Tryptophan") %>%
  mutate(Trp_pct = round(100 * prevalence, 1), mean_burden = round(mean_burden, 2)) %>%
  dplyr::select(threshold, genome_type, n, Trp_pct, mean_burden) %>%
  as.data.frame() %>% print(row.names = FALSE)

p1 <- ggplot(mag_vs_iso, aes(x = isolate, y = MAG)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(size = 2.5, colour = "#2E4D6F") +
  geom_text(aes(label = gsub("^L\\.", "", AminoAcid)), hjust = -0.15,
            size = 3, colour = "grey30") +
  coord_fixed(xlim = c(0, 0.5), ylim = c(0, 0.5)) +
  theme_minimal(base_size = 12) +
  labs(x = "prevalence in isolates", y = "prevalence in MAGs")
ggsave(file.path(OUT_FIGS, "fig1_mag_vs_isolate.pdf"), p1, width = 6, height = 6)

# ===========================================================================
# FIGURE 2 -- phylogenetic half-life
# ===========================================================================
cat("\n=== Figure 2: phylogenetic half-life ===\n")

tree <- read.tree(file.path(COHORT_DIR, "tree_mags_tree.nwk"))
# The cohort tree is already pruned. Rescale by the FULL tree's height, so half-lives are in units of
# the full bac120 tree's root-to-tip depth.
tree <- rescale_tree_as_submitted(tree)

d <- mags_tree %>% column_to_rownames("GCF")
d <- d[tree$tip.label, , drop = FALSE]
stopifnot(identical(rownames(d), tree$tip.label))
cat(sprintf("  %d genomes, %d tips, btol = %d\n", nrow(d), length(tree$tip.label), BTOL_HL))

hl_models <- list()
hl_diag   <- list()

for (resp in RESPONSES) {
  cat(".", sep = "")
  f <- as.formula(paste0("`", resp, "` ~ 1"))
  r <- fit_phyloglm_recorded(f, d, tree, btol = BTOL_HL,
                             label = resp, model = "intercept_only")
  hl_models[[resp]] <- r$fit
  hl_diag[[resp]]   <- r$diag
}
cat("\n")

hl_diag <- bind_rows(hl_diag)

halflife_df <- hl_diag %>%
  filter(fitted) %>%
  transmute(AminoAcid = factor(label, levels = RESPONSES),
            alpha,
            half_life = log(2) / alpha,
            n, btol, warned, eta_frac_of_btol, alphaWarn, verdict) %>%
  arrange(AminoAcid)

write_tsv(halflife_df, file.path(OUT_TABLES, "halflife.tsv"))
cat("\nHalf-life (units of root-to-tip depth):\n")
print(as.data.frame(halflife_df %>%
        mutate(alpha = round(alpha, 3), half_life = round(half_life, 4))),
      row.names = FALSE)

p2 <- ggplot(halflife_df, aes(x = AminoAcid, y = half_life)) +
  geom_col(width = 0.7, fill = "#2E4D6F") +
  coord_flip() +
  scale_x_discrete(labels = function(x) gsub("^L\\.", "", x)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank()) +
  labs(x = NULL, y = expression(phylogenetic~half~life~(t[1/2])))
ggsave(file.path(OUT_FIGS, "fig2_halflife.pdf"), p2, width = 6, height = 6)

# ===========================================================================
# Save and report
# ===========================================================================
save_model_bundle(
  models      = hl_models,
  diagnostics = hl_diag,
  out_dir     = OUT_MODELS,
  name        = "halflife",
  inputs      = c(file.path(COHORT_DIR, "mags_tree.tsv"),
                  file.path(COHORT_DIR, "tree_mags_tree.nwk")),
  notes       = paste("Intercept-only phyloglm, logistic_MPLE, btol =", BTOL_HL,
                      "- the package default.",
                      "Tree rescaled to unit height, so half-life is in units",
                      "of root-to-tip depth.")
)

report_convergence(hl_diag)

cat("\nWrote tables:\n")
for (f in c("prevalence_by_cohort.tsv", "prevalence_by_cohort_long.tsv",
            "prevalence_mag_vs_isolate.tsv", "halflife.tsv"))
  cat("  ", file.path(OUT_TABLES, f), "\n", sep = "")
cat("Wrote figures:\n")
for (f in c("fig1_mag_vs_isolate.pdf", "fig2_halflife.pdf"))
  cat("  ", file.path(OUT_FIGS, f), "\n", sep = "")
cat("\nThe published figures are drawn by S22_revised_main_figures.R.\n")
