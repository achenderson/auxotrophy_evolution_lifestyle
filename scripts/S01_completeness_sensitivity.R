# S01_completeness_sensitivity.R
#
# Does the >=85% completeness threshold inflate auxotrophy calls?
#
# THE QUESTION
# ------------
# Is 85% completeness stringent enough to call auxotrophy, given that a missing
# biosynthesis gene looks like a missing pathway?
# Auxotrophy burden does fall with completeness in the raw data: MAGs at 85-90%
# carry a mean of 4.53 auxotrophies against 3.38 at >=98%, a difference of 1.15.
#
# But that comparison confounds two things. Low-completeness assemblies are not
# a random sample of taxa -- they are enriched for lineages that are harder to
# assemble, and those lineages may be genuinely more auxotrophic. So the raw
# gradient is an upper bound on the artefact, not an estimate of it.
#
# THE DESIGN
# ----------
# Compare genomes WITHIN the same genus. Genus membership holds lifestyle
# roughly constant, so a residual association between completeness and burden
# inside a genus is attributable to assembly completeness rather than biology.
#
# Two estimators, reported together:
#
#   (1) Paired contrast. For genera containing at least `MIN_PER_SIDE` genomes
#       below `LOW_MAX` completeness and at least that many at or above
#       `HIGH_MIN`, take the difference in mean burden. Intuitive, but uses
#       only genera that span both extremes.
#
#   (2) Within-genus (fixed-effects) slope. Centre burden and completeness
#       within each genus, then regress. Uses every genus with at least two
#       genomes, so far more data, and gives the effect per percentage point
#       of completeness.
#
# WHY specI IS NOT USED: every MAG in this dataset has its own specI cluster
# (8,249 MAGs, 8,249 clusters), so there is no within-species replication at
# all. Genus is the finest rank with usable replication.
#
# LIMITATIONS, stated plainly because they bound the interpretation:
#   - Genus is broad. Low-completeness members of a genus may be genuinely
#     different species with different lifestyles, so these estimates are not
#     clean causal effects; they bound the artefact rather than isolate it.
#   - Genera spanning both completeness extremes are a non-random subset.
#   - Completeness is itself a CheckM2 estimate, with its own error.
#
# Run from the scripts/ directory:
#   Rscript S01_completeness_sensitivity.R

suppressPackageStartupMessages({
  library(tidyverse)
})

# Deliberately reads the c85 cohort at either threshold: this analysis IS the
# comparison across completeness, so it needs the low-completeness genomes.
COHORT      <- "../cohorts/c85/all_high_quality.tsv"
METADATA    <- "../data/filtered_bac120metadata.tsv"
OUT_TABLES  <- "../results/tables"
OUT_FIGS    <- "../figures"

LOW_MAX      <- 95   # "low completeness" is < this
HIGH_MIN     <- 98   # "near complete" is >= this
MIN_PER_SIDE <- 2    # genomes required on each side of a genus contrast

for (d in c(OUT_TABLES, OUT_FIGS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

RESPONSES <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

# ---------------------------------------------------------------------------
# Data: MAGs only, with GTDB genus attached
# ---------------------------------------------------------------------------
cat("Reading inputs\n")
mags <- read_tsv(COHORT, show_col_types = FALSE) %>%
  filter(metagenome == "YES") %>%
  mutate(Completeness = as.numeric(Completeness)) %>%
  filter(!is.na(Completeness))

meta <- read_tsv(METADATA, show_col_types = FALSE,
                 col_select = c("accession", "gtdb_taxonomy")) %>%
  mutate(genus  = str_match(gtdb_taxonomy, "g__([^;]*)")[, 2],
         phylum = str_match(gtdb_taxonomy, "p__([^;]*)")[, 2]) %>%
  mutate(across(c(genus, phylum), ~ na_if(str_trim(.x), ""))) %>%
  dplyr::select(accession, genus, phylum)

d <- mags %>%
  left_join(meta, by = c("GCF" = "accession")) %>%
  filter(!is.na(genus))

cat(sprintf("  MAGs with a GTDB genus : %d  (%d genera, %d phyla)\n",
            nrow(d), n_distinct(d$genus), n_distinct(d$phylum)))

# ---------------------------------------------------------------------------
# Reference: the raw, confounded gradient
# ---------------------------------------------------------------------------
bands <- d %>%
  mutate(band = cut(Completeness, c(85, 90, 95, 98, Inf),
                    labels = c("85-90", "90-95", "95-98", ">=98"),
                    right = FALSE)) %>%
  filter(!is.na(band)) %>%
  group_by(band) %>%
  summarise(n = n(), mean_burden = mean(sum_auxos), .groups = "drop")

raw_gap <- bands$mean_burden[bands$band == "85-90"] -
           bands$mean_burden[bands$band == ">=98"]

cat("\nRaw gradient (confounded by taxonomic composition):\n")
print(as.data.frame(bands %>% mutate(mean_burden = round(mean_burden, 2))),
      row.names = FALSE)
cat(sprintf("  85-90%% minus >=98%% : %+.2f auxotrophies\n", raw_gap))

# ---------------------------------------------------------------------------
# Estimator 1: within-genus paired contrast
# ---------------------------------------------------------------------------
cat("\n=== Estimator 1: within-genus paired contrast ===\n")

paired <- d %>%
  mutate(side = case_when(Completeness <  LOW_MAX  ~ "low",
                          Completeness >= HIGH_MIN ~ "high",
                          TRUE                     ~ NA_character_)) %>%
  filter(!is.na(side)) %>%
  group_by(genus, side) %>%
  summarise(n = n(), burden = mean(sum_auxos), .groups = "drop") %>%
  pivot_wider(names_from = side, values_from = c(n, burden)) %>%
  filter(!is.na(n_low), !is.na(n_high),
         n_low >= MIN_PER_SIDE, n_high >= MIN_PER_SIDE) %>%
  mutate(difference = burden_low - burden_high) %>%
  arrange(desc(difference))

if (nrow(paired) < 3) {
  stop("Only ", nrow(paired), " genera span both completeness strata; ",
       "the paired contrast is not usable. Loosen LOW_MAX / HIGH_MIN / MIN_PER_SIDE.")
}

tt <- t.test(paired$difference)
wt <- suppressWarnings(wilcox.test(paired$difference, exact = FALSE))

cat(sprintf("  genera contributing      : %d\n", nrow(paired)))
cat(sprintf("  genomes (low / high)     : %d / %d\n",
            sum(paired$n_low), sum(paired$n_high)))
cat(sprintf("  mean burden, low         : %.2f\n", mean(paired$burden_low)))
cat(sprintf("  mean burden, near-compl. : %.2f\n", mean(paired$burden_high)))
cat(sprintf("  mean difference          : %+.2f  (95%% CI %+.2f to %+.2f)\n",
            tt$estimate, tt$conf.int[1], tt$conf.int[2]))
cat(sprintf("  median difference        : %+.2f\n", median(paired$difference)))
cat(sprintf("  genera with low > high   : %d / %d (%.0f%%)\n",
            sum(paired$difference > 0), nrow(paired),
            100 * mean(paired$difference > 0)))
cat(sprintf("  paired t                 : t = %.2f, p = %.4g\n", tt$statistic, tt$p.value))
cat(sprintf("  Wilcoxon signed-rank     : p = %.4g\n", wt$p.value))
cat(sprintf("\n  share of the raw gradient explained by completeness: %.0f%%\n",
            100 * unname(tt$estimate) / raw_gap))

write_tsv(paired, file.path(OUT_TABLES, "completeness_within_genus_paired.tsv"))

# ---------------------------------------------------------------------------
# Estimator 2: within-genus (fixed-effects) slope
# ---------------------------------------------------------------------------
cat("\n=== Estimator 2: within-genus slope ===\n")

fe <- d %>%
  group_by(genus) %>%
  filter(n() >= 2, sd(Completeness) > 0) %>%
  mutate(burden_c = sum_auxos   - mean(sum_auxos),
         comp_c   = Completeness - mean(Completeness)) %>%
  ungroup()

m_fe <- lm(burden_c ~ comp_c + 0, data = fe)   # no intercept: already centred
s    <- summary(m_fe)$coefficients
ci   <- confint(m_fe)

cat(sprintf("  genera used               : %d\n", n_distinct(fe$genus)))
cat(sprintf("  genomes used              : %d\n", nrow(fe)))
cat(sprintf("  slope per 1%% completeness : %+.4f auxotrophies (SE %.4f, p = %.3g)\n",
            s[1, 1], s[1, 2], s[1, 4]))
cat(sprintf("  95%% CI                    : %+.4f to %+.4f\n", ci[1, 1], ci[1, 2]))
cat(sprintf("  implied 87.5%% vs 99%%      : %+.2f auxotrophies\n",
            s[1, 1] * (87.5 - 99)))

# Naive expectation if auxotrophy were called by gene presence alone
naive <- tibble(
  completeness = c(87.5, 92.5, 96.5, 99.0),
  k3 = 1 - (completeness / 100)^3,
  k5 = 1 - (completeness / 100)^5,
  k8 = 1 - (completeness / 100)^8
)
cat("\n  For comparison, P(at least one gene of a k-gene pathway absent):\n")
print(as.data.frame(naive %>% mutate(across(starts_with("k"), ~ round(100 * .x, 1)))),
      row.names = FALSE)

# ---------------------------------------------------------------------------
# Per amino acid: where does the inflation concentrate?
# ---------------------------------------------------------------------------
cat("\n=== Per amino acid, within-genus prevalence difference ===\n")

per_aa <- d %>%
  mutate(side = case_when(Completeness <  LOW_MAX  ~ "low",
                          Completeness >= HIGH_MIN ~ "high",
                          TRUE                     ~ NA_character_)) %>%
  filter(!is.na(side), genus %in% paired$genus) %>%
  group_by(genus, side) %>%
  summarise(across(all_of(RESPONSES), ~ mean(.x == 0)), .groups = "drop") %>%
  pivot_longer(all_of(RESPONSES), names_to = "AminoAcid", values_to = "prevalence") %>%
  pivot_wider(names_from = side, values_from = prevalence) %>%
  filter(!is.na(low), !is.na(high)) %>%
  group_by(AminoAcid) %>%
  summarise(n_genera        = n(),
            prev_low        = mean(low),
            prev_high       = mean(high),
            difference      = mean(low - high),
            p_value         = tryCatch(t.test(low - high)$p.value, error = function(e) NA_real_),
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         AminoAcid = factor(AminoAcid, levels = RESPONSES)) %>%
  arrange(desc(difference))

print(as.data.frame(per_aa %>%
        mutate(across(c(prev_low, prev_high, difference), ~ round(100 * .x, 1)),
               across(c(p_value, p_adj), ~ signif(.x, 3)))), row.names = FALSE)

write_tsv(per_aa, file.path(OUT_TABLES, "completeness_within_genus_per_aa.tsv"))

# ---------------------------------------------------------------------------
# Threshold sensitivity: is the estimate an artefact of our cutoffs?
# ---------------------------------------------------------------------------
cat("\n=== Sensitivity to the cutoffs ===\n")

grid <- expand_grid(low_max = c(92, 95, 97), high_min = c(97, 98, 99),
                    min_side = c(1, 2, 3)) %>%
  filter(low_max < high_min)

sens <- grid %>%
  mutate(res = pmap(list(low_max, high_min, min_side), function(lm_, hm_, ms_) {
    p <- d %>%
      mutate(side = case_when(Completeness <  lm_ ~ "low",
                              Completeness >= hm_ ~ "high",
                              TRUE                ~ NA_character_)) %>%
      filter(!is.na(side)) %>%
      group_by(genus, side) %>%
      summarise(n = n(), burden = mean(sum_auxos), .groups = "drop") %>%
      pivot_wider(names_from = side, values_from = c(n, burden)) %>%
      filter(!is.na(n_low), !is.na(n_high), n_low >= ms_, n_high >= ms_) %>%
      mutate(difference = burden_low - burden_high)
    if (nrow(p) < 3) return(tibble(n_genera = nrow(p), mean_diff = NA_real_, p_value = NA_real_))
    tt <- t.test(p$difference)
    tibble(n_genera = nrow(p), mean_diff = unname(tt$estimate), p_value = tt$p.value)
  })) %>%
  unnest(res)

print(as.data.frame(sens %>% mutate(mean_diff = round(mean_diff, 3),
                                    p_value = signif(p_value, 3))), row.names = FALSE)
write_tsv(sens, file.path(OUT_TABLES, "completeness_sensitivity_grid.tsv"))

# ---------------------------------------------------------------------------
# Figure: two panels
# ---------------------------------------------------------------------------
pa <- ggplot(fe, aes(x = comp_c, y = burden_c)) +
  geom_point(alpha = 0.15, size = 0.7, colour = "grey40") +
  geom_smooth(method = "lm", formula = y ~ x + 0, se = TRUE, colour = "#2E4D6F") +
  theme_minimal(base_size = 11) +
  labs(subtitle = sprintf("a  within-genus slope: %+.3f auxotrophies per 1%% completeness",
                          s[1, 1]),
       x = "completeness, centred within genus (%)",
       y = "auxotrophy burden, centred within genus")

pb <- ggplot(per_aa, aes(x = reorder(gsub("^L\\.", "", AminoAcid), difference),
                         y = 100 * difference)) +
  geom_col(fill = "#2E4D6F", width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey40") +
  coord_flip() +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank()) +
  labs(subtitle = sprintf("b  per amino acid, %d genera", nrow(paired)),
       x = NULL,
       y = "prevalence difference, low minus near-complete (pp)")

pdf(file.path(OUT_FIGS, "figS_completeness_within_genus.pdf"), width = 11, height = 5)
print(pa); print(pb)
dev.off()

cat("\nWrote tables:\n")
for (f in c("completeness_within_genus_paired.tsv",
            "completeness_within_genus_per_aa.tsv",
            "completeness_sensitivity_grid.tsv"))
  cat("  ", file.path(OUT_TABLES, f), "\n", sep = "")
cat("Wrote figure:\n  ", file.path(OUT_FIGS, "figS_completeness_within_genus.pdf"),
    "\n  (two pages; combine with patchwork or in Illustrator for a two-panel figure)\n", sep = "")
