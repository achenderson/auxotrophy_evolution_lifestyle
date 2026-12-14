# S11_mag_validation.R
#
# Benchmarks gapseq auxotrophy predictions on simulated metagenome-assembled
# genomes, and asks whether prediction error depends on assembly completeness.
#
# Supplementary Figure S3: are the simulated MAGs called reliably, and is the 85%
# completeness threshold stringent enough to call auxotrophy?
#
# TWO COMPARISONS, answering different questions
# ----------------------------------------------
#   vs COMPLETE-GENOME PREDICTION  gapseq applied to the same organism's
#       complete assembly. The same method on the same organism, differing only
#       in whether the genome came from a metagenome. Any disagreement is
#       attributable to the assembly step. NOT a comparison against truth.
#
#   vs LAB PHENOTYPE  experimentally determined auxotrophy. Ground truth, but
#       bounded by gapseq's own accuracy, so sensitivity is ~78% rather than
#       ~98% for reasons that have nothing to do with assembly.
#
# The first isolates the effect of assembly from that of gapseq itself.
#
# INPUTS
#   data/mag_validation_data_v2.tsv   MAG predictions + CheckM QC, 28 communities
#   data/supp_validation_data.tsv     per genome x compound: gapseq call on the
#                                     complete genome (`auxotroph`) and the
#                                     experimental phenotype (`auxo_lab`)
#
# Joined on the 9-digit assembly accession plus compound name. MAGICIAN mangles
# accessions (GCF_0001859051_ASM18590v1_genomic), hence the normalisation.
#
# Run from the scripts/ directory:
#   Rscript S11_mag_validation.R

suppressPackageStartupMessages({
  library(tidyverse)
})

MAG_PATH   <- "../data/mag_validation_data_v2.tsv"
REF_PATH   <- "../data/supp_validation_data.tsv"
OUT_TABLES <- "../results/tables"
OUT_FIGS   <- "../figures"

# Completeness bands. Four, deliberately: the trend across them is itself
# evidence, so they are not pooled to tighten the lowest interval. The lowest
# band is small (see the printed bin counts) and is reported with a confidence
# interval rather than as a bare point estimate.
BAND_BREAKS <- c(86, 90, 95, 98, Inf)
BAND_LABELS <- c("86-90", "90-95", "95-98", ">=98")
BAND_MID    <- c(88, 92.5, 96.5, 99)     # for the naive-expectation curve

# The existing isolate benchmark, for the comparison table. Hard-coded from the
# published confusion matrix because it is computed elsewhere (script S01).
ISOLATE <- tibble(comparison = "Isolate genomes (existing benchmark)",
                  TP = 142, FP = 67, TN = 3779, FN = 40)   # duplicate genome removed (S21)

# A pathway of PATHWAY_K genes, each independently absent with probability
# (1 - completeness), is called auxotrophic by a gene-presence method with
# probability 1 - completeness^k. This is the scale against which the observed
# false-positive rate should be read.
PATHWAY_K <- 5

for (d in c(OUT_TABLES, OUT_FIGS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# Wilson score interval: appropriate here because several cells are small and
# the normal approximation misbehaves near 0.
wilson <- function(x, n, conf = 0.95) {
  if (is.na(x) || is.na(n) || n == 0) return(c(NA_real_, NA_real_))
  z  <- qnorm(1 - (1 - conf) / 2)
  p  <- x / n
  d  <- 1 + z^2 / n
  c  <- (p + z^2 / (2 * n)) / d
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(max(0, c - hw), min(1, c + hw))
}

confusion <- function(d, truth_col) {
  d <- d %>% filter(!is.na(auxotroph), !is.na(.data[[truth_col]]))
  tibble(
    n_bins = n_distinct(d$bin_name),
    n      = nrow(d),
    TP     = sum(d$auxotroph == 1 & d[[truth_col]] == 1),
    FP     = sum(d$auxotroph == 1 & d[[truth_col]] == 0),
    TN     = sum(d$auxotroph == 0 & d[[truth_col]] == 0),
    FN     = sum(d$auxotroph == 0 & d[[truth_col]] == 1)
  )
}

add_rates <- function(d) {
  d %>% mutate(
    Accuracy    = (TP + TN) / (TP + FP + TN + FN),
    Sensitivity = TP / (TP + FN),
    Specificity = TN / (TN + FP),
    FP_rate     = FP / (FP + TN)          # false auxotrophy among prototrophs
  )
}

# ---------------------------------------------------------------------------
# Load and join
# ---------------------------------------------------------------------------
cat("Reading inputs\n")
mag <- read_tsv(MAG_PATH, show_col_types = FALSE)
ref <- read_tsv(REF_PATH, show_col_types = FALSE)
# GCF_000011065 appears twice in the reference file with identical rows; keep one
ref <- distinct(ref)
stopifnot(!anyDuplicated(ref[c("genome", "Compound.name")]))

cat(sprintf("  MAG rows %d across %d bins\n", nrow(mag), n_distinct(mag$bin_name)))
cat(sprintf("  reference rows %d across %d genomes\n", nrow(ref), n_distinct(ref$genome)))

joined <- mag %>%
  mutate(genome_acc = str_match(genome, "(GC[AF]_\\d{9})")[, 2]) %>%
  inner_join(
    ref %>% dplyr::select(genome, Compound.name,
                          ref_gapseq = auxotroph, auxo_lab),
    by = c("genome_acc" = "genome", "Compound.name")
  ) %>%
  mutate(band = cut(completeness, BAND_BREAKS, labels = BAND_LABELS, right = FALSE))

cat(sprintf("\njoined: %d comparisons, %d bins, %d genomes, %d compounds\n",
            nrow(joined), n_distinct(joined$bin_name),
            n_distinct(joined$genome_acc), n_distinct(joined$Compound.name)))
cat(sprintf("completeness  %.1f - %.1f%%\ncontamination %.1f - %.1f%%\n",
            min(joined$completeness), max(joined$completeness),
            min(joined$contamination), max(joined$contamination)))

if (nrow(joined) == 0) stop("Join produced no rows -- check accession normalisation.")
if (any(is.na(joined$band)))
  warning(sum(is.na(joined$band)), " comparisons fall outside the completeness bands")

# ---------------------------------------------------------------------------
# Overall: the three-row comparison table
# ---------------------------------------------------------------------------
overall <- bind_rows(
  ISOLATE %>% mutate(n_bins = NA_integer_, n = TP + FP + TN + FN),
  confusion(joined, "auxo_lab")    %>% mutate(comparison = "MAGs vs experimental phenotype"),
  confusion(joined, "ref_gapseq")  %>% mutate(comparison = "MAGs vs complete-genome prediction")
) %>%
  add_rates() %>%
  dplyr::select(comparison, n_bins, n, TP, FP, TN, FN,
                Accuracy, Sensitivity, Specificity, FP_rate)

cat("\n=== Overall ===\n")
print(as.data.frame(overall %>%
        mutate(across(c(Accuracy, Sensitivity, Specificity, FP_rate),
                      ~ round(100 * .x, 1)))), row.names = FALSE)

write_tsv(overall, file.path(OUT_TABLES, "mag_validation_overall.tsv"))

# ---------------------------------------------------------------------------
# By completeness band
# ---------------------------------------------------------------------------
by_band <- map_dfr(c(ref_gapseq = "ref_gapseq", auxo_lab = "auxo_lab"), function(tc) {
  joined %>%
    group_by(band) %>%
    group_modify(~ confusion(.x, tc)) %>%
    ungroup() %>%
    mutate(truth = tc)
}) %>%
  add_rates() %>%
  mutate(
    comparison = if_else(truth == "ref_gapseq",
                         "vs complete-genome prediction", "vs lab phenotype"),
    ci_lo = map2_dbl(FP, FP + TN, ~ wilson(.x, .y)[1]),
    ci_hi = map2_dbl(FP, FP + TN, ~ wilson(.x, .y)[2]),
    sens_lo = map2_dbl(TP, TP + FN, ~ wilson(.x, .y)[1]),
    sens_hi = map2_dbl(TP, TP + FN, ~ wilson(.x, .y)[2]),
    spec_lo = map2_dbl(TN, TN + FP, ~ wilson(.x, .y)[1]),
    spec_hi = map2_dbl(TN, TN + FP, ~ wilson(.x, .y)[2])
  )

cat("\n=== By completeness band ===\n")
for (cmp in unique(by_band$comparison)) {
  cat("\n", cmp, "\n", sep = "")
  print(as.data.frame(
    by_band %>% filter(comparison == cmp) %>%
      transmute(band, n_bins, n, TP, FP, TN, FN,
                Sens = round(100 * Sensitivity, 1),
                Spec = round(100 * Specificity, 1),
                FP_rate = round(100 * FP_rate, 1),
                FP_CI = sprintf("%.1f-%.1f", 100 * ci_lo, 100 * ci_hi))),
    row.names = FALSE)
}

write_tsv(by_band, file.path(OUT_TABLES, "mag_validation_by_completeness.tsv"))

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
naive <- tibble(
  band  = factor(BAND_LABELS, levels = BAND_LABELS),
  mid   = BAND_MID,
  naive = 1 - (BAND_MID / 100)^PATHWAY_K
)

fp <- by_band %>% filter(truth == "ref_gapseq")

pa <- ggplot(fp, aes(x = band, y = 100 * FP_rate)) +
  geom_line(data = naive, aes(x = band, y = 100 * naive, group = 1),
            linetype = "dashed", colour = "grey55") +
  geom_point(data = naive, aes(x = band, y = 100 * naive),
             shape = 1, size = 2.4, colour = "grey55") +
  geom_errorbar(aes(ymin = 100 * ci_lo, ymax = 100 * ci_hi),
                width = 0.12, colour = "#2E4D6F") +
  geom_point(size = 2.8, colour = "#2E4D6F") +
  geom_text(aes(label = paste0(n_bins, " bins"), y = 100 * ci_hi),
            vjust = -0.9, size = 2.9, colour = "grey35") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.14))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank()) +
  labs(subtitle = paste0("a  false auxotrophy vs the complete-genome prediction\n",
                         "   dashed: expected from gene presence alone, ",
                         PATHWAY_K, "-gene pathway"),
       x = "CheckM completeness (%)",
       y = "prototrophic cases called auxotrophic (%)")

pb <- by_band %>%
  dplyr::select(band, comparison, Sensitivity, Specificity,
                sens_lo, sens_hi, spec_lo, spec_hi) %>%
  pivot_longer(c(Sensitivity, Specificity), names_to = "metric", values_to = "value") %>%
  mutate(lo = if_else(metric == "Sensitivity", sens_lo, spec_lo),
         hi = if_else(metric == "Sensitivity", sens_hi, spec_hi)) %>%
  ggplot(aes(x = band, y = 100 * value, colour = metric, group = metric)) +
  geom_line() +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = 0.1) +
  geom_point(size = 2.2) +
  facet_wrap(~ comparison, ncol = 1) +
  scale_colour_manual(values = c(Sensitivity = "#B3573B", Specificity = "#2E4D6F")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "top", legend.title = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0)) +
  labs(subtitle = "b  sensitivity and specificity by completeness",
       x = "CheckM completeness (%)", y = "%")

out_pdf <- file.path(OUT_FIGS, "figS_mag_validation.pdf")
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  ggsave(out_pdf, pa + pb + patchwork::plot_layout(widths = c(1, 1)),
         width = 11, height = 6, device = cairo_pdf)
  cat("\nFigure written as a single two-panel page.\n")
} else {
  pdf(out_pdf, width = 7, height = 5, onefile = TRUE)
  print(pa); print(pb)
  dev.off()
  cat("\npatchwork not installed: figure written as two pages; combine manually.\n")
}

# ---------------------------------------------------------------------------
# False auxotrophies per genome, and what they imply for the study cohort
# ---------------------------------------------------------------------------
# Main text (Section 2) quotes false auxotrophies per bin below 95% and at
# >= 98% completeness, and a cohort-wide estimate. Counted against the
# complete-genome prediction, over the 16 amino acids modelled in the paper.
# The cohort estimate weights the per-bin rate in each completeness band by the
# share of study MAGs (cohorts/c85/mags.tsv) in that band.
MODELLED <- c("L-Glutamine", "L-Asparagine", "L-Serine", "L-Lysine", "L-Cysteine",
              "L-Tyrosine", "L-Arginine", "L-Threonine", "L-Valine", "L-Leucine",
              "L-Phenylalanine", "L-Isoleucine", "L-Histidine", "L-Methionine",
              "L-Proline", "L-Tryptophan")
stopifnot(all(MODELLED %in% joined$Compound.name))
fa <- joined %>%
  filter(Compound.name %in% MODELLED) %>%
  group_by(bin_name, band) %>%
  summarise(false_aux = sum(auxotroph == 1 & ref_gapseq == 0), .groups = "drop")
fa_band <- fa %>% group_by(band) %>%
  summarise(n_bins = n(), false_aux_per_bin = mean(false_aux), .groups = "drop")
fa_lt95 <- fa %>% filter(band %in% c("86-90", "90-95"))
fa_ge98 <- fa %>% filter(band == ">=98")

cohort <- read_tsv("../cohorts/c85/mags.tsv", show_col_types = FALSE) %>%
  # study MAGs start at 85%; the 85-86% ones go in the lowest band
  mutate(band = cut(as.numeric(Completeness), c(0, BAND_BREAKS[-1]), labels = BAND_LABELS, right = FALSE))
stopifnot(!anyNA(cohort$band))
share <- cohort %>% count(band) %>% mutate(share = n / sum(n))
cohort_est <- share %>% left_join(fa_band, by = "band") %>%
  summarise(est = sum(share * false_aux_per_bin)) %>% pull(est)
mean_aux <- mean(rowSums(cohort[, str_replace(MODELLED, "-", ".")] == 0))

per_genome <- tibble(
  quantity = c("false auxotrophies per bin, <95% completeness",
               "false auxotrophies per bin, >=98% completeness",
               "expected false auxotrophies per study MAG",
               "mean auxotrophies per study MAG"),
  value = c(mean(fa_lt95$false_aux), mean(fa_ge98$false_aux), cohort_est, mean_aux),
  n_bins = c(nrow(fa_lt95), nrow(fa_ge98), NA, NA))
cat("\n=== False auxotrophies per genome (16 modelled amino acids) ===\n")
print(as.data.frame(fa_band), row.names = FALSE)
print(as.data.frame(per_genome %>% mutate(value = round(value, 2))), row.names = FALSE)
write_tsv(bind_rows(fa_band %>% mutate(band = as.character(band)), per_genome),
          file.path(OUT_TABLES, "mag_validation_false_aux_per_genome.tsv"))

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
ref_row <- overall %>% filter(comparison == "MAGs vs complete-genome prediction")
lab_row <- overall %>% filter(comparison == "MAGs vs experimental phenotype")
iso_row <- overall %>% filter(str_detect(comparison, "^Isolate"))
worst   <- fp %>% slice_max(FP_rate, n = 1)

cat("\n", strrep("-", 70), "\n", sep = "")
cat("For the response letter:\n\n")
cat(sprintf("  Against the complete-genome prediction, MAG calls agree in %.1f%%\n",
            100 * ref_row$Accuracy))
cat(sprintf("  of %d comparisons across %d bins (sensitivity %.1f%%, specificity %.1f%%).\n",
            ref_row$n, ref_row$n_bins, 100 * ref_row$Sensitivity, 100 * ref_row$Specificity))
cat(sprintf("  Auxotrophy was falsely called in %.1f%% of prototrophic cases.\n\n",
            100 * ref_row$FP_rate))
cat(sprintf("  Against experimental phenotypes: sensitivity %.1f%%, specificity %.1f%%,\n",
            100 * lab_row$Sensitivity, 100 * lab_row$Specificity))
cat(sprintf("  accuracy %.1f%% -- against %.1f%%, %.1f%% and %.1f%% for isolate genomes.\n\n",
            100 * lab_row$Accuracy, 100 * iso_row$Sensitivity,
            100 * iso_row$Specificity, 100 * iso_row$Accuracy))
cat(sprintf("  Worst completeness band (%s, %d bins): false auxotrophy %.1f%% (CI %.1f-%.1f),\n",
            worst$band, worst$n_bins, 100 * worst$FP_rate,
            100 * worst$ci_lo, 100 * worst$ci_hi))
cat(sprintf("  against %.1f%% expected from gene presence alone at that completeness.\n",
            100 * (1 - (BAND_MID[1] / 100)^PATHWAY_K)))
cat(strrep("-", 70), "\n")

cat("\nWrote:\n")
for (f in c("mag_validation_overall.tsv", "mag_validation_by_completeness.tsv"))
  cat("  ", file.path(OUT_TABLES, f), "\n", sep = "")
cat("  ", out_pdf, "\n", sep = "")
