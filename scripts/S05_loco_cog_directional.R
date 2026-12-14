# S05_loco_cog_directional.R
#
# Supplementary Figures S13 (per-class bar), S14 (per-bin line) and S15
# (COG x class heatmap): leave-one-class-out (LOCO) directional concordance of
# the burden -> COG composition shifts (the Figure 4c models).
#
# For each GTDB class with >= MIN_CLASS_SIZE genomes in the cohort:
#   1. per COG, z-score the raw COG percentage within the TRAINING set and refit
#      phylolm (Pagel's lambda) COG ~ burden bin on all other genomes,
#   2. BH across that COG's 7 bin terms; keep bins with p_adj < 0.05,
#   3. in the held-out class, raw mean COG % in the focal bin minus bin "0",
#   4. concordant = sign(held-out difference) == sign(training coefficient).
#
# The models are Gaussian phylolm fits, so AUXO_MULTISTART has no effect here.
#
# DIRECTION: burden = number of auxotrophies. The training coefficient is the
#   shift of the COG relative to bin "0"; the held-out statistic is
#   mean(focal bin) - mean(bin 0) on the same COG %.
#
# COHORT: mags_tree (tree: tree_mags_tree.nwk).
#
# GTDB CLASS: joined from ../data/proGenomes3_specI_lineageGTDB.tab by specI.
#   The cohort column `class` is the fine ENVIRONMENT and is not used.
#
# COG QUANTITY: raw COG percentages (results/models/cog_fractions.tsv), not CLR,
#   z-scaled within each training fold. All reported concordance quantities are
#   invariant to the choice of scaling constants.
#
# BINS: genomes with burden 15-16 are included in the top bin ("13-14"), unlike
#   in script 05, where they are not modelled.
#
# TREE: rescaled by the height of the full bac120 tree (see paths.R).
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript S05_loco_cog_directional.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(parallel)
  library(svglite)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS, COG_Z_PATH

MIN_CLASS_SIZE <- 50
MIN_TEST_N     <- 10
MIN_BIN_N      <- 5
P_THRESH       <- 0.05
N_WORKERS      <- 2     # capped at 2

COHORT_PATH   <- file.path(COHORT_DIR, "mags_tree.tsv")
TREE_PATH     <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
COG_FRAC_PATH <- "../results/models/cog_fractions.tsv"
LINEAGE_PATH  <- "../data/proGenomes3_specI_lineageGTDB.tab"

BIN_LEVELS <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13-14")

# ---------------------------------------------------------------------------
# Load cohort, bins, COG fractions
# ---------------------------------------------------------------------------
cohort <- read_tsv(COHORT_PATH, show_col_types = FALSE)
L_cols <- grep("^L\\.", names(cohort), value = TRUE)
stopifnot(length(L_cols) == 16,
          all(16 - rowSums(cohort[, L_cols]) == cohort$sum_auxos))

traits <- cohort %>%
  mutate(sum_auxos_bin = case_when(
    sum_auxos == 0       ~ "0",
    sum_auxos %in% 1:2   ~ "1-2",
    sum_auxos %in% 3:4   ~ "3-4",
    sum_auxos %in% 5:6   ~ "5-6",
    sum_auxos %in% 7:8   ~ "7-8",
    sum_auxos %in% 9:10  ~ "9-10",
    sum_auxos %in% 11:12 ~ "11-12",
    sum_auxos %in% 13:14 ~ "13-14",
    TRUE                 ~ "13-14"   # 15-16 also top bin
  )) %>%
  mutate(sum_auxos_bin = factor(sum_auxos_bin, levels = BIN_LEVELS)) %>%
  mutate(sum_auxos_bin = relevel(sum_auxos_bin, ref = "0"))

cogf <- read_tsv(COG_FRAC_PATH, show_col_types = FALSE)
traits <- traits %>% left_join(cogf, by = "genome")

cog_cols <- grep("^cog_", names(traits), value = TRUE)
cog_cols <- setdiff(cog_cols, c("cog_Y", "cog_A", "cog_B", "cog_W", "cog_Z"))
stopifnot(length(cog_cols) == 18)
if (any(is.na(traits[, cog_cols])))
  stop("Cohort genomes without COG fractions: cohort and cog_fractions.tsv disagree.")
cat("COG categories to test:", length(cog_cols), "\n")

tree <- read.tree(TREE_PATH)
tree <- rescale_tree_as_submitted(tree)
stopifnot(setequal(tree$tip.label, traits$GCF))

tax <- read_tsv(LINEAGE_PATH, show_col_types = FALSE) %>%
  dplyr::select(specI, gtdb_class = class)
stopifnot(!anyDuplicated(tax$specI))
n_before <- nrow(traits)
traits <- traits %>% left_join(tax, by = "specI") %>% column_to_rownames("GCF")
stopifnot(nrow(traits) == n_before)

cat(sprintf("  %s mags_tree: %d genomes, %d tips; burden 15-16 placed in bin 13-14: %d\n",
            TAG, nrow(traits), length(tree$tip.label), sum(traits$sum_auxos >= 15)))
cat(sprintf("  genomes without a GTDB class after the specI join: %d\n",
            sum(is.na(traits$gtdb_class))))
print(table(traits$sum_auxos_bin))

class_counts <- traits %>% count(gtdb_class, sort = TRUE)
cat("\n=== Class sizes in COG-model MAGs (top 25) ===\n")
print(head(class_counts, 25), row.names = FALSE)
valid_classes <- class_counts %>% filter(n >= MIN_CLASS_SIZE) %>% pull(gtdb_class)
if (any(is.na(valid_classes))) cat("NOTE: NA class meets MIN_CLASS_SIZE (skipped by MIN_TEST_N)\n")
cat(sprintf("\n%d classes with >= %d MAGs will be used as holdouts\n",
            length(valid_classes), MIN_CLASS_SIZE))
write_tsv(class_counts %>% mutate(threshold = THRESHOLD,
                                  eligible_holdout = n >= MIN_CLASS_SIZE),
          file.path(OUT_TABLES, "loco_cog_class_sizes.tsv"))

# ---------------------------------------------------------------------------
# LOCO, parallel over held-out classes
# ---------------------------------------------------------------------------
loco_one_class <- function(cls) {
  train_gcfs <- rownames(traits)[is.na(traits$gtdb_class) | traits$gtdb_class != cls]
  test_gcfs  <- rownames(traits)[!is.na(traits$gtdb_class) & traits$gtdb_class == cls]
  if (length(test_gcfs) < MIN_TEST_N) return(NULL)

  train_tree <- drop.tip(tree, setdiff(tree$tip.label, train_gcfs))
  n_concordant <- 0L; n_tested <- 0L
  pair_details <- list(); diags <- list(); coef_tabs <- list()

  for (cog in cog_cols) {
    train_df <- traits[train_gcfs, c(cog, "sum_auxos_bin"), drop = FALSE] %>% drop_na()
    if (nrow(train_df) < 30) next
    cog_mean_train <- mean(train_df[[cog]], na.rm = TRUE)
    cog_sd_train   <- sd(train_df[[cog]], na.rm = TRUE)
    if (cog_sd_train == 0) next
    train_df[[cog]] <- as.numeric(scale(train_df[[cog]]))

    fit_tree_i <- drop.tip(train_tree, setdiff(train_tree$tip.label, rownames(train_df)))
    res <- suppressWarnings(fit_phylolm_safe(as.formula(paste0(cog, " ~ sum_auxos_bin")),
                                             data = train_df, phy = fit_tree_i,
                                             model = "lambda"))
    diags[[cog]] <- phylolm_diagnostics(res, label = paste(cls, cog, sep = "||"),
                                        model = "lambda_bin_loco") %>%
      mutate(held_out_class = cls, cog = cog,
             train_mean_pct = cog_mean_train, train_sd_pct = cog_sd_train)
    fit <- res$fit
    if (is.null(fit)) { message("  phylolm failed for ", cls, " ", cog); next }

    all_coefs <- as.data.frame(summary(fit)$coefficients) %>%
      rownames_to_column("Term") %>% mutate(held_out_class = cls, cog = cog)
    coef_tabs[[cog]] <- all_coefs

    coefs <- all_coefs %>%
      filter(Term != "(Intercept)") %>%
      mutate(bin        = str_remove(Term, "^sum_auxos_bin"),
             p_adj      = p.adjust(`p.value`, method = "BH"),
             train_sign = sign(Estimate)) %>%
      filter(p_adj < P_THRESH)
    if (nrow(coefs) == 0) next

    test_cog <- traits[test_gcfs, c(cog, "sum_auxos_bin"), drop = FALSE] %>% drop_na()
    mean_bin0 <- mean(test_cog[[cog]][test_cog$sum_auxos_bin == "0"], na.rm = TRUE)
    n_bin0    <- sum(test_cog$sum_auxos_bin == "0", na.rm = TRUE)
    if (n_bin0 < MIN_BIN_N || is.na(mean_bin0)) next

    for (i in seq_len(nrow(coefs))) {
      focal_bin  <- coefs$bin[i]
      train_sign <- coefs$train_sign[i]
      test_vals  <- test_cog[[cog]][test_cog$sum_auxos_bin == focal_bin]
      n_focal    <- sum(!is.na(test_vals))
      if (n_focal < MIN_BIN_N) next
      mean_diff  <- mean(test_vals, na.rm = TRUE) - mean_bin0
      test_sign  <- sign(mean_diff)
      concordant <- !is.na(test_sign) && (test_sign == train_sign)
      n_tested     <- n_tested + 1L
      n_concordant <- n_concordant + as.integer(concordant)
      pair_details[[paste(cog, focal_bin, sep = "||")]] <- tibble(
        held_out_class = cls,
        cog            = cog,
        bin            = focal_bin,
        train_coef     = round(coefs$Estimate[i], 4),
        train_p_adj    = round(coefs$p_adj[i], 4),
        train_sign     = train_sign,
        test_mean_diff = round(mean_diff, 4),
        test_sign      = test_sign,
        concordant     = concordant,
        n_bin0_test    = n_bin0,
        n_bin_test     = n_focal,
        n_train        = nrow(train_df),
        # added (scale-free; comparable across thresholds):
        train_coef_pp  = round(coefs$Estimate[i] * cog_sd_train, 4)
      )
    }
  }

  cs <- if (n_tested == 0) NULL else tibble(
    held_out_class = cls,
    n_pairs_tested = n_tested,
    n_concordant   = n_concordant,
    pct_concordant = round(100 * n_concordant / n_tested, 1),
    n_test_genomes = length(test_gcfs))
  list(class_summary = cs, pair_detail = bind_rows(pair_details),
       diag = bind_rows(diags), coefs = bind_rows(coef_tabs))
}

cat(sprintf("\nFitting %d classes x %d COGs on %d workers...\n",
            length(valid_classes), length(cog_cols), N_WORKERS))
t0 <- Sys.time()
loco <- mclapply(valid_classes, loco_one_class, mc.cores = N_WORKERS,
                 mc.preschedule = FALSE)
names(loco) <- valid_classes
errs <- vapply(loco, function(x) inherits(x, "try-error"), logical(1))
if (any(errs)) stop("Worker error for: ", paste(valid_classes[errs], collapse = ", "),
                    "\n", paste(unlist(loco[errs]), collapse = "\n"))
cat(sprintf("  done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
loco <- loco[!vapply(loco, is.null, logical(1))]

# ---------------------------------------------------------------------------
# Summaries -- identical computation
# ---------------------------------------------------------------------------
class_summary   <- bind_rows(lapply(loco, `[[`, "class_summary"))
pair_detail_all <- bind_rows(lapply(loco, `[[`, "pair_detail"))
diag_df         <- bind_rows(lapply(loco, `[[`, "diag"))
coef_df         <- bind_rows(lapply(loco, `[[`, "coefs"))

for (cls in class_summary$held_out_class)
  cat(sprintf("  >> Class %s: %d/%d (COG, bin) pairs concordant (%.1f%%)\n", cls,
              class_summary$n_concordant[class_summary$held_out_class == cls],
              class_summary$n_pairs_tested[class_summary$held_out_class == cls],
              class_summary$pct_concordant[class_summary$held_out_class == cls]))

cat("\n=== Per-class directional concordance ===\n")
print(class_summary %>% arrange(desc(pct_concordant)), n = Inf)

n_total_concordant <- sum(pair_detail_all$concordant, na.rm = TRUE)
n_total_tested     <- sum(!is.na(pair_detail_all$concordant))
cat(sprintf(
  "\nOverall concordance across all (COG x bin x class) combinations: %.1f%% (%d/%d)\n",
  100 * n_total_concordant / n_total_tested, n_total_concordant, n_total_tested))

cat("\n=== Per-COG concordance (pooled across bins and held-out classes) ===\n")
cog_summary <- pair_detail_all %>%
  group_by(cog) %>%
  summarise(n_pairs        = n(),
            n_concordant   = sum(concordant, na.rm = TRUE),
            pct_concordant = round(100 * n_concordant / n_pairs, 1),
            .groups = "drop") %>%
  arrange(desc(pct_concordant))
print(cog_summary, n = Inf)

cat("\n=== Per-bin concordance (pooled across COGs and held-out classes) ===\n")
bin_summary <- pair_detail_all %>%
  mutate(bin = factor(bin, levels = c("1-2","3-4","5-6","7-8","9-10","11-12","13-14"))) %>%
  group_by(bin) %>%
  summarise(n_pairs        = n(),
            n_concordant   = sum(concordant, na.rm = TRUE),
            pct_concordant = round(100 * n_concordant / n_pairs, 1),
            .groups = "drop") %>%
  arrange(bin)
print(bin_summary, n = Inf)

# Added diagnostic: classes below 50% concordance; COG x class cells < 50%
cat("\nHeld-out classes with concordance <= 50%:",
    paste(class_summary$held_out_class[class_summary$pct_concordant <= 50], collapse = ", "), "\n")
cat(sprintf("Binomial test, overall concordance vs 0.5: P = %.3g (pairs are not independent; descriptive)\n",
            binom.test(n_total_concordant, n_total_tested)$p.value))

# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
p_bar <- ggplot(class_summary,
                aes(x = reorder(held_out_class, pct_concordant), y = pct_concordant)) +
  geom_col(fill = "#4393c3", alpha = 0.85) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey40") +
  coord_flip() +
  labs(
    title    = "LOCO COG directional concordance by held-out class",
    subtitle = sprintf("Each bar = %% of significant (COG × bin) pairs where held-out direction matches training\nDashed = 50%% chance level"),
    x = NULL, y = "Concordant pairs (%)"
  ) +
  theme_minimal(base_size = 13)
ggsave(file.path(OUT_FIGS, "supp_loco_cog_bar.svg"),
       plot = p_bar, width = 7, height = 5,
       device = svglite::svglite, fix_text_size = FALSE)

heatmap_df <- pair_detail_all %>%
  group_by(held_out_class, cog) %>%
  summarise(n_pairs        = n(),
            n_concordant   = sum(concordant, na.rm = TRUE),
            pct_concordant = 100 * n_concordant / n_pairs,
            .groups = "drop") %>%
  mutate(cog_label = str_remove(cog, "^cog_"))
cog_order <- cog_summary %>% arrange(desc(pct_concordant)) %>%
  pull(cog) %>% str_remove("^cog_")
cls_order <- class_summary %>% arrange(desc(pct_concordant)) %>% pull(held_out_class)
heatmap_df <- heatmap_df %>%
  mutate(cog_label      = factor(cog_label,      levels = rev(cog_order)),
         held_out_class = factor(held_out_class, levels = cls_order))
p_heat <- ggplot(heatmap_df,
                 aes(x = held_out_class, y = cog_label, fill = pct_concordant)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#d6604d", mid = "grey90", high = "#4393c3",
                       midpoint = 50, limits = c(0, 100),
                       name = "Concordant\npairs (%)") +
  labs(
    title    = "LOCO cross-validation: COG directional concordance",
    subtitle = "% of significant (COG × bin) pairs concordant in held-out class\nBlue > 50% = generalises; red < 50% = opposite direction",
    x = "Held-out class", y = "COG category"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
ggsave(file.path(OUT_FIGS, "supp_loco_cog_directional.svg"),
       plot = p_heat, width = 10, height = 7,
       device = svglite::svglite, fix_text_size = FALSE)

p_bin <- ggplot(bin_summary, aes(x = bin, y = pct_concordant, group = 1)) +
  geom_line(colour = "#4393c3", linewidth = 1) +
  geom_point(aes(size = n_pairs), colour = "#4393c3", alpha = 0.85) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey40") +
  scale_size_continuous(name = "N pairs tested", range = c(2, 6)) +
  labs(
    title    = "LOCO concordance by burden bin",
    subtitle = "Does replication of COG shifts improve at higher auxotrophy burden?\nDashed = 50% chance level",
    x = "Auxotrophy burden bin", y = "Concordant pairs (%)"
  ) +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(OUT_FIGS, "supp_loco_cog_by_bin.svg"),
       plot = p_bin, width = 7, height = 5,
       device = svglite::svglite, fix_text_size = FALSE)

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
saveRDS(list(class_summary = class_summary,
             pair_detail   = pair_detail_all,
             cog_summary   = cog_summary,
             bin_summary   = bin_summary),
        file.path(OUT_MODELS, "loco_cog_directional_results.rds"))
write_tsv(class_summary,   file.path(OUT_MODELS, "loco_cog_directional_class_summary.tsv"))
write_tsv(cog_summary,     file.path(OUT_MODELS, "loco_cog_directional_cog_summary.tsv"))
write_tsv(bin_summary,     file.path(OUT_MODELS, "loco_cog_directional_bin_summary.tsv"))
write_tsv(pair_detail_all, file.path(OUT_MODELS, "loco_cog_directional_pairs.tsv"))
write_tsv(coef_df,         file.path(OUT_MODELS, "loco_cog_directional_train_coefs.tsv"))

# Bundle: full phylolm objects for ~400 fits on ~6k tips would be several
# hundred MB, so the bundle keeps each fit's coefficient table (all terms,
# z scale) plus the diagnostics (lambda, logLik, training mean/SD).
save_model_bundle(
  split(coef_df, coef_df$held_out_class), diag_df, OUT_MODELS, "loco_cog_directional",
  inputs = c(COHORT_PATH, TREE_PATH, COG_FRAC_PATH, LINEAGE_PATH),
  notes  = paste("phylolm lambda, training-fold z-scored raw COG % ~ burden bin",
                 "(15-16 in top bin); held-out raw mean difference vs bin 0;",
                 "GTDB class from specI lineage; models = coefficient tables.")
)
cat(sprintf("\nphylolm fits: %d, failed: %d; lambda range %.3f-%.3f\n",
            nrow(diag_df), sum(!diag_df$fitted),
            min(diag_df$optpar, na.rm = TRUE), max(diag_df$optpar, na.rm = TRUE)))
cat(sprintf("AUXO_MULTISTART = %s (no phyloglm in this script; has no effect)\n",
            Sys.getenv("AUXO_MULTISTART", "<unset>")))
cat("\nDone.\n")
