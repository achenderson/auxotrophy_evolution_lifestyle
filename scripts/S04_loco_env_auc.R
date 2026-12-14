# S04_loco_env_auc.R
#
# Supplementary Figure S23: leave-one-class-out (LOCO) cross-validation of the
# environment -> auxotrophy signal, scored by AUC.
#
# For each GTDB class with >= MIN_CLASS_SIZE genomes in the cohort:
#   1. refit phyloglm (resp ~ broadclass) on all other genomes,
#   2. predict the held-out class from fixed effects only (intercept + env),
#   3. AUC against observed auxotrophy status.
#
# COHORT: mags_tree_env (tree: tree_mags_tree_env.nwk).
#
# GTDB CLASS: joined from ../data/proGenomes3_specI_lineageGTDB.tab by specI.
#   The cohort column `class` is the fine ENVIRONMENT (freshwater, marine, ...),
#   not the GTDB class, so it is not used here.
#
# MODELS: phyloglm(method = "logistic_MPLE", btol = 50), contr.sum, levels
#   animal/aquatic/soil/plant; L.Glutamine on animal/aquatic/soil with plant
#   genomes removed from train and test. Training sets with any empty
#   response x environment cell are skipped.
#
# DIRECTION: the models are fitted on 1 = prototroph, so 1/(1+exp(Xb)) is
#   P(auxotrophic). `auc` scores P(auxotrophic) against auxotrophy with a fixed
#   direction. The column `auc_submitted_method` holds the AUC with the
#   orientation used in the original submission, kept as a diagnostic.
#
# ALSO WRITTEN
#   - class composition table (share of each class in its dominant environment)
#   - in-sample AUC "ceiling" for environment alone
#   - number of qualifying held-out classes per amino acid
#
# Run from scripts/ after 03:
#   AUXO_THRESHOLD=85 Rscript S04_loco_env_auc.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(pROC)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

MIN_CLASS_SIZE <- 50
BTOL_ENV       <- 50
N_WORKERS      <- 2    # capped at 2

cohort_path  <- file.path(COHORT_DIR, "mags_tree_env.tsv")
tree_path    <- file.path(COHORT_DIR, "tree_mags_tree_env.nwk")
lineage_path <- "../data/proGenomes3_specI_lineageGTDB.tab"

# ---------------------------------------------------------------------------
# Load cohort, tree, lineage
# ---------------------------------------------------------------------------
traits <- read_tsv(cohort_path, show_col_types = FALSE) %>%
  column_to_rownames("GCF")

tree <- read.tree(tree_path)
# Rescale by the height of the full bac120 tree (see paths.R).
tree <- rescale_tree_as_submitted(tree)
stopifnot(setequal(tree$tip.label, rownames(traits)))

tax <- read_tsv(lineage_path, show_col_types = FALSE) %>%
  dplyr::select(specI, gtdb_phylum = phylum, gtdb_class = class)
stopifnot(!anyDuplicated(tax$specI))   # left_join cannot duplicate genomes

n_before <- nrow(traits)
traits <- traits %>%
  rownames_to_column("GCF") %>%
  left_join(tax, by = "specI") %>%
  column_to_rownames("GCF")
stopifnot(nrow(traits) == n_before)

cat(sprintf("  %d genomes, %d tips, btol = %d, MIN_CLASS_SIZE = %d\n",
            nrow(traits), length(tree$tip.label), BTOL_ENV, MIN_CLASS_SIZE))
cat(sprintf("  genomes without a GTDB class after the specI join: %d\n",
            sum(is.na(traits$gtdb_class))))
print(table(traits$broadclass))

class_counts <- traits %>% count(gtdb_class, sort = TRUE)
cat("\n=== Class sizes in env-model MAGs (top 25) ===\n")
print(head(class_counts, 25), row.names = FALSE)

valid_classes <- class_counts %>%
  filter(n >= MIN_CLASS_SIZE) %>%
  pull(gtdb_class)
# NA would pass n >= 50 if >= 50 genomes lacked a class; this only
# reports it (no NA classes are expected after the join).
if (any(is.na(valid_classes))) cat("NOTE: NA class meets MIN_CLASS_SIZE\n")

cat(sprintf("\n%d classes with >= %d MAGs will be used as holdouts\n",
            length(valid_classes), MIN_CLASS_SIZE))

responses <- c("L.Lysine", "L.Isoleucine", "L.Arginine", "L.Serine",
               "L.Methionine", "L.Tryptophan", "L.Phenylalanine", "L.Tyrosine",
               "L.Cysteine", "L.Leucine", "L.Histidine", "L.Proline",
               "L.Asparagine", "L.Valine", "L.Threonine", "L.Glutamine")

# Prevalence order used by every other figure (03 responses_ordered)
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

# ===========================================================================
# Class composition table (new output; descriptive only)
# ===========================================================================
env_levels_all <- c("animal", "aquatic", "soil", "plant")
class_comp <- traits %>%
  filter(!is.na(gtdb_class)) %>%
  count(gtdb_phylum, gtdb_class, broadclass) %>%
  pivot_wider(names_from = broadclass, values_from = n, values_fill = 0) %>%
  { for (lv in env_levels_all) if (!lv %in% names(.)) .[[lv]] <- 0L; . } %>%
  mutate(n_genomes = animal + aquatic + soil + plant)
class_comp <- class_comp %>%
  mutate(dominant_env   = env_levels_all[max.col(as.matrix(class_comp[, env_levels_all]),
                                                  ties.method = "first")],
         n_dominant     = pmax(animal, aquatic, soil, plant),
         share_dominant = round(n_dominant / n_genomes, 4),
         eligible_holdout = n_genomes >= MIN_CLASS_SIZE,
         threshold      = THRESHOLD) %>%
  dplyr::select(threshold, gtdb_phylum, gtdb_class, n_genomes,
                all_of(env_levels_all), dominant_env, n_dominant, share_dominant,
                eligible_holdout) %>%
  arrange(desc(eligible_holdout), desc(n_genomes))
write_tsv(class_comp, file.path(OUT_TABLES, "loco_class_env_composition.tsv"))

elig_comp <- class_comp %>% filter(eligible_holdout)
cat("\n=== Environmental composition of eligible hold-out classes ===\n")
print(as.data.frame(elig_comp %>% dplyr::select(-threshold)), row.names = FALSE)
cat(sprintf("Median share in dominant environment (eligible classes): %.3f\n",
            median(elig_comp$share_dominant)))
cat(sprintf("Genome-weighted share in dominant environment (eligible): %.3f\n",
            sum(elig_comp$n_dominant) / sum(elig_comp$n_genomes)))

# ===========================================================================
# LOCO fits, parallel over held-out classes
# ===========================================================================
loco_one_class <- function(cls) {
  out_rows <- list(); out_diag <- list(); out_fits <- list()

  train_idx <- rownames(traits)[is.na(traits$gtdb_class) | traits$gtdb_class != cls]
  test_idx  <- rownames(traits)[!is.na(traits$gtdb_class) & traits$gtdb_class == cls]
  if (length(test_idx) < 10) return(NULL)

  train_tree <- drop.tip(tree, setdiff(tree$tip.label, train_idx))

  for (resp in responses) {
    if (resp == "L.Glutamine") {
      env_levels <- c("animal", "aquatic", "soil")
      train_df <- traits[train_idx, c(resp, "broadclass")] %>%
        drop_na() %>%
        filter(broadclass %in% env_levels) %>%
        mutate(broadclass = factor(broadclass, levels = env_levels))
    } else {
      env_levels <- c("animal", "aquatic", "soil", "plant")
      train_df <- traits[train_idx, c(resp, "broadclass")] %>%
        drop_na() %>%
        mutate(broadclass = factor(broadclass, levels = env_levels))
    }
    contrasts(train_df$broadclass) <- contr.sum(length(env_levels))

    skip_reason <- NA_character_
    if (any(table(train_df[[resp]], train_df$broadclass) == 0)) {
      out_rows[[resp]] <- tibble(held_out_class = cls, response = resp,
                                 skipped = "train: empty resp x env cell")
      next
    }

    fit_tree <- drop.tip(train_tree, setdiff(train_tree$tip.label, rownames(train_df)))

    r <- fit_phyloglm_recorded(as.formula(paste0("`", resp, "` ~ broadclass")),
                               train_df, fit_tree, btol = BTOL_ENV,
                               label = paste(cls, resp, sep = "||"), model = "env_loco")
    out_diag[[resp]] <- r$diag %>% mutate(held_out_class = cls, response = resp)
    fit <- r$fit
    if (is.null(fit)) {
      out_rows[[resp]] <- tibble(held_out_class = cls, response = resp,
                                 skipped = "model failed")
      next
    }
    out_fits[[resp]] <- fit

    test_df <- traits[test_idx, c(resp, "broadclass")] %>% drop_na()
    if (resp == "L.Glutamine") test_df <- test_df %>% filter(broadclass %in% env_levels)

    if (nrow(test_df) < 5 || length(unique(test_df[[resp]])) < 2) {
      out_rows[[resp]] <- tibble(held_out_class = cls, response = resp,
                                 n_train = nrow(train_df), n_test = nrow(test_df),
                                 skipped = "test: < 5 genomes or one outcome")
      next
    }

    test_df$broadclass <- factor(test_df$broadclass, levels = env_levels)
    contrasts(test_df$broadclass) <- contr.sum(length(env_levels))
    X_test <- model.matrix(~ broadclass, data = test_df)

    coefs <- coef(fit)
    coef_names <- intersect(colnames(X_test), names(coefs))
    logit_pred <- X_test[, coef_names, drop = FALSE] %*% coefs[coef_names]
    prob_pred  <- 1 / (1 + exp(logit_pred))    # = P(y = 0) = P(auxotrophic)

    obs <- 1 - test_df[[resp]]                 # 1 = auxotrophic
    if (length(unique(obs)) < 2) next

    # --- Reported AUC: P(auxotrophic) vs auxotrophy, fixed direction ---
    auc_val <- tryCatch(
      as.numeric(auc(roc(obs, as.numeric(prob_pred), levels = c(0, 1),
                         direction = "<", quiet = TRUE))),
      error = function(e) NA_real_)

    # --- Diagnostic: the submitted statistic (opposite orientation, direction "auto") ---
    roc_old <- tryCatch(roc(obs, as.numeric(1 - prob_pred), quiet = TRUE),
                        error = function(e) NULL)
    auc_old <- if (is.null(roc_old)) NA_real_ else as.numeric(auc(roc_old))

    out_rows[[resp]] <- tibble(
      held_out_class   = cls,
      response         = resp,
      n_train          = nrow(train_df),
      n_test           = nrow(test_df),
      auc              = auc_val,
      auc_submitted_method = auc_old,
      auc_direction_auto = if (is.null(roc_old)) NA_character_ else roc_old$direction,
      n_test_auxo      = sum(obs),
      n_distinct_pred  = length(unique(round(as.numeric(prob_pred), 10))),
      skipped          = NA_character_
    )
  }
  list(rows = bind_rows(out_rows), diag = bind_rows(out_diag), fits = out_fits)
}

cat(sprintf("\nFitting %d classes x %d responses on %d workers...\n",
            length(valid_classes), length(responses), N_WORKERS))
t0 <- Sys.time()
loco <- mclapply(valid_classes, loco_one_class, mc.cores = N_WORKERS,
                 mc.preschedule = FALSE)
names(loco) <- valid_classes
errs <- vapply(loco, function(x) inherits(x, "try-error"), logical(1))
if (any(errs)) stop("Worker error for: ", paste(valid_classes[errs], collapse = ", "),
                    "\n", paste(unlist(loco[errs]), collapse = "\n"))
cat(sprintf("  done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

all_rows <- bind_rows(lapply(loco, `[[`, "rows"))
diag_df  <- bind_rows(lapply(loco, `[[`, "diag"))
fits     <- lapply(loco, `[[`, "fits")

# auc_df: main columns first, then diagnostics
auc_df <- all_rows %>%
  filter(is.na(skipped)) %>%
  dplyr::select(held_out_class, response, n_train, n_test, auc,
                auc_submitted_method, auc_direction_auto, n_test_auxo, n_distinct_pred)
skips <- all_rows %>% filter(!is.na(skipped)) %>%
  dplyr::select(held_out_class, response, any_of(c("n_train", "n_test")), skipped)
if (nrow(skips)) { cat("\nSkipped class x response combinations:\n"); print(as.data.frame(skips), row.names = FALSE) }

# ===========================================================================
# Summary -- identical computation
# ===========================================================================
auc_summary <- auc_df %>%
  group_by(response) %>%
  summarise(
    mean_auc   = round(mean(auc, na.rm = TRUE), 3),
    median_auc = round(median(auc, na.rm = TRUE), 3),
    min_auc    = round(min(auc, na.rm = TRUE), 3),
    max_auc    = round(max(auc, na.rm = TRUE), 3),
    n_classes  = sum(!is.na(auc)),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_auc))
cat("\n=== AUC summary across held-out classes ===\n")
print(as.data.frame(auc_summary), row.names = FALSE)

per_aa_median_raw <- tapply(auc_df$auc, auc_df$response, median, na.rm = TRUE)
cat(sprintf("\nOverall mean AUC across all AA x class combinations: %.3f\n",
            mean(auc_df$auc, na.rm = TRUE)))
cat(sprintf("Fraction of AA x class combinations with AUC > 0.5: %.1f%%\n",
            100 * mean(auc_df$auc > 0.5, na.rm = TRUE)))
cat(sprintf("Median of per-AA median AUC: %.4f (unrounded) / %.4f (of 3-dp medians)\n",
            median(per_aa_median_raw), median(auc_summary$median_auc)))
cat(sprintf("Median AUC over all AA x class combinations: %.4f\n", median(auc_df$auc, na.rm = TRUE)))
cat(sprintf("Per-AA medians range: %.3f-%.3f; AAs with median > 0.5: %d/%d\n",
            min(auc_summary$median_auc), max(auc_summary$median_auc),
            sum(auc_summary$median_auc > 0.5), nrow(auc_summary)))
cat(sprintf("Held-out class AUC range: %.3f-%.3f\n", min(auc_df$auc, na.rm = TRUE),
            max(auc_df$auc, na.rm = TRUE)))
st <- binom.test(sum(per_aa_median_raw > 0.5), length(per_aa_median_raw))
cat(sprintf("Sign test, per-AA medians > 0.5: %d/%d, P = %.3f\n",
            sum(per_aa_median_raw > 0.5), length(per_aa_median_raw), st$p.value))

cat("\n--- Diagnostic: the SUBMITTED AUC (double flip; not the reported statistic) ---\n")
cat(sprintf("pROC auto-direction choices: %s\n",
            paste(names(table(auc_df$auc_direction_auto)),
                  table(auc_df$auc_direction_auto), sep = "=", collapse = "  ")))
cat(sprintf("Median submitted-method AUC over all combinations: %.4f; median of per-AA medians: %.4f\n",
            median(auc_df$auc_submitted_method, na.rm = TRUE),
            median(tapply(auc_df$auc_submitted_method, auc_df$response, median, na.rm = TRUE))))

# ===========================================================================
# In-sample AUC ceiling for environment alone (new output)
# ===========================================================================
# (a) "perfect knowledge of per-environment rates": predictor = the observed
#     auxotrophy rate of the genome's environment, on the whole cohort.
#     L.Glutamine on animal/aquatic/soil to match its model.
# (b) in-sample fixed-effect AUC of the full-cohort env phyloglm from script 03
#     (env_models_bundle.rds), if present -- the same predictor LOCO uses but
#     without holding anything out.
ceiling_rows <- list()
env03_path <- file.path(OUT_MODELS, "env_models_bundle.rds")
env03 <- if (file.exists(env03_path)) readRDS(env03_path)$models$full_phylo else NULL
for (resp in responses) {
  d <- traits[, c(resp, "broadclass")] %>% drop_na()
  if (resp == "L.Glutamine") d <- d %>% filter(broadclass != "plant")
  obs  <- 1 - d[[resp]]
  rate <- ave(obs, d$broadclass, FUN = mean)
  auc_rate <- as.numeric(auc(roc(obs, rate, levels = c(0, 1), direction = "<", quiet = TRUE)))
  auc_rate_allenv <- {
    d2 <- traits[, c(resp, "broadclass")] %>% drop_na(); o2 <- 1 - d2[[resp]]
    as.numeric(auc(roc(o2, ave(o2, d2$broadclass, FUN = mean), levels = c(0, 1),
                       direction = "<", quiet = TRUE)))
  }
  auc_fe <- NA_real_
  if (!is.null(env03[[resp]])) {
    f   <- env03[[resp]]
    lev <- if (resp == "L.Glutamine") c("animal", "aquatic", "soil") else env_levels_all
    dd  <- d; dd$broadclass <- factor(dd$broadclass, levels = lev)
    contrasts(dd$broadclass) <- contr.sum(length(lev))
    X   <- model.matrix(~ broadclass, dd)
    p_auxo <- 1 / (1 + exp(X[, names(coef(f))] %*% coef(f)))
    auc_fe <- as.numeric(auc(roc(obs, as.numeric(p_auxo), levels = c(0, 1),
                                 direction = "<", quiet = TRUE)))
  }
  ceiling_rows[[resp]] <- tibble(response = resp, n = nrow(d), prevalence = mean(obs),
                                 auc_insample_env_rates = auc_rate,
                                 auc_insample_env_rates_incl_plant = auc_rate_allenv,
                                 auc_insample_phyloglm_fixed = auc_fe)
}
ceiling_df <- bind_rows(ceiling_rows) %>%
  left_join(auc_summary %>% dplyr::select(response, loco_median_auc = median_auc,
                                          n_classes), by = "response") %>%
  mutate(threshold = THRESHOLD) %>%
  arrange(factor(response, levels = responses_ordered))
write_tsv(ceiling_df, file.path(OUT_TABLES, "loco_env_insample_auc_ceiling.tsv"))
cat("\n=== In-sample AUC ceiling (environment alone) ===\n")
print(as.data.frame(ceiling_df %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
cat(sprintf("Median in-sample AUC (per-environment rates): %.3f\n", median(ceiling_df$auc_insample_env_rates)))
cat(sprintf("Median in-sample AUC (rates, Gln incl. plant): %.3f\n", median(ceiling_df$auc_insample_env_rates_incl_plant)))
if (!all(is.na(ceiling_df$auc_insample_phyloglm_fixed)))
  cat(sprintf("Median in-sample AUC (03 phyloglm fixed effects): %.3f\n",
              median(ceiling_df$auc_insample_phyloglm_fixed)))

# Classes qualifying per amino acid
qual <- auc_summary %>% dplyr::select(response, n_classes) %>%
  mutate(n_eligible_classes = length(valid_classes), threshold = THRESHOLD) %>%
  arrange(factor(response, levels = responses_ordered))
write_tsv(qual, file.path(OUT_TABLES, "loco_env_classes_per_aa.tsv"))

# ===========================================================================
# Supplementary Figure S23
# ===========================================================================
overall_median <- median(per_aa_median_raw)
plot_df <- auc_df %>%
  mutate(AA = factor(str_remove(response, "^L\\."),
                     levels = rev(str_remove(responses_ordered, "^L\\."))))

set.seed(1)   # jitter only
p_auc <- ggplot(plot_df, aes(x = AA, y = auc)) +
  geom_hline(yintercept = 0.5, linewidth = 0.9, colour = "black") +
  geom_hline(yintercept = overall_median, linetype = "dashed", colour = "#2E4D6F",
             linewidth = 0.5) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.6, size = 1.8, colour = "#2E4D6F") +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               colour = "black", linewidth = 0.4) +
  annotate("text", x = Inf, y = 0.5, label = "chance (0.5)", vjust = 1.5,
           hjust = -0.05, size = 3) +
  annotate("text", x = Inf, y = overall_median,
           label = sprintf("overall median = %.3f", overall_median),
           vjust = 1.5, hjust = 1.05, size = 3, colour = "#2E4D6F") +
  scale_x_discrete(expand = expansion(add = c(0.6, 1.3))) +   # room for line labels
  coord_flip() +
  labs(
    title    = "LOCO cross-validation: environment -> auxotrophy (AUC)",
    subtitle = paste0(
      sprintf("Completeness >= %d%%; %d held-out GTDB classes (>= %d genomes). ",
              THRESHOLD, length(valid_classes), MIN_CLASS_SIZE),
      "Each point = one held-out class;\ncrossbar = median per amino acid; ",
      "solid line = chance; dashed line = overall median of per-amino-acid medians.\n",
      sprintf("In-sample ceiling (environment alone): median AUC %.3f. ",
              median(ceiling_df$auc_insample_env_rates)),
      "Amino acids ordered by prevalence (lowest at top)."),
    x = NULL, y = "AUC"
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title.position = "plot",
        plot.subtitle = element_text(size = 8.5, lineheight = 1.1),
        plot.margin = margin(10, 15, 10, 10),
        plot.title = element_text(margin = margin(b = 4)),
        panel.grid.minor = element_blank())
ggsave(file.path(OUT_FIGS, "figS13_loco_env_auc.pdf"), p_auc, width = 8.5, height = 7.3)

# ===========================================================================
# Save and report
# ===========================================================================
saveRDS(auc_df, file.path(OUT_MODELS, "loco_env_auc_results.rds"))
write_tsv(auc_df, file.path(OUT_MODELS, "loco_env_auc_results.tsv"))
write_tsv(auc_summary, file.path(OUT_MODELS, "loco_env_auc_summary.tsv"))

save_model_bundle(
  models      = fits,
  diagnostics = diag_df,
  out_dir     = OUT_MODELS,
  name        = "loco_env_auc",
  inputs      = c(cohort_path, tree_path, lineage_path, "../cohorts/full_tree_height.txt"),
  notes       = paste("LOCO by GTDB class (specI lineage join), MIN_CLASS_SIZE =", MIN_CLASS_SIZE,
                      "; phyloglm logistic_MPLE btol =", BTOL_ENV,
                      "; resp ~ broadclass contr.sum; Gln without plant.",
                      "Tree divided by full bac120 height (rescale_tree_as_submitted).")
)

report_convergence(diag_df)
