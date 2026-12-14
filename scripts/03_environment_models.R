# 03_environment_models.R
#
# Figure 3, Tables S1a/S1b: does broad environment predict auxotrophy?
#
# Fits the environment models, partitions R2_lik between phylogeny and
# environment, and computes the environment-only dAIC (the comparison with COG
# predictors is in script 04).
#
# COHORT: mags_tree_env (tree: tree_mags_tree_env.nwk).
#
# MODELS: phyloglm(method = "logistic_MPLE", btol = 50) and glm (binomial),
#   resp ~ broadclass and resp ~ 1, sum-to-zero coding, levels
#   animal/aquatic/soil/plant; plant coefficient imputed as -(sum of others)
#   with SE from the vcov. L.Glutamine is fitted with plant excluded (zero
#   plant glutamine auxotrophs) on levels animal/aquatic/soil, soil imputed.
#
# Run from scripts/ (after S06, which supplies the Figure 3 error bars):
#   AUXO_THRESHOLD=85 Rscript 03_environment_models.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(rr2)
  library(ggrepel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

BTOL_ENV <- 50   

cohort_path <- file.path(COHORT_DIR, "mags_tree_env.tsv")
tree_path   <- file.path(COHORT_DIR, "tree_mags_tree_env.nwk")

# ---------------------------------------------------------------------------
# Load cohort and tree
# ---------------------------------------------------------------------------
traits <- read_tsv(cohort_path, show_col_types = FALSE) %>%
  column_to_rownames("GCF")

tree <- read.tree(tree_path)
# Rescale by the height of the full bac120 tree (see paths.R).
tree <- rescale_tree_as_submitted(tree)
stopifnot(setequal(tree$tip.label, rownames(traits)))

cat(sprintf("  %d genomes, %d tips, btol = %d\n",
            nrow(traits), length(tree$tip.label), BTOL_ENV))
print(table(traits$broadclass))

# L.Glutamine excluded here -- fitted separately below
responses <- c("L.Lysine", "L.Isoleucine", "L.Arginine", "L.Serine",
               "L.Methionine", "L.Tryptophan", "L.Phenylalanine", "L.Tyrosine",
               "L.Cysteine", "L.Leucine", "L.Histidine", "L.Proline", "L.Asparagine",
               "L.Valine", "L.Threonine")
predictors <- "broadclass"

# Figure order
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

# ===========================================================================
# Model fitting
# ===========================================================================
traits$broadclass <- factor(traits$broadclass, levels = c("animal", "aquatic", "soil", "plant"))
contrast_lookup <- levels(traits$broadclass)

traitsg <- traits %>% filter(broadclass != "plant")
traitsg$broadclass <- factor(traitsg$broadclass, levels = c("animal", "aquatic", "soil"))
contrast_lookup_g <- levels(traitsg$broadclass)

# --- tidy functions, -------------------
tidy_phyloglm_safe <- function(fit, response_name, factor_levels) {
  coefs <- summary(fit)$coefficients
  df <- tibble(
    response  = response_name,
    predictor = rownames(coefs),
    estimate  = coefs[, "Estimate"],
    s_e       = coefs[, "StdErr"],
    z_value   = coefs[, "z.value"],
    p_value   = 2 * pnorm(-abs(coefs[, "z.value"]))
  )
  idx <- grep("^broadclass", df$predictor)
  if (length(idx) > 0) {
    vc <- vcov(fit)
    beta_last <- -sum(df$estimate[idx])
    var_last  <- sum(vc[idx, idx])
    se_last   <- sqrt(var_last)
    z_last    <- beta_last / se_last
    p_last    <- 2 * pnorm(-abs(z_last))
    df <- bind_rows(df, tibble(response = response_name, predictor = "imputed",
                               estimate = beta_last, s_e = se_last,
                               z_value = z_last, p_value = p_last))
  }
  factor_map <- setNames(factor_levels, paste0("broadclass", seq_along(factor_levels)))
  df %>%
    mutate(predictor = case_when(
      predictor %in% names(factor_map) ~ factor_map[predictor],
      predictor == "imputed" ~ factor_levels[length(factor_levels)],
      TRUE ~ predictor
    )) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"))
}

tidy_glm_safe <- function(fit, response_name, factor_levels) {
  coefs <- coef(summary(fit))
  df <- tibble(
    response  = response_name,
    predictor = rownames(coefs),
    estimate  = coefs[, "Estimate"],
    s_e       = coefs[, "Std. Error"],
    z_value   = coefs[, "Estimate"] / coefs[, "Std. Error"],
    p_value   = 2 * pnorm(-abs(coefs[, "Estimate"] / coefs[, "Std. Error"]))
  )
  idx <- grep("^broadclass", df$predictor)
  if (length(idx) > 0) {
    vc <- vcov(fit)
    beta_last <- -sum(df$estimate[idx])
    var_last  <- sum(vc[idx, idx])
    se_last   <- sqrt(var_last)
    z_last    <- beta_last / se_last
    p_last    <- 2 * pnorm(-abs(z_last))
    df <- bind_rows(df, tibble(response = response_name, predictor = "imputed",
                               estimate = beta_last, s_e = se_last,
                               z_value = z_last, p_value = p_last))
  }
  factor_map <- setNames(factor_levels, paste0("broadclass", seq_along(factor_levels)))
  df %>%
    mutate(predictor = case_when(
      predictor %in% names(factor_map) ~ factor_map[predictor],
      predictor == "imputed" ~ factor_levels[length(factor_levels)],
      TRUE ~ predictor
    )) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"))
}

# --- fit one response ---------------------------
full_phylo_results      <- list()
intercept_phylo_results <- list()
full_glm_results        <- list()
intercept_glm_results   <- list()
diags                   <- list()
n_used                  <- list()

fit_one <- function(resp, dat, lookup) {
  df <- dat[, c(resp, predictors)] %>% drop_na()
  stopifnot(all(rownames(df) %in% tree$tip.label))   # rownames survived drop_na
  df[[predictors]] <- factor(df[[predictors]], levels = lookup)
  contrasts(df[[predictors]]) <- contr.sum(length(levels(df[[predictors]])))

  formula_full      <- as.formula(paste0("`", resp, "` ~ ", predictors))
  formula_intercept <- as.formula(paste0("`", resp, "` ~ 1"))

  full_res <- fit_phyloglm_recorded(formula_full, df, tree, btol = BTOL_ENV,
                                    label = resp, model = "env")
  int_res  <- fit_phyloglm_recorded(formula_intercept, df, tree, btol = BTOL_ENV,
                                    label = resp, model = "intercept")

  full_phylo_results[[resp]]      <<- full_res$fit
  intercept_phylo_results[[resp]] <<- int_res$fit
  intercept_glm_results[[resp]]   <<- glm(formula_intercept, data = df, family = binomial)
  full_glm_results[[resp]]        <<- glm(formula_full,      data = df, family = binomial)
  diags[[paste(resp, "env")]]       <<- full_res$diag
  diags[[paste(resp, "intercept")]] <<- int_res$diag
  n_used[[resp]] <<- tibble(response = resp, n = nrow(df),
                            n_auxotroph = sum(df[[resp]] == 0),
                            !!!setNames(as.list(as.integer(table(df[[predictors]]))),
                                        paste0("n_", lookup)),
                            !!!setNames(as.list(as.integer(tapply(df[[resp]] == 0,
                                                                   df[[predictors]], sum))),
                                        paste0("aux_", lookup)))
}

for (resp in responses) { cat(".", sep = ""); fit_one(resp, traits, contrast_lookup) }
cat(" glutamine (plant excluded)\n")
fit_one("L.Glutamine", traitsg, contrast_lookup_g)

diag_df <- bind_rows(diags)
n_df    <- bind_rows(n_used)

# --- tidy extraction --------------------------------------
lookup_for <- function(aa) if (aa == "L.Glutamine") contrast_lookup_g else contrast_lookup
phylo_results <- imap_dfr(full_phylo_results, ~ tidy_phyloglm_safe(.x, .y, lookup_for(.y)))
glm_results   <- imap_dfr(full_glm_results,   ~ tidy_glm_safe(.x, .y, lookup_for(.y)))

write_tsv(phylo_results, file.path(OUT_MODELS, "phyloglm_environment_predicts_auxos.tsv"))
write_tsv(glm_results,   file.path(OUT_MODELS, "glm_environment_predicts_auxos.tsv"))
write_tsv(n_df,          file.path(OUT_TABLES, "env_model_sample_sizes.tsv"))

amino_acids <- names(full_phylo_results)   # 15 + L.Glutamine

# ===========================================================================
# Environment dAIC and phylo-vs-glm dAIC
# ===========================================================================
aic_env <- tibble(
  Response          = amino_acids,
  AIC_null_phylo    = sapply(amino_acids, function(aa) AIC(intercept_phylo_results[[aa]])),
  AIC_env_phylo     = sapply(amino_acids, function(aa) AIC(full_phylo_results[[aa]])),
  # dAIC = AIC(null) - AIC(full); positive = environment improves fit
  DeltaAIC_env_only = AIC_null_phylo - AIC_env_phylo,
  # AIC(phylo full) - AIC(glm full); negative = phylo better
  DeltaAIC_phylo_vs_glm = AIC_env_phylo -
    sapply(amino_acids, function(aa) AIC(full_glm_results[[aa]])),
  Response_label    = str_remove(Response, "^L\\.")
)
write_tsv(aic_env, file.path(OUT_MODELS, "aic_env_only.tsv"))
cat("\nEnvironment dAIC (env-only phyloglm vs intercept phyloglm):\n")
print(as.data.frame(aic_env %>% dplyr::select(Response, DeltaAIC_env_only, DeltaAIC_phylo_vs_glm) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)

# ===========================================================================
# R2_lik partition
# ===========================================================================
R2_total_val  <- sapply(amino_acids, function(aa) rr2::R2_lik(full_phylo_results[[aa]],      intercept_glm_results[[aa]]))
R2_phylo_val  <- sapply(amino_acids, function(aa) rr2::R2_lik(intercept_phylo_results[[aa]], intercept_glm_results[[aa]]))
R2_glm_val    <- sapply(amino_acids, function(aa) rr2::R2_lik(full_glm_results[[aa]],        intercept_glm_results[[aa]]))
R2_env_unique <- R2_total_val - R2_phylo_val

# Rounded to 3 dp, plus unrounded columns
r2_df <- tibble(
  AminoAcid           = amino_acids,
  R2_total            = round(R2_total_val,   3),
  R2_phylo            = round(R2_phylo_val,   3),
  R2_env_unique       = round(R2_env_unique,  3),
  R2_env_pct_of_total = round(R2_env_unique / R2_total_val * 100, 1),
  R2_glm              = round(R2_glm_val, 3),
  R2_total_raw        = R2_total_val,
  R2_phylo_raw        = R2_phylo_val,
  R2_env_unique_raw   = R2_env_unique
) %>% arrange(desc(R2_phylo))
write_tsv(r2_df, file.path(OUT_MODELS, "r2_fulldata.tsv"))

cat("\n=== Full-data R2 partitioning ===\n")
print(as.data.frame(r2_df %>% dplyr::select(AminoAcid:R2_glm)), row.names = FALSE)
cat(sprintf("\nMean R2_total:      %.3f\n", mean(R2_total_val)))
cat(sprintf("Mean R2_phylo:      %.3f\n", mean(R2_phylo_val)))
cat(sprintf("Mean R2_env_unique: %.3f\n", mean(R2_env_unique)))
cat(sprintf("AAs with R2_env > 0.05: %d/16\n", sum(R2_env_unique > 0.05)))
neg <- names(R2_env_unique)[R2_env_unique < 0]
if (length(neg)) cat("WARNING: negative R2_env (optimisation failure?):", neg, "\n")

# ===========================================================================
# Tables S1a / S1b
# ===========================================================================
clean_aa  <- function(x) str_remove(x, "^L\\.")
sig_stars <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                                   p < 0.05 ~ "*", TRUE ~ "")
env_results <- phylo_results %>%
  mutate(
    `Amino acid`          = clean_aa(response),
    Predictor             = str_to_title(predictor),
    `Estimate (log-odds)` = round(estimate, 3),
    `Std. error`          = round(s_e, 3),
    `Z value`             = round(z_value, 3),
    `P value`             = signif(p_value, 3),
    `P adj (BH)`          = signif(p_adj, 3),
    `Sig`                 = sig_stars(p_adj)
  ) %>%
  dplyr::select(`Amino acid`, Predictor, `Estimate (log-odds)`,
                `Std. error`, `Z value`, `P value`, `P adj (BH)`, Sig)
s1_intercepts <- env_results %>% filter(Predictor == "(Intercept)")
s1_coefs      <- env_results %>% filter(Predictor != "(Intercept)")
write_tsv(s1_intercepts, file.path(OUT_TABLES, "table_s1a_env_intercepts.tsv"))
write_tsv(s1_coefs,      file.path(OUT_TABLES, "table_s1b_env_coefs.tsv"))

# ===========================================================================
# Figure 3
# ===========================================================================
colors <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711"
)

# --- panel a: absolute predicted probabilities, GLM vs phyloglm --------------
get_abs_logodds <- function(fit, levels, resp) {
  b <- coef(fit)
  idx <- grep("broadclass", names(b))
  full_vals <- c(b[idx], -sum(b[idx])) + b["(Intercept)"]
  tibble(Environment = levels, Response = resp, LO_Auxo = -as.numeric(full_vals))
}
lo_phylo <- imap_dfr(full_phylo_results, ~ get_abs_logodds(.x, lookup_for(.y), .y) %>%
                       mutate(Model_Type = "Phylo_Corrected"))
lo_glm   <- imap_dfr(full_glm_results,   ~ get_abs_logodds(.x, lookup_for(.y), .y) %>%
                       mutate(Model_Type = "Uncorrected_GLM"))

scatter_data_labeled <- bind_rows(lo_phylo, lo_glm) %>%
  mutate(Prob = exp(LO_Auxo) / (1 + exp(LO_Auxo)),
         Response = factor(Response, levels = responses_ordered)) %>%
  dplyr::select(Environment, Response, Model_Type, Prob) %>%
  pivot_wider(names_from = Model_Type, values_from = Prob) %>%
  mutate(is_below = Phylo_Corrected < Uncorrected_GLM,
         point_label = ifelse(is_below, paste0(Environment, ": ", Response), ""))
write_tsv(scatter_data_labeled, file.path(OUT_TABLES, "fig3a_predicted_probabilities.tsv"))

p3a <- ggplot(scatter_data_labeled,
              aes(x = Uncorrected_GLM, y = Phylo_Corrected, color = Response)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", alpha = 0.5) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text_repel(aes(label = point_label), size = 3, box.padding = 0.5,
                  point.padding = 0.3, segment.color = "grey50",
                  show.legend = FALSE, max.overlaps = Inf) +
  scale_color_manual(values = colors) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  theme_bw() +
  theme(legend.position = "right", panel.grid.minor = element_blank()) +
  labs(title = "Comparison of Predicted Auxotrophy Probabilities",
       subtitle = "Labeled points indicate where Phylogenetic Correction REDUCED predicted prevalence",
       x = "Uncorrected GLM Probability (%)", y = "Phylo-Corrected Probability (%)",
       color = "Amino Acid")
ggsave(file.path(OUT_FIGS, "fig3a_predicted_probabilities.pdf"), p3a, width = 10, height = 8)

# Text examples quoted in the manuscript
model_shift_stats <- scatter_data_labeled %>%
  group_by(Response) %>%
  mutate(Global_Mean_GLM = mean(Uncorrected_GLM),
         Global_Mean_Phylo = mean(Phylo_Corrected)) %>%
  ungroup() %>%
  mutate(Local_From = round(Uncorrected_GLM * 100, 1), Local_To = round(Phylo_Corrected * 100, 1),
         Global_From = round(Global_Mean_GLM * 100, 1), Global_To = round(Global_Mean_Phylo * 100, 1))
cat("\nManuscript text examples:\n")
print(as.data.frame(model_shift_stats %>%
  filter((Response == "L.Asparagine" & Environment == "animal") |
         (Response == "L.Lysine" & Environment == "aquatic")) %>%
  dplyr::select(Response, Environment, Local_From, Local_To, Global_From, Global_To)), row.names = FALSE)

# --- Clogg's z-test for the GLM -> phyloglm shift
df_comparison_test <- bind_rows(phylo_results %>% mutate(source = "phylo"),
                                glm_results   %>% mutate(source = "glm")) %>%
  filter(predictor != "(Intercept)") %>%
  dplyr::select(response, predictor, source, estimate, s_e) %>%
  pivot_wider(names_from = source, values_from = c(estimate, s_e)) %>%
  mutate(z_score = (estimate_glm - estimate_phylo) / sqrt(s_e_glm^2 + s_e_phylo^2),
         shift_p_val = 2 * (1 - pnorm(abs(z_score))))
write_tsv(df_comparison_test, file.path(OUT_TABLES, "fig3_clogg_shift_test.tsv"))

# --- panel b: lollipop of phyloglm environment ORs
combined_colors <- c("uncorrected" = "grey70", "animal" = "#854B56",
                     "aquatic" = "#2E4D6F", "soil" = "#B38711", "plant" = "#637E4A")
habitat_levels <- c("animal", "aquatic", "soil", "plant")
dummy_limits_vert <- data.frame(
  predictor  = factor(c("animal", "animal", "aquatic", "aquatic", "soil", "soil", "plant", "plant"),
                      levels = habitat_levels),
  odds_ratio = c(0.5, 5, 0.5, 5, 0.1, 1, 0.1, 1),
  response   = factor(responses_ordered[1], levels = responses_ordered)
)
df_plot_final <- phylo_results %>%
  filter(predictor != "(Intercept)") %>%
  mutate(odds_ratio = exp(-1 * estimate),
         odds_lo = exp(-1 * (estimate + 1.96 * s_e)),
         odds_hi = exp(-1 * (estimate - 1.96 * s_e)),
         is_sig = p_adj < 0.05,
         response = factor(response, levels = responses_ordered),
         predictor = factor(predictor, levels = habitat_levels),
         color_group = predictor,
         final_size = ifelse(is_sig, 3.8, 1.2),
         sig_star = ifelse(is_sig, "*", ""))
df_sticks_final <- df_plot_final %>%
  group_by(response, predictor) %>%
  summarise(max_reach = odds_ratio, star_label = sig_star, .groups = "drop")

p3b <- ggplot(df_plot_final, aes(x = response, y = odds_ratio)) +
  geom_blank(data = dummy_limits_vert) +
  geom_segment(data = df_sticks_final,
               aes(x = response, xend = response, y = 1, yend = max_reach, color = predictor),
               linewidth = 2.5, alpha = 0.3) +
  geom_linerange(aes(ymin = odds_lo, ymax = odds_hi, color = color_group),
                 linewidth = 0.55, alpha = 0.45) +
  geom_text(data = df_sticks_final, aes(x = response, y = 1, label = star_label),
            size = 6, color = "black", fontface = "bold") +
  geom_point(aes(color = color_group, fill = color_group, size = final_size),
             shape = 21, stroke = 0.6) +
  facet_wrap(~ predictor, ncol = 1, scales = "free_y", strip.position = "right") +
  scale_y_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5)) +
  scale_color_manual(values = combined_colors) +
  scale_fill_manual(values = combined_colors) +
  scale_size_identity() +
  theme_minimal() +
  theme(strip.text = element_text(face = "bold", size = 11, angle = 0),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 9),
        panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        panel.spacing = unit(1.2, "lines"), legend.position = "none") +
  labs(title = "Environment effects on auxotrophy (phylogenetically corrected)",
       x = "Amino Acid", y = "Odds Ratio (relative to grand mean)")
ggsave(file.path(OUT_FIGS, "fig3b_env_odds_ratios.pdf"), p3b, width = 6, height = 7)

# --- panel d: R2 partition -----------------------
df_r2 <- tibble(AminoAcid = factor(r2_df$AminoAcid, levels = responses_ordered),
                Total = r2_df$R2_total, EnvUnique = r2_df$R2_env_unique)
jack_ci_path <- file.path(OUT_MODELS, "r2_jackknife_ci.tsv")   # written by S06, if run
has_ci <- file.exists(jack_ci_path)
if (has_ci) {
  jack_ci <- read_tsv(jack_ci_path, show_col_types = FALSE) %>%
    mutate(AminoAcid = factor(AminoAcid, levels = responses_ordered))
  df_r2 <- df_r2 %>%
    left_join(jack_ci %>% filter(component == "R2_total") %>%
                transmute(AminoAcid, lo_total = mean - se, hi_total = mean + se), by = "AminoAcid") %>%
    left_join(jack_ci %>% filter(component == "R2_env") %>%
                transmute(AminoAcid, lo_env = mean - se, hi_env = mean + se), by = "AminoAcid")
} else cat("No jackknife CI file found -- panel d plotted without error bars.\n")

p3d <- ggplot(df_r2, aes(x = AminoAcid)) +
  geom_col(aes(y = Total), fill = "grey80") +
  geom_col(aes(y = EnvUnique, fill = AminoAcid), show.legend = FALSE) +
  scale_fill_manual(values = colors) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank()) +
  labs(title = "Unique Environmental Contribution (R²)",
       subtitle = "Grey = Total R² | Coloured = Unique Environment R²",
       y = "R²_lik", x = NULL)
if (has_ci) {
  p3d <- p3d +
    geom_errorbar(aes(ymin = lo_total, ymax = hi_total), width = 0.3, colour = "grey40", linewidth = 0.5) +
    geom_errorbar(aes(ymin = lo_env, ymax = hi_env, colour = AminoAcid), width = 0.3,
                  linewidth = 0.7, show.legend = FALSE) +
    scale_colour_manual(values = colors)
}
ggsave(file.path(OUT_FIGS, "fig3d_r2_partition.pdf"), p3d, width = 8, height = 6)

# --- OR plot with uncorrected GLM alongside (phyloglm_env_auxo.pdf) ---
model_compare <- rbind(phylo_results %>% mutate(source = "phylo_corrected"),
                       glm_results   %>% mutate(source = "uncorrected")) %>%
  filter(predictor != "(Intercept)") %>%
  mutate(sig_label = ifelse(p_adj < 0.05, "Significant", "Not Significant"),
         odds_ratio = exp(-1 * estimate),
         or_lower = exp(-1 * estimate - s_e),
         or_upper = exp(-1 * estimate + s_e),
         response = factor(response, levels = responses_ordered),
         color_group = ifelse(source == "uncorrected", "uncorrected", predictor),
         point_fill = ifelse(sig_label == "Significant", "white", color_group)) %>%
  complete(predictor, response = factor(responses_ordered, levels = responses_ordered))
combined_colors_04 <- c("uncorrected" = "grey70", "animal" = "#854B56", "aquatic" = "#2E4D6F",
                        "soil" = "#9C7C50", "plant" = "#235D46")
p04 <- ggplot(model_compare, aes(x = response, y = odds_ratio, group = interaction(source, predictor))) +
  geom_errorbar(aes(ymin = or_lower, ymax = or_upper, color = color_group), width = 0.25) +
  geom_line(aes(color = color_group), linewidth = 0.8) +
  geom_point(aes(color = color_group, fill = point_fill, shape = sig_label), size = 2.5, stroke = 1) +
  geom_hline(yintercept = 1, linetype = "solid") +
  facet_wrap(~ predictor, scales = "free_x", ncol = 1, strip.position = "right") +
  scale_y_log10(breaks = c(0.1, 0.5, 1, 2, 10)) +
  scale_color_manual(values = combined_colors_04) +
  scale_fill_manual(values = c(combined_colors_04, "white" = "white"), guide = "none") +
  scale_shape_manual(values = c("Significant" = 21, "Not Significant" = 16)) +
  theme_minimal() +
  theme(strip.text.y.right = element_text(angle = 0, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7), legend.position = "top") +
  labs(x = "Amino Acid", y = "Odds Ratio (Auxotrophy)", title = "Environmental Effects on Auxotrophy")
suppressWarnings(ggsave(file.path(OUT_FIGS, "s_env_or_phylo_vs_glm.pdf"), p04, width = 7, height = 12))

# ===========================================================================
# Save and report
# ===========================================================================
save_model_bundle(
  models      = list(full_phylo      = full_phylo_results,
                     intercept_phylo = intercept_phylo_results,
                     full_glm        = full_glm_results,
                     intercept_glm   = intercept_glm_results),
  diagnostics = diag_df,
  out_dir     = OUT_MODELS,
  name        = "env_models",
  inputs      = c(cohort_path, tree_path, "../cohorts/full_tree_height.txt"),
  notes       = paste("phyloglm logistic_MPLE btol =", BTOL_ENV, "+ glm binomial;",
                      "resp ~ broadclass (contr.sum; animal/aquatic/soil/plant) and resp ~ 1.",
                      "L.Glutamine fitted without plant (levels animal/aquatic/soil).",
                      "Tree divided by full bac120 height (rescale_tree_as_submitted).")
)

n_sig <- phylo_results %>% filter(predictor != "(Intercept)") %>%
  summarise(n_coef = n(), n_sig_bh = sum(p_adj < 0.05))
cat(sprintf("\nphyloglm env coefficients significant after BH (p_adj < 0.05): %d / %d\n",
            n_sig$n_sig_bh, n_sig$n_coef))

report_convergence(diag_df)
