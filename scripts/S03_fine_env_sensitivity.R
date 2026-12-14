# S03_fine_env_sensitivity.R
#
# Environment models refitted with the fine-grained environment labels (`class`)
# instead of the four broad classes (`broadclass`), compared against the
# broad-class models. Not shown in the SI: replaced by S13/S13b (Figure S10),
# which compare the two label sets on identical genomes.
#
# COHORT: selected with S03_COHORT (default "mags_tree_env"). With
# S03_COHORT=mags_tree, genomes whose broad class is "other" are included too;
# their fine labels (engineered_system, sediment, coastal, ...) add six levels.
#
# FINE LABELS: joined by GCF from ../data/FINAL_high_qual_auxos_and_env.tsv,
# column `class`. The cohort files carry the same column; the join asserts that
# the two agree.
#
# MODELS: phyloglm(method = "logistic_MPLE", btol = 50), resp ~ class and
#   resp ~ 1, sum-to-zero coding. Fine classes with < 30 genomes are dropped
#   (cohort-wide); then, per amino acid, classes with zero auxotrophs, then
#   classes left with < 30 genomes. The broad models are fitted here with the
#   specification of script 03, on mags_tree_env.
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript S03_fine_env_sensitivity.R
#   AUXO_THRESHOLD=85 S03_COHORT=mags_tree Rscript S03_fine_env_sensitivity.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(rr2)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

BTOL_ENV       <- 50
MIN_GROUP_SIZE <- 30

FINE_COHORT <- Sys.getenv("S03_COHORT", "mags_tree_env")
stopifnot(FINE_COHORT %in% c("mags_tree_env", "mags_tree"))
SFX <- if (FINE_COHORT == "mags_tree_env") "" else paste0("_", FINE_COHORT)
cat(sprintf("[S03] fine-label models on cohort %s\n", FINE_COHORT))

data_path        <- "../data/FINAL_high_qual_auxos_and_env.tsv"
fine_cohort_path <- file.path(COHORT_DIR, paste0(FINE_COHORT, ".tsv"))
fine_tree_path   <- file.path(COHORT_DIR, paste0("tree_", FINE_COHORT, ".nwk"))
env_cohort_path  <- file.path(COHORT_DIR, "mags_tree_env.tsv")
env_tree_path    <- file.path(COHORT_DIR, "tree_mags_tree_env.nwk")

# Fine models: all 16 in one loop
responses <- c("L.Lysine", "L.Isoleucine", "L.Arginine", "L.Serine",
               "L.Methionine", "L.Tryptophan", "L.Phenylalanine", "L.Tyrosine",
               "L.Cysteine", "L.Leucine", "L.Histidine", "L.Proline",
               "L.Asparagine", "L.Valine", "L.Threonine", "L.Glutamine")

# Display order
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

all_diags <- list()

# ===========================================================================
# 1. Fine-label models
# ===========================================================================
src <- read_tsv(data_path, show_col_types = FALSE) %>% dplyr::select(GCF, class)
stopifnot(!anyDuplicated(src$GCF))

cohort <- read_tsv(fine_cohort_path, show_col_types = FALSE)
traits <- cohort %>%
  rename(class_cohort = class) %>%
  left_join(src, by = "GCF")
stopifnot(!any(is.na(traits$class)),
          identical(traits$class, traits$class_cohort))
traits <- traits %>% dplyr::select(-class_cohort) %>% column_to_rownames("GCF")

tree <- read.tree(fine_tree_path)
tree <- rescale_tree_as_submitted(tree)   # full-tree height, as submitted
stopifnot(setequal(tree$tip.label, rownames(traits)))
cat(sprintf("  %d genomes, %d tips, btol = %d\n",
            nrow(traits), length(tree$tip.label), BTOL_ENV))

# Drop fine classes with < MIN_GROUP_SIZE genomes (cohort-wide)
class_counts  <- table(traits$class)
valid_classes <- names(class_counts[class_counts >= MIN_GROUP_SIZE])

cat("Fine classes retained (n >=", MIN_GROUP_SIZE, "):\n")
print(sort(class_counts[valid_classes], decreasing = TRUE))
cat("\nFine classes dropped (too small):\n")
print(sort(class_counts[!names(class_counts) %in% valid_classes], decreasing = TRUE))

class_census <- tibble(class = names(class_counts),
                       n = as.integer(class_counts)) %>%
  left_join(cohort %>% distinct(class, broadclass), by = "class") %>%
  mutate(retained_cohort_wide = class %in% valid_classes) %>%
  arrange(desc(n))

traits <- traits %>% filter(class %in% valid_classes)
cat("\nMAGs after filtering:", nrow(traits), "\n")

full_phylo_fine      <- list()
intercept_phylo_fine <- list()
aic_log              <- list()
fine_n               <- list()
fine_genomes         <- list()

for (resp in responses) {
  cat("\nFitting:", resp, "\n")

  df <- traits[, c(resp, "class")] %>% drop_na()

  # Drop fine classes with zero auxotrophs for this amino acid
  class_auxo_counts <- df %>%
    group_by(class) %>%
    summarise(n_auxo = sum(.data[[resp]] == 0), .groups = "drop")
  zero_classes <- class_auxo_counts %>% filter(n_auxo == 0) %>% pull(class)
  if (length(zero_classes) > 0) {
    cat("  Dropping zero-auxotroph classes for", resp, ":",
        paste(zero_classes, collapse = ", "), "\n")
    df <- df %>% filter(!class %in% zero_classes)
  }

  # Drop classes that become too small after per-AA filtering
  small_classes <- df %>% count(class) %>% filter(n < MIN_GROUP_SIZE) %>% pull(class)
  if (length(small_classes) > 0) {
    cat("  Dropping small classes for", resp, ":",
        paste(small_classes, collapse = ", "), "\n")
    df <- df %>% filter(!class %in% small_classes)
  }
  stopifnot(all(rownames(df) %in% tree$tip.label))   # rownames survived filter
  fine_genomes[[resp]] <- sort(rownames(df))

  class_levels <- sort(unique(df$class))
  df$class <- factor(df$class, levels = class_levels)
  contrasts(df$class) <- contr.sum(length(class_levels))

  formula_full      <- as.formula(paste0("`", resp, "` ~ class"))
  formula_intercept <- as.formula(paste0("`", resp, "` ~ 1"))

  full_res      <- fit_phyloglm_recorded(formula_full,      df, tree, btol = BTOL_ENV,
                                         label = resp, model = "fine_env")
  intercept_res <- fit_phyloglm_recorded(formula_intercept, df, tree, btol = BTOL_ENV,
                                         label = resp, model = "fine_intercept")
  all_diags[[paste(resp, "fine_env")]]       <- full_res$diag
  all_diags[[paste(resp, "fine_intercept")]] <- intercept_res$diag

  full_phylo_fine[[resp]]      <- full_res$fit
  intercept_phylo_fine[[resp]] <- intercept_res$fit

  aic_log[[resp]] <- tibble(
    response          = resp,
    aic_full_fine     = full_res$fit$aic,
    aic_intercept     = intercept_res$fit$aic,
    delta_aic_fine    = intercept_res$fit$aic - full_res$fit$aic,  # positive = fine model fits better
    n_classes         = length(class_levels),
    classes_used      = paste(class_levels, collapse = "; "),
    full_btol_warned  = full_res$diag$warned,
    int_btol_warned   = intercept_res$diag$warned,
    # sample size and what was dropped
    n_fine            = nrow(df),
    classes_dropped_zero_auxo = paste(zero_classes,  collapse = "; "),
    classes_dropped_small     = paste(small_classes, collapse = "; ")
  )

  fine_n[[resp]] <- df %>%
    group_by(class) %>%
    summarise(n = n(), n_auxo = sum(.data[[resp]] == 0), .groups = "drop") %>%
    mutate(response = resp, .before = 1)
}

aic_fine_df <- bind_rows(aic_log)
fine_n_df   <- bind_rows(fine_n)
print(aic_fine_df %>% dplyr::select(response, delta_aic_fine, n_classes, n_fine, full_btol_warned))

# ===========================================================================
# 2. Broad-class models, as in script 03 (refitted here; always on
#    mags_tree_env)
# ===========================================================================
cat("\n=== Broad-class models (script 03 specification) on mags_tree_env ===\n")
btraits <- read_tsv(env_cohort_path, show_col_types = FALSE) %>%
  column_to_rownames("GCF")
btree <- rescale_tree_as_submitted(read.tree(env_tree_path))
stopifnot(setequal(btree$tip.label, rownames(btraits)))

predictors <- "broadclass"
btraits$broadclass <- factor(btraits$broadclass, levels = c("animal", "aquatic", "soil", "plant"))
contrast_lookup <- levels(btraits$broadclass)
btraitsg <- btraits %>% filter(broadclass != "plant")
btraitsg$broadclass <- factor(btraitsg$broadclass, levels = c("animal", "aquatic", "soil"))
contrast_lookup_g <- levels(btraitsg$broadclass)

full_broad <- list(); phylo_only <- list(); broad_n <- list()
for (resp in responses) {
  cat(".")
  dat    <- if (resp == "L.Glutamine") btraitsg else btraits
  lookup <- if (resp == "L.Glutamine") contrast_lookup_g else contrast_lookup
  df <- dat[, c(resp, predictors)] %>% drop_na()
  stopifnot(all(rownames(df) %in% btree$tip.label))
  df[[predictors]] <- factor(df[[predictors]], levels = lookup)
  contrasts(df[[predictors]]) <- contr.sum(length(levels(df[[predictors]])))
  ff <- as.formula(paste0("`", resp, "` ~ ", predictors))
  fi <- as.formula(paste0("`", resp, "` ~ 1"))
  rf <- fit_phyloglm_recorded(ff, df, btree, btol = BTOL_ENV, label = resp, model = "broad_env")
  ri <- fit_phyloglm_recorded(fi, df, btree, btol = BTOL_ENV, label = resp, model = "broad_intercept")
  full_broad[[resp]] <- rf$fit
  phylo_only[[resp]] <- ri$fit
  all_diags[[paste(resp, "broad_env")]]       <- rf$diag
  all_diags[[paste(resp, "broad_intercept")]] <- ri$diag
  broad_n[[resp]] <- tibble(response = resp, n_broad = nrow(df),
                            broad_genomes = list(sort(rownames(df))))
}
cat("\n")
broad_n_df <- bind_rows(broad_n)

# DeltaAIC_env_only: AIC(null) - AIC(full)
broad_aic <- tibble(
  Response          = responses,
  DeltaAIC_env_only = sapply(responses, function(aa) AIC(phylo_only[[aa]]) - AIC(full_broad[[aa]]))
)

# ===========================================================================
# 3. Compare fine vs broad
# ===========================================================================
comparison <- aic_fine_df %>%
  dplyr::select(response, delta_aic_fine) %>%
  left_join(
    broad_aic %>% dplyr::select(Response, delta_aic_broad = DeltaAIC_env_only),
    by = c("response" = "Response")
  ) %>%
  mutate(
    AA_label = str_remove(response, "^L\\."),
    fine_explains_more = delta_aic_fine > delta_aic_broad
  )

# Are fine and broad fitted on the same genomes?
# Only then is the comparison of the two dAICs a like-for-like one, and
# then AIC(broad) - AIC(fine) is a direct model comparison (fine nests broad
# because every fine class lies inside one broad class).
same_data <- map2_lgl(fine_genomes[responses], broad_n_df$broad_genomes, identical)
comparison <- comparison %>%
  mutate(n_fine   = aic_fine_df$n_fine,
         n_broad  = broad_n_df$n_broad,
         same_genomes = same_data,
         aic_full_broad = sapply(responses, function(aa) AIC(full_broad[[aa]])),
         aic_full_fine  = aic_fine_df$aic_full_fine,
         delta_aic_fine_vs_broad = if_else(same_genomes, aic_full_broad - aic_full_fine, NA_real_))

# ---------------------------------------------------------------------------
# DIAGNOSTIC ONLY (added; not used in any figure or in the columns above).
# Where fine and broad models share genomes, the fine model nests the broad
# one, so a properly maximised fine fit cannot have a lower logLik than the
# broad fit. When it does, refit the fine model with the optimiser started at
# the broad solution (start.alpha = broad alpha, start.beta = broad group
# effects re-expressed in fine sum-to-zero coding). Same formula, data, btol
# and method; only the starting point differs. Reported, never substituted.
# ---------------------------------------------------------------------------
fine_to_broad <- cohort %>% distinct(class, broadclass) %>% deframe()
fit_from_start <- function(formula, data, phy, btol, start.alpha, start.beta) {
  warned <- FALSE; msgs <- character(0)
  fit <- tryCatch(withCallingHandlers(
    phyloglm(formula, data = data, phy = phy, method = "logistic_MPLE", btol = btol,
             start.alpha = start.alpha, start.beta = start.beta),
    warning = function(w) {
      m <- conditionMessage(w)
      if (grepl("btol|boundary", m)) { warned <<- TRUE; msgs <<- c(msgs, m) }
      invokeRestart("muffleWarning")
    }), error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL })
  list(fit = fit, warned = warned, messages = msgs, btol = btol)
}

restart_check <- list()
for (i in which(comparison$same_genomes)) {
  resp <- responses[i]
  ff <- full_phylo_fine[[resp]]; fb <- full_broad[[resp]]
  if (ff$logLik >= fb$logLik) next
  blev <- if (resp == "L.Glutamine") contrast_lookup_g else contrast_lookup
  cb   <- coef(fb)
  beff <- c(cb[-1], -sum(cb[-1])); names(beff) <- blev       # sum-to-zero, last imputed
  df <- traits[fine_genomes[[resp]], c(resp, "class")]
  lv <- sort(unique(df$class))
  df$class <- factor(df$class, levels = lv)
  contrasts(df$class) <- contr.sum(length(lv))
  g  <- cb[1] + beff[fine_to_broad[lv]]
  sb <- unname(c(mean(g), (g - mean(g))[-length(g)]))
  res <- fit_from_start(as.formula(paste0("`", resp, "` ~ class")), df, tree, BTOL_ENV,
                        start.alpha = fb$alpha, start.beta = sb)
  dg  <- phyloglm_diagnostics(res, resp, "fine_env_start_from_broad_DIAGNOSTIC")
  all_diags[[paste(resp, "fine_env_start_from_broad")]] <- dg
  restart_check[[resp]] <- tibble(
    response = resp,
    logLik_broad = fb$logLik, logLik_fine_default = ff$logLik,
    logLik_fine_start_broad = dg$logLik,
    alpha_broad = fb$alpha, alpha_fine_default = ff$alpha, alpha_fine_start_broad = dg$alpha,
    delta_aic_fine_default    = aic_fine_df$delta_aic_fine[i],
    delta_aic_fine_start_broad = aic_fine_df$aic_intercept[i] - dg$AIC,
    delta_aic_broad = comparison$delta_aic_broad[i],
    verdict_start_broad = dg$verdict)
}
restart_df <- bind_rows(restart_check)
if (nrow(restart_df) > 0) {
  cat("\n=== DIAGNOSTIC: fine fits with logLik below the nested broad fit ===\n")
  print(as.data.frame(restart_df), digits = 6, row.names = FALSE)
}
write_tsv(restart_df, file.path(OUT_TABLES, paste0("fine_env_restart_diagnostic", SFX, ".tsv")))

cat("\n=== Fine vs Broad ΔAIC comparison ===\n")
cat("(Positive ΔAIC = fine/broad model fits better than intercept-only)\n\n")
print(comparison %>% dplyr::select(AA_label, delta_aic_broad, delta_aic_fine,
                                   fine_explains_more, n_fine, n_broad, same_genomes,
                                   delta_aic_fine_vs_broad), n = Inf)

cat("\nAmino acids where fine labels explain MORE than broad labels:",
    sum(comparison$fine_explains_more, na.rm = TRUE), "/", nrow(comparison), "\n")
cat("Mean ΔAIC broad:", round(mean(comparison$delta_aic_broad, na.rm = TRUE), 2), "\n")
cat("Mean ΔAIC fine: ", round(mean(comparison$delta_aic_fine,  na.rm = TRUE), 2), "\n")

n_broad_gt2 <- sum(comparison$delta_aic_broad > 2, na.rm = TRUE)
n_fine_gt2  <- sum(comparison$delta_aic_fine  > 2, na.rm = TRUE)
n_broad_gt7 <- sum(comparison$delta_aic_broad > 7, na.rm = TRUE)
n_fine_gt7  <- sum(comparison$delta_aic_fine  > 7, na.rm = TRUE)
n_aa        <- nrow(comparison)
cat("\n=== Burnham & Anderson threshold summary ===\n")
cat(sprintf("ΔAIC > 2 (meaningful improvement):  broad %d/%d,  fine %d/%d\n",
            n_broad_gt2, n_aa, n_fine_gt2, n_aa))
cat(sprintf("ΔAIC > 7 (strong improvement):       broad %d/%d,  fine %d/%d\n",
            n_broad_gt7, n_aa, n_fine_gt7, n_aa))

support <- function(x) case_when(x > 7 ~ "strong", x > 4 ~ "moderate",
                                 x > 2 ~ "slight", TRUE ~ "negligible")
cat("\n=== Per-amino-acid detail ===\n")
comparison %>%
  mutate(broad_support = support(delta_aic_broad),
         fine_support  = support(delta_aic_fine)) %>%
  dplyr::select(AA_label, delta_aic_broad, broad_support, delta_aic_fine, fine_support,
                fine_explains_more) %>%
  arrange(desc(delta_aic_broad)) %>%
  print(n = Inf)

# ===========================================================================
# 4. Plot dAIC -- content unchanged
# ===========================================================================
comparison_long <- comparison %>%
  pivot_longer(cols = c(delta_aic_broad, delta_aic_fine),
               names_to = "label_type", values_to = "delta_aic") %>%
  mutate(label_type = recode(label_type,
    "delta_aic_broad" = "Broad (4 classes)",
    "delta_aic_fine"  = "Fine (≥30 genomes/class)"
  ))

p_aic <- ggplot(comparison_long, aes(x = reorder(AA_label, delta_aic), y = delta_aic,
                                     fill = label_type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("Broad (4 classes)" = "#4393c3",
                               "Fine (≥30 genomes/class)" = "#d6604d")) +
  coord_flip() +
  labs(
    title = "Fine vs broad environment labels: ΔAIC",
    subtitle = "ΔAIC = AIC(intercept-only) − AIC(full env model)\nPositive = environment improves fit",
    x = NULL, y = "ΔAIC",
    fill = "Environment resolution"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")
ggsave(file.path(OUT_FIGS, paste0("supp_fine_vs_broad_env_aic", SFX, ".pdf")),
       p_aic, width = 8, height = 7, device = cairo_pdf)

# ===========================================================================
# 5. R2 comparison -- unchanged
# ===========================================================================
colors <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711"
)

shared_aas <- intersect(names(full_phylo_fine), names(full_broad))
r2_df <- tibble(
  AminoAcid    = shared_aas,
  R2_env_broad = sapply(shared_aas, function(aa)
    rr2::R2_lik(full_broad[[aa]], phylo_only[[aa]])),
  R2_env_fine  = sapply(shared_aas, function(aa)
    rr2::R2_lik(full_phylo_fine[[aa]], intercept_phylo_fine[[aa]]))
) %>%
  mutate(AminoAcid = factor(AminoAcid, levels = responses_ordered))

r2_long <- r2_df %>%
  dplyr::select(AminoAcid, R2_env_broad, R2_env_fine) %>%
  pivot_longer(cols = c(R2_env_broad, R2_env_fine),
               names_to = "label_type", values_to = "R2_env") %>%
  mutate(label_type = recode(label_type,
    "R2_env_broad" = "Broad (4 classes)",
    "R2_env_fine"  = "Fine (≥30/class)"
  ))

plot_r2 <- ggplot(r2_long, aes(x = AminoAcid)) +
  geom_col(aes(y = R2_env, fill = label_type),
           position = position_dodge(width = 0.75), width = 0.7, alpha = 0.9) +
  scale_fill_manual(values = c("Broad (4 classes)" = "#4393c3",
                               "Fine (≥30/class)"  = "#d6604d")) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom") +
  labs(
    title    = "Unique environmental contribution to R² — fine vs broad labels",
    subtitle = "Grey = phylogenetic R² (shared baseline). Coloured = unique environment R².",
    x = NULL, y = "R² (likelihood)",
    fill = "Environment resolution"
  )
ggsave(file.path(OUT_FIGS, paste0("supp_r2_fine_vs_broad", SFX, ".pdf")),
       plot_r2, width = 10, height = 6, device = cairo_pdf)

cat("\n=== R² summary: unique environment contribution ===\n")
r2_out <- r2_df %>%
  mutate(AA = str_remove(as.character(AminoAcid), "^L\\."),
         diff = R2_env_fine - R2_env_broad) %>%
  arrange(desc(diff))
print(r2_out %>% dplyr::select(AA, R2_env_broad, R2_env_fine, diff), n = Inf)

# ===========================================================================
# 6. Save
# ===========================================================================
write_tsv(aic_fine_df,  file.path(OUT_MODELS, paste0("aic_fine_env", SFX, ".tsv")))
write_tsv(comparison,   file.path(OUT_MODELS, paste0("aic_fine_vs_broad_comparison", SFX, ".tsv")))
write_tsv(r2_out,       file.path(OUT_TABLES, paste0("fine_vs_broad_r2", SFX, ".tsv")))
write_tsv(class_census, file.path(OUT_TABLES, paste0("fine_env_class_census", SFX, ".tsv")))
write_tsv(fine_n_df,    file.path(OUT_TABLES, paste0("fine_env_model_sample_sizes", SFX, ".tsv")))

diag_df <- bind_rows(all_diags) %>% mutate(fine_cohort = FINE_COHORT)
save_model_bundle(
  models      = list(full_phylo_fine = full_phylo_fine,
                     intercept_phylo_fine = intercept_phylo_fine,
                     full_phylo_broad = full_broad,
                     intercept_phylo_broad = phylo_only),
  diagnostics = diag_df,
  out_dir     = OUT_MODELS,
  name        = paste0("fine_env", SFX),
  inputs      = c(data_path, fine_cohort_path, fine_tree_path, env_cohort_path, env_tree_path),
  notes       = paste("Fine models: phyloglm logistic_MPLE btol 50, resp ~ class, contr.sum,",
                      "levels sort(unique(class)), classes >= 30 cohort-wide then per-AA",
                      "zero-auxotroph and < 30 drops, on cohort", FINE_COHORT, ".",
                      "Broad models: script 03 specification on mags_tree_env.")
)

report_convergence(diag_df)
cat("\nDone.\n")
