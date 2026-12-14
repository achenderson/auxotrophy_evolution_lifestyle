# S06_r2_jackknife.R
#
# Supplementary Figure S7, Table S2 (jackknife SEs), and the error bars of
# Figure 3: delete-one-GTDB-class jackknife of the R2_lik partition
# (phylogeny vs environment) for the environment models.
#
# COHORT: mags_tree_env (tree: tree_mags_tree_env.nwk). Models are fitted on
#   this cohort only.
#
# HELD-OUT CLASSES: GTDB classes with >= MIN_CLASS_SIZE genomes, counted on
#   mags_tree (i.e. including genomes whose environment is "other"). mags_tree
#   is read only to count class sizes; no genome from outside mags_tree_env
#   enters any model. Counting on mags_tree_env instead gives a strict subset of
#   these classes and is reported from the same fits as a sensitivity check.
#
# MODELS: per held-out class and amino acid, phyloglm(resp ~ broadclass) and
#   phyloglm(resp ~ 1), logistic_MPLE, btol = 50, plus glm(resp ~ 1, binomial);
#   contr.sum; glutamine on levels animal/aquatic/soil (plant genomes dropped).
#   Replicate set to NA if n < 30, response constant, or any empty
#   response x broadclass cell.
#   R2_total = R2_lik(full, glm0); R2_phylo = R2_lik(int, glm0);
#   R2_env = R2_total - R2_phylo.
#   CI: SE_jack = sqrt((n-1)/n * sum((x - mean)^2)); mean +/- qt(.975, n-1)*SE,
#   n = number of non-NA replicates for that amino acid.
#
# Run from scripts/ (before 03):
#   AUXO_THRESHOLD=85 Rscript S06_r2_jackknife.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(rr2)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

MIN_CLASS_SIZE <- 50
BTOL_ENV       <- 50
N_CORES        <- 2L
MULTISTART_CHECK <- TRUE  # diagnostic cross-started refits; primary outputs unaffected

cohort_path  <- file.path(COHORT_DIR, "mags_tree_env.tsv")
tree_path    <- file.path(COHORT_DIR, "tree_mags_tree_env.nwk")
count_path   <- file.path(COHORT_DIR, "mags_tree.tsv")      # class-size counting only
mags_path    <- file.path(COHORT_DIR, "mags.tsv")           # figure x-axis order only
tax_path     <- "../data/proGenomes3_specI_lineageGTDB.tab"
r2full_path  <- file.path(OUT_MODELS, "r2_fulldata.tsv")    # written by 03

# ---------------------------------------------------------------------------
# Load cohort, tree, GTDB class
# ---------------------------------------------------------------------------
tax <- read_tsv(tax_path, show_col_types = FALSE) %>%
  dplyr::select(specI, gtdb_class = class)
stopifnot(!anyDuplicated(tax$specI))

traits <- read_tsv(cohort_path, show_col_types = FALSE) %>%
  left_join(tax, by = "specI") %>%
  column_to_rownames("GCF")

tree <- read.tree(tree_path)
tree <- rescale_tree_as_submitted(tree)   # old: full tree / max depth, then pruned
stopifnot(setequal(tree$tip.label, rownames(traits)))

responses_std <- c("L.Lysine", "L.Isoleucine", "L.Arginine", "L.Serine",
                   "L.Methionine", "L.Tryptophan", "L.Phenylalanine", "L.Tyrosine",
                   "L.Cysteine", "L.Leucine", "L.Histidine", "L.Proline",
                   "L.Asparagine", "L.Valine", "L.Threonine")
responses_all <- c(responses_std, "L.Glutamine")

# Holdout eligibility, counted on all tree MAGs (incl. "other")
count_base <- read_tsv(count_path, show_col_types = FALSE) %>%
  dplyr::select(GCF, specI) %>% left_join(tax, by = "specI")
class_counts  <- count_base %>% count(gtdb_class, sort = TRUE)
valid_classes <- class_counts %>% filter(n >= MIN_CLASS_SIZE) %>% pull(gtdb_class)

# For the record: how many env-cohort genomes each holdout actually removes,
# and which classes would qualify if counted on mags_tree_env
env_counts <- traits %>% count(gtdb_class, name = "n_env")
class_table <- class_counts %>% rename(n_mags_tree = n) %>%
  left_join(env_counts, by = "gtdb_class") %>%
  mutate(n_env = replace_na(n_env, 0L),
         eligible_old_rule = n_mags_tree >= MIN_CLASS_SIZE,
         eligible_env_rule = n_env       >= MIN_CLASS_SIZE) %>%
  filter(eligible_old_rule | eligible_env_rule)
valid_classes_env <- class_table %>% filter(eligible_env_rule) %>% pull(gtdb_class)
stopifnot(all(valid_classes_env %in% valid_classes))

cat(sprintf("  %d genomes (%s), %d tips, btol = %d, %d workers\n",
            nrow(traits), TAG, length(tree$tip.label), BTOL_ENV, N_CORES))
cat(sprintf("  %d classes eligible as holdouts (>= %d MAGs in mags_tree)\n",
            length(valid_classes), MIN_CLASS_SIZE))
cat(sprintf("  %d of them also have >= %d genomes in mags_tree_env\n",
            length(valid_classes_env), MIN_CLASS_SIZE))
print(as.data.frame(class_table), row.names = FALSE)
write_tsv(class_table, file.path(OUT_TABLES, "r2_jackknife_holdout_classes.tsv"))

# ---------------------------------------------------------------------------
# Fit functions, diagnostics via fit_helpers
# ---------------------------------------------------------------------------
na_result <- function(resp, cls, reason, n = NA_integer_) {
  list(row = tibble(held_out = cls, response = resp, n = n, skipped = reason,
                    R2_total = NA_real_, R2_phylo = NA_real_,
                    logLik_full = NA_real_, logLik_int = NA_real_, logLik_glm0 = NA_real_,
                    alpha_full = NA_real_, alpha_int = NA_real_),
       diag = NULL)
}

# Same as fit_phyloglm_safe() (fit_helpers.R) but passes starting values;
# used only by the diagnostic multistart check.
fit_phyloglm_start <- function(formula, data, phy, btol, start.alpha = NULL, start.beta = NULL) {
  warned <- FALSE
  fit <- tryCatch(withCallingHandlers(
    phyloglm(formula, data = data, phy = phy, method = "logistic_MPLE", btol = btol,
             start.alpha = start.alpha, start.beta = start.beta),
    warning = function(w) {
      if (grepl("btol|boundary", conditionMessage(w))) warned <<- TRUE
      invokeRestart("muffleWarning")
    }), error = function(e) NULL)
  list(fit = fit, warned = warned)
}

fit_one_aa <- function(resp, df_full, phy_tree, env_levels, cls) {
  df <- df_full[, c(resp, "broadclass"), drop = FALSE] %>% drop_na()

  # For glutamine, restrict to 3-environment genomes
  df$broadclass <- factor(df$broadclass, levels = env_levels)
  df <- df %>% filter(!is.na(broadclass))
  contrasts(df$broadclass) <- contr.sum(length(env_levels))

  if (nrow(df) < 30 || length(unique(df[[resp]])) < 2)
    return(na_result(resp, cls, "n<30 or constant", nrow(df)))

  # Check for complete separation
  tab <- table(df[[resp]], df$broadclass)
  if (any(tab == 0))
    return(na_result(resp, cls, "empty resp x broadclass cell", nrow(df)))

  fit_tree <- drop.tip(phy_tree, setdiff(phy_tree$tip.label, rownames(df)))

  formula_full <- as.formula(paste0("`", resp, "` ~ broadclass"))
  formula_int  <- as.formula(paste0("`", resp, "` ~ 1"))

  r_full  <- fit_phyloglm_recorded(formula_full, df, fit_tree, btol = BTOL_ENV,
                                   label = resp, model = "env")
  r_int_p <- fit_phyloglm_recorded(formula_int,  df, fit_tree, btol = BTOL_ENV,
                                   label = resp, model = "intercept")
  fit_int_g <- tryCatch(glm(formula_int, data = df, family = binomial),
                        error = function(e) NULL)
  diag <- bind_rows(r_full$diag, r_int_p$diag) %>% mutate(held_out = cls, .before = 1)

  if (is.null(r_full$fit) || is.null(r_int_p$fit) || is.null(fit_int_g)) {
    out <- na_result(resp, cls, "fit failed", nrow(df)); out$diag <- diag
    return(out)
  }

  R2_total <- tryCatch(rr2::R2_lik(r_full$fit,  fit_int_g), error = function(e) NA_real_)
  R2_phylo <- tryCatch(rr2::R2_lik(r_int_p$fit, fit_int_g), error = function(e) NA_real_)

  row <- tibble(held_out = cls, response = resp, n = nrow(df), skipped = NA_character_,
                R2_total = R2_total, R2_phylo = R2_phylo,
                logLik_full = as.numeric(logLik(r_full$fit)),
                logLik_int  = as.numeric(logLik(r_int_p$fit)),
                logLik_glm0 = as.numeric(logLik(fit_int_g)),
                alpha_full  = r_full$fit$alpha, alpha_int = r_int_p$fit$alpha,
                penlogLik_full = r_full$fit$penlogLik, penlogLik_int = r_int_p$fit$penlogLik)

  # ---- DIAGNOSTIC ONLY (does not change any primary
  # output). Cross-started refits: full model from the intercept model's
  # (alpha, beta, env coefs = 0); intercept model from the full model's alpha.
  # Keeps whichever start reaches the higher MPLE objective (penlogLik) and
  # records the R2 that would result.
  if (MULTISTART_CHECK) {
    k <- length(env_levels) - 1
    f2 <- fit_phyloglm_start(formula_full, df, fit_tree, btol = BTOL_ENV,
                            start.alpha = r_int_p$fit$alpha,
                            start.beta = c(coef(r_int_p$fit), rep(0, k)))
    i2 <- fit_phyloglm_start(formula_int, df, fit_tree, btol = BTOL_ENV,
                            start.alpha = r_full$fit$alpha)
    best <- function(a, b) if (!is.null(b$fit) && isTRUE(b$fit$penlogLik > a$penlogLik + 1e-6)) b$fit else a
    bf <- best(r_full$fit, f2); bi <- best(r_int_p$fit, i2)
    row <- row %>% mutate(
      penlogLik_full_alt = .grab(f2$fit$penlogLik), logLik_full_alt = .grab(f2$fit$logLik),
      penlogLik_int_alt  = .grab(i2$fit$penlogLik), logLik_int_alt  = .grab(i2$fit$logLik),
      warned_alt = f2$warned | i2$warned,
      R2_total_best = tryCatch(rr2::R2_lik(bf, fit_int_g), error = function(e) NA_real_),
      R2_phylo_best = tryCatch(rr2::R2_lik(bi, fit_int_g), error = function(e) NA_real_))
  }
  list(row = row, diag = diag)
}

# ---------------------------------------------------------------------------
# Jackknife
# ---------------------------------------------------------------------------
n_jack <- length(valid_classes)
n_aa   <- length(responses_all)
R2_total_mat <- matrix(NA_real_, nrow = n_jack, ncol = n_aa,
                       dimnames = list(valid_classes, responses_all))
R2_phylo_mat <- R2_total_mat

rows  <- list()
diags <- list()
holdout_n <- list()
t0 <- Sys.time()

for (i in seq_along(valid_classes)) {
  cls <- valid_classes[i]
  train_gcfs <- rownames(traits)[is.na(traits$gtdb_class) | traits$gtdb_class != cls]
  train_df   <- traits[train_gcfs, , drop = FALSE]
  train_tree <- drop.tip(tree, setdiff(tree$tip.label, train_gcfs))
  holdout_n[[cls]] <- tibble(held_out = cls, n_removed_env = nrow(traits) - length(train_gcfs),
                             n_train = length(train_gcfs))
  cat(sprintf("\n[%d/%d] Holding out class: %s (%d env-cohort genomes removed)  %.1f min\n",
              i, n_jack, cls, nrow(traits) - length(train_gcfs),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  results <- mclapply(responses_all, function(resp) {
    env_levels <- if (resp == "L.Glutamine") c("animal", "aquatic", "soil")
                  else c("animal", "aquatic", "soil", "plant")
    tryCatch(fit_one_aa(resp, train_df, train_tree, env_levels, cls),
             error = function(e) na_result(resp, cls, paste("ERROR:", conditionMessage(e))))
  }, mc.cores = N_CORES)
  names(results) <- responses_all

  for (resp in responses_all) {
    r <- results[[resp]]
    if (!is.list(r) || is.null(r$row)) r <- na_result(resp, cls, "worker failed")
    R2_total_mat[cls, resp] <- r$row$R2_total
    R2_phylo_mat[cls, resp] <- r$row$R2_phylo
    rows[[paste(cls, resp)]]  <- r$row
    diags[[paste(cls, resp)]] <- r$diag
    cat(sprintf("  %-16s R2_total=%6.3f  R2_phylo=%6.3f%s\n", resp,
                r$row$R2_total, r$row$R2_phylo,
                ifelse(is.na(r$row$skipped), "", paste0("  [", r$row$skipped, "]"))))
  }
}

R2_env_mat <- R2_total_mat - R2_phylo_mat
rep_df  <- bind_rows(rows) %>% mutate(R2_env = R2_total - R2_phylo)
diag_df <- bind_rows(diags)
holdout_df <- bind_rows(holdout_n)

# ---------------------------------------------------------------------------
# Jackknife SE and 95% CI
# ---------------------------------------------------------------------------
jackknife_ci <- function(mat) {
  n <- nrow(mat)
  apply(mat, 2, function(x) {
    x   <- x[!is.na(x)]
    n_i <- length(x)
    if (n_i < 3) return(c(mean = NA, se = NA, lo = NA, hi = NA))
    mu  <- mean(x)
    se  <- sqrt((n_i - 1) / n_i * sum((x - mu)^2))
    t_crit <- qt(0.975, df = n_i - 1)
    c(mean = mu, se = se, lo = mu - t_crit * se, hi = mu + t_crit * se)
  }) %>% t() %>% as.data.frame() %>% rownames_to_column("AminoAcid")
}

ci_all <- bind_rows(
  jackknife_ci(R2_total_mat) %>% mutate(component = "R2_total"),
  jackknife_ci(R2_phylo_mat) %>% mutate(component = "R2_phylo"),
  jackknife_ci(R2_env_mat)   %>% mutate(component = "R2_env")
)

# Number of non-NA replicates per amino acid (= n in the SE formula; df = n-1)
n_reps <- tibble(AminoAcid = responses_all,
                 n_jack_total = colSums(!is.na(R2_total_mat)),
                 n_jack_env   = colSums(!is.na(R2_env_mat)))

cat("\n=== Jackknife CI summary ===\n")
print(ci_all %>% mutate(across(where(is.numeric), ~ round(., 3))) %>%
        arrange(component, AminoAcid), row.names = FALSE)
cat("\nNon-NA jackknife replicates per amino acid:\n")
print(as.data.frame(n_reps), row.names = FALSE)

# Sensitivity: the same CI using only classes eligible under the env-cohort count
ci_env_rule <- bind_rows(
  jackknife_ci(R2_total_mat[valid_classes_env, , drop = FALSE]) %>% mutate(component = "R2_total"),
  jackknife_ci(R2_phylo_mat[valid_classes_env, , drop = FALSE]) %>% mutate(component = "R2_phylo"),
  jackknife_ci(R2_env_mat[valid_classes_env, , drop = FALSE])   %>% mutate(component = "R2_env")
) %>% mutate(class_rule = sprintf(">=%d in mags_tree_env (%d classes)", MIN_CLASS_SIZE,
                                  length(valid_classes_env)))

# ---------------------------------------------------------------------------
# Negative partial R2 = failed optimisation
# ---------------------------------------------------------------------------
neg <- rep_df %>% filter(!is.na(R2_env), R2_env < 0)
if (nrow(neg)) {
  cat("\nWARNING: negative R2_env replicates (logLik_full < logLik_int => optimisation failure):\n")
  print(as.data.frame(neg %>% dplyr::select(held_out, response, n, R2_total, R2_phylo, R2_env,
                                            logLik_full, logLik_int, alpha_full, alpha_int)),
        row.names = FALSE)
} else cat("\nNo negative R2_env replicates.\n")

# ---------------------------------------------------------------------------
# DIAGNOSTIC: multi-start check (primary outputs above are
# unchanged). Also applied to the full-data fits, whose
# R2 values are the Table S2 / Figure 3 point estimates (computed in 03).
# ---------------------------------------------------------------------------
ci_best <- NULL; ms_full <- NULL
if (MULTISTART_CHECK) {
  ms_full <- bind_rows(mclapply(responses_all, function(resp) {
    env_levels <- if (resp == "L.Glutamine") c("animal", "aquatic", "soil")
                  else c("animal", "aquatic", "soil", "plant")
    fit_one_aa(resp, traits, tree, env_levels, "(none: full data)")$row
  }, mc.cores = N_CORES))
  ms_all <- bind_rows(rep_df, ms_full) %>%
    mutate(gain_full = pmax(penlogLik_full_alt - penlogLik_full, 0, na.rm = TRUE),
           gain_int  = pmax(penlogLik_int_alt  - penlogLik_int,  0, na.rm = TRUE),
           R2_env_best = R2_total_best - R2_phylo_best)
  write_tsv(ms_all, file.path(OUT_MODELS, "r2_jackknife_multistart_check.tsv"))

  cat("\n=== Multistart check (diagnostic) ===\n")
  cat(sprintf("  jackknife fits where an alternative start raised penlogLik by > 0.01: full %d, intercept %d (of %d)\n",
              sum(ms_all$gain_full > 0.01 & ms_all$held_out != "(none: full data)", na.rm = TRUE),
              sum(ms_all$gain_int  > 0.01 & ms_all$held_out != "(none: full data)", na.rm = TRUE),
              sum(!is.na(rep_df$R2_total))))
  cat(sprintf("  ... by > 1 log-lik unit: full %d, intercept %d\n",
              sum(ms_all$gain_full > 1 & ms_all$held_out != "(none: full data)", na.rm = TRUE),
              sum(ms_all$gain_int  > 1 & ms_all$held_out != "(none: full data)", na.rm = TRUE)))
  big <- ms_all %>% filter(gain_full > 0.01 | gain_int > 0.01) %>%
    dplyr::select(held_out, response, gain_full, gain_int, R2_env, R2_env_best) %>%
    arrange(desc(pmax(gain_full, gain_int)))
  if (nrow(big)) print(as.data.frame(big %>% mutate(across(where(is.numeric), ~ round(., 4)))),
                       row.names = FALSE)
  cat("  full-data fits:\n")
  print(as.data.frame(ms_full %>% transmute(response, R2_total = round(R2_total, 4),
                                            R2_phylo = round(R2_phylo, 4),
                                            R2_total_best = round(R2_total_best, 4),
                                            R2_phylo_best = round(R2_phylo_best, 4))), row.names = FALSE)
  cat(sprintf("  negative R2_env after best-of-starts: %d\n",
              sum(ms_all$R2_env_best < 0, na.rm = TRUE)))

  mk <- function(col) {
    m <- R2_total_mat; m[] <- NA_real_
    for (k in seq_len(nrow(rep_df))) m[rep_df$held_out[k], rep_df$response[k]] <- rep_df[[col]][k]
    m
  }
  Rt_b <- mk("R2_total_best"); Rp_b <- mk("R2_phylo_best")
  ci_best <- bind_rows(
    jackknife_ci(Rt_b) %>% mutate(component = "R2_total"),
    jackknife_ci(Rp_b) %>% mutate(component = "R2_phylo"),
    jackknife_ci(Rt_b - Rp_b) %>% mutate(component = "R2_env")) %>%
    mutate(fits = "best of default and cross-started (diagnostic)")
  write_tsv(ci_best, file.path(OUT_MODELS, "r2_jackknife_ci_multistart.tsv"))
}

# ---------------------------------------------------------------------------
# Save -- same objects, threshold-aware paths
# ---------------------------------------------------------------------------
saveRDS(
  list(
    R2_total_mat      = R2_total_mat,
    R2_phylo_mat      = R2_phylo_mat,
    R2_env_mat        = R2_env_mat,
    ci_summary        = ci_all,
    valid_classes     = valid_classes,
    # additions
    n_replicates      = n_reps,
    valid_classes_env = valid_classes_env,
    ci_summary_env_rule = ci_env_rule,
    holdout_sizes     = holdout_df,
    replicates        = rep_df,
    ci_summary_multistart = ci_best,     # diagnostic only
    fulldata_multistart   = ms_full      # diagnostic only
  ),
  file.path(OUT_MODELS, "r2_jackknife_estimates.rds")
)
write_tsv(ci_all,      file.path(OUT_MODELS, "r2_jackknife_ci.tsv"))   # read by 03 (Fig 3d)
write_tsv(ci_env_rule, file.path(OUT_MODELS, "r2_jackknife_ci_env_class_rule.tsv"))
write_tsv(rep_df,      file.path(OUT_MODELS, "r2_jackknife_replicates.tsv"))

# Fits are NOT stored (480+ phyloglm objects, ~150 MB). Per-fit logLik/alpha are in `replicates`, from which R2_lik can be
# recomputed exactly; diagnostics are stored in full.
save_model_bundle(
  models      = list(replicates = rep_df, holdout_sizes = holdout_df),
  diagnostics = diag_df,
  out_dir     = OUT_MODELS,
  name        = "r2_jackknife",
  inputs      = c(cohort_path, tree_path, count_path, tax_path,
                  "../cohorts/full_tree_height.txt"),
  notes       = paste("Delete-one-GTDB-class jackknife; classes >=", MIN_CLASS_SIZE,
                      "MAGs in mags_tree; phyloglm logistic_MPLE btol =", BTOL_ENV,
                      "env + intercept, glm intercept. Fit objects not stored.")
)

# ---------------------------------------------------------------------------
# Table S2. Full-data R2 from 03 (r2_fulldata.tsv) with jackknife SE in brackets.
# ---------------------------------------------------------------------------
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)
if (file.exists(r2full_path)) {
  r2full <- read_tsv(r2full_path, show_col_types = FALSE)
  se_w <- ci_all %>% filter(component %in% c("R2_total", "R2_env")) %>%
    dplyr::select(AminoAcid, component, se) %>%
    pivot_wider(names_from = component, values_from = se, names_prefix = "se_")
  s2b_full <- r2full %>% left_join(se_w, by = "AminoAcid") %>%
    left_join(n_reps, by = "AminoAcid") %>%
    mutate(AminoAcid = factor(AminoAcid, levels = responses_ordered)) %>%
    arrange(AminoAcid)
  s2b <- s2b_full %>%
    transmute(`Amino acid`           = sub("^L\\.", "L-", as.character(AminoAcid)),
              `R2_total (SE)`        = paste0(R2_total, " (", round(se_R2_total, 3), ")"),
              R2_phylo               = R2_phylo,
              `R2_env unique (SE)`   = paste0(R2_env_unique, " (", round(se_R2_env, 3), ")"),
              `R2_env % of total`    = R2_env_pct_of_total)
  write_tsv(s2b, file.path(OUT_TABLES, "table_s2b_r2_partitioning.tsv"))
  # extended version with the 95% t-intervals and replicate counts
  ci_w <- ci_all %>% dplyr::select(AminoAcid, component, mean, se, lo, hi) %>%
    pivot_wider(names_from = component, values_from = c(mean, se, lo, hi))
  write_tsv(r2full %>% left_join(ci_w, by = "AminoAcid") %>% left_join(n_reps, by = "AminoAcid") %>%
              mutate(AminoAcid = factor(AminoAcid, levels = responses_ordered)) %>% arrange(AminoAcid),
            file.path(OUT_TABLES, "table_s2b_r2_partitioning_with_ci.tsv"))
  cat("\nTable S2b:\n"); print(as.data.frame(s2b), row.names = FALSE)
} else cat("\nr2_fulldata.tsv not found (run 03 first) -- Table S2b not written.\n")

# ---------------------------------------------------------------------------
# Supplementary Figure S7
# ---------------------------------------------------------------------------
# Order: global MAG auxotrophy frequency over all MAGs (metagenome == YES)
# in FINAL_high_qual_auxos_and_env.tsv == cohort `mags` at this threshold.
aa_order <- read_tsv(mags_path, show_col_types = FALSE) %>%
  summarise(across(starts_with("L."), ~ mean(. == 0, na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "aa", values_to = "freq") %>%
  arrange(freq) %>% pull(aa)
clean_aa <- function(x) sub("^L\\.", "", x)
tidy_mat <- function(mat, component) {
  as.data.frame(mat) %>% rownames_to_column("held_out_class") %>%
    pivot_longer(-held_out_class, names_to = "aa", values_to = "value") %>%
    mutate(component = component)
}
jack_long <- bind_rows(tidy_mat(R2_total_mat, "R2_total"), tidy_mat(R2_env_mat, "R2_env")) %>%
  mutate(aa = factor(aa, levels = aa_order),
         aa_label = factor(clean_aa(as.character(aa)), levels = clean_aa(aa_order)),
         component = factor(component, levels = c("R2_total", "R2_env"),
                            labels = c("R2[total]", "R2[env]")))
ref_ticks <- ci_all %>% filter(component %in% c("R2_total", "R2_env")) %>%
  mutate(aa = factor(AminoAcid, levels = aa_order),
         aa_label = factor(clean_aa(as.character(AminoAcid)), levels = clean_aa(aa_order)),
         component = factor(component, levels = c("R2_total", "R2_env"),
                            labels = c("R2[total]", "R2[env]")))
set.seed(1)   # jitter only
p_jack <- ggplot(jack_long, aes(x = aa_label, y = value)) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.6, colour = "#2E4D6F") +
  geom_crossbar(data = ref_ticks, aes(y = mean, ymin = mean, ymax = mean),
                width = 0.6, colour = "black", linewidth = 0.7) +
  facet_wrap(~ component, ncol = 1, scales = "free_y", labeller = label_parsed) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold")) +
  labs(x = "Amino acid (ordered by auxotrophy frequency, rarest left)",
       title = "Jackknife sensitivity: per-replicate R2 estimates",
       subtitle = "Points = held-out GTDB class; tick = jackknife mean")
suppressWarnings(
  ggsave(file.path(OUT_FIGS, "supp_r2_jackknife_sensitivity.pdf"), plot = p_jack,
         device = if (capabilities("cairo")) cairo_pdf else "pdf", width = 12, height = 7))

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
cat(sprintf("\nJackknife replicates: %d classes (counted on mags_tree); %d (env-cohort rule)\n",
            n_jack, length(valid_classes_env)))
cat(sprintf("NAs in R2_total: %d / %d\n", sum(is.na(R2_total_mat)), length(R2_total_mat)))
mm <- ci_all %>% group_by(component) %>% summarise(mean_of_means = mean(mean, na.rm = TRUE))
print(as.data.frame(mm), row.names = FALSE)
cat(sprintf("Elapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

report_convergence(diag_df)
