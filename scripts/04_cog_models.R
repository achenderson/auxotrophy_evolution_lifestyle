# 04_cog_models.R
#
# Figure 4a / Table S3  univariate COG models (one COG category -> one auxotrophy)
# Figure 4b / Table S4  joint COG + environment models, and the AIC comparison
#
# COHORTS (read from cohorts/)
#   Fig 4a / S3   mags_tree       tree_mags_tree.nwk       btol = 40
#   Fig 4b / S4   mags_tree_env   tree_mags_tree_env.nwk   btol = 30
#
# NOTES
#   1. Environment is sum-to-zero coded, as in Figure 3. Model fit and AIC do
#      not depend on the coding.
#   2. Every dAIC in Table S4, and the difference between them, is computed on
#      one data set: the four joint-model fits and the intercept-only fit of an
#      amino acid share the same genomes and the same tree.
#   3. COG predictors are read from COG_Z_PATH (written by script 01).
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript 04_cog_models.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(rr2)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS, COG_Z_PATH

BTOL_UNI   <- 40
BTOL_JOINT <- 30

# (order kept: it only affects row order; BH is order-invariant)
RESPONSES <- c(
  "L.Lysine", "L.Isoleucine", "L.Arginine", "L.Serine",
  "L.Methionine", "L.Tryptophan", "L.Phenylalanine",
  "L.Tyrosine", "L.Cysteine", "L.Leucine",
  "L.Histidine", "L.Proline", "L.Asparagine",
  "L.Valine", "L.Threonine", "L.Glutamine"
)
RESPONSES_ORDERED <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

COG_REF <- tibble(
  Predictor = c("cog_J", "cog_K", "cog_L", "cog_D", "cog_V", "cog_T", "cog_M", "cog_N",
                "cog_U", "cog_O", "cog_C", "cog_G", "cog_E", "cog_F", "cog_H", "cog_I",
                "cog_P", "cog_Q"),
  Full_Name = c("Translation", "Transcription", "Replication/Repair", "Cell Cycle",
                "Defense", "Signal Transduction", "Cell Wall", "Motility",
                "Intracellular Traffic", "Posttrans. Mod", "Energy Production",
                "Carbohydrate Transport", "Amino Acid Transport", "Nucleotide Transport",
                "Coenzyme Transport", "Lipid Transport", "Inorganic Ion Transport",
                "Secondary Metabolites"),
  Broad_Class = c(rep("Information Storage", 3),
                  rep("Cellular Processes", 7),
                  rep("Metabolism", 8))
)

AUXO_COLORS <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711"
)

# ---------------------------------------------------------------------------
# Data: cohort + shared COG predictors (CLR, z-scaled once on c85 mags_tree)
# ---------------------------------------------------------------------------
cog_z <- read_tsv(COG_Z_PATH, show_col_types = FALSE)
COG_ALL <- grep("^cog_", names(cog_z), value = TRUE)
stopifnot(length(COG_ALL) == 18, setequal(COG_ALL, COG_REF$Predictor))

# cog_clr_z.tsv is keyed by `genome` (the accession without the GB_/RS_ prefix);
# the cohort carries both GCF and genome, so the join is on `genome` and the
# row names / tree tips are GCF.
load_cohort <- function(cohort_name, tree_name) {
  co_path   <- file.path(COHORT_DIR, paste0(cohort_name, ".tsv"))
  tree_path <- file.path(COHORT_DIR, tree_name)
  co <- read_tsv(co_path, show_col_types = FALSE)

  missing <- setdiff(co$genome, cog_z$genome)
  if (length(missing) > 0)
    stop(sprintf("%d of %d %s genomes have no COG predictors (e.g. %s). Do not proceed.",
                 length(missing), nrow(co), cohort_name,
                 paste(head(missing, 3), collapse = ", ")))

  d <- co %>% left_join(cog_z, by = "genome")
  stopifnot(nrow(d) == nrow(co), !anyNA(d[, COG_ALL]))

  tree <- rescale_tree_as_submitted(read.tree(tree_path))   # see paths.R
  d <- d %>% column_to_rownames("GCF")
  stopifnot(setequal(rownames(d), tree$tip.label))
  d <- d[tree$tip.label, , drop = FALSE]

  cat(sprintf("  %-14s %5d genomes, all with COG predictors; %d tips\n",
              cohort_name, nrow(d), length(tree$tip.label)))
  list(d = d, tree = tree, inputs = c(co_path, tree_path, COG_Z_PATH))
}

# ---------------------------------------------------------------------------
# RESTART DIAGNOSTIC (does not change any reported number)
# ---------------------------------------------------------------------------
# phyloglm(logistic_MPLE) can stop at a local optimum. For each model we refit
# once, starting from a nested smaller model's solution (its coefficients, zeros
# for the extra terms, and its alpha), and record whether that finds a better
# optimum. The default fits remain the results.
restart_from <- function(default_fit, nested_fit, formula, data, phy, btol) {
  if (is.null(default_fit) || is.null(nested_fit)) return(NULL)
  b0 <- setNames(rep(0, length(coef(default_fit))), names(coef(default_fit)))
  shared <- intersect(names(coef(nested_fit)), names(b0))
  b0[shared] <- coef(nested_fit)[shared]
  tryCatch(suppressWarnings(
    phyloglm(formula, data = data, phy = phy, method = "logistic_MPLE", btol = btol,
             start.beta = unname(b0), start.alpha = nested_fit$alpha)),
    error = function(e) NULL)
}
restart_row <- function(label, model, restart_from_name, default_fit, restart_fit) {
  if (is.null(default_fit) || is.null(restart_fit))
    return(tibble(label = label, model = model, restart_from = restart_from_name,
                  restart_ok = FALSE))
  cd <- coef(default_fit); cr <- coef(restart_fit)[names(cd)]
  nonint <- names(cd) != "(Intercept)"
  tibble(
    label = label, model = model, restart_from = restart_from_name, restart_ok = TRUE,
    logLik_default    = as.numeric(default_fit$logLik),
    logLik_restart    = as.numeric(restart_fit$logLik),
    logLik_diff       = as.numeric(restart_fit$logLik - default_fit$logLik),
    penlogLik_default = as.numeric(default_fit$penlogLik),
    penlogLik_restart = as.numeric(restart_fit$penlogLik),
    penlogLik_diff    = as.numeric(restart_fit$penlogLik - default_fit$penlogLik),
    AIC_default       = default_fit$aic,
    AIC_restart       = restart_fit$aic,
    alpha_default     = default_fit$alpha,
    alpha_restart     = restart_fit$alpha,
    n_sign_changes    = sum(sign(cd[nonint]) != sign(cr[nonint])),
    max_abs_coef_diff = max(abs(cd - cr))
  )
}

# AUXO_04_JOINT_ONLY=1 re-runs only Fig 4b / Table S4 and reuses the saved
# univariate outputs (when only the joint models need refitting).
JOINT_ONLY <- Sys.getenv("AUXO_04_JOINT_ONLY") == "1"
if (JOINT_ONLY) {
  cat("=== Fig 4a / Table S3: SKIPPED (AUXO_04_JOINT_ONLY=1); reusing saved outputs ===\n")
  uni_diag    <- read_tsv(file.path(OUT_MODELS, "cog_univariate_diagnostics.tsv"), show_col_types = FALSE)
  uni_restart <- read_tsv(file.path(OUT_MODELS, "cog_univariate_restart_diagnostic.tsv"), show_col_types = FALSE)
} else {
# ===========================================================================
# FIGURE 4a / TABLE S3 -- univariate COG models
# ===========================================================================
cat("=== Fig 4a / Table S3: univariate COG models (mags_tree, btol = 40) ===\n")
uni <- load_cohort("mags_tree", "tree_mags_tree.nwk")

uni_rows    <- list()
uni_models  <- list()
uni_diag    <- list()
uni_restart <- list()

for (response in RESPONSES) {
  cat(response, "")
  # intercept-only fit: starting point for the restart diagnostic only
  uni_int <- fit_phyloglm_safe(as.formula(paste(response, "~ 1"), env = globalenv()),
                               uni$d[, response, drop = FALSE], uni$tree,
                               btol = BTOL_UNI)$fit
  for (pred in COG_ALL) {          # all 18 COGs: 05 did not drop E or J here
    df <- uni$d[, c(response, pred), drop = FALSE]
    df <- na.omit(df)
    if (length(unique(df[[response]])) < 2) next
    if (sd(df[[pred]]) == 0) next

    f <- as.formula(paste(response, "~", pred), env = globalenv())
    r <- fit_phyloglm_recorded(f, df, uni$tree, btol = BTOL_UNI,
                               label = response, model = pred)
    key <- paste(response, pred)
    uni_models[[key]] <- r$fit
    uni_diag[[key]]   <- r$diag
    uni_restart[[key]] <- restart_row(response, pred, "intercept_only", r$fit,
                                      restart_from(r$fit, uni_int, f, df, uni$tree, BTOL_UNI))
    if (is.null(r$fit)) next

    sm <- summary(r$fit)$coefficients
    uni_rows[[key]] <- tibble(
      Response    = response,
      Predictor   = pred,
      LogOdds     = sm[2, "Estimate"] * -1,     # sign flipped so + = more auxotrophy
      StdError    = sm[2, "StdErr"],
      Z           = sm[2, "z.value"],
      P           = sm[2, "p.value"],
      OddsRatio   = exp(sm[2, "Estimate"]),     # NOT flipped (kept)
      BtolReached = r$diag$warned
    )
  }
}
cat("\n")

uni_diag <- bind_rows(uni_diag)
uni_restart <- bind_rows(uni_restart)
write_tsv(uni_restart, file.path(OUT_MODELS, "cog_univariate_restart_diagnostic.tsv"))

univariate_df <- bind_rows(uni_rows) %>%
  mutate(P_adj = p.adjust(P, method = "BH")) %>%              # , across all 288
  left_join(COG_REF, by = "Predictor") %>%
  mutate(Response  = factor(Response, levels = RESPONSES_ORDERED),
         Full_Name = factor(Full_Name, levels = unique(COG_REF$Full_Name))) %>%
  left_join(uni_diag %>% dplyr::select(Response = label, Predictor = model, n,
                                       eta_frac_of_btol, prob_margin, alpha,
                                       alphaWarn, verdict) %>%
              mutate(Response = factor(Response, levels = RESPONSES_ORDERED)),
            by = c("Response", "Predictor"))

saveRDS(univariate_df, file.path(OUT_MODELS, "univariate_cog_results.rds"))

# Table S3, plus the
# convergence verdict (the bare warning flag is kept alongside for continuity).
sig_stars <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                                   p < 0.05 ~ "*", TRUE ~ "")
s3 <- univariate_df %>%
  arrange(factor(as.character(Response), levels = RESPONSES),
          match(Predictor, COG_ALL)) %>%
  transmute(
    `Amino acid`            = str_remove(as.character(Response), "^L\\."),
    `COG category`          = Full_Name,
    `COG class`             = Broad_Class,
    `Log-odds (per 1 SD)`   = round(LogOdds, 3),
    `Std. error`            = round(StdError, 3),
    `Z value`               = round(Z, 3),
    `P value`               = signif(P, 3),
    `P adj (BH)`            = signif(P_adj, 3),
    `Sig`                   = sig_stars(P_adj),
    `Convergence warning`   = ifelse(BtolReached, "btol limit reached", ""),
    `Convergence verdict`   = verdict,
    `n`                     = n
  )
write_tsv(s3, file.path(OUT_TABLES, "table_s3_univariate_cog.tsv"))

save_model_bundle(
  models = uni_models, diagnostics = uni_diag, out_dir = OUT_MODELS,
  name = "cog_univariate", inputs = uni$inputs,
  notes = paste("Univariate phyloglm, logistic_MPLE, btol =", BTOL_UNI,
                "; one COG (CLR, z-scaled on c85 mags_tree) per model; cohort mags_tree;",
                "tree rescaled by the FULL bac120 height (rescale_tree_as_submitted).")
)

cat(sprintf("  univariate fits: %d; significant after BH: %d\n",
            nrow(univariate_df), sum(univariate_df$P_adj < 0.05)))

# --- Fig 4a: heatmap (figures/figure4.Rmd panel_a) and bar chart ---
heatmap_df <- univariate_df %>%
  mutate(non_sig_label = ifelse(P_adj >= 0.05, "X", ""))
lim <- max(abs(heatmap_df$LogOdds), na.rm = TRUE)
p4a <- ggplot(heatmap_df, aes(x = Response, y = Full_Name)) +
  geom_tile(aes(fill = LogOdds), color = "white", linewidth = 0.1) +
  geom_text(aes(label = non_sig_label), color = "grey30", size = 3, alpha = 0.6) +
  scale_fill_gradient2(low = "#2E4D6F", mid = "white", high = "#B3573B",
                       midpoint = 0, name = "Log-Odds", limits = c(-lim, lim),
                       breaks = c(-lim, 0, lim), labels = function(x) round(x, 1)) +
  facet_grid(Broad_Class ~ ., scales = "free_y", space = "free_y") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 9),
        axis.text.y = element_text(size = 9),
        strip.text.y = element_text(angle = 0, face = "bold", size = 10),
        panel.grid = element_blank()) +
  labs(title = sprintf("Genomic predictors of auxotrophy (%s, n = %d)", TAG, nrow(uni$d)),
       x = "Amino Acid", y = "COG Functional Category")
ggsave(file.path(OUT_FIGS, "fig4a_cog_heatmap.pdf"), p4a, width = 10, height = 8)

p4a_bars <- ggplot(univariate_df,
                   aes(x = Response, y = LogOdds, fill = Response, alpha = P_adj < 0.05)) +
  geom_errorbar(aes(ymin = LogOdds - StdError, ymax = LogOdds + StdError),
                width = 0.3, alpha = 0.5, color = "black", linewidth = 0.4) +
  geom_col(width = 0.7, color = "white", linewidth = 0.1) +
  geom_text(data = filter(univariate_df, verdict != "interior"),
            aes(label = "*", vjust = ifelse(LogOdds >= 0, -0.5, 1.5)),
            size = 6, color = "black", alpha = 1, inherit.aes = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
  facet_wrap(~Full_Name, scales = "fixed") +
  scale_fill_manual(values = AUXO_COLORS) +
  scale_alpha_manual(values = c("FALSE" = 0.2, "TRUE" = 1), guide = "none") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.text = element_text(face = "bold"), legend.position = "none") +
  labs(title = "Significant COG Effects Across Auxotrophies",
       subtitle = "Bars = log-odds +/- 1 SE. Faded = n.s. (BH). * = verdict not interior.",
       x = "Amino Acid", y = "Log-odds (Effect Size)")
ggsave(file.path(OUT_FIGS, "fig4a_cog_bars.pdf"), p4a_bars, width = 12, height = 12)

}  # end univariate section (skipped when JOINT_ONLY)

# ===========================================================================
# FIGURE 4b / TABLE S4 -- joint COG + environment models
# ===========================================================================
cat("\n=== Fig 4b / Table S4: joint models (mags_tree_env, btol = 30) ===\n")
jnt <- load_cohort("mags_tree_env", "tree_mags_tree_env.nwk")
cat("  broadclass levels:", paste(sort(unique(jnt$d$broadclass)), collapse = ", "),
    "(sum-to-zero contrasts, as in Figure 3)\n")

# cog_E and cog_J excluded from the joint models
COG_JOINT <- setdiff(COG_ALL, c("cog_E", "cog_J"))
stopifnot(length(COG_JOINT) == 16)
BROAD <- "broadclass"

importance_results <- list()
all_model_objects  <- list()
joint_diag         <- list()
s4_rows            <- list()
joint_restart      <- list()
s4_restart_rows    <- list()

safe_r2 <- function(...) tryCatch(R2_lik(...), error = function(e) NA_real_)
aic_or_na <- function(fit) if (is.null(fit)) NA_real_ else AIC(fit)

for (response in RESPONSES) {
  cat(response, "")
  df <- jnt$d[, c(response, BROAD, COG_JOINT), drop = FALSE]
  df <- na.omit(df)
  if (length(unique(df[[response]])) < 2) next
  # Glutamine without plant, as in Figure 3: plant
  # has no glutamine auxotrophs, and that separation makes AIC computed at the
  # penalised estimates unreliable.
  if (response == "L.Glutamine") df <- df[df[[BROAD]] != "plant", , drop = FALSE]
  # Sum-to-zero coding, as in Figure 3. Environment coefficients are
  # deviations from the mean of the four environments.
  df[[BROAD]] <- factor(df[[BROAD]], levels = intersect(c("animal", "aquatic", "soil", "plant"),
                                                        unique(df[[BROAD]])))
  contrasts(df[[BROAD]]) <- contr.sum(nlevels(df[[BROAD]]))
  curr_tree <- keep.tip(jnt$tree, rownames(df))

  full_vars     <- c(BROAD, COG_JOINT)
  form_full     <- as.formula(paste(response, "~", paste(full_vars, collapse = " + ")), env = globalenv())
  form_no_cogs  <- as.formula(paste(response, "~", BROAD), env = globalenv())
  form_no_broad <- as.formula(paste(response, "~", paste(COG_JOINT, collapse = " + ")), env = globalenv())
  form_null     <- as.formula(paste(response, "~ 1"), env = globalenv())

  full_res <- fit_phyloglm_recorded(form_full, df, curr_tree, btol = BTOL_JOINT,
                                    label = response, model = "full")
  joint_diag[[paste(response, "full")]] <- full_res$diag
  if (is.null(full_res$fit)) next

  no_cogs_res  <- fit_phyloglm_recorded(form_no_cogs,  df, curr_tree, btol = BTOL_JOINT,
                                        label = response, model = "no_cogs")
  no_broad_res <- fit_phyloglm_recorded(form_no_broad, df, curr_tree, btol = BTOL_JOINT,
                                        label = response, model = "no_broad")
  null_res     <- fit_phyloglm_recorded(form_null,     df, curr_tree, btol = BTOL_JOINT,
                                        label = response, model = "null")
  # NESTED STARTS. The 20-parameter full model sometimes ended
  # BELOW a model nested inside it (env-given-COGs dAIC down to -20.8, which is
  # impossible when both are maximised). Starting the full model from each
  # nested solution (extra terms = 0) can only reach an equal or better
  # optimum, so keep whichever penalised likelihood is highest. Same model and
  # estimator; only the optimiser's starting point changes.
  if (MULTISTART) {
    for (nested in list(no_broad_res$fit, no_cogs_res$fit)) {
      rs <- restart_from(full_res$fit, nested, form_full, df, curr_tree, BTOL_JOINT)
      if (!is.null(rs) && .objective(rs) > .objective(full_res$fit) + 1e-6) {
        full_res$fit <- rs
        full_res$diag$start_used <- "nested"
        full_res$diag$logLik <- as.numeric(rs$logLik)
        full_res$diag$AIC    <- as.numeric(rs$aic)
        full_res$diag$alpha  <- as.numeric(rs$alpha)
      }
    }
  }
  joint_diag[[paste(response, "full")]]     <- full_res$diag
  joint_diag[[paste(response, "no_cogs")]]  <- no_cogs_res$diag
  joint_diag[[paste(response, "no_broad")]] <- no_broad_res$diag
  joint_diag[[paste(response, "null")]]     <- null_res$diag

  fit_glm  <- suppressWarnings(glm(form_full, data = df, family = binomial))
  null_glm <- suppressWarnings(glm(form_null, data = df, family = binomial))

  all_model_objects[[response]] <- list(
    full = full_res$fit, no_cogs = no_cogs_res$fit, no_broad = no_broad_res$fit,
    null = null_res$fit, glm_only = fit_glm, glm_null = null_glm
  )

  full_loglik <- as.numeric(logLik(full_res$fit))
  warned_any  <- function(...) any(vapply(list(...), function(x) isTRUE(x$diag$warned), logical(1)))

  # --- pooled COGs (full vs no-COG) ---
  importance_results[[paste(response, "POOLED_COGS")]] <- tibble(
    Response = response, Predictor = "ALL_COGS_POOLED",
    PartialR2 = safe_r2(full_res$fit, no_cogs_res$fit),
    DeltaAIC  = AIC(no_cogs_res$fit) - AIC(full_res$fit),
    LRT_P     = pchisq(2 * (full_loglik - as.numeric(logLik(no_cogs_res$fit))),
                       df = length(COG_JOINT), lower.tail = FALSE),
    BtolReached = warned_any(full_res, no_cogs_res)
  )
  # --- broadclass unique (full vs no-broadclass) ---
  importance_results[[paste(response, "BROADCLASS_POOLED")]] <- tibble(
    Response = response, Predictor = "BROADCLASS_ONLY",
    PartialR2 = safe_r2(full_res$fit, no_broad_res$fit),
    DeltaAIC  = AIC(no_broad_res$fit) - AIC(full_res$fit),
    LRT_P     = pchisq(2 * (full_loglik - as.numeric(logLik(no_broad_res$fit))),
                       df = length(coef(full_res$fit)) - length(coef(no_broad_res$fit)),
                       lower.tail = FALSE),
    BtolReached = warned_any(full_res, no_broad_res)
  )
  # --- phylogeny: R2_lik only ---
  r2p <- safe_r2(full_res$fit, null_res$fit)
  r2g <- safe_r2(fit_glm, null_glm)
  importance_results[[paste(response, "PHYLO_EFFECT")]] <- tibble(
    Response = response, Predictor = "PHYLOGENY_SIGNAL",
    R2_phyloglm = r2p, R2_glm = r2g, DeltaR2 = r2p - r2g,
    DeltaAIC = NA_real_, LRT_P = NA_real_,
    BtolReached = isTRUE(full_res$diag$warned)
  )

  # --- Table S4 (rebuilt): every Delta-AIC on THIS df and THIS tree ---
  a_full <- AIC(full_res$fit); a_nc <- aic_or_na(no_cogs_res$fit)
  a_nb   <- aic_or_na(no_broad_res$fit); a_null <- aic_or_na(null_res$fit)
  verd <- c(full_res$diag$verdict, no_cogs_res$diag$verdict,
            no_broad_res$diag$verdict, null_res$diag$verdict)
  s4_rows[[response]] <- tibble(
    Response               = response,
    n                      = nrow(df),
    n_auxotrophic          = sum(df[[response]] == 0),
    dAIC_env_only          = a_null - a_nc,    # env vs intercept
    dAIC_env_given_cog     = a_nb   - a_full,  # env added to COG model
    ddAIC_env              = (a_nb - a_full) - (a_null - a_nc),
    dAIC_cog_only          = a_null - a_nb,    # COGs vs intercept
    dAIC_cog_given_env     = a_nc   - a_full,  # COGs added to env model    (Fig 4b COG pillar)
    dAIC_full_vs_null      = a_null - a_full,
    models_all_interior    = all(verd == "interior")
  )

  # --- restart diagnostic (reported numbers above are untouched) ---
  rs_nc  <- restart_from(no_cogs_res$fit,  null_res$fit,     form_no_cogs,  df, curr_tree, BTOL_JOINT)
  rs_nb  <- restart_from(no_broad_res$fit, null_res$fit,     form_no_broad, df, curr_tree, BTOL_JOINT)
  rs_fnb <- restart_from(full_res$fit,     no_broad_res$fit, form_full,     df, curr_tree, BTOL_JOINT)
  rs_fnc <- restart_from(full_res$fit,     no_cogs_res$fit,  form_full,     df, curr_tree, BTOL_JOINT)
  joint_restart[[response]] <- bind_rows(
    restart_row(response, "no_cogs",  "null",     no_cogs_res$fit,  rs_nc),
    restart_row(response, "no_broad", "null",     no_broad_res$fit, rs_nb),
    restart_row(response, "full",     "no_broad", full_res$fit,     rs_fnb),
    restart_row(response, "full",     "no_cogs",  full_res$fit,     rs_fnc)
  )
  # Sensitivity only: S4 quantities recomputed from whichever fit of each model
  # reached the higher PENALISED log-likelihood (the quantity MPLE maximises).
  best_of <- function(...) {
    fs <- Filter(Negate(is.null), list(...))
    fs[[which.max(vapply(fs, function(f) f$penlogLik, numeric(1)))]]
  }
  b_full <- best_of(full_res$fit, rs_fnb, rs_fnc)
  b_nc   <- best_of(no_cogs_res$fit, rs_nc)
  b_nb   <- best_of(no_broad_res$fit, rs_nb)
  s4_restart_rows[[response]] <- tibble(
    Response = response,
    dAIC_env_only_best      = a_null - b_nc$aic,
    dAIC_env_given_cog_best = b_nb$aic - b_full$aic,
    ddAIC_env_best          = (b_nb$aic - b_full$aic) - (a_null - b_nc$aic),
    dAIC_cog_only_best      = a_null - b_nb$aic,
    dAIC_cog_given_env_best = b_nc$aic - b_full$aic
  )
}
cat("\n")

joint_restart <- bind_rows(joint_restart)
write_tsv(joint_restart, file.path(OUT_MODELS, "cog_joint_restart_diagnostic.tsv"))
s4_restart <- bind_rows(s4_restart_rows)
write_tsv(s4_restart, file.path(OUT_MODELS, "aic_env_comparison_restart_sensitivity.tsv"))

joint_diag <- bind_rows(joint_diag)

importance_df <- bind_rows(importance_results) %>%
  mutate(PartialR2_raw = PartialR2,                 # kept so negative R2 stays visible
         PartialR2     = pmax(0, PartialR2))

saveRDS(importance_df, file.path(OUT_MODELS, "phyloglm_importance_df_no_cog_E.rds"))

neg_r2 <- importance_df %>% filter(!is.na(PartialR2_raw), PartialR2_raw < -1e-6)
if (nrow(neg_r2) > 0) {
  cat("\n  WARNING: negative partial R2 (optimisation problem):\n")
  print(as.data.frame(neg_r2 %>% dplyr::select(Response, Predictor, PartialR2_raw, DeltaAIC)))
}

# best-model summary
best_model_summary <- imap_dfr(all_model_objects, function(mods, resp_name) {
  aic_values <- c(Full = AIC(mods$full), No_COGs = AIC(mods$no_cogs), No_Broad = AIC(mods$no_broad))
  tibble(Response = resp_name, Best_Model = names(which.min(aic_values)),
         AIC_Best = min(aic_values), Full_Model_Delta = AIC(mods$full) - min(aic_values))
})
write_tsv(best_model_summary, file.path(OUT_TABLES, "joint_best_model_summary.tsv"))
print(as.data.frame(best_model_summary))

s4_raw <- bind_rows(s4_rows)
write_tsv(s4_raw, file.path(OUT_MODELS, "aic_env_comparison.tsv"))

s4 <- s4_raw %>%
  transmute(
    `Amino acid`                                 = str_remove(Response, "^L\\."),
    `n`                                          = n,
    `n auxotrophic`                              = n_auxotrophic,
    `ΔAIC environment only (vs null)`            = round(dAIC_env_only, 2),
    `ΔAIC environment given COGs`                = round(dAIC_env_given_cog, 2),
    `ΔΔAIC environment (given COGs − only)`      = round(ddAIC_env, 2),
    `ΔAIC COGs only (vs null)`                   = round(dAIC_cog_only, 2),
    `ΔAIC COGs given environment`                = round(dAIC_cog_given_env, 2),
    `ΔAIC full (vs null)`                        = round(dAIC_full_vs_null, 2),
    `All four fits interior`                     = models_all_interior
  ) %>%
  arrange(`ΔΔAIC environment (given COGs − only)`)
write_tsv(s4, file.path(OUT_TABLES, "table_s4_multivariate_aic.tsv"))
cat("\nTable S4 (all Delta-AICs within one cohort, one data set per amino acid):\n")
print(as.data.frame(s4), row.names = FALSE)

save_model_bundle(
  models = all_model_objects, diagnostics = joint_diag, out_dir = OUT_MODELS,
  name = "cog_joint", inputs = jnt$inputs,
  notes = paste("Joint phyloglm, logistic_MPLE, btol =", BTOL_JOINT,
                "; full = broadclass + 16 COGs (E, J excluded); no_cogs; no_broad; null;",
                "cohort mags_tree_env (4 classes, treatment contrasts, ref animal);",
                "glm_only/glm_null are plain binomial glm for R2 comparison only.")
)

# --- Fig 4b: Delta-AIC pillars (figures/figure4.Rmd panel_c) ---
pillar_df <- importance_df %>%
  filter(Predictor %in% c("BROADCLASS_ONLY", "ALL_COGS_POOLED")) %>%
  mutate(Predictor = recode(Predictor,
                            BROADCLASS_ONLY = "Broadclass (Environment)",
                            ALL_COGS_POOLED = "Pooled COGs (Genomics)"),
         Response = factor(Response, levels = RESPONSES_ORDERED))
p4b <- ggplot(pillar_df, aes(x = Predictor, y = DeltaAIC, fill = Predictor)) +
  geom_col(alpha = 0.9, color = "black", linewidth = 0.2) +
  facet_grid(. ~ Response, scales = "fixed",
             labeller = labeller(Response = function(x) str_remove(x, "^L\\."))) +
  scale_fill_manual(values = c("Broadclass (Environment)" = "#235D46",
                               "Pooled COGs (Genomics)" = "#69476A")) +
  coord_cartesian(ylim = c(-100, NA)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 7),
        axis.text.x = element_blank()) +
  labs(title = sprintf("Conditional importance of predictors (%s, mags_tree_env, n = %d)",
                       TAG, nrow(jnt$d)),
       x = "", y = "ΔAIC (reduced − full phyloglm)", fill = "Model Component")
ggsave(file.path(OUT_FIGS, "fig4b_aic_pillars.pdf"), p4b, width = 12, height = 4)

# ===========================================================================
# Convergence
# ===========================================================================
cat("\n--- univariate (btol 40) ---")
report_convergence(uni_diag)
cat("\n--- joint (btol 30) ---")
report_convergence(joint_diag)

summ_restart <- function(x, what) {
  x <- filter(x, restart_ok)
  cat(sprintf("\nRestart diagnostic, %s: %d refits; logLik up by > 1 unit: %d; penlogLik up by > 1: %d; max logLik gain %.2f; refits with any coefficient sign change: %d\n",
              what, nrow(x), sum(x$logLik_diff > 1), sum(x$penlogLik_diff > 1),
              max(x$logLik_diff), sum(x$n_sign_changes > 0)))
}
summ_restart(uni_restart, "univariate (from intercept-only)")
summ_restart(joint_restart, "joint (from nested model)")
print(as.data.frame(joint_restart %>% filter(logLik_diff > 1 | penlogLik_diff > 1) %>%
        dplyr::select(label, model, restart_from, logLik_diff, penlogLik_diff, n_sign_changes) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
cat("\nS4 sensitivity (best penalised fit of default/restarts), NOT the reported table:\n")
print(as.data.frame(s4_restart %>% mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)

cat("\nWrote:\n")
for (f in c(file.path(OUT_TABLES, c("table_s3_univariate_cog.tsv",
                                    "table_s4_multivariate_aic.tsv",
                                    "joint_best_model_summary.tsv")),
            file.path(OUT_MODELS, c("univariate_cog_results.rds",
                                    "phyloglm_importance_df_no_cog_E.rds",
                                    "aic_env_comparison.tsv")),
            file.path(OUT_FIGS, c("fig4a_cog_heatmap.pdf", "fig4a_cog_bars.pdf",
                                  "fig4b_aic_pillars.pdf"))))
  cat("  ", f, "\n", sep = "")
