# S09_cog_beyond_genome_size.R
#
# Supplementary Figure S12, Supplementary Methods S5.3: how much additional
# variance do COG functional categories explain once genome size and phylogeny
# are included?
#
#   Part 1  per amino acid, phyloglm (logistic_MPLE, btol = 30) of
#           null / log_gs_c / COGs / log_gs_c + COGs; partial R2_lik
#           (rr2::R2_lik) in both orderings, conditional dAIC, LRT for COGs | GS
#           (df = number of COG predictors), BH across amino acids.
#   Part 2  total auxotrophy count (sum_auxos), phylolm (Pagel's lambda), the
#           same four comparisons.
#   COG predictors in the multivariate models: the 18 retained categories minus
#   cog_E (circular with the response) and cog_J (boundary convergence), so 16.
#
# COHORT: mags_tree.
#
# COG PREDICTORS: COG_Z_PATH (cog_clr_z.tsv, CLR then z-scored on the >= 85%
# mags_tree cohort; written by script 01).
#
# GENOME SIZE: log_gs_c = scale(log(Genome_Size)), with centring/scaling
# constants from the >= 85% mags_tree cohort, shared by the >= 95% run. R2_lik,
# AIC, LRT and lambda are invariant to this linear rescaling.
#
# TREE: rescaled by the height of the full bac120 tree (see paths.R).
#
# FIGURE: each block's alone and conditioned partial R2 are placed next to each
# other, so that how much each block keeps when the other is added is directly
# visible; a further row shows the conditional dAIC.
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript S09_cog_beyond_genome_size.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(rr2)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS, COG_Z_PATH

COHORT_PATH <- file.path(COHORT_DIR, "mags_tree.tsv")
TREE_PATH   <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
SCALE_BASE  <- "../cohorts/c85/mags_tree.tsv"   # log genome size scaling base, always c85
BTOL        <- 30
N_CORES     <- 2                                # brief rule 7

responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

# ---------------------------------------------------------------------------
# 1. Cohort + COG predictors + genome size
# ---------------------------------------------------------------------------
cohort <- read_tsv(COHORT_PATH, show_col_types = FALSE)
cogz   <- read_tsv(COG_Z_PATH,  show_col_types = FALSE)

stopifnot(all(rowSums(cohort[, responses_ordered] == 0) == cohort$sum_auxos))

cog_cols <- setdiff(grep("^cog_", names(cogz), value = TRUE),
                    c("cog_Y", "cog_A", "cog_B", "cog_W", "cog_Z"))
stopifnot(length(cog_cols) == 18)

base_lgs <- log(read_tsv(SCALE_BASE, show_col_types = FALSE)$Genome_Size)
LGS_MEAN <- mean(base_lgs); LGS_SD <- sd(base_lgs)

traits <- cohort %>%
  dplyr::select(GCF, genome, Genome_Size, sum_auxos, all_of(responses_ordered)) %>%
  mutate(log_gs_c = (log(Genome_Size) - LGS_MEAN) / LGS_SD) %>%
  left_join(cogz %>% dplyr::select(genome, all_of(cog_cols)), by = "genome")
if (any(is.na(traits[, cog_cols])))
  stop("Cohort genomes without COG predictors: cohort and cog_clr_z.tsv disagree.")

tree <- rescale_tree_as_submitted(read.tree(TREE_PATH))
traits <- traits %>% filter(GCF %in% tree$tip.label) %>% column_to_rownames("GCF")
stopifnot(nrow(traits) == nrow(cohort))
tree   <- keep.tip(tree, rownames(traits))
traits <- traits[tree$tip.label, ]

cog_predictors <- setdiff(cog_cols, c("cog_E", "cog_J"))
k_cog <- length(cog_predictors)

cat(sprintf("Genomes: %d   Tree tips: %d\n", nrow(traits), length(tree$tip.label)))
cat(sprintf("COG predictors in multivariate models: %d (%s)\n", k_cog,
            paste(cog_predictors, collapse = ", ")))
cat(sprintf("log genome size (centred on c85 mags_tree) range: [%.2f, %.2f]\n",
            min(traits$log_gs_c), max(traits$log_gs_c)))

r_gs   <- cor(traits$log_gs_c, traits$sum_auxos, method = "pearson")
rho_gs <- cor(traits$log_gs_c, traits$sum_auxos, method = "spearman")
cat(sprintf("\nCorrelation log genome size vs auxotrophy count: Pearson r = %.3f, Spearman rho = %.3f\n",
            r_gs, rho_gs))

# ---------------------------------------------------------------------------
# 2. Part 1 -- per amino acid nested decomposition
# ---------------------------------------------------------------------------
safe_r2  <- function(a, b) tryCatch(rr2::R2_lik(a, b), error = function(e) NA_real_)
safe_aic <- function(m) tryCatch(AIC(m), error = function(e) NA_real_)
ll       <- function(m) tryCatch(as.numeric(logLik(m)), error = function(e) NA_real_)

cog_form <- paste(cog_predictors, collapse = " + ")

# Same warning capture as fit_helpers::fit_phyloglm_safe(), plus start values.
# Local to this script because fit_helpers.R is shared and has no start args.
# Used ONLY for the restart diagnostic.
fit_phyloglm_start <- function(formula, data, phy, btol, start.beta, start.alpha,
                               label, model) {
  warned <- FALSE; msgs <- character(0)
  fit <- tryCatch(withCallingHandlers(
    phyloglm(formula, data = data, phy = phy, method = "logistic_MPLE",
             btol = btol, start.beta = unname(start.beta), start.alpha = start.alpha),
    warning = function(w) {
      m <- conditionMessage(w)
      if (grepl("btol|boundary", m)) { warned <<- TRUE; msgs <<- c(msgs, m) }
      invokeRestart("muffleWarning")
    }), error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL })
  res <- list(fit = fit, warned = warned, messages = msgs, btol = btol)
  list(fit = fit, diag = phyloglm_diagnostics(res, label, model))
}

fit_one_aa <- function(resp) {
  df <- traits[, c(resp, "log_gs_c", cog_predictors), drop = FALSE]
  df <- df[complete.cases(df), , drop = FALSE]
  if (length(unique(df[[resp]])) < 2) return(NULL)
  tr <- keep.tip(tree, rownames(df))
  df <- df[tr$tip.label, , drop = FALSE]

  forms <- list(
    null = as.formula(paste0("`", resp, "` ~ 1")),
    gs   = as.formula(paste0("`", resp, "` ~ log_gs_c")),
    cog  = as.formula(paste0("`", resp, "` ~ ", cog_form)),
    both = as.formula(paste0("`", resp, "` ~ log_gs_c + ", cog_form))
  )
  fits <- lapply(names(forms), function(m)
    fit_phyloglm_recorded(forms[[m]], data = df, phy = tr, btol = BTOL,
                          label = resp, model = m))
  names(fits) <- names(forms)

  # DIAGNOSTIC ONLY :
  # refit each larger model once, starting from its nested model's default
  # solution (extra coefficients = 0, alpha = nested alpha). Reported numbers
  # still come from the default fits above.
  # Skipped when multi-start is on: fit_phyloglm_recorded() already tries the
  # nested-model start, so these refits would only duplicate it.
  f0 <- lapply(fits, `[[`, "fit")
  restarts <- list()
  if (!MULTISTART && !is.null(f0$null)) {
    b0 <- coef(f0$null)
    restarts$gs_from_null  <- fit_phyloglm_start(forms$gs,  df, tr, BTOL,
      c(b0, 0),            f0$null$alpha, resp, "gs_from_null")
    restarts$cog_from_null <- fit_phyloglm_start(forms$cog, df, tr, BTOL,
      c(b0, rep(0, k_cog)), f0$null$alpha, resp, "cog_from_null")
  }
  if (!MULTISTART && !is.null(f0$gs))
    restarts$both_from_gs  <- fit_phyloglm_start(forms$both, df, tr, BTOL,
      c(coef(f0$gs), rep(0, k_cog)), f0$gs$alpha, resp, "both_from_gs")
  if (!MULTISTART && !is.null(f0$cog)) {
    bc <- coef(f0$cog)
    restarts$both_from_cog <- fit_phyloglm_start(forms$both, df, tr, BTOL,
      c(bc[1], 0, bc[-1]), f0$cog$alpha, resp, "both_from_cog")
  }
  message(sprintf("[%s] %s fitted (n = %d)", format(Sys.time(), "%H:%M:%S"), resp, nrow(df)))
  list(resp = resp, n = nrow(df), fits = fits, restarts = restarts)
}

t0 <- Sys.time()
res_list <- mclapply(responses_ordered, fit_one_aa, mc.cores = N_CORES,
                     mc.preschedule = FALSE)
cat(sprintf("\nPart 1 fitted in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
names(res_list) <- responses_ordered
errs <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
if (any(errs)) stop("mclapply worker failed for: ", paste(responses_ordered[errs], collapse = ", "))

models <- list(); diags <- list(); part1 <- list()
for (resp in responses_ordered) {
  r <- res_list[[resp]]
  if (is.null(r)) { message("  ", resp, ": no variation in response -- skipped"); next }
  f <- lapply(r$fits, `[[`, "fit")
  for (m in names(r$fits)) {
    models[[paste(resp, m, sep = "__")]] <- r$fits[[m]]$fit
    diags[[paste(resp, m, sep = "__")]]  <- r$fits[[m]]$diag
  }
  if (is.null(f$both) || is.null(f$null)) {
    message("  ", resp, ": core model failed -- skipped"); next
  }
  w <- sapply(r$fits, function(x) x$diag$warned)
  part1[[resp]] <- tibble(
    AminoAcid          = resp,
    n                  = r$n,
    R2_gs_alone        = safe_r2(f$gs,   f$null),
    R2_cog_alone       = safe_r2(f$cog,  f$null),
    R2_cog_given_gs    = safe_r2(f$both, f$gs),
    R2_gs_given_cog    = safe_r2(f$both, f$cog),
    dAIC_cog_given_gs  = safe_aic(f$gs)  - safe_aic(f$both),
    dAIC_gs_given_cog  = safe_aic(f$cog) - safe_aic(f$both),
    LRT_P_cog_given_gs = pchisq(2 * (ll(f$both) - ll(f$gs)), df = k_cog,
                                lower.tail = FALSE),
    btol_warned        = w[["both"]] | w[["gs"]] | w[["cog"]],
    # extra diagnostics: log-likelihoods for the
    # nesting check below
    ll_null = ll(f$null), ll_gs = ll(f$gs), ll_cog = ll(f$cog), ll_both = ll(f$both)
  )
}

part1_df <- bind_rows(part1) %>%
  mutate(
    AminoAcid    = factor(AminoAcid, levels = responses_ordered),
    cog_retained = R2_cog_given_gs / R2_cog_alone,
    P_adj_cog    = p.adjust(LRT_P_cog_given_gs, method = "BH"),
    gs_retained  = R2_gs_given_cog / R2_gs_alone                    # new, for the asymmetry
  )

# Nesting check: a properly maximised nested likelihood can never decrease.
r2_cols <- c("R2_gs_alone", "R2_cog_alone", "R2_cog_given_gs", "R2_gs_given_cog")
neg <- part1_df %>% filter(if_any(all_of(r2_cols), ~ !is.na(.x) & .x < 0))
if (nrow(neg) > 0) {
  cat("\n*** NEGATIVE PARTIAL R2 -- optimisation failure; DO NOT REPORT these rows ***\n")
  print(as.data.frame(neg %>% dplyr::select(AminoAcid, all_of(r2_cols), starts_with("ll_"))))
} else cat("\nNesting check: no negative partial R2 (all nested log-likelihoods increase).\n")

print(as.data.frame(part1_df %>% dplyr::select(-starts_with("ll_"))), digits = 4)
write_tsv(part1_df, file.path(OUT_MODELS, "cog_vs_genome_size_per_aa.tsv"))

summ <- tibble(
  threshold            = THRESHOLD,
  n_genomes            = nrow(traits),
  r_gs_burden          = r_gs,
  rho_gs_burden        = rho_gs,
  mean_R2_gs_alone     = mean(part1_df$R2_gs_alone,     na.rm = TRUE),
  mean_R2_cog_alone    = mean(part1_df$R2_cog_alone,    na.rm = TRUE),
  mean_R2_cog_given_gs = mean(part1_df$R2_cog_given_gs, na.rm = TRUE),
  mean_R2_gs_given_cog = mean(part1_df$R2_gs_given_cog, na.rm = TRUE),
  mean_cog_retained    = mean(part1_df$cog_retained,    na.rm = TRUE),
  mean_gs_retained     = mean(part1_df$gs_retained,     na.rm = TRUE),
  cog_retained_ratio_of_means = mean_R2_cog_given_gs / mean_R2_cog_alone,
  gs_retained_ratio_of_means  = mean_R2_gs_given_cog / mean_R2_gs_alone,
  n_BH_sig_cog         = sum(part1_df$P_adj_cog < 0.05, na.rm = TRUE),
  n_dAIC_favours_cog   = sum(part1_df$dAIC_cog_given_gs > 2, na.rm = TRUE),
  n_dAIC_favours_gs    = sum(part1_df$dAIC_gs_given_cog > 2, na.rm = TRUE),
  n_aa                 = nrow(part1_df),
  n_negative_R2        = nrow(neg)
)
cat("\n=== Summary across amino acids ===\n")
print(as.data.frame(t(summ)))
write_tsv(summ, file.path(OUT_MODELS, "cog_vs_genome_size_summary.tsv"))

save_model_bundle(models, bind_rows(diags), OUT_MODELS, "cog_vs_gs_per_aa",
                  inputs = c(COHORT_PATH, TREE_PATH, COG_Z_PATH),
                  notes = "S09 Part 1: phyloglm logistic_MPLE btol=30; models null/gs/cog/both per AA")

# ---------------------------------------------------------------------------
# 2b. DIAGNOSTIC: restart from the nested solution (does NOT replace 2.)
# ---------------------------------------------------------------------------
# phyloglm(logistic_MPLE) can stop at a local optimum. Here each larger model
# was refitted once from its nested model's default solution. We record
# logLik_default vs logLik_restart, and what the four mean partial R2s would be
# if the better of the fits were used. The reported table above is unchanged.
if (!MULTISTART) {   # restart diagnostic only meaningful for default-start fits
restart_rows <- list(); best_rows <- list(); rs_models <- list(); rs_diags <- list()
for (resp in names(part1)) {
  r  <- res_list[[resp]]
  f  <- lapply(r$fits, `[[`, "fit")
  rs <- r$restarts
  for (nm in names(rs)) {
    rs_models[[paste(resp, nm, sep = "__")]] <- rs[[nm]]$fit
    rs_diags[[paste(resp, nm, sep = "__")]]  <- rs[[nm]]$diag
  }
  target <- c(gs_from_null = "gs", cog_from_null = "cog",
              both_from_gs = "both", both_from_cog = "both")
  for (nm in names(rs)) {
    tg <- target[[nm]]
    restart_rows[[paste(resp, nm)]] <- tibble(
      AminoAcid       = resp,
      model           = tg,
      restart_from    = sub("^.*_from_", "", nm),
      logLik_default  = ll(f[[tg]]),
      logLik_restart  = ll(rs[[nm]]$fit),
      diff            = logLik_restart - logLik_default,
      verdict_default = r$fits[[tg]]$diag$verdict,
      verdict_restart = rs[[nm]]$diag$verdict,
      alpha_default   = .grab(f[[tg]]$alpha),
      alpha_restart   = .grab(rs[[nm]]$fit$alpha)
    )
  }
  # best of default and restart(s) per model
  pick <- function(cands) {
    cands <- Filter(Negate(is.null), cands)
    lls <- vapply(cands, ll, numeric(1))
    cands[[which.max(replace(lls, is.na(lls), -Inf))]]
  }
  b <- list(
    null = f$null,
    gs   = pick(list(f$gs,   rs$gs_from_null$fit)),
    cog  = pick(list(f$cog,  rs$cog_from_null$fit)),
    both = pick(list(f$both, rs$both_from_gs$fit, rs$both_from_cog$fit))
  )
  best_rows[[resp]] <- tibble(
    AminoAcid          = resp,
    R2_gs_alone        = safe_r2(b$gs,   b$null),
    R2_cog_alone       = safe_r2(b$cog,  b$null),
    R2_cog_given_gs    = safe_r2(b$both, b$gs),
    R2_gs_given_cog    = safe_r2(b$both, b$cog),
    LRT_P_cog_given_gs = pchisq(2 * (ll(b$both) - ll(b$gs)), df = k_cog, lower.tail = FALSE),
    dAIC_cog_given_gs  = safe_aic(b$gs) - safe_aic(b$both)
  )
}
restart_df <- bind_rows(restart_rows)
best_df    <- bind_rows(best_rows) %>%
  mutate(P_adj_cog = p.adjust(LRT_P_cog_given_gs, method = "BH"))
write_tsv(restart_df, file.path(OUT_MODELS, "cog_vs_genome_size_restart_diagnostic.tsv"))
write_tsv(best_df,    file.path(OUT_MODELS, "cog_vs_genome_size_per_aa_bestfit_DIAGNOSTIC.tsv"))

restart_summ <- tibble(
  threshold            = THRESHOLD,
  fit_used             = c("default (reported)", "best of default/restart (diagnostic)"),
  mean_R2_gs_alone     = c(summ$mean_R2_gs_alone,     mean(best_df$R2_gs_alone)),
  mean_R2_cog_alone    = c(summ$mean_R2_cog_alone,    mean(best_df$R2_cog_alone)),
  mean_R2_cog_given_gs = c(summ$mean_R2_cog_given_gs, mean(best_df$R2_cog_given_gs)),
  mean_R2_gs_given_cog = c(summ$mean_R2_gs_given_cog, mean(best_df$R2_gs_given_cog)),
  n_BH_sig_cog         = c(summ$n_BH_sig_cog,         sum(best_df$P_adj_cog < 0.05)),
  n_dAIC_favours_cog   = c(summ$n_dAIC_favours_cog,   sum(best_df$dAIC_cog_given_gs > 2)),
  n_negative_R2        = c(summ$n_negative_R2,
                           sum(as.matrix(best_df[, r2_cols]) < 0, na.rm = TRUE))
)
write_tsv(restart_summ, file.path(OUT_MODELS, "cog_vs_genome_size_restart_summary.tsv"))

cat("\n=== Restart diagnostic (reported numbers unchanged) ===\n")
cat(sprintf("Restarts with logLik gain > 0.01: %d / %d;  > 1 unit: %d;  max gain %.2f;  restarts WORSE by > 0.01: %d\n",
            sum(restart_df$diff > 0.01, na.rm = TRUE), nrow(restart_df),
            sum(restart_df$diff > 1, na.rm = TRUE), max(restart_df$diff, na.rm = TRUE),
            sum(restart_df$diff < -0.01, na.rm = TRUE)))
print(as.data.frame(restart_df %>% filter(abs(diff) > 0.01)), digits = 5)
print(as.data.frame(restart_summ), digits = 4)

save_model_bundle(rs_models, bind_rows(rs_diags), OUT_MODELS, "cog_vs_gs_per_aa_restart",
                  inputs = c(COHORT_PATH, TREE_PATH, COG_Z_PATH),
                  notes = "S09 DIAGNOSTIC: larger models restarted from nested default solution")
cat("\nConvergence of the restart fits (diagnostic):")
report_convergence(bind_rows(rs_diags))
} else cat("\nRestart diagnostic skipped: multi-start fitting is on.\n")

# ---------------------------------------------------------------------------
# 3. Part 2 -- total auxotrophy count, phylolm lambda
# ---------------------------------------------------------------------------
df2 <- traits[, c("sum_auxos", "log_gs_c", cog_predictors), drop = FALSE]
df2 <- df2[complete.cases(df2), , drop = FALSE]
tr2 <- keep.tip(tree, rownames(df2))
df2 <- df2[tr2$tip.label, , drop = FALSE]
cat(sprintf("\nGenomes in count model: %d; count range %d-%d, mean %.2f\n",
            nrow(df2), min(df2$sum_auxos), max(df2$sum_auxos), mean(df2$sum_auxos)))

cforms <- list(
  null = as.formula("sum_auxos ~ 1"),
  gs   = as.formula("sum_auxos ~ log_gs_c"),
  cog  = as.formula(paste("sum_auxos ~", cog_form)),
  both = as.formula(paste("sum_auxos ~ log_gs_c +", cog_form))
)
cres  <- lapply(cforms, function(fm) fit_phylolm_safe(fm, df2, tr2, model = "lambda"))
cfit  <- lapply(cres, `[[`, "fit")
cdiag <- bind_rows(lapply(names(cres), function(m)
  phylolm_diagnostics(cres[[m]], label = "sum_auxos", model = m)))

count_df <- tibble(
  Quantity = c("genome size alone", "COGs alone",
               "COGs given genome size", "genome size given COGs"),
  R2_lik = c(safe_r2(cfit$gs, cfit$null), safe_r2(cfit$cog, cfit$null),
             safe_r2(cfit$both, cfit$gs), safe_r2(cfit$both, cfit$cog)),
  dAIC = c(safe_aic(cfit$null) - safe_aic(cfit$gs),
           safe_aic(cfit$null) - safe_aic(cfit$cog),
           safe_aic(cfit$gs)   - safe_aic(cfit$both),
           safe_aic(cfit$cog)  - safe_aic(cfit$both))
)
print(count_df)
if (any(count_df$R2_lik < 0, na.rm = TRUE))
  cat("\n*** NEGATIVE PARTIAL R2 in the count model -- DO NOT REPORT ***\n")
write_tsv(count_df, file.path(OUT_MODELS, "cog_vs_genome_size_count.tsv"))
cat(sprintf("\nlambda (count model): null %.3f, gs %.3f, cog %.3f, both %.3f\n",
            cdiag$optpar[1], cdiag$optpar[2], cdiag$optpar[3], cdiag$optpar[4]))
print(as.data.frame(cdiag))
save_model_bundle(cfit, cdiag, OUT_MODELS, "cog_vs_gs_count",
                  inputs = c(COHORT_PATH, TREE_PATH, COG_Z_PATH),
                  notes = "S09 Part 2: phylolm lambda, sum_auxos")

# ---------------------------------------------------------------------------
# 4. Figure (presentation change: shows the asymmetry; see header)
# ---------------------------------------------------------------------------
BLOCK_COG <- "COG composition"
BLOCK_GS  <- "log genome size"
COND_LEV  <- c("alone", "conditioned on the other block")

PANEL_A <- "a  COG composition: alone vs. given genome size (partial R\u00b2_lik)"
PANEL_B <- "b  Genome size: alone vs. given COG composition (partial R\u00b2_lik)"
PANEL_C <- "c  COGs conditioned on genome size, and genome size conditioned on COGs (\u0394AIC, penalises free parameters)"
PANELS  <- c(PANEL_A, PANEL_B, PANEL_C)

r2_long <- bind_rows(
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_A, block = BLOCK_COG,
         cond = COND_LEV[1], value = part1_df$R2_cog_alone),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_A, block = BLOCK_COG,
         cond = COND_LEV[2], value = part1_df$R2_cog_given_gs),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_B, block = BLOCK_GS,
         cond = COND_LEV[1], value = part1_df$R2_gs_alone),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_B, block = BLOCK_GS,
         cond = COND_LEV[2], value = part1_df$R2_gs_given_cog),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_C, block = BLOCK_COG,
         cond = COND_LEV[2], value = part1_df$dAIC_cog_given_gs),
  tibble(AminoAcid = part1_df$AminoAcid, panel = PANEL_C, block = BLOCK_GS,
         cond = COND_LEV[2], value = part1_df$dAIC_gs_given_cog)
) %>%
  mutate(fillkey   = paste(block, cond, sep = " | "),
         panel     = factor(panel, levels = PANELS),
         AminoAcid = factor(AminoAcid, levels = responses_ordered))

FILL_LEV <- c(paste(BLOCK_COG, COND_LEV, sep = " | "), paste(BLOCK_GS, COND_LEV, sep = " | "))
fill_vals <- setNames(c("#2E4D6F", "#9DB4CC", "grey35", "grey75"), FILL_LEV)
fill_labs <- c("COGs alone", "COGs | genome size", "Genome size alone", "Genome size | COGs")

# common y-axis on a and b
r2_max <- max(r2_long$value[r2_long$panel != PANEL_C], na.rm = TRUE)
pin_df <- tibble(AminoAcid = factor(responses_ordered[1], levels = responses_ordered),
                 panel = factor(c(PANEL_A, PANEL_B), levels = PANELS),
                 fillkey = FILL_LEV[1], value = r2_max * 1.02)

ann_df <- tibble(
  panel = factor(PANELS, levels = PANELS),
  label = c(
    sprintf("mean alone %.3f  ->  given GS %.3f   (%.0f%% retained)",
            summ$mean_R2_cog_alone, summ$mean_R2_cog_given_gs, 100 * summ$cog_retained_ratio_of_means),
    sprintf("mean alone %.3f  ->  given COGs %.3f   (%.0f%% retained)",
            summ$mean_R2_gs_alone, summ$mean_R2_gs_given_cog, 100 * summ$gs_retained_ratio_of_means),
    sprintf("mean \u0394AIC: COGs | GS %.0f   |   GS | COGs %.0f   (COG block %d df, GS 1 df)",
            mean(part1_df$dAIC_cog_given_gs), mean(part1_df$dAIC_gs_given_cog), k_cog)
  )
)

p <- ggplot(r2_long, aes(x = AminoAcid, y = value, fill = fillkey)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_blank(data = pin_df) +
  geom_text(data = ann_df, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.02, vjust = 1.6, size = 3.1, colour = "grey25") +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = fill_vals, breaks = FILL_LEV, labels = fill_labs) +
  scale_x_discrete(labels = function(x) gsub("L\\.", "", x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x        = element_text(angle = 45, hjust = 1),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0),
        legend.title       = element_blank(),
        legend.position    = "top") +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = NULL, y = NULL)

ggsave(file.path(OUT_FIGS, "supp_cog_beyond_genome_size.pdf"),
       plot = p, device = cairo_pdf, width = 9, height = 9.5)
cat(sprintf("\nFigure: %s\n", file.path(OUT_FIGS, "supp_cog_beyond_genome_size.pdf")))

report_convergence(bind_rows(diags))
