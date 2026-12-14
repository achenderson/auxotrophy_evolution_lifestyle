# S11_pglmm_robustness.R
#
# Supplementary Figure S25: two robustness checks on the Figure 5c PGLMMs
# (S02_pglmm_identity_and_count.R). Data preparation, leave-one-out binning,
# monomorphic-bin drop and model formula are those of S02.
#
# PART A -- ML likelihood-ratio test.
#   S02 compares REML log-likelihoods of models with different fixed effects.
#   Here both the full (Y0 ~ other_auxos_bin + (1|phylo)) and the intercept-only
#   (Y0 ~ 1 + (1|phylo)) PGLMMs are refitted with REML = FALSE. LRT = 2 dlogLik,
#   df = number of bin coefficients, BH across the 16 AAs. Reported next to
#   S02's REML LRT and s2, plus a plain binomial glm() LRT on the same rows.
#
# PART B -- restricted (within-GTDB-class) permutation.
#   B1 (PGLMM mirror): S02's shuffled control (set.seed(123), one permutation of
#       other_auxos_bin per AA, monomorphic-bin drop, one PGLMM per AA,
#       statistic = log2-enrichment span, i.e. max - min over bins of
#       log2(P(bin)/global prevalence)), with the free permutation replaced by a
#       permutation WITHIN GTDB class. Genomes in classes of size 1 stay as is.
#   B2 (GLM null distributions): the phylogenetic variance in S02 is ~0, so the
#       PGLMM is effectively a logistic regression. 999 within-class and 999
#       free permutations per AA with glm(Y0 ~ other_auxos_bin, binomial),
#       statistic = LRT deviance; the log2-enrichment span is recorded too.
#       Empirical p = (1 + #null >= obs)/1000.
#
# GTDB class: ../data/proGenomes3_specI_lineageGTDB.tab joined by specI.
#   The cohort column `class` is the fine ENVIRONMENT, not the GTDB class.
#
# MEMORY: each pglmm object holds a ~363 MB copy of the covariance, so workers
#   return and cache only the extracted numbers, never the fit object.
#
# Environment:
#   AUXO_THRESHOLD   = 85 | 95
#   S11_PGLMM_MIRROR = 1 (default) | 0   (0: skip the Part B1 PGLMM fits)
#   S11_PART_A       = 1 (default) | 0
#
# Run from scripts/ after S02:
#   AUXO_THRESHOLD=85 Rscript S11_pglmm_robustness.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phyr)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

RUN_MIRROR <- Sys.getenv("S11_PGLMM_MIRROR", "1") == "1"
RUN_A      <- Sys.getenv("S11_PART_A", "1") == "1"
N_CORES    <- 2L                       # brief rule 7
N_PERM     <- as.integer(Sys.getenv("S11_NPERM", "999"))   # 999 for the real run
CACHE_DIR  <- file.path(OUT_MODELS, "S11_pglmm_cache")
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- as in S02 -------------------------------------------
responses <- c("L.Lysine", "L.Isoleucine", "L.Arginine", "L.Glutamine", "L.Serine",
               "L.Methionine", "L.Tryptophan", "L.Phenylalanine", "L.Tyrosine",
               "L.Cysteine", "L.Leucine", "L.Histidine", "L.Proline", "L.Asparagine",
               "L.Valine", "L.Threonine")
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)
BIN_LEVELS <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13+")

# ===========================================================================
# Data (as S02) + GTDB class (as S04)
# ===========================================================================
cohort_path  <- file.path(COHORT_DIR, "mags_tree.tsv")
tree_path    <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
lineage_path <- "../data/proGenomes3_specI_lineageGTDB.tab"

traits <- read_tsv(cohort_path, show_col_types = FALSE)
stopifnot(!anyNA(traits[responses]))
stopifnot(all(traits$sum_auxos == 16 - rowSums(traits[responses])))

tree <- read.tree(tree_path)
tree <- rescale_tree_as_submitted(tree)
stopifnot(setequal(tree$tip.label, traits$GCF))

tax <- read_tsv(lineage_path, show_col_types = FALSE) %>%
  dplyr::select(specI, gtdb_class = class)
stopifnot(!anyDuplicated(tax$specI))
n_before <- nrow(traits)
traits <- traits %>% left_join(tax, by = "specI")
stopifnot(nrow(traits) == n_before)

traits <- traits %>% column_to_rownames("GCF")
traits$phylo <- rownames(traits)
traits_filtered <- traits %>% filter(sum_auxos <= 15)

cat(sprintf("  mags_tree: %d genomes; sum_auxos <= 15: %d; NA GTDB class: %d\n",
            nrow(traits), nrow(traits_filtered), sum(is.na(traits_filtered$gtdb_class))))
cls_sizes <- table(traits_filtered$gtdb_class, useNA = "no")
cat(sprintf("  GTDB classes: %d (size 1: %d; genomes in size-1 classes: %d; largest: %s = %d)\n",
            length(cls_sizes), sum(cls_sizes == 1), sum(cls_sizes == 1),
            names(which.max(cls_sizes)), max(cls_sizes)))

# ---- as in S02 ----------------------------------
make_bins <- function(other_auxos) {
  factor(
    case_when(
      other_auxos == 0       ~ "0",
      other_auxos %in% 1:2   ~ "1-2",
      other_auxos %in% 3:4   ~ "3-4",
      other_auxos %in% 5:6   ~ "5-6",
      other_auxos %in% 7:8   ~ "7-8",
      other_auxos %in% 9:10  ~ "9-10",
      other_auxos %in% 11:12 ~ "11-12",
      other_auxos >= 13      ~ "13+"
    ),
    levels = BIN_LEVELS
  )
}
drop_monomorphic <- function(d, resp) {
  if (length(unique(d$Y0)) < 2) { warning("Skipping ", resp, ": no variation"); return(NULL) }
  bin_variation <- d %>% group_by(other_auxos_bin) %>%
    summarise(n_vals = n_distinct(Y0), .groups = "drop")
  valid_bins <- bin_variation %>% filter(n_vals > 1) %>% pull(other_auxos_bin)
  if (length(valid_bins) < 2) { warning("Skipping ", resp, ": < 2 informative bins"); return(NULL) }
  d %>% filter(other_auxos_bin %in% valid_bins) %>%
    mutate(other_auxos_bin = droplevels(other_auxos_bin))
}
build_observed <- function(resp) {
  d <- traits_filtered
  d$other_auxos     <- d$sum_auxos - as.integer(d[[resp]] == 0)
  d$other_auxos_bin <- make_bins(d$other_auxos)
  d$Y0              <- as.integer(d[[resp]] == 0)
  d
}
obs_data <- setNames(lapply(responses, function(r) drop_monomorphic(build_observed(r), r)),
                     responses)

F_FULL <- Y0 ~ other_auxos_bin + (1 | phylo)
F_NULL <- Y0 ~ 1 + (1 | phylo)

# Global baseline over ALL mags_tree genomes, as in S02 (for the span statistic)
global_prob <- sapply(responses, function(r) mean(traits[[r]] == 0))

# ---------------------------------------------------------------------------
# Within-class permutation: shuffle x among genomes of the same GTDB class.
# Genomes in a size-1 class, or with no class, keep their value.
# ---------------------------------------------------------------------------
class_groups <- split(seq_len(nrow(traits_filtered)), traits_filtered$gtdb_class)  # NA dropped
class_groups <- Filter(function(ix) length(ix) > 1, class_groups)
permute_within <- function(x) {
  for (ix in class_groups) x[ix] <- x[ix[sample.int(length(ix))]]
  x
}

# ===========================================================================
# PGLMM fitting: cache holds extracted numbers only (memory fix, see header)
# ===========================================================================
summarise_fit <- function(fit) {
  list(B = fit$B, B.cov = as.matrix(fit$B.cov), B.zscore = fit$B.zscore,
       logLik = as.numeric(fit$logLik), ss = fit$ss, convcode = fit$convcode,
       niter = fit$niter, REML = fit$REML, n = nrow(fit$X))
}
fit_pglmm_cached <- function(key, formula, d, REML) {
  cache <- file.path(CACHE_DIR, paste0(key, ".rds"))
  if (file.exists(cache)) {
    res <- readRDS(cache)
    if (!is.null(res$fit) && identical(res$n, nrow(d)) &&
        identical(res$formula, deparse(formula)) && identical(res$REML, REML)) return(res)
  }
  msgs <- character(0)
  t0 <- Sys.time()
  fit <- tryCatch(
    withCallingHandlers(
      pglmm(formula, data = d, family = "binomial",
            cov_ranef = list(phylo = tree), REML = REML, verbose = FALSE),
      warning = function(w) {
        m <- conditionMessage(w)
        if (!grepl("dgTMatrix|deprecated|veraltet", m)) msgs <<- c(msgs, m)
        invokeRestart("muffleWarning")
      }),
    error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL })
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res <- list(fit = if (is.null(fit)) NULL else summarise_fit(fit),
              secs = secs, messages = msgs, n = nrow(d),
              formula = deparse(formula), REML = REML)
  rm(fit); gc(verbose = FALSE)
  saveRDS(res, cache)
  res
}

# Log2-enrichment span of a fitted bin model (S02 extract_probs + shuf_summary)
span_from_B <- function(B, resp) {
  b <- as.numeric(B)
  logit <- c(b[1], b[1] + b[-1])
  l2 <- log2(plogis(logit) / global_prob[[resp]])
  c(span = max(l2) - min(l2), max_abs = max(abs(l2)))
}

# ===========================================================================
# PART B2 first (cheap): GLM permutation null distributions
# ===========================================================================
# Fast equivalents of build -> (permute) -> drop_monomorphic -> glm, checked
# against the S02 functions on the observed data below.
glm_stat <- function(bin, y) {
  tab <- table(bin, factor(y, levels = 0:1))
  valid <- rownames(tab)[tab[, "0"] > 0 & tab[, "1"] > 0]
  if (length(unique(y)) < 2 || length(valid) < 2) return(NULL)
  keep <- bin %in% valid
  X <- model.matrix(~ droplevels(bin[keep]))
  f <- suppressWarnings(glm.fit(X, y[keep], family = binomial()))
  list(dev = f$null.deviance - f$deviance, df = ncol(X) - 1, b = f$coefficients)
}

glm_one <- function(resp) {
  d  <- build_observed(resp)
  x0 <- d$other_auxos_bin; y <- d$Y0
  stat <- function(x) {
    r <- glm_stat(x, y)
    if (is.null(r)) return(c(dev = NA_real_, span = NA_real_, df = NA_real_))
    c(dev = r$dev, span = span_from_B(r$b, resp)[["span"]], df = r$df)
  }
  obs <- stat(x0)
  # check the fast path against S02's drop + glm on the observed data
  od <- obs_data[[resp]]
  g  <- glm(Y0 ~ other_auxos_bin, family = binomial, data = od)
  stopifnot(abs((g$null.deviance - g$deviance) - obs[["dev"]]) < 1e-6,
            obs[["df"]] == nlevels(od$other_auxos_bin) - 1)
  i <- match(resp, responses)
  set.seed(1100 + i); within <- t(replicate(N_PERM, stat(permute_within(x0))))
  set.seed(2200 + i); free   <- t(replicate(N_PERM, stat(sample(x0))))
  list(resp = resp, obs = obs, within = within, free = free)
}

cat(sprintf("\n[B2] GLM permutations: %d within-class + %d free per AA\n", N_PERM, N_PERM))
t0 <- Sys.time()
glm_res <- mclapply(responses, glm_one, mc.cores = N_CORES, mc.preschedule = FALSE)
names(glm_res) <- responses
cat(sprintf("[B2] done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

emp_p <- function(null, obs) (1 + sum(null >= obs, na.rm = TRUE)) / (1 + sum(!is.na(null)))
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
perm_glm <- map_dfr(glm_res, function(r) {
  o <- r$obs
  tibble(AminoAcid = r$resp, model = "GLM (binomial, no phylogeny)",
         n_perm = N_PERM, df_obs = o[["df"]],
         obs_LRT_dev = o[["dev"]],
         within_LRT_q50 = q(r$within[, "dev"], .5), within_LRT_q95 = q(r$within[, "dev"], .95),
         within_LRT_q99 = q(r$within[, "dev"], .99), within_LRT_max = max(r$within[, "dev"], na.rm = TRUE),
         free_LRT_q50 = q(r$free[, "dev"], .5), free_LRT_q95 = q(r$free[, "dev"], .95),
         free_LRT_q99 = q(r$free[, "dev"], .99), free_LRT_max = max(r$free[, "dev"], na.rm = TRUE),
         p_emp_within = emp_p(r$within[, "dev"], o[["dev"]]),
         p_emp_free   = emp_p(r$free[, "dev"], o[["dev"]]),
         obs_over_within_q95 = o[["dev"]] / q(r$within[, "dev"], .95),
         obs_over_free_q95   = o[["dev"]] / q(r$free[, "dev"], .95),
         obs_log2_span = o[["span"]],
         within_span_q50 = q(r$within[, "span"], .5), within_span_q95 = q(r$within[, "span"], .95),
         within_span_max = max(r$within[, "span"], na.rm = TRUE),
         free_span_q50 = q(r$free[, "span"], .5), free_span_q95 = q(r$free[, "span"], .95),
         free_span_max = max(r$free[, "span"], na.rm = TRUE),
         p_emp_span_within = emp_p(r$within[, "span"], o[["span"]]),
         p_emp_span_free   = emp_p(r$free[, "span"], o[["span"]]),
         n_perm_failed_within = sum(is.na(r$within[, "dev"])),
         n_perm_failed_free   = sum(is.na(r$free[, "dev"])))
}) %>%
  mutate(p_emp_within_BH = p.adjust(p_emp_within, "BH"),
         p_emp_free_BH   = p.adjust(p_emp_free, "BH"),
         seed_within = 1100 + match(AminoAcid, responses),
         seed_free   = 2200 + match(AminoAcid, responses))
write_tsv(perm_glm, file.path(OUT_TABLES, "s11_perm_glm_null.tsv"))
cat("\n=== [B2, GLM] observed LRT deviance vs within-class / free permutation nulls ===\n")
print(as.data.frame(perm_glm %>% dplyr::select(AminoAcid, obs_LRT_dev, within_LRT_q95, within_LRT_max,
                                               free_LRT_q95, p_emp_within, p_emp_free,
                                               obs_log2_span, within_span_q95, free_span_q95)),
      row.names = FALSE, digits = 4)

# Long null table for the figure (kept with the models)
null_long <- map_dfr(glm_res, function(r) bind_rows(
  tibble(AminoAcid = r$resp, null = "within GTDB class", LRT_dev = r$within[, "dev"], span = r$within[, "span"]),
  tibble(AminoAcid = r$resp, null = "free",              LRT_dev = r$free[, "dev"],   span = r$free[, "span"])))
saveRDS(null_long, file.path(OUT_MODELS, "s11_perm_glm_null_draws.rds"))

fig_df <- null_long %>% mutate(AA = factor(str_remove(AminoAcid, "^L\\."),
                                           levels = str_remove(rev(responses_ordered), "^L\\.")))
obs_df <- perm_glm %>% mutate(AA = factor(str_remove(AminoAcid, "^L\\."), levels = levels(fig_df$AA)))
p_fig <- ggplot(fig_df, aes(y = AA, x = pmax(LRT_dev, 0.1), fill = null)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3, position = position_dodge(width = 0.75),
               width = 0.6) +
  geom_point(data = obs_df, aes(y = AA, x = obs_LRT_dev), inherit.aes = FALSE,
             shape = 23, size = 2.4, fill = "#B3573B", colour = "grey15") +
  scale_x_log10() +
  scale_fill_manual(values = c("free" = "grey80", "within GTDB class" = "#5B859E"),
                    name = "Permutation null\n(999 each)") +
  theme_minimal(base_size = 10) +
  labs(title = sprintf("Burden-identity association vs permutation nulls (GLM, %s)", TAG),
       subtitle = "Diamond: observed LRT deviance, glm(Y0 ~ other_auxos_bin, binomial)",
       x = "LRT deviance (log scale)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), legend.position = "right")
ggsave(file.path(OUT_FIGS, "s11_perm_null_vs_observed.pdf"), p_fig, width = 8, height = 7)

# ===========================================================================
# PGLMM jobs: Part A (ML full + ML null) and Part B1 (within-class mirror)
# ===========================================================================
# B1 datasets: S02's shuffle with sample() -> permute_within(). Built
# sequentially after one set.seed(123), in `responses` order.
set.seed(123)
wshuf_data <- list()
for (resp in responses) {
  traits_shuf <- traits_filtered
  traits_shuf$other_auxos <- traits_shuf$sum_auxos - as.integer(traits_shuf[[resp]] == 0)
  traits_shuf$other_auxos_bin <- make_bins(traits_shuf$other_auxos)
  traits_shuf$other_auxos_bin <- permute_within(traits_shuf$other_auxos_bin)  # S02: sample()
  traits_shuf$Y0 <- as.integer(traits_shuf[[resp]] == 0)
  wshuf_data[[resp]] <- drop_monomorphic(traits_shuf, resp)
}

jobs <- list()
if (RUN_A) jobs <- c(jobs,
  lapply(responses, function(r) list(key = paste0(TAG, "_MLfull_", r), resp = r, model = "ML_full",
                                     formula = F_FULL, d = obs_data[[r]], REML = FALSE)),
  lapply(responses, function(r) list(key = paste0(TAG, "_MLnull_", r), resp = r, model = "ML_null",
                                     formula = F_NULL, d = obs_data[[r]], REML = FALSE)))
if (RUN_MIRROR) jobs <- c(jobs,
  lapply(responses, function(r) list(key = paste0(TAG, "_wshuf_", r), resp = r, model = "within_shuffled",
                                     formula = F_FULL, d = wshuf_data[[r]], REML = TRUE)))
jobs <- Filter(function(j) !is.null(j$d), jobs)

cat(sprintf("\nFitting %d pglmm models on %d workers (cache: %s)\n", length(jobs), N_CORES, CACHE_DIR))
t_all <- Sys.time()
invisible(mclapply(jobs, function(j) {
  r <- fit_pglmm_cached(j$key, j$formula, j$d, j$REML)
  message(sprintf("  %s %-15s %-16s %7.1f s%s", format(Sys.time(), "%H:%M"), j$model, j$resp, r$secs,
                  if (is.null(r$fit)) paste("  FAILED:", r$messages[1]) else ""))
  !is.null(r$fit)
}, mc.cores = N_CORES, mc.preschedule = FALSE))
cat(sprintf("All fits done in %.1f min\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))

res <- lapply(jobs, function(j) readRDS(file.path(CACHE_DIR, paste0(j$key, ".rds"))))
if (!length(jobs)) { cat("No PGLMM jobs requested.\nS11 DONE\n"); quit(save = "no") }
diag_all <- map2_dfr(res, jobs, function(r, j) {
  f <- r$fit
  tibble(AminoAcid = j$resp, model = j$model, REML = j$REML, fitted = !is.null(f),
         n = if (is.null(f)) NA else f$n, n_coef = if (is.null(f)) NA else nrow(f$B),
         logLik = if (is.null(f)) NA else f$logLik,
         s2_phylo = if (is.null(f)) NA else as.numeric(f$ss[1]^2),
         convcode = if (is.null(f)) NA else paste(f$convcode, collapse = ","),
         seconds = r$secs, messages = paste(r$messages, collapse = " | "))
})
write_tsv(diag_all, file.path(OUT_MODELS, "S11_pglmm_diagnostics.tsv"))
get_fit <- function(model, resp) {
  i <- which(vapply(jobs, function(j) j$model == model && j$resp == resp, logical(1)))
  if (length(i)) res[[i]]$fit else NULL
}

# S02 outputs for comparison
s02_lrt  <- read_csv(file.path(OUT_MODELS, "script08_lrt_significance.csv"), show_col_types = FALSE)
s02_diag <- read_tsv(file.path(OUT_MODELS, "S02_pglmm_identity_diagnostics.tsv"), show_col_types = FALSE)
s02_s7   <- read_tsv(file.path(OUT_TABLES, "table_s7_pglmm_coefs.tsv"), show_col_types = FALSE)

# ===========================================================================
# PART A table
# ===========================================================================
if (RUN_A) {
  ml_lrt <- map_dfr(responses, function(resp) {
    ff <- get_fit("ML_full", resp); fn <- get_fit("ML_null", resp)
    od <- obs_data[[resp]]
    g1 <- glm(Y0 ~ other_auxos_bin, family = binomial, data = od)
    g0 <- glm(Y0 ~ 1, family = binomial, data = od)
    s2r <- s02_diag %>% filter(label == resp)
    lr  <- s02_lrt %>% filter(AminoAcid == resp)
    est_reml <- s02_s7 %>% filter(`Amino acid` == str_remove(resp, "^L\\.")) %>% pull(`Estimate (log-odds)`)
    if (is.null(ff) || is.null(fn)) return(tibble(AminoAcid = resp, fitted = FALSE))
    stopifnot(ff$n == fn$n, ff$n == nrow(od))
    lrt <- 2 * (ff$logLik - fn$logLik); df <- nrow(ff$B) - nrow(fn$B)
    tibble(AminoAcid = resp, fitted = TRUE, n = ff$n, df = df,
           logLik_full_ML = ff$logLik, logLik_null_ML = fn$logLik,
           LRT_ML = lrt, p_ML = pchisq(lrt, df, lower.tail = FALSE),
           log10_p_ML = pchisq(lrt, df, lower.tail = FALSE, log.p = TRUE) / log(10),
           s2_full_ML = as.numeric(ff$ss[1]^2), s2_null_ML = as.numeric(fn$ss[1]^2),
           convcode_full_ML = paste(ff$convcode, collapse = ","),
           convcode_null_ML = paste(fn$convcode, collapse = ","),
           LRT_REML_S02 = lr$LRT_Chisq, p_adj_REML_S02 = lr$p_adj,
           s2_full_REML_S02 = s2r$s2_phylo[s2r$model == "full"],
           s2_null_REML_S02 = s2r$s2_phylo[s2r$model == "null"],
           LRT_glm = g1$null.deviance - g1$deviance,
           logLik_full_glm = as.numeric(logLik(g1)), logLik_null_glm = as.numeric(logLik(g0)),
           max_abs_dB_ML_vs_REML = max(abs(round(as.numeric(ff$B), 3) - est_reml)),
           max_abs_dB_ML_vs_glm  = max(abs(as.numeric(ff$B) - coef(g1))))
  }) %>%
    mutate(p_adj_ML = p.adjust(p_ML, "BH"),
           log10_p_adj_ML_upper = pmin(log10_p_ML + log10(16), 0),
           Significant_ML_BH = p_adj_ML < 0.05) %>%
    relocate(p_adj_ML, .after = p_ML)
  write_tsv(ml_lrt, file.path(OUT_TABLES, "s11_ml_lrt.tsv"))
  cat("\n=== [A, PGLMM] ML LRT (REML = FALSE) vs S02 REML LRT ===\n")
  print(as.data.frame(ml_lrt %>% dplyr::select(AminoAcid, df, LRT_ML, log10_p_ML, p_adj_ML,
                                               s2_full_ML, s2_null_ML, LRT_REML_S02, LRT_glm,
                                               s2_full_REML_S02, max_abs_dB_ML_vs_glm)),
        row.names = FALSE, digits = 5)
}

# ===========================================================================
# PART B1 table: within-class PGLMM mirror of S02's shuffled control
# ===========================================================================
if (RUN_MIRROR) {
  s02_obs  <- read_csv(file.path(OUT_MODELS, "script08_log2_enrichment.csv"), show_col_types = FALSE)
  s02_shuf <- read_tsv(file.path(OUT_MODELS, "S02_shuffled_log2_enrichment.tsv"), show_col_types = FALSE)
  span_tbl <- function(df) df %>% group_by(AA) %>%
    summarise(span = max(log2_enrichment) - min(log2_enrichment),
              max_abs = max(abs(log2_enrichment)), .groups = "drop")
  obs_span  <- span_tbl(s02_obs)
  free_span <- span_tbl(s02_shuf)
  perm_pglmm <- map_dfr(responses, function(resp) {
    fw <- get_fit("within_shuffled", resp)
    if (is.null(fw)) return(tibble(AminoAcid = resp, fitted = FALSE))
    sp <- span_from_B(fw$B, resp)
    tibble(AminoAcid = resp, model = "PGLMM (REML, as S02)", fitted = TRUE, n = fw$n,
           bins_fitted = paste(sub("other_auxos_bin", "", rownames(fw$B))[-1], collapse = ","),
           obs_log2_span = obs_span$span[obs_span$AA == resp],
           within_shuf_log2_span = sp[["span"]],
           free_shuf_log2_span_S02 = free_span$span[free_span$AA == resp],
           obs_max_abs_log2 = obs_span$max_abs[obs_span$AA == resp],
           within_shuf_max_abs_log2 = sp[["max_abs"]],
           free_shuf_max_abs_log2_S02 = free_span$max_abs[free_span$AA == resp],
           within_shuf_s2 = as.numeric(fw$ss[1]^2),
           within_shuf_logLik = fw$logLik,
           within_shuf_max_abs_z = max(abs(fw$B.zscore[-1, 1])))
  })
  write_tsv(perm_pglmm, file.path(OUT_TABLES, "s11_restricted_perm_pglmm.tsv"))
  cat("\n=== [B1, PGLMM] log2-enrichment span: observed vs within-class shuffle vs S02 free shuffle ===\n")
  print(as.data.frame(perm_pglmm %>% dplyr::select(AminoAcid, obs_log2_span, within_shuf_log2_span,
                                                   free_shuf_log2_span_S02, within_shuf_s2)),
        row.names = FALSE, digits = 4)

  # Per-bin log2 enrichment of the within-class shuffled fits
  wl <- map_dfr(responses, function(resp) {
    fw <- get_fit("within_shuffled", resp); if (is.null(fw)) return(NULL)
    b <- as.numeric(fw$B)
    tibble(AA = resp, bin_label = c("0", sub("other_auxos_bin", "", rownames(fw$B))[-1]),
           prob_bin = plogis(c(b[1], b[1] + b[-1])), global_prob = global_prob[[resp]]) %>%
      mutate(log2_enrichment = log2(prob_bin / global_prob))
  })
  write_tsv(wl, file.path(OUT_MODELS, "s11_within_class_shuffled_log2_enrichment.tsv"))
}

cat("\n", strrep("-", 70), "\n", sep = "")
if (nrow(diag_all)) print(as.data.frame(diag_all %>% dplyr::select(-messages)), row.names = FALSE)
cat("S11 DONE\n")
