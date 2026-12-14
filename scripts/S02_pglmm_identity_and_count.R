# S02_pglmm_identity_and_count.R
#
# Figure 5c, Tables S7, S8a, S8b.
#
# For each amino acid: a binomial PGLMM (phyr::pglmm, package defaults: REML,
# frequentist PQL, optimizer nelder-mead-nlopt) of auxotrophy (Y0 = 1 if the
# column is 0) on the binned leave-one-out count of OTHER auxotrophies, with a
# phylogenetic random intercept. LRT against an intercept-only PGLMM on the
# same observations, BH-adjusted across amino acids.
#
# COHORT: mags_tree (tree_mags_tree.nwk), rescaled with rescale_tree_as_submitted().
# (phyr standardises the tree covariance internally, so the rescaling has no
# numerical effect here; it is applied for consistency.)
#
# SHUFFLED CONTROL: permutes the bin labels freely across genomes, which removes
# phylogenetic structure as well as the bin-identity association. The primary
# inference is the PGLMM LRT. S11_pglmm_robustness.R repeats the control with
# permutation restricted to within GTDB classes.
#
# Environment:
#   AUXO_THRESHOLD = 85 | 95
#   S02_MODE       = "full" (default) | "time" (fit one amino acid and stop)
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript S02_pglmm_identity_and_count.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phyr)
  library(scales)
  library(patchwork)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

MODE      <- Sys.getenv("S02_MODE", "full")
N_CORES   <- 2L                         # brief rule 7: at most 2 workers
CACHE_DIR <- file.path(OUT_MODELS, "S02_pglmm_cache")
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

# Fitting order; the shuffle seed stream follows this order
responses <- c("L.Lysine", "L.Isoleucine", "L.Arginine", "L.Glutamine", "L.Serine",
               "L.Methionine", "L.Tryptophan", "L.Phenylalanine", "L.Tyrosine",
               "L.Cysteine", "L.Leucine", "L.Histidine", "L.Proline", "L.Asparagine",
               "L.Valine", "L.Threonine")
# Display order
responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)
BIN_LEVELS         <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13+")
bin_levels_ordered <- BIN_LEVELS
bin_midpoints      <- c( 0.0, 1.5, 3.5, 5.5, 7.5, 9.5, 11.5, 14.0)

# ===========================================================================
# Data -- genome set read from the cohort, never re-derived
# ===========================================================================
cohort_path <- file.path(COHORT_DIR, "mags_tree.tsv")
tree_path   <- file.path(COHORT_DIR, "tree_mags_tree.nwk")

traits <- read_tsv(cohort_path, show_col_types = FALSE)
stopifnot(!anyNA(traits[responses]))
# Sum_auxos = 16 - sum(L.*). Cohort carries it; assert it is identical.
stopifnot(all(traits$sum_auxos == 16 - rowSums(traits[responses])))

tree <- read.tree(tree_path)
tree <- rescale_tree_as_submitted(tree)     # full-tree height, as submitted
stopifnot(setequal(tree$tip.label, traits$GCF))

traits <- traits %>% column_to_rownames("GCF")
traits$phylo <- rownames(traits)

# Drop sum_auxos == 16 (model's own subsetting)
traits_filtered <- traits %>% filter(sum_auxos <= 15)

cat(sprintf("  mags_tree: %d genomes, %d tips; sum_auxos <= 15: %d\n",
            nrow(traits), Ntip(tree), nrow(traits_filtered)))

# --- LOO bin construction ----------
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

# Monomorphic-bin drop (returns NULL if the amino acid does not vary).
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

# n per bin BEFORE the monomorphic drop
bin_counts <- map_dfr(responses, function(resp) {
  d <- build_observed(resp)
  d %>% group_by(other_auxos_bin, .drop = FALSE) %>%
    summarise(n = n(), n_auxotrophic = sum(Y0), .groups = "drop") %>%
    mutate(AA = resp,
           kept = n_auxotrophic > 0 & n_auxotrophic < n)   # monomorphic or empty -> dropped
}) %>% dplyr::select(AA, bin = other_auxos_bin, n, n_auxotrophic, kept)
write_tsv(bin_counts, file.path(OUT_TABLES, "S02_n_per_bin.tsv"))

obs_data <- setNames(lapply(responses, function(r) drop_monomorphic(build_observed(r), r)),
                     responses)

# ===========================================================================
# Fitting with cache + timing
# ===========================================================================
fit_pglmm_cached <- function(key, formula, d) {
  cache <- file.path(CACHE_DIR, paste0(key, ".rds"))
  if (file.exists(cache)) {
    res <- readRDS(cache)
    # failed fits (e.g. out of memory on the shared machine) are refitted
    if (!is.null(res$fit) && identical(res$n, nrow(d)) &&
        identical(res$formula, deparse(formula))) return(res)
  }
  msgs <- character(0)
  t0 <- Sys.time()
  fit <- tryCatch(
    withCallingHandlers(
      pglmm(formula, data = d, family = "binomial",
            cov_ranef = list(phylo = tree), verbose = FALSE),
      warning = function(w) {
        m <- conditionMessage(w)
        if (!grepl("dgTMatrix|deprecated|veraltet", m)) msgs <<- c(msgs, m)
        invokeRestart("muffleWarning")
      }),
    error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL })
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res <- list(fit = fit, secs = secs, messages = msgs, n = nrow(d),
              formula = deparse(formula))
  saveRDS(res, cache)
  res
}

pglmm_diag <- function(res, label, model) {
  f <- res$fit
  if (is.null(f)) return(tibble(label = label, model = model, fitted = FALSE,
                                seconds = res$secs,
                                messages = paste(res$messages, collapse = " | ")))
  tibble(label = label, model = model, fitted = TRUE,
         n = nrow(f$X), n_coef = nrow(f$B),
         bins = paste(sub("other_auxos_bin", "", rownames(f$B))[-1], collapse = ","),
         logLik = as.numeric(f$logLik),
         s2_phylo = as.numeric(f$ss[1]^2),
         convcode = paste(f$convcode, collapse = ","),
         niter = paste(f$niter, collapse = ","),
         REML = f$REML, bayes = f$bayes,
         max_abs_B = max(abs(f$B[, 1])),
         seconds = res$secs,
         warned = length(res$messages) > 0,
         messages = paste(res$messages, collapse = " | "))
}

F_FULL <- Y0 ~ other_auxos_bin + (1 | phylo)
F_NULL <- Y0 ~ 1 + (1 | phylo)

# ---------------------------------------------------------------------------
# Timing mode: one amino acid, full + null, then stop
# ---------------------------------------------------------------------------
if (MODE == "time") {
  resp <- Sys.getenv("S02_TIME_AA", "L.Serine")
  cat(sprintf("\n[time] %s, n = %d\n", resp, nrow(obs_data[[resp]])))
  rf <- fit_pglmm_cached(paste0(TAG, "_full_", resp), F_FULL, obs_data[[resp]])
  cat(sprintf("[time] full model: %.1f s\n", rf$secs))
  rn <- fit_pglmm_cached(paste0(TAG, "_null_", resp), F_NULL, obs_data[[resp]])
  cat(sprintf("[time] null model: %.1f s\n", rn$secs))
  print(pglmm_diag(rf, resp, "full")); print(pglmm_diag(rn, resp, "null"))
  print(rf$fit$B)
  quit(save = "no")
}

# ---------------------------------------------------------------------------
# Shuffled-control datasets, built sequentially so the RNG stream is
# reproducible: set.seed(123) once, then one sample() per amino
# acid in `responses` order. pglmm() does not consume RNG (checked), so
# fitting afterwards in parallel leaves the permutations unchanged.
# ---------------------------------------------------------------------------
set.seed(123)
shuf_data <- list()
for (resp in responses) {
  traits_shuf <- traits_filtered
  traits_shuf$other_auxos <- traits_shuf$sum_auxos - as.integer(traits_shuf[[resp]] == 0)
  traits_shuf$other_auxos_bin <- make_bins(traits_shuf$other_auxos)
  # Free permutation across all genomes (see header).
  traits_shuf$other_auxos_bin <- sample(traits_shuf$other_auxos_bin)
  traits_shuf$Y0 <- as.integer(traits_shuf[[resp]] == 0)
  shuf_data[[resp]] <- drop_monomorphic(traits_shuf, resp)
}

# ---------------------------------------------------------------------------
# All fits: 16 full + 16 null (LRT) + 16 shuffled, 2 workers
# ---------------------------------------------------------------------------
jobs <- c(
  lapply(responses, function(r) list(key = paste0(TAG, "_full_", r), resp = r, model = "full",
                                     formula = F_FULL, d = obs_data[[r]])),
  lapply(responses, function(r) list(key = paste0(TAG, "_null_", r), resp = r, model = "null",
                                     formula = F_NULL, d = obs_data[[r]])),
  lapply(responses, function(r) list(key = paste0(TAG, "_shuf_", r), resp = r, model = "shuffled",
                                     formula = F_FULL, d = shuf_data[[r]]))
)
jobs <- Filter(function(j) !is.null(j$d), jobs)

cat(sprintf("\nFitting %d pglmm models on %d workers (cache: %s)\n",
            length(jobs), N_CORES, CACHE_DIR))
t_all <- Sys.time()
# Workers return only a flag: each fit carries its own 363 MB copy of the
# phylogenetic covariance ($random.effects), and returning 48 of them to the
# parent made later forks inherit ~16 GB and die (R vector memory limit).
invisible(mclapply(jobs, function(j) {
  r <- fit_pglmm_cached(j$key, j$formula, j$d)
  message(sprintf("  %-9s %-16s %7.1f s%s", j$model, j$resp, r$secs,
                  if (is.null(r$fit)) paste("  FAILED:", r$messages[1]) else ""))
  !is.null(r$fit)
}, mc.cores = N_CORES, mc.preschedule = FALSE))
cat(sprintf("All fits done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_all, units = "mins"))))

# Load sequentially from the cache; identical covariance matrices are pointed at
# one shared copy (R copy-on-modify), so the fitted objects stay complete.
shared_re <- list()
fits <- lapply(jobs, function(j) {
  r <- readRDS(file.path(CACHE_DIR, paste0(j$key, ".rds")))
  if (!is.null(r$fit)) {
    hit <- Position(function(s) identical(s, r$fit$random.effects), shared_re)
    if (is.na(hit)) shared_re[[length(shared_re) + 1]] <<- r$fit$random.effects
    else r$fit$random.effects <- shared_re[[hit]]
  }
  gc(verbose = FALSE)
  r
})
cat(sprintf("Distinct covariance matrices across fits: %d\n", length(shared_re)))

diag_all <- bind_rows(map2(fits, jobs, ~ pglmm_diag(.x, .y$resp, .y$model)))
pick <- function(model) {
  idx <- which(vapply(jobs, function(j) j$model == model, logical(1)))
  out <- lapply(fits[idx], `[[`, "fit")
  names(out) <- vapply(jobs[idx], `[[`, character(1), "resp")
  Filter(Negate(is.null), out)
}
model_list_sig  <- pick("full")
model_list_lrt0 <- pick("null")
model_list_null <- pick("shuffled")   # the shuffled models
stopifnot(length(model_list_sig) == length(model_list_lrt0))

# ===========================================================================
# Predicted probabilities and enrichment
# ===========================================================================
# Global baseline over ALL mags_tree genomes (incl. sum_auxos = 16).
global_baselines <- traits %>%
  summarise(across(all_of(responses), ~ mean(. == 0, na.rm = TRUE))) %>%
  pivot_longer(cols = everything(), names_to = "AA", values_to = "global_prob")

extract_probs <- function(mlist) {
  map_dfr(names(mlist), function(resp) {
    fit <- mlist[[resp]]
    int_logit <- fit$B[1, 1]
    data.frame(term = rownames(fit$B), estimate = as.numeric(fit$B[, 1])) %>%
      mutate(AA        = resp,
             logit_val = if_else(term == "(Intercept)", int_logit, int_logit + estimate),
             prob_bin  = 1 / (1 + exp(-logit_val)),
             bin_label = str_remove(term, "other_auxos_bin") %>%
                         str_replace("\\(Intercept\\)", "0"))
  })
}
prob_results <- extract_probs(model_list_sig)

plot_data <- prob_results %>%
  left_join(global_baselines, by = "AA") %>%
  mutate(enrichment = prob_bin / global_prob, log2_enrichment = log2(enrichment)) %>%
  filter(AA %in% responses_ordered) %>%
  mutate(AA        = factor(AA, levels = rev(responses_ordered)),
         bin_label = factor(bin_label, levels = BIN_LEVELS)) %>%
  mutate(log2_capped = pmax(pmin(log2_enrichment, 2), -4))

# --- Heatmap -------------------------------------
p1 <- ggplot(plot_data, aes(x = bin_label, y = AA, fill = log2_capped)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradientn(colors = c("#2E4D6F", "white", "#B3573B"),
                       values = rescale(c(-4, 0, 2)), limits = c(-4, 2),
                       name = "Probability ratio\n(relative to global)",
                       breaks = log2(c(0.0625, 0.25, 1, 4)),
                       labels = c("0.06×", "0.25×", "1× (global)", "4×")) +
  theme_minimal() +
  labs(title = "Enrichment Heatmap (Relative to Global Frequency)",
       x = "Other Auxotrophies (excluding focal AA)", y = "Amino Acid") +
  theme(axis.text.y = element_text(face = "bold", size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(), legend.position = "left")
p2 <- ggplot(global_baselines %>% filter(AA %in% responses_ordered),
             aes(y = factor(AA, levels = rev(responses_ordered)), x = global_prob)) +
  geom_col(fill = "gray80", color = "white", width = 0.8) +
  scale_x_continuous(labels = percent, expand = c(0, 0), limits = c(0, 1)) +
  theme_minimal() + labs(x = "Global % Auxotrophy", y = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(size = 9, face = "bold"))
ggsave(file.path(OUT_FIGS, "S02_auxotrophy_count_heatmap.pdf"),
       p1 + p2 + plot_layout(widths = c(4, 1)), width = 8, height = 7)

# ===========================================================================
# LRT
# ===========================================================================
sig_table <- map_dfr(names(model_list_sig), function(resp) {
  fit_full <- model_list_sig[[resp]]
  fit_null <- model_list_lrt0[[resp]]
  stopifnot(nrow(fit_full$X) == nrow(fit_null$X))
  lrt_stat <- 2 * (fit_full$logLik - fit_null$logLik)
  df_diff  <- nrow(fit_full$B) - nrow(fit_null$B)
  tibble(AminoAcid   = resp,
         global_prev = global_baselines$global_prob[global_baselines$AA == resp],
         n           = nrow(fit_full$X),
         logLik_full = fit_full$logLik,
         logLik_null = fit_null$logLik,
         LRT_Chisq   = lrt_stat,
         df          = df_diff,
         p_value     = pchisq(lrt_stat, df = df_diff, lower.tail = FALSE),
         AIC_full    = -2 * fit_full$logLik + 2 * nrow(fit_full$B),
         AIC_null    = -2 * fit_null$logLik + 2 * nrow(fit_null$B))
}) %>%
  mutate(delta_AIC = AIC_null - AIC_full,
         p_adj = p.adjust(p_value, method = "BH"),
         Significant = ifelse(p_value < 0.05, "Yes", "No")) %>%
  arrange(p_value)

cat("\n=== LRT: full bin model vs phylogenetic intercept-only ===\n")
print(as.data.frame(sig_table %>% dplyr::select(AminoAcid, n, LRT_Chisq, df, p_value,
                                                p_adj, delta_AIC)), row.names = FALSE)
write_csv(sig_table, file.path(OUT_MODELS, "script08_lrt_significance.csv"))

# ===========================================================================
# Crossover + fold-range
# ===========================================================================
results_quant <- map_dfr(responses, function(resp) {
  aa_df   <- plot_data %>% filter(AA == resp) %>% arrange(bin_label)
  aa_vals <- aa_df$log2_enrichment
  aa_range <- 2^(max(aa_vals, na.rm = TRUE) - min(aa_vals, na.rm = TRUE))
  daic <- sig_table %>% filter(AminoAcid == resp) %>% pull(delta_AIC)
  # NB: indexes bin_levels_ordered by POSITION in
  # aa_vals, which assumes that no LOW bin was dropped (only
  # 13+ ever is; checked below). If no bin reaches 0 it assigns the
  # last bin ("13+"), i.e. the AA is depleted everywhere.
  idx  <- which(aa_vals >= 0)[1]
  xbin <- if (is.na(idx)) bin_levels_ordered[length(bin_levels_ordered)] else bin_levels_ordered[idx]
  xmid <- if (is.na(idx)) bin_midpoints[length(bin_midpoints)]           else bin_midpoints[idx]
  tibble(AA = resp, delta_AIC = daic, range_enrichment = aa_range,
         crossover_bin = xbin, crossover_mid = xmid,
         crossover_never_reached = is.na(idx),
         first_bin_fitted = as.character(aa_df$bin_label[1]))
}) %>% arrange(crossover_mid)
stopifnot(all(results_quant$first_bin_fitted == "0"))   # positional indexing is safe

cat("\n=== Crossover / fold-range / delta AIC ===\n")
print(as.data.frame(results_quant), row.names = FALSE)

# Figure 5c crossover uses the LAST AVAILABLE bin as the
# fallback, the table uses "13+"; and the range endpoints are the
# first and last AVAILABLE bins. SI S8.4 instead defines Range = L(13+) - L(1-2).
range_defs <- plot_data %>% arrange(AA, bin_label) %>% group_by(AA) %>%
  summarise(
    fig5c_crossover = { i <- which(log2_enrichment >= 0)[1]
                        if (is.na(i)) as.character(last(bin_label)) else as.character(bin_label[i]) },
    L_bin0      = log2_enrichment[bin_label == "0"],
    L_bin12     = log2_enrichment[bin_label == "1-2"],
    L_last      = last(log2_enrichment),
    last_bin    = as.character(last(bin_label)),
    range_fig5c_0_to_last = L_last - L_bin0,                 # main text / Fig 5c
    range_SI_12_to_13 = if (any(bin_label == "13+"))
                          log2_enrichment[bin_label == "13+"] - L_bin12 else NA_real_,
    prob_bin0 = prob_bin[bin_label == "0"],
    .groups = "drop") %>%
  mutate(AA = as.character(AA))
write_tsv(range_defs, file.path(OUT_TABLES, "S02_enrichment_range_definitions.tsv"))

# ===========================================================================
# Results summary
# ===========================================================================
short <- function(x) str_remove(x, "^L\\.")
cat("\n=== Global auxotrophy prevalence (%, all tree-matched MAGs) ===\n")
global_baselines %>% mutate(AA = short(AA), pct = round(global_prob * 100, 1)) %>%
  arrange(pct) %>% print(n = Inf)
cat("\n=== Predicted P(loss | occurring alone) -- bin '0' ===\n")
plot_data %>% as_tibble() %>% filter(bin_label == "0") %>%
  mutate(AA = short(as.character(AA)), pct = round(prob_bin * 100, 2)) %>%
  dplyr::select(AA, prob_bin_pct = pct) %>% arrange(prob_bin_pct) %>% print(n = Inf)
cat("\n=== AAs grouped by crossover bin ===\n")
results_quant %>% mutate(AA = short(AA)) %>% group_by(crossover_bin) %>%
  summarise(n = n(), AAs = paste(sort(AA), collapse = ", "), .groups = "drop") %>%
  arrange(match(crossover_bin, bin_levels_ordered)) %>% print(n = Inf)
cat("\n=== Full enrichment profile per AA (log2 ratio) ===\n")
plot_data %>% as_tibble() %>% mutate(AA = short(as.character(AA)), log2_enr = round(log2_enrichment, 2)) %>%
  dplyr::select(AA, bin_label, log2_enr) %>%
  pivot_wider(names_from = bin_label, values_from = log2_enr) %>%
  arrange(match(AA, short(rev(responses_ordered)))) %>% print(n = Inf)

# ===========================================================================
# Figure 5c: heatmap + crossover | range | prevalence
# ===========================================================================
auxo_colors <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711")

crossover_data <- plot_data %>% arrange(AA, bin_label) %>% group_by(AA) %>%
  summarise(crossover_bin = {
    idx <- which(log2_enrichment >= 0)[1]
    factor(if (is.na(idx)) as.character(last(bin_label)) else as.character(bin_label[idx]),
           levels = levels(plot_data$bin_label)) }, .groups = "drop")
range_data <- plot_data %>% arrange(AA, bin_label) %>% group_by(AA) %>%
  summarise(low_log2 = first(log2_enrichment), high_log2 = last(log2_enrichment),
            .groups = "drop") %>%
  mutate(AA = factor(AA, levels = levels(plot_data$AA)))

pc1 <- ggplot(plot_data, aes(x = bin_label, y = AA, fill = log2_capped)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_point(data = crossover_data, aes(x = crossover_bin, y = AA), inherit.aes = FALSE,
             shape = 25, fill = "white", color = "grey20", size = 2.2, stroke = 0.5) +
  scale_fill_gradientn(colors = c("#2E4D6F", "white", "#B3573B"),
                       values = rescale(c(-4, 0, 2)), limits = c(-4, 2),
                       name = "Probability ratio\n(relative to global)",
                       breaks = log2(c(0.0625, 0.25, 1, 4)),
                       labels = c("0.06×", "0.25×", "1× (global)", "4×")) +
  theme_minimal() +
  labs(title = "Enrichment of auxotrophy by co-auxotrophy burden",
       x = "Other auxotrophies (excluding focal AA)", y = "Amino Acid") +
  theme(axis.text.y = element_text(face = "bold", size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(), legend.position = "left")
p_range <- ggplot(range_data, aes(y = AA)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = low_log2, xmax = high_log2), height = 0.45,
                 color = "grey35", linewidth = 0.75) +
  geom_point(aes(x = low_log2), shape = 21, fill = "#2E4D6F", color = "white", size = 2.2) +
  geom_point(aes(x = high_log2), shape = 21, fill = "#B3573B", color = "white", size = 2.2) +
  theme_minimal() + labs(x = "Enrichment range\n(log₂, bins 0 → 13+)", y = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
pc2 <- ggplot(global_baselines %>% filter(AA %in% responses_ordered) %>%
                mutate(AA = factor(AA, levels = rev(responses_ordered))),
              aes(y = AA, x = global_prob, fill = AA)) +
  geom_col(color = "white", width = 0.8) +
  scale_fill_manual(values = auxo_colors) +
  scale_x_continuous(labels = percent, expand = c(0, 0), limits = c(0, 1)) +
  theme_minimal() + labs(x = "Global %", y = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "none")
ggsave(file.path(OUT_FIGS, "fig5c_identity_heatmap.pdf"),
       pc1 + p_range + pc2 + plot_layout(widths = c(5, 2, 1)), width = 11, height = 7)

# Crossover lollipop
results_sorted <- results_quant %>% arrange(crossover_mid) %>%
  mutate(AA = factor(AA, levels = AA), AA_short = str_remove(as.character(AA), "^L\\."))
p_lolli <- ggplot(results_sorted, aes(y = AA_short)) +
  geom_vline(xintercept = bin_midpoints, color = "grey92", linewidth = 0.4) +
  geom_segment(aes(x = bin_midpoints[1], xend = crossover_mid, yend = AA_short,
                   color = crossover_mid), linewidth = 0.8) +
  geom_point(aes(x = crossover_mid, color = crossover_mid), size = 4) +
  scale_color_gradient(low = "#2E4D6F", high = "#B3573B", name = "Threshold\n(bin midpoint)") +
  scale_x_continuous(breaks = bin_midpoints, labels = bin_levels_ordered, limits = c(0.5, 15)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank()) +
  labs(title = "Auxotrophy Burden Threshold per Amino Acid",
       subtitle = "First bin where predicted loss rate exceeds global prevalence (log2 enrichment ≥ 0)",
       x = "Auxotrophy count bin", y = NULL)
ggsave(file.path(OUT_FIGS, "S02_crossover_lollipop.pdf"), p_lolli, width = 7, height = 6)

# ===========================================================================
# Shuffled control
# ===========================================================================
null_comparison_data <- extract_probs(model_list_null) %>%
  left_join(global_baselines, by = "AA") %>%
  mutate(log2_enrichment = log2(prob_bin / global_prob), type = "Shuffled",
         log2_capped = pmax(pmin(log2_enrichment, 2), -4),
         AA = factor(AA, levels = rev(responses_ordered)),
         bin_label = factor(bin_label, levels = levels(plot_data$bin_label)))
full_comparison <- bind_rows(plot_data %>% mutate(type = "phylo mixed model"),
                             null_comparison_data)
p_shuf <- ggplot(full_comparison, aes(x = bin_label, y = AA, fill = log2_capped)) +
  geom_tile(color = "white", linewidth = 0.1) + facet_wrap(~type) +
  scale_fill_gradientn(colors = c("#2E4D6F", "white", "#B3573B"),
                       values = rescale(c(-4, 0, 2)), limits = c(-4, 2),
                       name = "Probability ratio\n(relative to global)",
                       breaks = log2(c(0.0625, 0.25, 1, 4)),
                       labels = c("0.06×", "0.25×", "1× (global)", "4×")) +
  theme_minimal() +
  labs(title = "Observed Patterns vs. Shuffled Control", x = "Auxotrophy Count Bin",
       y = "Amino Acid") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(OUT_FIGS, "S02_shuffled_control_heatmap.pdf"), p_shuf, width = 11, height = 7)

shuf_summary <- null_comparison_data %>% group_by(AA) %>%
  summarise(shuf_log2_range = max(log2_enrichment) - min(log2_enrichment),
            shuf_max_abs_log2 = max(abs(log2_enrichment)), .groups = "drop") %>%
  mutate(AA = as.character(AA))
write_tsv(null_comparison_data %>% mutate(AA = as.character(AA), bin_label = as.character(bin_label)) %>%
            dplyr::select(AA, bin_label, estimate, prob_bin, global_prob, log2_enrichment),
          file.path(OUT_MODELS, "S02_shuffled_log2_enrichment.tsv"))
cat("\n=== Shuffled control: log2-enrichment span per AA (should be ~flat) ===\n")
print(as.data.frame(shuf_summary), row.names = FALSE)

# ===========================================================================
# Tables S7, S8a, S8b and the script08_* CSVs
# ===========================================================================
clean_aa  <- function(x) str_remove(x, "^L\\.")
sig_stars <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")

# Table S7. Estimates are fit$B as is (log-odds
# of AUXOTROPHY, Y0 = 1 if column == 0); no negation anywhere. LRT columns are
# taken from this run.
pglmm_coefs <- map_dfr(names(model_list_sig), function(resp) {
  fit <- model_list_sig[[resp]]
  tibble(`Amino acid` = clean_aa(resp),
         Term = str_remove(rownames(fit$B), "sum_auxos_bin") %>%
                str_replace("\\(Intercept\\)", "Intercept (bin 0)"),
         Estimate = as.numeric(fit$B[, 1]),
         StdErr   = as.numeric(sqrt(diag(as.matrix(fit$B.cov)))),
         z        = as.numeric(fit$B.zscore[, 1]))
})
lrt_clean <- sig_table %>% mutate(`Amino acid` = clean_aa(AminoAcid)) %>%
  dplyr::select(`Amino acid`, `LRT χ²` = LRT_Chisq, `LRT df` = df,
                `LRT P` = p_value, `LRT P adj` = p_adj)
s7 <- pglmm_coefs %>%
  dplyr::select(`Amino acid`, Term, `Estimate (log-odds)` = Estimate,
                `Std. error` = StdErr, z) %>%
  left_join(lrt_clean, by = "Amino acid") %>%
  mutate(across(c(`Estimate (log-odds)`, `Std. error`, z), ~ round(., 3)),
         `LRT χ²` = round(`LRT χ²`, 2),
         across(c(`LRT P`, `LRT P adj`), ~ signif(., 3)),
         Sig = sig_stars(`LRT P adj`))
write_tsv(s7, file.path(OUT_TABLES, "table_s7_pglmm_coefs.tsv"))

# Table S8a. The enrichment range is a fold-range (2^span).
s8a <- results_quant %>%
  mutate(AA = gsub("L\\.", "L-", AA),
         burden_pattern = case_when(crossover_mid <= 3  ~ "early-crossover",
                                    crossover_mid <= 5  ~ "moderate-burden",
                                    crossover_mid <= 8  ~ "mid-burden",
                                    crossover_mid <= 11 ~ "high-burden",
                                    TRUE                ~ "extreme-burden")) %>%
  transmute(`Amino acid` = AA, delta_AIC = round(delta_AIC, 1),
            `Enrichment fold-range` = round(range_enrichment, 2),
            `Crossover bin` = crossover_bin, `Crossover mid.` = crossover_mid,
            `Burden pattern` = burden_pattern)
write_tsv(s8a, file.path(OUT_TABLES, "table_s8a_crossover_summary.tsv"))

# Table S8b, from this run's models.
log2_enrich <- prob_results %>% left_join(global_baselines, by = "AA") %>%
  mutate(enrichment = prob_bin / global_prob, log2_enrichment = log2(enrichment),
         log2_enrichment = ifelse(is.infinite(log2_enrichment), 0, log2_enrichment)) %>%
  dplyr::select(AA, bin_label, prob_bin, global_prob, enrichment, log2_enrichment)
write_csv(log2_enrich, file.path(OUT_MODELS, "script08_log2_enrichment.csv"))
s8b <- log2_enrich %>%
  transmute(`Amino acid` = clean_aa(AA), Bin = bin_label,
            `Pred. prob.` = prob_bin, `Global prev.` = global_prob,
            `Enrichment ratio` = enrichment, `Log2 enrichment` = log2_enrichment) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))
write_tsv(s8b, file.path(OUT_TABLES, "table_s8b_enrichment_profiles.tsv"))

write_csv(results_quant %>% left_join(global_baselines, by = "AA"),
          file.path(OUT_MODELS, "script08_thresholds.csv"))

# ===========================================================================
# Save and report
# ===========================================================================
save_model_bundle(
  models = list(full = model_list_sig, null_lrt = model_list_lrt0, shuffled = model_list_null),
  diagnostics = diag_all,
  out_dir = OUT_MODELS,
  name = "S02_pglmm_identity",
  inputs = c(cohort_path, tree_path),
  notes = paste("phyr::pglmm binomial, package defaults (REML = TRUE, frequentist),",
                "Y0 = 1 if auxotrophic; LOO other-auxotrophy bins; monomorphic bins dropped;",
                "shuffled control = free permutation; set.seed(123).")
)

cat("\n", strrep("-", 70), "\n", sep = "")
cat(sprintf("pglmm fits: %d (failed: %d, with warnings: %d)\n", nrow(diag_all),
            sum(!diag_all$fitted), sum(diag_all$warned, na.rm = TRUE)))
print(as.data.frame(diag_all %>% dplyr::select(label, model, n, n_coef, logLik, s2_phylo,
                                               convcode, seconds, warned)), row.names = FALSE)
cat(strrep("-", 70), "\n")
# report_convergence() is phyloglm-specific (btol/eta); pglmm has no btol, so
# the table above is the convergence record.
