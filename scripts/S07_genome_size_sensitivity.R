# S07_genome_size_sensitivity.R
#
# Supplementary Figure S24 (Supplementary Discussion 8). Do the COG-burden
# (Fig 4c) and auxotrophy-identity (Fig 5c) signals survive adding
# log(Genome_Size) as a fixed-effect covariate? Part 2 is superseded in the SI
# by S07b (Figure S19), which uses the bins of the current Figure 5c model.
#
#   Part 1  phylolm(model = "lambda"):
#             z(COG %) ~ sum_auxos_bin              ("orig")
#             z(COG %) ~ sum_auxos_bin + log_gs_c   ("adj")
#           the highest-burden-bin coefficient (13-14) is compared.
#   Part 2  phyr::pglmm binomial:
#             Y0 ~ other_auxos_bin + log_gs_c + (1 | phylo)
#           with leave-one-out bins "1","2-3",...,"12-15", genomes with
#           sum_auxos <= 15, global prevalence = mean(Y0) of the model data,
#           log2 enrichment = log2(p_bin / global).
#
# COHORT: mags_tree (tree_mags_tree.nwk).
#
# COG QUANTITY: raw COG percentage (cog_fractions.tsv), z-scored, not CLR, as in
# 05_cog_vs_burden.R. The z constants come from the >= 85% model set and are
# reused at >= 95%; p-values and lambda are invariant to this.
#
# GENOME-SIZE COVARIATE: log_gs_c = log(Genome_Size), centred and scaled over
# the >= 85% all_high_quality cohort (n = 16,398) and reused at >= 95%, so both
# sets of profiles refer to the same genome size.
#
# REFERENCE FITS FOR PART 2: two models without genome size are fitted:
#   orig_as_submitted : bins and prevalence of the original submission (bins of
#                       sum_auxos, genomes with sum_auxos >= 1)
#   orig_matched      : the adjusted model without log_gs_c, on identical data,
#                       bins and global prevalence (like-for-like)
# One figure is drawn against each.
#
# TREE: rescaled by the height of the full bac120 tree (see paths.R).
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript S07_genome_size_sensitivity.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(phyr)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS, COG_Z_PATH

N_CORES <- 2   # shared machine (brief rule 7)

COG_FRAC_PATH <- "../results/models/cog_fractions.tsv"    # raw %, see header
COHORT_PATH   <- file.path(COHORT_DIR, "mags_tree.tsv")
TREE_PATH     <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
COG_SCALE_BASE <- "../cohorts/c85/mags_tree.tsv"          # COG z base, always c85
GS_SCALE_BASE  <- "../cohorts/c85/all_high_quality.tsv"   # log GS base, always c85
CACHE_DIR <- file.path(OUT_MODELS, "S07_pglmm_cache")
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)
auxo_colors <- c(
  "L.Glutamine" = "#5B859E", "L.Serine" = "#2E4D6F", "L.Asparagine" = "#465D55",
  "L.Lysine" = "#637E4A", "L.Cysteine" = "#235D46", "L.Tyrosine" = "#9E7C62",
  "L.Arginine" = "#CB7456", "L.Leucine" = "#B3573B", "L.Threonine" = "#CF8683",
  "L.Valine" = "#995556", "L.Phenylalanine" = "#854B56", "L.Histidine" = "#A57EA0",
  "L.Isoleucine" = "#69476A", "L.Proline" = "#9C7C50", "L.Methionine" = "#CEAA38",
  "L.Tryptophan" = "#B38711"
)
pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else pdf

# ---------------------------------------------------------------------------
# 0. Cohort, tree, genome-size covariate
# ---------------------------------------------------------------------------
cohort <- read_tsv(COHORT_PATH, show_col_types = FALSE)
L_cols <- grep("^L\\.", names(cohort), value = TRUE)
stopifnot(length(L_cols) == 16, setequal(L_cols, responses_ordered),
          all(rowSums(cohort[, L_cols] == 0) == cohort$sum_auxos),
          !anyNA(cohort$Genome_Size))

gs_base <- read_tsv(GS_SCALE_BASE, show_col_types = FALSE)
stopifnot(nrow(gs_base) == 16398, !anyNA(gs_base$Genome_Size))
GS_MU <- mean(log(gs_base$Genome_Size))
GS_SD <- sd(log(gs_base$Genome_Size))
cohort <- cohort %>%
  mutate(log_genome_size = log(Genome_Size),
         log_gs_c        = (log_genome_size - GS_MU) / GS_SD)
cat(sprintf("  log GS scaling (c85 all_high_quality, n=%d): mean %.5f  sd %.5f\n",
            nrow(gs_base), GS_MU, GS_SD))
cat("  Genome size range (Mb):", round(range(cohort$Genome_Size / 1e6), 2), "\n")

tree_full <- rescale_tree_as_submitted(read.tree(TREE_PATH))
stopifnot(all(cohort$GCF %in% tree_full$tip.label))

# ===========================================================================
# PART 1 -- COG % ~ burden bin (+ log_gs_c), phylolm lambda
# ===========================================================================
cat("\n=== Part 1: COG burden models (Fig S17) ===\n")
BIN_LEVELS <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13-14")
bin_burden <- function(d) {
  d %>%
    mutate(sum_auxos_bin = case_when(
      sum_auxos == 0        ~ "0",
      sum_auxos %in% 1:2    ~ "1-2",
      sum_auxos %in% 3:4    ~ "3-4",
      sum_auxos %in% 5:6    ~ "5-6",
      sum_auxos %in% 7:8    ~ "7-8",
      sum_auxos %in% 9:10   ~ "9-10",
      sum_auxos %in% 11:12  ~ "11-12",
      sum_auxos %in% 13:14  ~ "13-14"
    )) %>%
    mutate(sum_auxos_bin = factor(sum_auxos_bin, levels = BIN_LEVELS),
           sum_auxos_bin = relevel(sum_auxos_bin, ref = "0"))
}

cogf <- read_tsv(COG_FRAC_PATH, show_col_types = FALSE)
traits_cog <- cohort %>% bin_burden() %>% left_join(cogf, by = "genome")
cog_cats <- grep("^cog_", names(traits_cog), value = TRUE)
cog_cats <- setdiff(cog_cats, c("cog_Y", "cog_A", "cog_B", "cog_W", "cog_Z"))
stopifnot(length(cog_cats) == 18)
if (anyNA(traits_cog[, cog_cats])) stop("cohort genomes missing from cog_fractions.tsv")
n_out <- sum(is.na(traits_cog$sum_auxos_bin))
traits_cog <- traits_cog %>% filter(!is.na(sum_auxos_bin))
cat(sprintf("  %d genomes; %d with burden 15-16 outside the bins (dropped); %d modelled\n",
            nrow(cohort), n_out, nrow(traits_cog)))

# z-scaling, constants from the c85 model set
cog_scale_set <- read_tsv(COG_SCALE_BASE, show_col_types = FALSE) %>%
  bin_burden() %>% filter(!is.na(sum_auxos_bin)) %>%
  dplyr::select(genome) %>% left_join(cogf, by = "genome")
cog_means_sds <- tibble(COG = cog_cats,
                        mean = sapply(cog_cats, function(c) mean(cog_scale_set[[c]])),
                        sd   = sapply(cog_cats, function(c) sd(cog_scale_set[[c]])))
stopifnot(max(cog_means_sds$mean) > 1)
for (cc in cog_cats) {
  ms <- cog_means_sds[cog_means_sds$COG == cc, ]
  traits_cog[[cc]] <- (traits_cog[[cc]] - ms$mean) / ms$sd
}

traits_phylo <- traits_cog %>% column_to_rownames("GCF")
tree_sub <- keep.tip(tree_full, rownames(traits_phylo))
traits_phylo <- traits_phylo[tree_sub$tip.label, ]
cat(sprintf("  tree tips: %d\n", length(tree_sub$tip.label)))

cog_models <- list(); cog_diags <- list(); cog_terms <- list(); cog_sens <- list()
for (cog in cog_cats) {
  message("  phylolm ", cog)
  r_o <- fit_phylolm_safe(as.formula(paste(cog, "~ sum_auxos_bin")),
                          data = traits_phylo, phy = tree_sub, model = "lambda")
  r_a <- fit_phylolm_safe(as.formula(paste(cog, "~ sum_auxos_bin + log_gs_c")),
                          data = traits_phylo, phy = tree_sub, model = "lambda")
  cog_diags[[paste0(cog, "_orig")]] <- phylolm_diagnostics(r_o, cog, "orig")
  cog_diags[[paste0(cog, "_adj")]]  <- phylolm_diagnostics(r_a, cog, "adj")
  if (is.null(r_o$fit) || is.null(r_a$fit)) {
    message("    fit failed for ", cog); next
  }
  cog_models[[paste0(cog, "_orig")]] <- r_o$fit
  cog_models[[paste0(cog, "_adj")]]  <- r_a$fit
  for (m in c("orig", "adj")) {
    f <- if (m == "orig") r_o$fit else r_a$fit
    cog_terms[[paste(cog, m)]] <- as.data.frame(summary(f)$coefficients) %>%
      rownames_to_column("Term") %>% mutate(COG = cog, model = m)
  }
  coef_orig <- coef(r_o$fit); coef_adj <- coef(r_a$fit)
  bin_terms <- grep("sum_auxos_bin", names(coef_orig), value = TRUE)
  top_term  <- tail(bin_terms, 1)
  cog_sens[[cog]] <- tibble(COG = cog, top_term = top_term,
                            orig = unname(coef_orig[top_term]),
                            adj  = unname(coef_adj[top_term]),
                            gs_coef = unname(coef_adj["log_gs_c"]))
}
cog_sens_df <- bind_rows(cog_sens)
cog_diags   <- bind_rows(cog_diags)
stopifnot(nrow(cog_sens_df) > 0)

# Additional reporting from the same fits: p-values,
# BH over the 126 bin terms within each model family (as in 05).
cog_terms_df <- bind_rows(cog_terms) %>%
  group_by(model) %>%
  mutate(p_adj = ifelse(grepl("sum_auxos_bin", Term),
                        p.adjust(ifelse(grepl("sum_auxos_bin", Term), p.value, NA), "BH"),
                        NA_real_)) %>%
  ungroup()
top_p <- cog_terms_df %>%
  semi_join(cog_sens_df %>% dplyr::select(COG, Term = top_term), by = c("COG", "Term")) %>%
  dplyr::select(COG, model, p_adj) %>%
  pivot_wider(names_from = model, values_from = p_adj, names_prefix = "p_adj_")
gs_p <- cog_terms_df %>% filter(Term == "log_gs_c") %>%
  dplyr::select(COG, gs_se = StdErr, gs_p = p.value)
cog_sens_df <- cog_sens_df %>% left_join(top_p, by = "COG") %>% left_join(gs_p, by = "COG") %>%
  mutate(orig_pp = orig * cog_means_sds$sd[match(COG, cog_means_sds$COG)],
         adj_pp  = adj  * cog_means_sds$sd[match(COG, cog_means_sds$COG)],
         threshold = THRESHOLD)

cog_r   <- cor(cog_sens_df$orig, cog_sens_df$adj, use = "complete.obs")
cog_mad <- mean(abs(cog_sens_df$orig - cog_sens_df$adj), na.rm = TRUE)
cat(sprintf("  COG categories fitted: %d\n", nrow(cog_sens_df)))
cat(sprintf("  Pearson r (orig vs adj, top bin): %.3f\n", cog_r))
cat(sprintf("  Mean |delta coefficient|        : %.4f\n", cog_mad))
cat(sprintf("  Genome size coefficient range   : [%.3f, %.3f]\n",
            min(cog_sens_df$gs_coef), max(cog_sens_df$gs_coef)))

write_tsv(cog_sens_df,  file.path(OUT_TABLES, "S07_cog_topbin_orig_vs_adj.tsv"))
write_tsv(cog_terms_df, file.path(OUT_TABLES, "S07_cog_all_terms_orig_vs_adj.tsv"))
write_tsv(cog_means_sds, file.path(OUT_MODELS, "S07_cog_response_scaling.tsv"))

# Figure S17
p_cog <- ggplot(cog_sens_df, aes(x = orig, y = adj, label = COG)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 3, colour = "#2E4D6F", alpha = 0.8) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = 20, colour = "grey30") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  labs(
    title    = "COG burden coefficients: original vs genome-size-adjusted",
    subtitle = "Highest burden bin coefficient (phylolm); dashed line = 1:1",
    x        = "Original coefficient",
    y        = "Size-adjusted coefficient (+log genome size)"
  )
ggsave(file.path(OUT_FIGS, "supp_genome_size_sens_cog.pdf"), plot = p_cog,
       device = pdf_dev, width = 7, height = 6)
ggsave(file.path(OUT_FIGS, "supp_genome_size_sens_cog.svg"), plot = p_cog,
       device = svglite::svglite, width = 7, height = 6)

save_model_bundle(
  cog_models, cog_diags, OUT_MODELS, "S07_cog_gs",
  inputs = c(COHORT_PATH, TREE_PATH, COG_FRAC_PATH, COG_SCALE_BASE, GS_SCALE_BASE),
  notes = paste("phylolm lambda: z(COG %) ~ burden bin [+ log_gs_c];",
                "COG z from c85 mags_tree model set; log GS scaled on c85 all_high_quality;",
                "burden 15-16 dropped (outside bins)")
)

# ===========================================================================
# PART 2 -- auxotrophy identity pglmm (+ log_gs_c)
# ===========================================================================
cat("\n=== Part 2: identity pglmm (Fig S18) ===\n")
bin_breaks <- c(-Inf, 1, 3, 5, 7, 9, 11, Inf)
bin_labels <- c("1", "2-3", "4-5", "6-7", "8-9", "10-11", "12-15")

# Adjusted model data: sum_auxos <= 15
traits_08 <- cohort %>% filter(sum_auxos <= 15) %>% column_to_rownames("GCF")
traits_08$phylo <- rownames(traits_08)
tree_08 <- keep.tip(tree_full, rownames(traits_08))
cat(sprintf("  adjusted/matched: %d genomes (sum_auxos <= 15) | tree tips %d\n",
            nrow(traits_08), length(tree_08$tip.label)))

# Original submission (orig_as_submitted): sum_auxos >= 1,
# global prevalence over sum_auxos >= 1 (incl. 16), model on 1 <= sum <= 15,
# non-LOO bins of sum_auxos.
traits_v0_all <- cohort %>% filter(sum_auxos >= 1)
traits_v0 <- traits_v0_all %>% filter(sum_auxos <= 15) %>%
  mutate(sum_auxos_bin = case_when(
    sum_auxos == 1       ~ "1",
    sum_auxos %in% 2:3   ~ "2-3",
    sum_auxos %in% 4:5   ~ "4-5",
    sum_auxos %in% 6:7   ~ "6-7",
    sum_auxos %in% 8:9   ~ "8-9",
    sum_auxos %in% 10:11 ~ "10-11",
    sum_auxos >= 12      ~ "12-15"),
    sum_auxos_bin = relevel(factor(sum_auxos_bin, levels = bin_labels), ref = "1")) %>%
  column_to_rownames("GCF")
traits_v0$phylo <- rownames(traits_v0)
tree_v0 <- keep.tip(tree_full, rownames(traits_v0))
global_v0 <- sapply(responses_ordered, function(a) mean(traits_v0_all[[a]] == 0))
cat(sprintf("  as-submitted original: %d genomes (1 <= sum_auxos <= 15) | global prev over %d (sum_auxos >= 1)\n",
            nrow(traits_v0), nrow(traits_v0_all)))

loo_data <- function(resp) {
  traits_08 %>%
    mutate(Y0 = as.integer(get(resp) == 0),
           other_auxos = rowSums(across(all_of(setdiff(responses_ordered, resp)),
                                        ~ . == 0), na.rm = TRUE)) %>%
    mutate(other_auxos_bin = cut(other_auxos, breaks = bin_breaks,
                                 labels = bin_labels, right = TRUE)) %>%
    filter(!is.na(other_auxos_bin), !is.na(log_gs_c)) %>%
    mutate(other_auxos_bin = relevel(droplevels(other_auxos_bin), ref = "1"))
}

slim_pglmm <- function(f) {
  # pglmm objects carry n x n matrices; keep what the analysis and checks need.
  if (is.null(f)) return(NULL)
  f[c("formula", "B", "B.se", "B.cov", "B.zscore", "B.pvalue", "s2r", "s2resid",
      "logLik", "AIC", "BIC", "REML", "convcode", "niter")] %>%
    c(list(n = nrow(f$data), Y_mean = mean(f$Y)))
}

pglmm_diag <- function(f, label, model, msg = "") {
  if (is.null(f)) return(tibble(label = label, model = model, fitted = FALSE, messages = msg))
  tibble(label = label, model = model, fitted = TRUE, n = f$n,
         n_coef = nrow(f$B), convcode = as.integer(f$convcode),
         # nloptr status: 1-4 = success (3 = ftol reached), 5 = maxeval (40) reached
         conv_ok = as.integer(f$convcode) %in% 1:4,
         niter = as.integer(f$niter[1]), s2_phylo = as.numeric(f$s2r),
         logLik = as.numeric(f$logLik), AIC = as.numeric(f$AIC),
         max_abs_B = max(abs(f$B[, 1])), any_na_B = anyNA(f$B), messages = msg)
}

fit_job <- function(job) {
  cache <- file.path(CACHE_DIR, sprintf("%s__%s.rds", job$model, job$resp))
  if (file.exists(cache)) return(readRDS(cache))
  resp <- job$resp
  if (job$model == "orig_as_submitted") {
    d <- traits_v0; d$Y0 <- as.integer(d[[resp]] == 0)
    form <- Y0 ~ sum_auxos_bin + (1 | phylo); tr <- tree_v0
  } else {
    d <- loo_data(resp)
    tr <- keep.tip(tree_08, rownames(d))
    form <- if (job$model == "adj") Y0 ~ other_auxos_bin + log_gs_c + (1 | phylo)
            else                    Y0 ~ other_auxos_bin + (1 | phylo)
  }
  msg <- ""
  t0 <- Sys.time()
  f <- tryCatch(
    withCallingHandlers(
      pglmm(form, data = d, family = "binomial", cov_ranef = list(phylo = tr),
            verbose = FALSE),
      warning = function(w) {
        if (!grepl("dgTMatrix|deprecated|veraltet", conditionMessage(w)))
          msg <<- paste(msg, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) { msg <<- paste("ERROR:", conditionMessage(e)); NULL })
  out <- list(resp = resp, model = job$model, fit = slim_pglmm(f),
              global_prev = if (job$model == "orig_as_submitted") unname(global_v0[resp])
                            else mean(d$Y0, na.rm = TRUE),
              n_bins = if (job$model == "orig_as_submitted") nlevels(droplevels(d$sum_auxos_bin))
                       else nlevels(d$other_auxos_bin),
              msg = msg, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  saveRDS(out, cache)
  out
}

jobs <- c(lapply(responses_ordered, function(r) list(resp = r, model = "adj")),
          lapply(responses_ordered, function(r) list(resp = r, model = "orig_matched")),
          lapply(responses_ordered, function(r) list(resp = r, model = "orig_as_submitted")))
t_start <- Sys.time()
res <- mclapply(jobs, fit_job, mc.cores = N_CORES, mc.preschedule = FALSE)
cat(sprintf("  pglmm fits done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(bad)) stop("mclapply job failures: ", sum(bad))

pg_models <- setNames(lapply(res, `[[`, "fit"),
                      vapply(res, function(x) paste(x$model, x$resp, sep = "__"), ""))
pg_diags <- bind_rows(lapply(res, function(x) pglmm_diag(x$fit, x$resp, x$model, x$msg)))

# log2 enrichment per AA x bin
enrich_from <- function(x) {
  f <- x$fit
  if (is.null(f)) return(NULL)
  prefix <- if (x$model == "orig_as_submitted") "sum_auxos_bin" else "other_auxos_bin"
  intercept <- as.numeric(f$B[1, 1])
  coef_df <- data.frame(term = rownames(f$B), estimate = as.numeric(f$B[, 1]))
  bin_logodds <- sapply(bin_labels, function(b) {
    if (b == "1") intercept else {
      idx <- match(paste0(prefix, b), coef_df$term)
      intercept + ifelse(is.na(idx), NA_real_, coef_df$estimate[idx])
    }
  })
  p <- plogis(as.numeric(bin_logodds))
  tibble(AminoAcid = x$resp, model = x$model, bin = bin_labels,
         prob_bin = p, global_prev = x$global_prev, log2_enrich = log2(p / x$global_prev))
}
enrich_long <- bind_rows(lapply(res, enrich_from))
# Infinite log2 values are replaced by 0
# (none expected; checked here).
stopifnot(!any(is.infinite(enrich_long$log2_enrich)))

enrich_wide <- enrich_long %>%
  pivot_wider(id_cols = c(AminoAcid, bin), names_from = model,
              values_from = c(prob_bin, global_prev, log2_enrich)) %>%
  mutate(threshold = THRESHOLD,
         AminoAcid = factor(AminoAcid, levels = responses_ordered),
         bin = factor(bin, levels = bin_labels)) %>%
  arrange(AminoAcid, bin)
write_tsv(enrich_wide, file.path(OUT_TABLES, "S07_pglmm_log2_enrichment.tsv"))

cmp_stats <- function(x, y) c(r = cor(x, y, use = "complete.obs"),
                              mad = mean(abs(x - y), na.rm = TRUE))
s_sub <- cmp_stats(enrich_wide$log2_enrich_orig_as_submitted, enrich_wide$log2_enrich_adj)
s_mat <- cmp_stats(enrich_wide$log2_enrich_orig_matched,      enrich_wide$log2_enrich_adj)
cat(sprintf("  adj vs orig_as_submitted : r = %.3f  mean|d log2| = %.4f\n", s_sub["r"], s_sub["mad"]))
cat(sprintf("  adj vs orig_matched      : r = %.3f  mean|d log2| = %.4f\n", s_mat["r"], s_mat["mad"]))

gs_pglmm <- bind_rows(lapply(res, function(x) {
  if (x$model != "adj" || is.null(x$fit)) return(NULL)
  tibble(AminoAcid = x$resp, gs_coef = x$fit$B["log_gs_c", 1],
         gs_se = x$fit$B.se["log_gs_c", 1], gs_p = x$fit$B.pvalue["log_gs_c", 1])
}))
write_tsv(gs_pglmm %>% mutate(threshold = THRESHOLD),
          file.path(OUT_TABLES, "S07_pglmm_gs_coefs.tsv"))

# Figure S18
plot_s18 <- function(xcol, r_val, xlab, file) {
  df <- enrich_wide %>% mutate(x = .data[[xcol]], y = log2_enrich_adj)
  p <- ggplot(df, aes(x = x, y = y, colour = AminoAcid, shape = bin)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(size = 2.5, alpha = 0.85) +
    scale_colour_manual(values = auxo_colors, guide = "none") +
    facet_wrap(~ AminoAcid, ncol = 4,
               labeller = labeller(AminoAcid = function(x) gsub("L\\.", "", x))) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 8)) +
    labs(title    = "PGLMM log₂ enrichment: original vs genome-size-adjusted",
         subtitle = sprintf("Pearson r = %.3f across all AA × bin combinations; dashed = 1:1", r_val),
         x = xlab, y = "Size-adjusted log₂ enrichment (+log genome size)",
         shape = "Burden bin")
  ggsave(file.path(OUT_FIGS, paste0(file, ".pdf")), plot = p, device = pdf_dev,
         width = 12, height = 10)
  ggsave(file.path(OUT_FIGS, paste0(file, ".svg")), plot = p,
         device = svglite::svglite, width = 12, height = 10)
}
plot_s18("log2_enrich_orig_as_submitted", s_sub["r"], "Original log₂ enrichment",
         "supp_genome_size_sens_pglmm")
plot_s18("log2_enrich_orig_matched", s_mat["r"], "Original log₂ enrichment",
         "supp_genome_size_sens_pglmm_matched")

save_model_bundle(
  pg_models, pg_diags, OUT_MODELS, "S07_pglmm_gs",
  inputs = c(COHORT_PATH, TREE_PATH, GS_SCALE_BASE),
  notes = paste("phyr::pglmm binomial; adj = Y0 ~ LOO bin + log_gs_c + (1|phylo);",
                "orig_matched = same without log_gs_c; orig_as_submitted = old",
                "extract_script08_results.R model (sum_auxos>=1, non-LOO bins).",
                "Fits slimmed (n x n matrices dropped).")
)

# ---------------------------------------------------------------------------
# Summary + convergence
# ---------------------------------------------------------------------------
summary_tbl <- tribble(
  ~quantity, ~value,
  "n_mags_tree", nrow(cohort),
  "cog_n_modelled", nrow(traits_cog),
  "cog_r_orig_vs_adj", cog_r,
  "cog_mean_abs_delta", cog_mad,
  "cog_gs_coef_min", min(cog_sens_df$gs_coef),
  "cog_gs_coef_max", max(cog_sens_df$gs_coef),
  "cog_gs_coef_n_neg", sum(cog_sens_df$gs_coef < 0),
  "cog_topbin_sign_kept", sum(sign(cog_sens_df$orig) == sign(cog_sens_df$adj)),
  "cog_topbin_sig_orig", sum(cog_sens_df$p_adj_orig < 0.05),
  "cog_topbin_sig_adj", sum(cog_sens_df$p_adj_adj < 0.05),
  "cog_topbin_sig_both_same_sign", sum(cog_sens_df$p_adj_orig < 0.05 & cog_sens_df$p_adj_adj < 0.05 &
                                       sign(cog_sens_df$orig) == sign(cog_sens_df$adj)),
  "cog_allbins_sig_orig", sum(cog_terms_df$p_adj[cog_terms_df$model == "orig"] < 0.05, na.rm = TRUE),
  "cog_allbins_sig_adj",  sum(cog_terms_df$p_adj[cog_terms_df$model == "adj"]  < 0.05, na.rm = TRUE),
  "pglmm_n_adj", nrow(traits_08),
  "pglmm_n_as_submitted", nrow(traits_v0),
  "pglmm_r_adj_vs_as_submitted", unname(s_sub["r"]),
  "pglmm_mad_adj_vs_as_submitted", unname(s_sub["mad"]),
  "pglmm_r_adj_vs_matched", unname(s_mat["r"]),
  "pglmm_mad_adj_vs_matched", unname(s_mat["mad"])
) %>% mutate(threshold = THRESHOLD)
write_tsv(summary_tbl, file.path(OUT_TABLES, "S07_summary.tsv"))
cat("\n"); print(as.data.frame(summary_tbl), row.names = FALSE)

cat("\npglmm convergence:\n")
print(as.data.frame(pg_diags %>% count(model, fitted, conv_ok)), row.names = FALSE)
cat(sprintf("  phylogenetic variance s2_phylo: median %.4g, max %.4g, n == 0: %d of %d\n",
            median(pg_diags$s2_phylo, na.rm = TRUE), max(pg_diags$s2_phylo, na.rm = TRUE),
            sum(pg_diags$s2_phylo == 0, na.rm = TRUE), sum(pg_diags$fitted)))
cat("\nphylolm (Part 1): lambda range ",
    paste(round(range(cog_diags$optpar, na.rm = TRUE), 3), collapse = " - "),
    "; failed fits: ", sum(!cog_diags$fitted), "\n", sep = "")
cat("No phyloglm fits in this script: no btol applies (report_convergence not applicable).\n")
