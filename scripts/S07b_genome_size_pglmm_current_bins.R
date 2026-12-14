# S07b_genome_size_pglmm_current_bins.R
#
# Supplementary Figure S19: does the auxotrophy-identity profile of Figure 5 survive adding
# log genome size as a covariate?
#
# S07 (Part 2) answered this with the bins of an earlier version of the Figure 5
# model ("1" = 0-1 other auxotrophies, "2-3", ..., "12-15"). Figure 5 now uses
# the bins of S02 (0, 1-2, 3-4, ..., 11-12, 13+). This script refits the S02
# model with log genome size added, on exactly the S02 data, and compares it to
# the S02 fits, which are read from the S02 cache (not refitted):
#
#   S02:  Y0 ~ other_auxos_bin + (1 | phylo)
#   here: Y0 ~ other_auxos_bin + log_gs + (1 | phylo)
#
# log_gs = log(Genome_Size) centred and scaled over the S02 model genomes
# (mags_tree, sum_auxos <= 15), so adjusted bin probabilities refer to a genome
# of average size in the data being modelled. Enrichment is computed as in S02:
# log2(bin probability / global prevalence over all mags_tree genomes).
#
# Run from scripts/ AFTER S02:  AUXO_THRESHOLD=85 Rscript S07b_genome_size_pglmm_current_bins.R

suppressPackageStartupMessages({
  library(tidyverse); library(ape); library(phyr); library(parallel)
})
source("fit_helpers.R")
source("paths.R")

N_CORES   <- 2L
S02_CACHE <- file.path(OUT_MODELS, "S02_pglmm_cache")
CACHE_DIR <- file.path(OUT_MODELS, "S07b_pglmm_cache")
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)
responses <- responses_ordered
BIN_LEVELS <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13+")

# --- data: identical to S02 -------------------------------------------------
traits <- read_tsv(file.path(COHORT_DIR, "mags_tree.tsv"), show_col_types = FALSE)
stopifnot(all(traits$sum_auxos == 16 - rowSums(traits[responses])))
tree <- rescale_tree_as_submitted(read.tree(file.path(COHORT_DIR, "tree_mags_tree.nwk")))
stopifnot(setequal(tree$tip.label, traits$GCF))
traits <- traits %>% column_to_rownames("GCF")
traits$phylo <- rownames(traits)
traits_filtered <- traits %>% filter(sum_auxos <= 15)
traits_filtered$log_gs <- as.numeric(scale(log(traits_filtered$Genome_Size)))

make_bins <- function(o) factor(case_when(
  o == 0 ~ "0", o %in% 1:2 ~ "1-2", o %in% 3:4 ~ "3-4", o %in% 5:6 ~ "5-6",
  o %in% 7:8 ~ "7-8", o %in% 9:10 ~ "9-10", o %in% 11:12 ~ "11-12", o >= 13 ~ "13+"),
  levels = BIN_LEVELS)

drop_monomorphic <- function(d) {
  ok <- d %>% group_by(other_auxos_bin) %>% summarise(v = n_distinct(Y0), .groups = "drop") %>%
    filter(v > 1) %>% pull(other_auxos_bin)
  d %>% filter(other_auxos_bin %in% ok) %>% mutate(other_auxos_bin = droplevels(other_auxos_bin))
}

obs_data <- setNames(lapply(responses, function(resp) {
  d <- traits_filtered
  d$other_auxos     <- d$sum_auxos - as.integer(d[[resp]] == 0)
  d$other_auxos_bin <- make_bins(d$other_auxos)
  d$Y0              <- as.integer(d[[resp]] == 0)
  drop_monomorphic(d)
}), responses)

F_ADJ <- Y0 ~ other_auxos_bin + log_gs + (1 | phylo)

fit_cached <- function(resp) {
  cache <- file.path(CACHE_DIR, paste0(TAG, "_adj_", resp, ".rds"))
  d <- obs_data[[resp]]
  if (file.exists(cache)) {
    r <- readRDS(cache); if (!is.null(r$fit) && identical(r$n, nrow(d))) return(TRUE)
  }
  msgs <- character(0); t0 <- Sys.time()
  fit <- tryCatch(withCallingHandlers(
    pglmm(F_ADJ, data = d, family = "binomial", cov_ranef = list(phylo = tree), verbose = FALSE),
    warning = function(w) {
      m <- conditionMessage(w)
      if (!grepl("dgTMatrix|deprecated|veraltet", m)) msgs <<- c(msgs, m)
      invokeRestart("muffleWarning")
    }), error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL })
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  # keep only what is needed; the full object carries an n x n matrix
  slim <- if (is.null(fit)) NULL else
    list(B = fit$B, B.se = fit$B.se, B.pvalue = fit$B.pvalue, ss = fit$ss,
         logLik = fit$logLik, convcode = fit$convcode)
  saveRDS(list(fit = slim, n = nrow(d), secs = secs, messages = msgs), cache)
  message(sprintf("  %-16s %6.1f s%s", resp, secs, if (is.null(fit)) "  FAILED" else ""))
  !is.null(fit)
}

ok <- unlist(mclapply(responses, fit_cached, mc.cores = N_CORES, mc.preschedule = FALSE))
stopifnot(all(ok))

# --- enrichment, as in S02 ----------------------------------------------------
global <- traits %>% summarise(across(all_of(responses), ~ mean(. == 0))) %>%
  pivot_longer(everything(), names_to = "AA", values_to = "global_prob")

probs <- function(B, resp, model) {
  b <- B[, 1]; bins <- grep("^other_auxos_bin", names(b), value = TRUE)
  ref <- setdiff(levels(obs_data[[resp]]$other_auxos_bin), sub("other_auxos_bin", "", bins))
  stopifnot(length(ref) == 1)
  tibble(AA = resp, model = model,
         bin = c(ref, sub("other_auxos_bin", "", bins)),
         logit = c(b[["(Intercept)"]], b[["(Intercept)"]] + b[bins]))
}

res <- map_dfr(responses, function(resp) {
  orig <- readRDS(file.path(S02_CACHE, paste0(TAG, "_full_", resp, ".rds")))
  stopifnot(identical(orig$n, nrow(obs_data[[resp]])))
  adj  <- readRDS(file.path(CACHE_DIR, paste0(TAG, "_adj_", resp, ".rds")))
  bind_rows(probs(orig$fit$B, resp, "orig"), probs(adj$fit$B, resp, "adj"))
}) %>%
  left_join(global, by = "AA") %>%
  mutate(log2_enrichment = log2(plogis(logit) / global_prob)) %>%
  select(AA, bin, model, log2_enrichment) %>%
  pivot_wider(names_from = model, values_from = log2_enrichment) %>%
  mutate(bin = factor(bin, levels = BIN_LEVELS),
         AA  = factor(AA, levels = responses_ordered)) %>%
  arrange(AA, bin)

gs <- map_dfr(responses, function(resp) {
  f <- readRDS(file.path(CACHE_DIR, paste0(TAG, "_adj_", resp, ".rds")))$fit
  tibble(AA = resp, gs_coef = f$B["log_gs", 1], gs_se = f$B.se["log_gs", 1],
         gs_p = f$B.pvalue["log_gs", 1])
})

r   <- cor(res$orig, res$adj)
mad <- mean(abs(res$orig - res$adj))
cross <- res %>% group_by(AA) %>%
  summarise(cross_orig = as.character(bin[which(orig >= 0)[1]]),
            cross_adj  = as.character(bin[which(adj  >= 0)[1]]), .groups = "drop")
write_tsv(res, file.path(OUT_TABLES, "S07b_log2_enrichment_orig_vs_adj.tsv"))
write_tsv(gs,  file.path(OUT_TABLES, "S07b_pglmm_gs_coefs.tsv"))
write_tsv(cross, file.path(OUT_TABLES, "S07b_crossover_orig_vs_adj.tsv"))
cat(sprintf("n points %d; r = %.3f; mean |d log2| = %.3f; crossover unchanged %d/16\n",
            nrow(res), r, mad, sum(cross$cross_orig == cross$cross_adj, na.rm = TRUE)))
print(gs, n = Inf); print(cross, n = Inf)

# --- figure -------------------------------------------------------------------
cols <- c(  # project palette (S07 / S02)
  "L.Glutamine" = "#5B859E", "L.Serine" = "#2E4D6F", "L.Asparagine" = "#465D55",
  "L.Lysine" = "#637E4A", "L.Cysteine" = "#235D46", "L.Tyrosine" = "#9E7C62",
  "L.Arginine" = "#CB7456", "L.Leucine" = "#B3573B", "L.Threonine" = "#CF8683",
  "L.Valine" = "#995556", "L.Phenylalanine" = "#854B56", "L.Histidine" = "#A57EA0",
  "L.Isoleucine" = "#69476A", "L.Proline" = "#9C7C50", "L.Methionine" = "#CEAA38",
  "L.Tryptophan" = "#B38711")
p <- ggplot(res, aes(orig, adj, colour = AA)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_path(aes(group = AA), linewidth = 0.3, alpha = 0.6) +
  geom_point(size = 1.8) +
  geom_text(data = res %>% filter(bin %in% c("0", "13+")), aes(label = bin),
            size = 2.4, nudge_y = 0.35, show.legend = FALSE) +
  scale_colour_manual(values = cols, guide = "none") +
  facet_wrap(~ AA, ncol = 4, labeller = labeller(AA = function(x) sub("L\\.", "", x))) +
  coord_equal() +
  labs(x = expression(log[2]*" enrichment, Figure 5 model"),
       y = expression(log[2]*" enrichment, + log genome size")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(OUT_FIGS, "supp_genome_size_sens_pglmm_current_bins.pdf"), p,
       width = 8, height = 8.5, device = cairo_pdf)
ggsave(file.path(OUT_FIGS, "supp_genome_size_sens_pglmm_current_bins.png"), p,
       width = 8, height = 8.5, dpi = 150)
