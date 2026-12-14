# S08_null_permutation.R
#
# Supplementary Figure S8: null permutation test for phylogenetic half-lives.
#
# For each amino acid, the observed 0/1 auxotrophy vector is permuted across
# the tips of the tree N_PERM times, and an intercept-only phyloglm is refitted
# to each permuted vector. log(2)/alpha of those fits is the null distribution
# of half-lives. The observed half-lives are read from script 02's output
# (results/<TAG>/tables/halflife.tsv), not refitted here.
#
# COHORT   mags_tree (6,754 at >=85%, 4,392 at >=95%), tree_mags_tree.nwk
# MODEL    phyloglm(trait ~ 1, method = "logistic_MPLE"), btol = 10, as in
#          script 02
# N_PERM   100
# SEED     fixed, with one L'Ecuyer-CMRG stream per amino acid created in
#          amino-acid order, so the result is identical whether it runs serially
#          or on 2 workers.
#
# Run from scripts/ after 02:
#   AUXO_THRESHOLD=85 Rscript S08_null_permutation.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

N_PERM    <- 100
BTOL_HL   <- 10         # package default, as in script 02
N_WORKERS <- 2          # results do not depend on it
SEED      <- 15L        # see header

responses_ordered <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

# ---------------------------------------------------------------------------
# Data: cohort + pre-pruned tree
# ---------------------------------------------------------------------------
cohort_path <- file.path(COHORT_DIR, "mags_tree.tsv")
tree_path   <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
obs_path    <- file.path(OUT_TABLES, "halflife.tsv")   # written by script 02

traits_raw <- read_tsv(cohort_path, show_col_types = FALSE)
tree       <- read.tree(tree_path)
# Rescale by the height of the full bac120 tree (see paths.R).
tree       <- rescale_tree_as_submitted(tree)

# Row order is kept as in the cohort file, NOT reordered to the tree. sample() permutes values in row
# order, so row order decides which genome receives which permuted value.
traits <- traits_raw %>% column_to_rownames("GCF")
stopifnot(setequal(rownames(traits), tree$tip.label))
cat(sprintf("  %d genomes, %d tips, btol = %d, N_PERM = %d, seed = %d\n",
            nrow(traits), Ntip(tree), BTOL_HL, N_PERM, SEED))

# ---------------------------------------------------------------------------
# Permutation fits
# ---------------------------------------------------------------------------
fit_permuted <- function(trait_vec, tree, label, perm) {
  df <- data.frame(trait = trait_vec, row.names = names(trait_vec))
  r  <- fit_phyloglm_recorded(trait ~ 1, data = df, phy = tree, btol = BTOL_HL,
                              label = label, model = paste0("perm_", perm))
  # NA on error, log(2)/alpha otherwise
  r$diag %>% mutate(perm = perm,
                    perm_hl = if (is.null(r$fit)) NA_real_ else log(2) / r$fit$alpha)
}

# One independent RNG stream per amino acid, generated in amino-acid order in
# the parent, so the draws do not depend on N_WORKERS or scheduling.
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)
streams <- vector("list", length(responses_ordered))
s <- .Random.seed
for (i in seq_along(responses_ordered)) { streams[[i]] <- s; s <- nextRNGStream(s) }
names(streams) <- responses_ordered

cat(sprintf("Running %d permutations per AA on %d workers...\n", N_PERM, N_WORKERS))
t0 <- Sys.time()

perm_results <- mclapply(responses_ordered, function(resp) {
  assign(".Random.seed", streams[[resp]], envir = .GlobalEnv)
  if (!resp %in% colnames(traits)) return(NULL)
  obs_vec  <- setNames(traits[[resp]], rownames(traits))
  obs_vec  <- obs_vec[!is.na(obs_vec)]
  sub_tree <- keep.tip(tree, names(obs_vec))

  out <- vector("list", N_PERM)
  for (k in seq_len(N_PERM)) {
    shuffled <- sample(obs_vec)
    names(shuffled) <- names(obs_vec)
    out[[k]] <- fit_permuted(shuffled, sub_tree, resp, k)
  }
  bind_rows(out)
}, mc.cores = N_WORKERS, mc.set.seed = FALSE, mc.preschedule = FALSE)

errs <- vapply(perm_results, inherits, logical(1), "try-error")
if (any(errs)) stop("worker failed: ", paste(responses_ordered[errs], collapse = ", "))
perm_diag <- bind_rows(perm_results)
cat(sprintf("Done in %.1f min. %d fits (%d AAs x %d permutations), %d NA\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            nrow(perm_diag), n_distinct(perm_diag$label), N_PERM,
            sum(is.na(perm_diag$perm_hl))))

# AminoAcid x perm_hl
perm_df <- perm_diag %>% transmute(AminoAcid = label, perm_hl)
saveRDS(perm_df, file.path(OUT_MODELS, "null_permutation_halflives.rds"))
write_tsv(perm_diag %>% select(AminoAcid = label, perm, perm_hl, alpha, alphaWarn,
                               warned, eta_frac_of_btol, verdict, logLik, n),
          file.path(OUT_TABLES, "null_permutation_halflives.tsv"))

# ---------------------------------------------------------------------------
# Observed vs null: empirical p and an "outside the null" flag.
# One-sided: phylogenetic signal = LONGER half-life than under permutation.
# p = (1 + #{perm_hl >= obs}) / (1 + #non-NA perms); minimum 1/101 ~ 0.0099.
# ---------------------------------------------------------------------------
obs_df <- read_tsv(obs_path, show_col_types = FALSE) %>%
  select(AminoAcid, alpha_obs = alpha, half_life_obs = half_life, n_obs = n)
stopifnot(nrow(obs_df) == 16, all(obs_df$n_obs == nrow(traits)))

summary_df <- perm_diag %>%
  group_by(AminoAcid = label) %>%
  summarise(n_perm      = sum(!is.na(perm_hl)),
            null_min    = min(perm_hl, na.rm = TRUE),
            null_median = median(perm_hl, na.rm = TRUE),
            null_q95    = unname(quantile(perm_hl, 0.95, na.rm = TRUE)),
            null_max    = max(perm_hl, na.rm = TRUE),
            n_alpha_at_upper_bound = sum(alphaWarn == 2, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(obs_df, by = "AminoAcid") %>%
  rowwise() %>%
  mutate(n_ge = sum(perm_diag$perm_hl[perm_diag$label == AminoAcid] >= half_life_obs,
                    na.rm = TRUE),
         p_emp = (1 + n_ge) / (1 + n_perm),
         outside_null = half_life_obs > null_max,
         ratio_obs_to_null_median = half_life_obs / null_median) %>%
  ungroup() %>%
  mutate(AminoAcid = factor(AminoAcid, levels = responses_ordered)) %>%
  arrange(AminoAcid) %>%
  select(AminoAcid, half_life_obs, null_min, null_median, null_q95, null_max,
         ratio_obs_to_null_median, n_ge, n_perm, p_emp, outside_null,
         n_alpha_at_upper_bound)

write_tsv(summary_df, file.path(OUT_TABLES, "null_permutation_summary.tsv"))
cat("\nObserved vs null half-life:\n")
print(as.data.frame(summary_df %>% mutate(across(where(is.double), ~ signif(.x, 4)))),
      row.names = FALSE)

# ---------------------------------------------------------------------------
# Supplementary Figure S8
# ---------------------------------------------------------------------------
auxo_colors <- c(
  L.Glutamine = "#5B859E", L.Serine = "#2E4D6F", L.Asparagine = "#465D55",
  L.Lysine = "#637E4A", L.Cysteine = "#235D46", L.Tyrosine = "#9E7C62",
  L.Arginine = "#CB7456", L.Leucine = "#B3573B", L.Threonine = "#CF8683",
  L.Valine = "#995556", L.Phenylalanine = "#854B56", L.Histidine = "#A57EA0",
  L.Isoleucine = "#69476A", L.Proline = "#9C7C50", L.Methionine = "#CEAA38",
  L.Tryptophan = "#B38711"
)
aa_labels <- setNames(sub("^L\\.", "", names(auxo_colors)), names(auxo_colors))

N_PERM_PLOT <- perm_df %>% count(AminoAcid) %>% pull(n) %>% max()
obs_plot  <- obs_df %>% mutate(AminoAcid = factor(AminoAcid, levels = rev(responses_ordered)))
perm_plot <- perm_df %>% mutate(AminoAcid = factor(AminoAcid, levels = rev(responses_ordered)))

supp_null <- ggplot(perm_plot, aes(y = AminoAcid)) +
  geom_boxplot(aes(x = perm_hl), fill = "grey80", colour = "grey50",
               width = 0.6, outlier.size = 0.5, outlier.alpha = 0.4) +
  geom_point(data = obs_plot, aes(x = half_life_obs, colour = AminoAcid),
             size = 3, shape = 18) +
  scale_colour_manual(values = auxo_colors) +
  scale_y_discrete(labels = function(x) aa_labels[x]) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position    = "none",
    axis.title.y       = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  ) +
  labs(
    title    = "Observed vs. null-permuted phylogenetic half-life",
    subtitle = sprintf("Grey = distribution of %d random permutations; diamond = observed", N_PERM_PLOT),
    x        = "Phylogenetic half-life (t½)"
  )
ggsave(file.path(OUT_FIGS, "supp_null_permutation_halflives.pdf"),
       plot = supp_null, width = 7, height = 6, device = cairo_pdf)

# ---------------------------------------------------------------------------
# Save and report. The 1,600 fitted objects are not kept (each carries the
# full design and tree data, ~GB in total); every fit's diagnostics and its
# half-life are, and the fixed seed regenerates any of them.
# ---------------------------------------------------------------------------
save_model_bundle(
  models      = list(),
  diagnostics = perm_diag,
  out_dir     = OUT_MODELS,
  name        = "null_permutation",
  inputs      = c(cohort_path, tree_path, obs_path),
  notes       = sprintf(paste("Intercept-only phyloglm on permuted traits, logistic_MPLE,",
                              "btol = %d, N_PERM = %d, seed = %d (L'Ecuyer-CMRG, one",
                              "stream per amino acid). Fitted objects not stored."),
                        BTOL_HL, N_PERM, SEED)
)

# Permuted fits are EXPECTED to sit at phyloglm's alpha upper bound
# (exp(log.alpha.bound)/Tmax): a permuted trait has no phylogenetic signal, so
# alpha runs to its maximum. Print a compact report rather than 1,600 rows.
cat(sprintf("\nConvergence: %d permuted fits\n", sum(perm_diag$fitted)))
cat(sprintf("  emitted a btol warning : %d\n", sum(perm_diag$warned, na.rm = TRUE)))
print(table(verdict = perm_diag$verdict, alphaWarn = perm_diag$alphaWarn, useNA = "ifany"))
cat(sprintf("  alpha range            : %.2f - %.2f\n",
            min(perm_diag$alpha, na.rm = TRUE), max(perm_diag$alpha, na.rm = TRUE)))
unexpected <- perm_diag %>% filter(!fitted | verdict != "interior" |
                                     (!is.na(alphaWarn) & alphaWarn == 1))
if (nrow(unexpected) > 0) {
  cat("  Fits NOT interior in eta, or alpha at the LOWER bound (unexpected):\n")
  report_convergence(unexpected)
} else {
  cat("  every fit interior in eta; the only boundary is alpha (upper), as expected\n")
}

cat("\nWrote:\n")
for (f in c(file.path(OUT_MODELS, "null_permutation_halflives.rds"),
            file.path(OUT_TABLES, "null_permutation_halflives.tsv"),
            file.path(OUT_TABLES, "null_permutation_summary.tsv"),
            file.path(OUT_FIGS, "supp_null_permutation_halflives.pdf")))
  cat("  ", f, "\n", sep = "")
