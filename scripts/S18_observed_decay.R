# S18_observed_decay.R
#
# Supplementary Figure S6: how well does the phylogenetic model describe the data?
#
# For every pair of genomes in the half-life cohort, compares the observed
# similarity in auxotrophy state with the correlation implied by the fitted
# intercept-only phyloglm (script 02).
#
# Observed similarity: phi coefficient (Pearson correlation of the 0/1 states)
# over all pairs in a tree-distance bin.
# Model: exp(-alpha * d), d = path length between the two genomes. phyloglm
# (logistic_MPLE, Ives & Garland 2010) models the 0/1 trait itself as a
# two-state process (no latent variable), so this is directly comparable with
# phi. Checked against the package's own covariance transform for all
# 22.8M pairs (agreement to 3 decimals in every bin).
#
# Uncertainty: delete-one-phylum jackknife (GTDB phylum via specI). Pairs are
# not independent, so binomial intervals would be far too narrow.
#
# Reads finished models only; fits nothing. Run from scripts/:
#   Rscript S18_observed_decay.R                       (>= 85%)
#   AUXO_THRESHOLD=95 Rscript S18_observed_decay.R     (>= 95%)

suppressPackageStartupMessages({
  library(ape)
  library(tidyverse)
})
source("paths.R")

bundle <- readRDS(file.path(OUT_MODELS, "halflife_bundle.rds"))
RESPONSES <- names(bundle$models)

tree <- rescale_tree_as_submitted(read.tree(file.path(COHORT_DIR, "tree_mags_tree.nwk")))
d <- read_tsv(file.path(COHORT_DIR, "mags_tree.tsv"), show_col_types = FALSE)
tax <- read_tsv("../data/proGenomes3_specI_lineageGTDB.tab", show_col_types = FALSE) %>%
  dplyr::select(specI, gtdb_phylum = phylum)
stopifnot(!anyDuplicated(tax$specI))
d <- d %>% left_join(tax, by = "specI") %>%
  mutate(gtdb_phylum = replace_na(gtdb_phylum, "unassigned")) %>%
  as.data.frame()
rownames(d) <- d$GCF
d <- d[tree$tip.label, , drop = FALSE]
stopifnot(identical(rownames(d), tree$tip.label))
n <- Ntip(tree)

phyla <- sort(unique(d$gtdb_phylum))
K <- length(phyla)
ph <- match(d$gtdb_phylum, phyla)
cat(sprintf("%d genomes, %d phyla for the jackknife\n", n, K))

# --- all pairs ---------------------------------------------------------------
M <- mrca(tree)
stopifnot(identical(rownames(M), tree$tip.label))
ut <- which(upper.tri(M))
mrca_id <- M[ut]; rm(M); invisible(gc())
i <- ((ut - 1L) %% n) + 1L
j <- ((ut - 1L) %/% n) + 1L
rm(ut); invisible(gc())
depth <- node.depth.edgelength(tree)
dist <- depth[i] + depth[j] - 2 * depth[mrca_id]
rm(mrca_id); invisible(gc())

BREAKS <- c(0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, Inf)
nb <- length(BREAKS) - 1L
bin <- findInterval(dist, BREAKS)

# Sufficient statistics per (bin, phylum of i, phylum of j)
key <- ((bin - 1L) * K + (ph[i] - 1L)) * K + (ph[j] - 1L) + 1L
NKEY <- nb * K * K
cell_sum <- function(x) {
  s <- rowsum(x, key)
  out <- numeric(NKEY); out[as.integer(rownames(s))] <- s[, 1]
  array(out, c(K, K, nb))   # [phylum j, phylum i, bin] (key order: j fastest)
}
A_n    <- cell_sum(rep(1, length(key)))
A_dist <- cell_sum(dist)
rm(dist); invisible(gc())

# Remove, for one phylum g, every pair that has a member in g.
drop_g <- function(A, g) {
  tot <- apply(A, 3, sum)
  if (is.null(g)) return(tot)
  tot - apply(A[g, , , drop = FALSE], 3, sum) - apply(A[, g, , drop = FALSE], 3, sum) +
    A[g, g, ]
}

n_pairs   <- drop_g(A_n, NULL)
mean_dist <- drop_g(A_dist, NULL) / n_pairs

phi_from <- function(A_both, A_s, g, y) {
  keep <- if (is.null(g)) rep(TRUE, n) else ph != g
  p <- mean(y[keep])
  np <- drop_g(A_n, g)
  (drop_g(A_both, g) / np - p * drop_g(A_s, g) / np + p^2) / (p * (1 - p))
}

res <- list()
for (resp in RESPONSES) {
  m <- bundle$models[[resp]]
  y <- as.numeric(d[[resp]] == 0)              # 1 = auxotrophic
  A_both <- cell_sum(y[i] * y[j])
  A_s    <- cell_sum(y[i] + y[j])
  est <- phi_from(A_both, A_s, NULL, y)
  jk  <- sapply(seq_len(K), function(g) phi_from(A_both, A_s, g, y))   # nb x K
  se  <- sqrt((K - 1) / K * rowSums((jk - rowMeans(jk))^2))
  res[[resp]] <- tibble(
    AminoAcid = resp, alpha = m$alpha, half_life = log(2) / m$alpha,
    prevalence = mean(y),
    bin_lo = BREAKS[-(nb + 1L)], bin_hi = BREAKS[-1L],
    n_pairs = n_pairs, mean_dist = mean_dist,
    phi_obs = est, phi_se = se,
    phi_lo = est - 1.96 * se, phi_hi = est + 1.96 * se,
    rho_model = exp(-m$alpha * mean_dist)
  )
  cat(".")
}
cat("\n")
res <- bind_rows(res)
write_tsv(res, file.path(OUT_TABLES, "observed_decay.tsv"))

# --- summary: where does observed similarity first fall to half its nearest-bin value?
summ <- res %>%
  group_by(AminoAcid) %>%
  summarise(
    half_life = first(half_life), prevalence = first(prevalence),
    phi_nearest = first(phi_obs), rho_nearest = first(rho_model),
    model_within_ci = sum(rho_model >= phi_lo & rho_model <= phi_hi),
    n_bins = n(),
    mean_abs_gap = weighted.mean(abs(phi_obs - rho_model), n_pairs),
    .groups = "drop")
write_tsv(summ, file.path(OUT_TABLES, "observed_decay_summary.tsv"))
print(as.data.frame(summ %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))

# --- figure --------------------------------------------------------------------
H <- FULL_TREE_HEIGHT     # convert tree units to substitutions per site
plot_df <- res %>%
  mutate(AminoAcid = factor(sub("^L\\.", "", AminoAcid),
                            levels = sub("^L\\.", "", RESPONSES)),
         x = mean_dist * H)
curve_df <- res %>% distinct(AminoAcid, alpha) %>%
  mutate(AminoAcid = factor(sub("^L\\.", "", AminoAcid), levels = levels(plot_df$AminoAcid))) %>%
  crossing(x = seq(0, max(plot_df$x), length.out = 200)) %>%
  mutate(rho = exp(-alpha * x / H))

p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_line(data = curve_df, aes(x, rho), colour = "#2a78d6", linewidth = 0.7) +
  geom_errorbar(data = plot_df, aes(x, ymin = phi_lo, ymax = phi_hi),
                width = 0, colour = "grey25", linewidth = 0.4) +
  geom_point(data = plot_df, aes(x, phi_obs), size = 1.3, colour = "black") +
  facet_wrap(~ AminoAcid, ncol = 4) +
  coord_cartesian(ylim = c(-0.25, 1)) +
  labs(x = "Distance between genomes on the tree (substitutions per site)",
       y = "Correlation in auxotrophy state",
       caption = "Points: observed (phi), 95% delete-one-phylum jackknife interval. Line: fitted model, exp(-alpha d).") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank())
ggsave(file.path(OUT_FIGS, "figS_observed_decay.pdf"), p, width = 7.5, height = 7)
ggsave(file.path(OUT_FIGS, "figS_observed_decay.png"), p, width = 7.5, height = 7, dpi = 200)
cat("Wrote", file.path(OUT_TABLES, "observed_decay.tsv"), "and figS_observed_decay.pdf/png\n")
