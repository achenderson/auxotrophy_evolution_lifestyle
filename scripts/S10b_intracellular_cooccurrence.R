# S10b_intracellular_cooccurrence.R
#
# Recounts co-occurrence (Fig 5a) after removing the intracellular lineages
# flagged by S10. Reports both nulls, for MAGs as a whole.
#
# Run from scripts/ after S10:
#   AUXO_THRESHOLD=85 Rscript S10b_intracellular_cooccurrence.R
suppressPackageStartupMessages({ library(tidyverse); library(vegan) })
source("paths.R")
set.seed(10)
m <- read_tsv(file.path(COHORT_DIR, "mags.tsv"), show_col_types = FALSE)
f <- read_tsv(file.path(OUT_MODELS, "intracellular_flagged_genomes.tsv"), show_col_types = FALSE)
RESP <- grep("^L[.]", names(m), value = TRUE)
sets <- list(all = character(0), old_list = f$genome[f$in_old_list], extended = f$genome)
ut <- function(x) x[upper.tri(x)]
stat <- function(gs) {
  d <- m %>% filter(!genome %in% gs); X <- 1L * (as.matrix(d[, RESP]) == 0); n <- nrow(X)
  o <- ut(crossprod(X)) / n; p <- colMeans(X); e <- ut(outer(p, p))
  Y <- X[rowSums(X) > 0, ]; nm <- nullmodel(Y, "curveball"); thin <- 5 * nrow(Y)
  s <- simulate(nm, nsim = 200, thin = thin, burnin = 10 * thin)
  em <- rowMeans(sapply(seq_len(dim(s)[3]), function(i) ut(crossprod(s[, , i])))) / n
  list(obs = o, row = tibble(threshold = THRESHOLD, n = n,
    slope_independence = coef(lm(o ~ e))[[2]], mean_obs_exp = mean(o / e), pairs_above = sum(o > e),
    slope_margin = coef(lm(o ~ em))[[2]], pairs_above_margin = sum(o > em),
    burden_var = var(rowSums(X)), burden_var_independence = sum(p * (1 - p))))
}
r <- lapply(sets, stat); base <- r$all$obs / outer(colMeans(m[, RESP] == 0), colMeans(m[, RESP] == 0))[upper.tri(diag(16))]
tab <- imap_dfr(r, ~ .x$row %>% mutate(set = .y, .before = 1))
write_tsv(tab, file.path(OUT_TABLES, "intracellular_sens_cooccurrence.tsv"))
print(as.data.frame(tab %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
cat("Pairwise r of observed frequency with vs without:", round(cor(r$all$obs, r$old_list$obs), 4), round(cor(r$all$obs, r$extended$obs), 4), "\n")
