# S16_cooccurrence_margin_null.R
#
# Co-auxotrophy against a margin-preserving null. A curveball
# sampler (vegan) draws random genome x amino acid matrices that keep BOTH every
# genome's number of auxotrophies AND every amino acid's total, as the Rasch
# sampler does. It therefore asks whether pairs co-occur beyond what burden
# alone produces. It cannot test whether burden is uneven, because it holds
# burden fixed, so the burden comparison with independence is reported too.
#
# Two independent chains per genome set are compared as a convergence check.
#
# Run from scripts/:  AUXO_THRESHOLD=85 Rscript S16_cooccurrence_margin_null.R

suppressPackageStartupMessages({ library(tidyverse); library(vegan) })
source("paths.R")
set.seed(16)

N_SIM <- 500   # per chain; two chains
BATCH <- 50
MAGS  <- read_tsv(file.path(COHORT_DIR, "mags.tsv"), show_col_types = FALSE)
RESP  <- grep("^L[.]", names(MAGS), value = TRUE)
GROUPS <- list(global = rep(TRUE, nrow(MAGS)))
for (e in c("animal", "aquatic", "soil", "plant")) GROUPS[[e]] <- MAGS$broadclass == e

upper <- function(m) m[upper.tri(m)]

chain <- function(X, nsim, thin, burnin) {
  nm <- nullmodel(X, "curveball")
  sims <- matrix(NA_real_, nsim, choose(ncol(X), 2)); done <- 0; first <- TRUE
  while (done < nsim) {
    k <- min(BATCH, nsim - done)
    s <- simulate(nm, nsim = k, thin = thin, burnin = if (first) burnin else 0, seed = NULL)
    for (i in seq_len(k)) sims[done + i, ] <- upper(crossprod(s[, , i]))
    # continue the chain from the last matrix drawn
    nm <- nullmodel(s[, , k], "curveball")
    done <- done + k; first <- FALSE
  }
  sims
}

one <- function(g) {
  X <- 1L * (as.matrix(MAGS[GROUPS[[g]], RESP]) == 0)
  X <- X[, colSums(X) > 0 & colSums(X) < nrow(X), drop = FALSE]
  X <- X[rowSums(X) > 0, , drop = FALSE]   # genomes with no auxotrophy cannot trade
  n_all <- sum(GROUPS[[g]])
  cat(sprintf("[%s] %s: %d genomes (%d with >= 1 auxotrophy), %d amino acids\n",
              format(Sys.time(), "%H:%M"), g, n_all, nrow(X), ncol(X)))
  thin <- 5 * nrow(X); burn <- 10 * thin
  a <- chain(X, N_SIM, thin, burn); b <- chain(X, N_SIM, thin, burn)
  all_sims <- rbind(a, b)

  pr <- which(upper.tri(diag(ncol(X))), arr.ind = TRUE)
  obs <- upper(crossprod(X)); p <- colSums(X) / n_all
  exp_ind <- (p[pr[, 1]] * p[pr[, 2]]) * n_all
  exp_null <- colMeans(all_sims); sdv <- apply(all_sims, 2, sd)
  z <- ifelse(sdv > 0, (obs - exp_null) / sdv, 0)
  emp <- (1 + pmin(colSums(all_sims >= rep(obs, each = nrow(all_sims))),
                   colSums(all_sims <= rep(obs, each = nrow(all_sims)))) * 2) / (nrow(all_sims) + 1)
  emp <- pmin(emp, 1)
  aa <- sub("^L[.]", "", colnames(X))
  pairs <- tibble(group = g, pair = paste(aa[pr[, 1]], aa[pr[, 2]], sep = "-"),
                  observed = obs / n_all, expected_independence = exp_ind / n_all,
                  expected_margin = exp_null / n_all, sd_margin = sdv / n_all,
                  obs_exp_independence = observed / expected_independence,
                  obs_exp_margin = observed / expected_margin, z = z, p_emp = emp) %>%
    mutate(p_adj = p.adjust(p_emp, "BH"))
  fi <- coef(lm(observed ~ expected_independence, pairs))[2]
  fm <- coef(lm(observed ~ expected_margin, pairs))[2]
  burden <- rowSums(1L * (as.matrix(MAGS[GROUPS[[g]], RESP]) == 0))
  pf <- colMeans(as.matrix(MAGS[GROUPS[[g]], RESP]) == 0)
  list(pairs = pairs, summary = tibble(
    threshold = THRESHOLD, group = g, n_genomes = n_all, n_pairs = nrow(pairs),
    slope_independence = fi, slope_margin = fm,
    mean_obs_exp_independence = mean(pairs$obs_exp_independence[is.finite(pairs$obs_exp_independence)]),
    mean_obs_exp_margin = mean(pairs$obs_exp_margin[is.finite(pairs$obs_exp_margin)]),
    pairs_above_independence = sum(pairs$observed > pairs$expected_independence),
    pairs_above_margin = sum(pairs$observed > pairs$expected_margin),
    sig_above_margin = sum(pairs$p_adj < 0.05 & pairs$z > 0),
    sig_below_margin = sum(pairs$p_adj < 0.05 & pairs$z < 0),
    burden_var_observed = var(burden), burden_var_independence = sum(pf * (1 - pf)),
    chains_r = cor(colMeans(a), colMeans(b)),
    chains_max_z_diff = max(abs(colMeans(a) - colMeans(b)) / pmax(sdv, 1e-9))))
}

res <- lapply(names(GROUPS), one)
pairs <- bind_rows(lapply(res, `[[`, "pairs")); summ <- bind_rows(lapply(res, `[[`, "summary"))
write_tsv(pairs, file.path(OUT_TABLES, "coauxo_margin_null_pairs.tsv"))
write_tsv(summ,  file.path(OUT_TABLES, "coauxo_margin_null_summary.tsv"))
print(as.data.frame(summ %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
cat("\nStrongest above and below, global:\n")
gl <- pairs %>% filter(group == "global") %>% arrange(desc(z))
print(as.data.frame(bind_rows(head(gl, 15), tail(gl, 15)) %>% select(pair, observed, expected_margin, obs_exp_margin, z, p_adj) %>%
                      mutate(across(where(is.double), ~ signif(.x, 3)))), row.names = FALSE)
