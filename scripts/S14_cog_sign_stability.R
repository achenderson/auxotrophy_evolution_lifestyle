# S14_cog_sign_stability.R
#
# DIAGNOSTIC. Fits each univariate COG model (Fig 4a / Table S3,
# btol 40) from many starts and records EVERY solution reached, not only the
# best. Question: how many coefficients have another near-equally good solution
# with the opposite sign? Such a coefficient is not well determined, whatever
# its p-value says: the standard error is conditional on the fitted alpha and on
# that one optimum. "Near-equal" = within 1.92 penalised log-likelihood units,
# the usual 95% likelihood-interval cut-off.
#
# Run from scripts/:  AUXO_THRESHOLD=85 Rscript S14_cog_sign_stability.R

suppressPackageStartupMessages({ library(tidyverse); library(parallel) })
source("fit_helpers.R")
source("paths.R")

BTOL <- 40; N_CORES <- 3; NEAR <- 1.92
cog <- read_tsv(COG_Z_PATH, show_col_types = FALSE)
preds <- grep("^cog_", names(cog), value = TRUE)
d <- read_tsv(file.path(COHORT_DIR, "mags_tree.tsv"), show_col_types = FALSE) %>%
  left_join(cog, by = "genome") %>% column_to_rownames("GCF")
tree <- rescale_tree_as_submitted(read.tree(file.path(COHORT_DIR, "tree_mags_tree.nwk")))
d <- d[tree$tip.label, ]
stopifnot(!anyNA(d[, preds]))
responses <- grep("^L[.]", names(d), value = TRUE)

sol <- function(r, label) {
  if (is.null(r$fit)) return(NULL)
  s <- summary(r$fit)$coefficients
  tibble(start = label, est_auxo = -s[2, "Estimate"], se = s[2, "StdErr"], z = s[2, "z.value"],
         p = 2 * pnorm(-abs(s[2, "z.value"])), alpha = r$fit$alpha,
         logLik = r$fit$logLik, pen = r$fit$penlogLik)
}

one_aa <- function(resp) {
  out <- list()
  f0 <- as.formula(paste0("`", resp, "` ~ 1"))
  r0 <- fit_phyloglm_safe(f0, d[, resp, drop = FALSE], tree, btol = BTOL)$fit
  for (pr in preds) {
    df <- d[, c(resp, pr)]
    f  <- as.formula(paste0("`", resp, "` ~ ", pr))
    gl <- suppressWarnings(glm(f, data = df, family = binomial))
    betas <- list(int = c(unname(coef(r0)), 0), glm = unname(coef(gl)))
    alphas <- list(auto = NULL, null = r0$alpha, a0.5 = 0.5, a1 = 1, a2 = 2, a4 = 4, a8 = 8)
    rows <- list(sol(fit_phyloglm_safe(f, df, tree, btol = BTOL), "default"))
    for (bn in names(betas)) for (an in names(alphas))
      rows[[length(rows) + 1]] <- sol(fit_phyloglm_safe(f, df, tree, btol = BTOL,
        start.beta = betas[[bn]], start.alpha = alphas[[an]]), paste(bn, an, sep = ":"))
    out[[pr]] <- bind_rows(rows) %>% mutate(response = resp, predictor = pr, .before = 1)
  }
  message(sprintf("[%s] %s done", format(Sys.time(), "%H:%M"), resp))
  bind_rows(out)
}

all <- mclapply(responses, one_aa, mc.cores = N_CORES, mc.preschedule = FALSE)
errs <- vapply(all, inherits, logical(1), "try-error")
if (any(errs)) stop("failed: ", paste(responses[errs], collapse = ", "), "\n", all[errs][[1]])
all <- bind_rows(all)
write_tsv(all, file.path(OUT_MODELS, "cog_sign_stability_solutions.tsv"))

summ <- all %>% group_by(response, predictor) %>%
  summarise(best_pen = max(pen), best_est = est_auxo[which.max(pen)], best_p = p[which.max(pen)],
            best_alpha = alpha[which.max(pen)],
            n_near = sum(pen >= best_pen - NEAR),
            near_min = min(est_auxo[pen >= best_pen - NEAR]),
            near_max = max(est_auxo[pen >= best_pen - NEAR]),
            alpha_near_min = min(alpha[pen >= best_pen - NEAR]),
            alpha_near_max = max(alpha[pen >= best_pen - NEAR]),
            opposite_gap = { o <- pen[sign(est_auxo) != sign(best_est)]
                             if (length(o)) best_pen - max(o) else NA_real_ },
            .groups = "drop") %>%
  mutate(flips_near = near_min < 0 & near_max > 0, sig_best = p.adjust(best_p, "BH") < 0.05)
write_tsv(summ, file.path(OUT_TABLES, "cog_sign_stability.tsv"))

cat(sprintf("Models: %d; significant at best fit: %d\n", nrow(summ), sum(summ$sig_best)))
cat(sprintf("Opposite-sign solution within %.2f units: %d (of which significant at best fit: %d)\n",
            NEAR, sum(summ$flips_near), sum(summ$flips_near & summ$sig_best)))
cat(sprintf("Any opposite-sign solution reached at all: %d\n", sum(!is.na(summ$opposite_gap))))
print(as.data.frame(summ %>% group_by(predictor) %>%
  summarise(sig = sum(sig_best), sig_and_flips = sum(sig_best & flips_near), flips_near = sum(flips_near)) %>%
  arrange(desc(flips_near))), row.names = FALSE)
