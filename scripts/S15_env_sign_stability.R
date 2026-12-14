# S15_env_sign_stability.R
#
# DIAGNOSTIC, the Fig 3b counterpart of S14. Fits each environment
# model (sum-to-zero; glutamine without plant; btol 50) from many starts and
# records every solution reached. Starts: phyloglm's default; intercept-only and
# GLM coefficients x seven alpha starts; and, for every solution of the same
# search under treatment coding, a sum-coded restart mapped exactly from it.
# Only sum-coded fits are compared, because the penalised likelihood differs by
# a constant between codings. All four environment coefficients are recorded,
# the last imputed as minus the sum of the others, as in script 03.
# "Near-equal" = within 1.92 penalised log-likelihood units.
#
# Run from scripts/:  AUXO_THRESHOLD=85 Rscript S15_env_sign_stability.R

suppressPackageStartupMessages({ library(tidyverse); library(parallel) })
source("fit_helpers.R")
source("paths.R")

BTOL <- 50; N_CORES <- 3; NEAR <- 1.92
d <- read_tsv(file.path(COHORT_DIR, "mags_tree_env.tsv"), show_col_types = FALSE) %>%
  column_to_rownames("GCF")
tree <- rescale_tree_as_submitted(read.tree(file.path(COHORT_DIR, "tree_mags_tree_env.nwk")))
responses <- grep("^L[.]", names(d), value = TRUE)
ALPHAS <- list(auto = NULL, a0.5 = 0.5, a1 = 1, a2 = 2, a4 = 4, a8 = 8)

sol <- function(fit, label, lv) {
  if (is.null(fit)) return(NULL)
  b <- coef(fit); V <- fit$vcov; k <- length(lv); idx <- 2:k
  est <- c(b[idx], -sum(b[idx]))
  se  <- c(sqrt(diag(V)[idx]), sqrt(sum(V[idx, idx])))
  tibble(start = label, environment = lv, est_auxo = -est, se = se,
         p = 2 * pnorm(-abs(est / se)), alpha = fit$alpha,
         logLik = fit$logLik, pen = fit$penlogLik)
}

one <- function(resp) {
  lv <- if (resp == "L.Glutamine") c("animal", "aquatic", "soil") else c("animal", "aquatic", "soil", "plant")
  df <- d[d$broadclass %in% lv, c(resp, "broadclass")]
  tr <- keep.tip(tree, rownames(df)); df <- df[tr$tip.label, ]
  df$broadclass <- factor(df$broadclass, levels = lv)
  dS <- df; contrasts(dS$broadclass) <- contr.sum(length(lv))
  dT <- df; contrasts(dT$broadclass) <- contr.treatment(length(lv))
  f  <- as.formula(paste0("`", resp, "` ~ broadclass"))
  f0 <- as.formula(paste0("`", resp, "` ~ 1"))
  r0 <- fit_phyloglm_safe(f0, df[, resp, drop = FALSE], tr, btol = BTOL)$fit
  XS <- model.matrix(f, model.frame(f, dS)); XT <- model.matrix(f, model.frame(f, dT))
  al <- c(ALPHAS, list(null = r0$alpha))
  search <- function(data, X, tag) {
    g <- suppressWarnings(glm(f, data = data, family = binomial))
    be <- list(int = c(unname(coef(r0)), rep(0, length(lv) - 1)), glm = unname(coef(g)))
    fits <- list(default = fit_phyloglm_safe(f, data, tr, btol = BTOL)$fit)
    for (bn in names(be)) {
      if (max(abs(as.numeric(X %*% be[[bn]]))) >= BTOL) next
      for (an in names(al))
        fits[[paste(tag, bn, an, sep = ":")]] <- fit_phyloglm_safe(f, data, tr, btol = BTOL,
          start.beta = be[[bn]], start.alpha = al[[an]])$fit
    }
    Filter(Negate(is.null), fits)
  }
  fS <- search(dS, XS, "sum"); fT <- search(dT, XT, "trt")
  mapped <- lapply(names(fT), function(n) {
    b <- as.numeric(qr.solve(XS, as.numeric(XT %*% coef(fT[[n]]))))
    fit_phyloglm_safe(f, dS, tr, btol = BTOL, start.beta = b, start.alpha = fT[[n]]$alpha)$fit
  })
  names(mapped) <- paste0("via_", names(fT))
  all <- c(fS, Filter(Negate(is.null), mapped))
  message(sprintf("[%s] %s done (%d solutions)", format(Sys.time(), "%H:%M"), resp, length(all)))
  bind_rows(lapply(names(all), function(n) sol(all[[n]], n, lv))) %>%
    mutate(response = resp, .before = 1)
}

res <- mclapply(responses, one, mc.cores = N_CORES, mc.preschedule = FALSE)
errs <- vapply(res, inherits, logical(1), "try-error")
if (any(errs)) stop("failed: ", paste(responses[errs], collapse = ", "), "\n", res[errs][[1]])
res <- bind_rows(res)
write_tsv(res, file.path(OUT_MODELS, "env_sign_stability_solutions.tsv"))

summ <- res %>% group_by(response, environment) %>%
  summarise(best_pen = max(pen), best_est = est_auxo[which.max(pen)], best_se = se[which.max(pen)],
            best_p = p[which.max(pen)], best_alpha = alpha[which.max(pen)],
            near_min = min(est_auxo[pen >= best_pen - NEAR]),
            near_max = max(est_auxo[pen >= best_pen - NEAR]),
            alpha_near_min = min(alpha[pen >= best_pen - NEAR]),
            alpha_near_max = max(alpha[pen >= best_pen - NEAR]),
            opposite_gap = { o <- pen[sign(est_auxo) != sign(best_est)]
                             if (length(o)) best_pen - max(o) else NA_real_ },
            .groups = "drop") %>%
  group_by(response) %>% mutate(p_adj = p.adjust(best_p, "BH")) %>% ungroup() %>%
  mutate(sig_best = p_adj < 0.05, flips_near = near_min < 0 & near_max > 0)
write_tsv(summ, file.path(OUT_TABLES, "env_sign_stability.tsv"))

# Does the search reach at least as good a fit as the reported model?
rep <- read_tsv(file.path(OUT_MODELS, "phyloglm_environment_predicts_auxos.tsv"), show_col_types = FALSE) %>%
  filter(predictor != "(Intercept)") %>% transmute(response, environment = predictor, reported = -estimate, reported_p = p_adj)
chk <- inner_join(summ, rep, by = c("response", "environment"))
cat(sprintf("Reported vs best here: sign agreement %d/%d; max |difference| %.3f\n",
            sum(sign(chk$best_est) == sign(chk$reported)), nrow(chk), max(abs(chk$best_est - chk$reported))))
cat(sprintf("Coefficients: %d; significant at best fit: %d\n", nrow(summ), sum(summ$sig_best)))
cat(sprintf("Opposite-sign solution within %.2f units: %d (significant at best fit: %d)\n",
            NEAR, sum(summ$flips_near), sum(summ$flips_near & summ$sig_best)))
print(as.data.frame(summ %>% group_by(environment) %>%
  summarise(up_sig = sum(sig_best & best_est > 0), down_sig = sum(sig_best & best_est < 0),
            flips = sum(flips_near), sig_and_flips = sum(flips_near & sig_best))), row.names = FALSE)
print(as.data.frame(summ %>% filter(flips_near) %>%
  transmute(response, environment, best_est = round(best_est, 3), p_adj = signif(p_adj, 2),
            near_min = round(near_min, 3), near_max = round(near_max, 3),
            alpha_lo = round(alpha_near_min, 2), alpha_hi = round(alpha_near_max, 2),
            gap = round(opposite_gap, 2))), row.names = FALSE)
