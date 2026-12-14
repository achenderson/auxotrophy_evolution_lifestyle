# fit_helpers.R
#
# Shared model-fitting helpers. Sourced by every modelling script; not a
# pipeline step in itself.
#
# phyloglm's "btol limit reached" warning says that the optimiser touched the
# bound on the linear predictor at some point; it does not say that the converged
# solution sits on the bound. Every fit here therefore records interpretable
# diagnostics, and `save_model_bundle()` writes the fits and their diagnostics
# together with input checksums.
#
# HOW TO READ THE DIAGNOSTICS
#
#   eta_frac_of_btol   max|linear predictor| / btol. Near 1 means the bound is
#                      binding. Well below 1 means any warning was transient
#                      and the estimate is not bound-limited.
#
#   prob_margin        how far the most extreme fitted probability is from 0
#                      or 1, against `prob_floor_from_btol` = 1/(1+exp(btol)),
#                      the floor btol implies. A margin far above that floor
#                      means the bound is not active.
#
#   alphaWarn          phyloglm's own flag for the phylogenetic parameter:
#                      0 = not near a bound, 1 = near lower, 2 = near upper.
#                      A btol warning together with a non-zero alphaWarn
#                      points to quasi-separation rather than numerical noise.
#
#   verdict            "interior" / "near bound" / "at bound", from the two
#                      quantitative checks above rather than from the warning.
#
# IF A MODEL IS AT THE BOUND: raising btol is NOT automatically the fix. It
# widens the search space, and the optimiser may land on a WORSE solution. Only
# accept a higher btol if it gives a HIGHER log-likelihood and no negative
# partial R2.

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
})

# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------
.grab <- function(expr, default = NA_real_) {
  tryCatch({
    v <- expr
    if (is.null(v) || length(v) == 0) default else v
  }, error = function(e) default)
}

.md5 <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  unname(tools::md5sum(path))
}

# ---------------------------------------------------------------------------
# phyloglm: fit, capturing btol/boundary warnings instead of printing them
# ---------------------------------------------------------------------------
fit_phyloglm_safe <- function(formula, data, phy, btol = 30,
                              method = "logistic_MPLE",
                              start.beta = NULL, start.alpha = NULL) {
  warned <- FALSE
  msgs   <- character(0)

  fit <- tryCatch({
    withCallingHandlers(
      phyloglm(formula, data = data, phy = phy, method = method, btol = btol,
               start.beta = start.beta, start.alpha = start.alpha),
      warning = function(w) {
        m <- conditionMessage(w)
        if (grepl("btol|boundary", m)) {
          warned <<- TRUE
          msgs   <<- c(msgs, m)
        }
        invokeRestart("muffleWarning")
      }
    )
  }, error = function(e) {
    msgs <<- c(msgs, paste("ERROR:", conditionMessage(e)))
    NULL
  })

  list(fit = fit, warned = warned, messages = msgs, btol = btol)
}

# ---------------------------------------------------------------------------
# phyloglm: diagnostics for one fit
# ---------------------------------------------------------------------------
phyloglm_diagnostics <- function(res, label = NA_character_,
                                 model = NA_character_) {
  if (is.null(res$fit)) {
    return(tibble(label = label, model = model, fitted = FALSE,
                  btol = res$btol, warned = res$warned,
                  messages = paste(res$messages, collapse = " | ")))
  }
  f    <- res$fit
  btol <- res$btol

  eta <- .grab(as.numeric(f$linear.predictors), NA_real_)
  fv  <- .grab(as.numeric(f$fitted.values), NA_real_)

  max_abs_eta <- if (all(is.na(eta))) NA_real_ else max(abs(eta), na.rm = TRUE)
  min_fit <- if (all(is.na(fv))) NA_real_ else min(fv, na.rm = TRUE)
  max_fit <- if (all(is.na(fv))) NA_real_ else max(fv, na.rm = TRUE)

  prob_margin <- if (is.na(min_fit)) NA_real_ else min(min_fit, 1 - max_fit)
  prob_floor  <- if (is.na(btol)) NA_real_ else 1 / (1 + exp(btol))
  eta_frac    <- if (is.na(max_abs_eta) || is.na(btol)) NA_real_ else max_abs_eta / btol

  verdict <- dplyr::case_when(
    is.na(eta_frac)                                                    ~ "unknown",
    eta_frac >= 0.99                                                   ~ "at bound",
    !is.na(prob_margin) & !is.na(prob_floor) &
      prob_margin <= prob_floor * 10                                   ~ "at bound",
    eta_frac >= 0.90                                                   ~ "near bound",
    TRUE                                                               ~ "interior"
  )

  tibble(
    label                = label,
    model                = model,
    fitted               = TRUE,
    n                    = .grab(as.integer(f$n), NA_integer_),
    n_coef               = .grab(length(coef(f)), NA_integer_),
    btol                 = btol,
    warned               = res$warned,
    max_abs_eta          = max_abs_eta,
    eta_frac_of_btol     = eta_frac,
    min_fitted_prob      = min_fit,
    max_fitted_prob      = max_fit,
    prob_margin          = prob_margin,
    prob_floor_from_btol = prob_floor,
    alpha                = .grab(as.numeric(f$alpha)),
    alphaWarn            = .grab(as.integer(f$alphaWarn), NA_integer_),
    convergence          = .grab(as.integer(f$convergence), NA_integer_),
    logLik               = .grab(as.numeric(logLik(f))),
    AIC                  = .grab(as.numeric(AIC(f))),
    verdict              = verdict,
    messages             = paste(res$messages, collapse = " | ")
  )
}

# ---------------------------------------------------------------------------
# Multi-start fitting
# ---------------------------------------------------------------------------
# phyloglm's optimiser often stops at a local optimum when started from its
# default values. Example: the Ile environment model at c85 had logLik -2116.9
# from the default start but -2072.9 when started from the intercept-only
# solution; environment dAIC went 28 -> 116 and the aquatic coefficient changed
# sign. The model and estimator are unchanged; only the starting point differs.
#
# Every model is fitted from up to three starts and the fit with the highest
# objective is kept:
#   "default"    phyloglm's own starting values (used in the original submission)
#   "intercept"  the intercept-only solution, zeros for the other coefficients,
#                and the intercept-only alpha
#   "glm"        coefficients from an ordinary binomial GLM on the same rows
# Each coefficient start is crossed with several alpha starts (ALPHA_GRID), and
# the best solution is then polished by one restart from itself (~15 fits).
# The objective compared is penlogLik for logistic_MPLE (the quantity that
# method maximises) and logLik otherwise.
#
# Set AUXO_MULTISTART=0 to reproduce the default-start fits.
MULTISTART <- Sys.getenv("AUXO_MULTISTART", "1") != "0"
# Alpha starting values crossed with each coefficient start: three
# starts alone left 7/16 environment models disagreeing between sum-to-zero and
# treatment coding of the same model; an alpha grid plus GLM start resolved them).
ALPHA_GRID <- c(0.5, 1, 2, 4, 8)

.objective <- function(fit) {
  if (is.null(fit)) return(-Inf)
  v <- if (!is.null(fit$penlogLik)) fit$penlogLik else fit$logLik
  if (is.null(v) || !is.finite(v)) -Inf else as.numeric(v)
}

fit_phyloglm_multistart <- function(formula, data, phy, btol = 30,
                                    method = "logistic_MPLE", cross_coding = TRUE) {
  res_def <- fit_phyloglm_safe(formula, data, phy, btol = btol, method = method)
  cands <- list(default = res_def)

  mf <- tryCatch(model.frame(formula, data), error = function(e) NULL)
  X  <- if (is.null(mf)) NULL else tryCatch(model.matrix(formula, mf), error = function(e) NULL)
  p  <- if (is.null(X)) NA_integer_ else ncol(X)

  if (!is.na(p) && p > 1) {
    # Coefficient starts: intercept-only solution (others 0) and ordinary GLM.
    beta_starts <- list()
    f0 <- update(formula, . ~ 1)
    r0 <- fit_phyloglm_safe(f0, data, phy, btol = btol, method = method)
    alpha0 <- if (is.null(r0$fit)) NULL else r0$fit$alpha
    if (!is.null(r0$fit))
      beta_starts$intercept <- c(unname(coef(r0$fit)), rep(0, p - 1))
    g <- tryCatch(suppressWarnings(glm(formula, data = mf, family = binomial)),
                  error = function(e) NULL)
    if (!is.null(g)) {
      b <- unname(coef(g))
      if (length(b) == p && all(is.finite(b)) && max(abs(as.numeric(X %*% b))) < btol)
        beta_starts$glm <- b
    }
    # Alpha starts: the likelihood is often multimodal in alpha, so cross each
    # coefficient start with a grid (plus phyloglm's own choice and the
    # intercept-only alpha).
    alpha_starts <- c(list(auto = NULL),
                      if (!is.null(alpha0)) list(null = alpha0),
                      setNames(as.list(ALPHA_GRID), paste0("a", ALPHA_GRID)))
    for (bn in names(beta_starts)) for (an in names(alpha_starts)) {
      cands[[paste(bn, an, sep = ":")]] <- fit_phyloglm_safe(
        formula, data, phy, btol = btol, method = method,
        start.beta = beta_starts[[bn]], start.alpha = alpha_starts[[an]])
    }
    # Cross-coding start. Sum-to-zero and treatment coding are
    # the same model, but the optimiser can reach a better optimum under one
    # than the other (Phe environment model: 17.5 logLik units). For any factor
    # with non-treatment contrasts, search again under treatment coding, map
    # that solution EXACTLY into this coding (same linear predictor, solved by
    # least squares on the design matrices), and continue from it. Reported
    # coefficients stay in the caller's coding.
    fac <- names(mf)[vapply(mf, function(v) is.factor(v) && !is.null(attr(v, "contrasts")) &&
                              !isTRUE(all.equal(unname(attr(v, "contrasts")),
                                                unname(contr.treatment(nlevels(v))))),
                            logical(1))]
    if (cross_coding && length(fac) > 0) {
      dT <- data
      for (v in fac) contrasts(dT[[v]]) <- contr.treatment(nlevels(dT[[v]]))
      rT <- fit_phyloglm_multistart(formula, dT, phy, btol = btol, method = method,
                                    cross_coding = FALSE)
      if (!is.null(rT$fit)) {
        XT <- model.matrix(formula, model.frame(formula, dT))
        eta_T <- as.numeric(XT %*% coef(rT$fit))
        b_map <- tryCatch(as.numeric(qr.solve(X, eta_T)), error = function(e) NULL)
        if (!is.null(b_map) && length(b_map) == p)
          cands$via_treatment <- fit_phyloglm_safe(formula, data, phy, btol = btol,
                                                   method = method,
                                                   start.beta = b_map,
                                                   start.alpha = rT$fit$alpha)
      }
    }

    # Polish: restart once from the best solution found so far.
    obj  <- vapply(cands, function(r) .objective(r$fit), numeric(1))
    bf   <- cands[[which.max(obj)]]$fit
    if (!is.null(bf))
      cands$polish <- fit_phyloglm_safe(formula, data, phy, btol = btol,
                                        method = method,
                                        start.beta = unname(coef(bf)),
                                        start.alpha = bf$alpha)
  }

  obj  <- vapply(cands, function(r) .objective(r$fit), numeric(1))
  best <- names(which.max(obj))
  out  <- cands[[best]]
  out$start_used        <- best
  out$objective_default <- obj[["default"]]
  out$objective_best    <- max(obj)
  out$objective_gain    <- max(obj) - obj[["default"]]
  out$n_starts          <- length(obj)
  # spread among starts that converged: a large spread means a rugged surface
  out$objective_spread  <- max(obj) - sort(obj[is.finite(obj)], decreasing = TRUE)[min(2, sum(is.finite(obj)))]
  out$starts_tried      <- paste(sprintf("%s=%.2f", names(obj), obj), collapse = "; ")
  out
}

# Fit and diagnose in one call. Returns list(fit = , diag = ).
fit_phyloglm_recorded <- function(formula, data, phy, btol = 30,
                                  label = NA_character_, model = NA_character_) {
  res <- if (MULTISTART) fit_phyloglm_multistart(formula, data, phy, btol = btol)
         else fit_phyloglm_safe(formula, data, phy, btol = btol)
  diag <- phyloglm_diagnostics(res, label, model)
  diag$multistart        <- MULTISTART
  diag$start_used        <- if (is.null(res$start_used)) "default" else res$start_used
  diag$objective_default <- if (is.null(res$objective_default)) NA_real_ else res$objective_default
  diag$objective_gain    <- if (is.null(res$objective_gain)) 0 else res$objective_gain
  diag$starts_tried      <- if (is.null(res$starts_tried)) NA_character_ else res$starts_tried
  list(fit = res$fit, diag = diag)
}

# ---------------------------------------------------------------------------
# phylolm: Gaussian, so no btol. Recorded for completeness and consistency.
# ---------------------------------------------------------------------------
fit_phylolm_safe <- function(formula, data, phy, model = "lambda") {
  msgs <- character(0)
  fit <- tryCatch(
    phylolm(formula, data = data, phy = phy, model = model),
    error = function(e) { msgs <<- c(msgs, conditionMessage(e)); NULL }
  )
  list(fit = fit, messages = msgs)
}

phylolm_diagnostics <- function(res, label = NA_character_,
                                model = NA_character_) {
  if (is.null(res$fit)) {
    return(tibble(label = label, model = model, fitted = FALSE,
                  messages = paste(res$messages, collapse = " | ")))
  }
  f <- res$fit
  tibble(
    label   = label,
    model   = model,
    fitted  = TRUE,
    n       = .grab(as.integer(f$n), NA_integer_),
    n_coef  = .grab(length(coef(f)), NA_integer_),
    optpar  = .grab(as.numeric(f$optpar)),   # Pagel's lambda, for model="lambda"
    sigma2  = .grab(as.numeric(f$sigma2)),
    logLik  = .grab(as.numeric(logLik(f))),
    AIC     = .grab(as.numeric(AIC(f))),
    messages = paste(res$messages, collapse = " | ")
  )
}

# ---------------------------------------------------------------------------
# Save fits and their diagnostics TOGETHER, with input checksums
# ---------------------------------------------------------------------------
# A summary table can no longer outlive the
# fits it came from, because both are written in one call alongside the md5 of
# every input used.
save_model_bundle <- function(models, diagnostics, out_dir, name,
                              inputs = character(0), notes = NULL) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  prov <- tibble(
    file = inputs,
    md5  = vapply(inputs, .md5, character(1)),
    size = vapply(inputs, function(p) if (file.exists(p)) file.size(p) else NA_real_, numeric(1))
  )

  bundle <- list(
    name        = name,
    created     = Sys.time(),
    R_version   = R.version.string,
    inputs      = prov,
    notes       = notes,
    diagnostics = diagnostics,
    models      = models
  )

  rds <- file.path(out_dir, paste0(name, "_bundle.rds"))
  tsv <- file.path(out_dir, paste0(name, "_diagnostics.tsv"))
  saveRDS(bundle, rds)
  write_tsv(diagnostics, tsv)

  cat(sprintf("\nSaved bundle : %s\n", rds))
  cat(sprintf("Diagnostics  : %s\n", tsv))
  invisible(bundle)
}

# ---------------------------------------------------------------------------
# Print a short convergence report. Call this at the end of every fitting
# script so problems are visible immediately, not discovered months later.
# ---------------------------------------------------------------------------
report_convergence <- function(diagnostics) {
  d <- diagnostics %>% filter(.data$fitted)
  if (nrow(d) == 0) { cat("\nNo models fitted.\n"); return(invisible(NULL)) }

  cat("\n", strrep("-", 70), "\n", sep = "")
  cat(sprintf("Convergence: %d models fitted\n", nrow(d)))

  if ("warned" %in% names(d))
    cat(sprintf("  emitted a btol warning : %d\n", sum(d$warned, na.rm = TRUE)))
  if ("verdict" %in% names(d)) {
    v <- table(d$verdict)
    cat("  verdict                :",
        paste(sprintf("%s=%d", names(v), as.integer(v)), collapse = "  "), "\n")
  }
  if ("alphaWarn" %in% names(d))
    cat(sprintf("  alpha at a bound       : %d\n",
                sum(!is.na(d$alphaWarn) & d$alphaWarn != 0)))
  if ("objective_gain" %in% names(d)) {
    cat(sprintf("  multi-start            : %s\n",
                if (isTRUE(any(d$multistart))) "on" else "off"))
    cat(sprintf("  improved on default >1 : %d  (max gain %.2f)\n",
                sum(d$objective_gain > 1, na.rm = TRUE),
                suppressWarnings(max(d$objective_gain, na.rm = TRUE))))
  }

  flagged <- d %>% filter(.data$verdict %in% c("at bound", "near bound") |
                          (!is.na(.data$alphaWarn) & .data$alphaWarn != 0))
  if (nrow(flagged) > 0) {
    cat("\n  Models where the bound may be constraining the solution:\n")
    flagged %>%
      dplyr::select(any_of(c("label", "model", "btol", "max_abs_eta",
                             "eta_frac_of_btol", "prob_margin", "alpha",
                             "alphaWarn", "verdict"))) %>%
      as.data.frame() %>% print(row.names = FALSE)
    cat("\n  Before raising btol, check that a higher value gives a HIGHER\n")
    cat("  log-likelihood. A wider bound can find a worse optimum.\n")
  } else if (any(d$warned, na.rm = TRUE)) {
    cat("\n  Warnings fired, but every converged solution is interior:\n")
    cat("  these estimates are not bound-limited.\n")
  }
  cat(strrep("-", 70), "\n")
  invisible(flagged)
}
