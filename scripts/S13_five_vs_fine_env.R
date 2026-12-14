# S13_five_vs_fine_env.R
#
# Does finer environmental resolution explain more? Compares, on IDENTICAL
# genomes, five broad classes (animal, aquatic, soil, plant, other) with the
# fine labels (13 classes at >= 85%). Identical genomes are needed because dAIC
# is not comparable across different genome sets.
#
# Fine-class rules are those of S03: classes with < 30 genomes
# dropped, then per amino acid classes with zero auxotrophs dropped, then
# classes that fall below 30. The five-class model uses the same rows.
#
# Fine labels nest within broad classes, so the fine model must fit at least as
# well on the penalised likelihood. It is therefore also started from the
# five-class solution, and any violation is reported.
#
# Run from scripts/:  AUXO_THRESHOLD=85 Rscript S13_five_vs_fine_env.R

suppressPackageStartupMessages({ library(tidyverse); library(parallel) })
source("fit_helpers.R")
source("paths.R")

BTOL <- 50; MIN_GROUP <- 30; N_CORES <- 2
d <- read_tsv(file.path(COHORT_DIR, "mags_tree.tsv"), show_col_types = FALSE) %>%
  column_to_rownames("GCF")
tree <- rescale_tree_as_submitted(read.tree(file.path(COHORT_DIR, "tree_mags_tree.nwk")))
stopifnot(setequal(rownames(d), tree$tip.label))

# every fine label must map to one broad class, or the models are not nested
map <- d %>% distinct(class, broadclass)
stopifnot(!anyDuplicated(map$class))

keep <- d %>% count(class) %>% filter(n >= MIN_GROUP) %>% pull(class)
d <- d[d$class %in% keep, ]
responses <- grep("^L[.]", names(d), value = TRUE)

one <- function(resp) {
  df <- d[, c(resp, "class", "broadclass")] %>% drop_na()
  zero <- df %>% group_by(class) %>% summarise(a = sum(.data[[resp]] == 0), .groups = "drop") %>%
    filter(a == 0) %>% pull(class)
  df <- df %>% filter(!class %in% zero)
  small <- df %>% count(class) %>% filter(n < MIN_GROUP) %>% pull(class)
  df <- df %>% filter(!class %in% small)
  df$class <- factor(df$class, levels = sort(unique(df$class)))
  contrasts(df$class) <- contr.sum(nlevels(df$class))
  df$broadclass <- factor(df$broadclass, levels = sort(unique(df$broadclass)))
  contrasts(df$broadclass) <- contr.sum(nlevels(df$broadclass))

  f0 <- as.formula(paste0("`", resp, "` ~ 1"))
  fb <- as.formula(paste0("`", resp, "` ~ broadclass"))
  ff <- as.formula(paste0("`", resp, "` ~ class"))
  r0 <- fit_phyloglm_recorded(f0, df, tree, btol = BTOL, label = resp, model = "null")
  rb <- fit_phyloglm_recorded(fb, df, tree, btol = BTOL, label = resp, model = "broad5")
  rf <- fit_phyloglm_recorded(ff, df, tree, btol = BTOL, label = resp, model = "fine")

  # Nested start: map the five-class solution exactly into the fine coding
  Xb <- model.matrix(fb, model.frame(fb, df)); Xf <- model.matrix(ff, model.frame(ff, df))
  b  <- as.numeric(qr.solve(Xf, as.numeric(Xb %*% coef(rb$fit))))
  rs <- fit_phyloglm_safe(ff, df, tree, btol = BTOL, start.beta = b, start.alpha = rb$fit$alpha)
  used_nested <- !is.null(rs$fit) && .objective(rs$fit) > .objective(rf$fit) + 1e-6
  fine <- if (used_nested) rs$fit else rf$fit

  message(sprintf("[%s] %s done", format(Sys.time(), "%H:%M"), resp))
  list(row = tibble(
    response = resp, n = nrow(df),
    n_fine = nlevels(df$class), n_broad = nlevels(df$broadclass),
    fine_dropped = paste(c(zero, small), collapse = "; "),
    dAIC_broad5 = r0$fit$aic - rb$fit$aic,
    dAIC_fine   = r0$fit$aic - fine$aic,
    fine_minus_broad5 = rb$fit$aic - fine$aic,   # positive = fine fits better
    pen_broad5 = rb$fit$penlogLik, pen_fine = fine$penlogLik,
    nested_ok  = fine$penlogLik >= rb$fit$penlogLik - 0.01,
    fine_used_nested_start = used_nested),
    diag = bind_rows(r0$diag, rb$diag, rf$diag))
}

res <- mclapply(responses, one, mc.cores = N_CORES, mc.preschedule = FALSE)
errs <- vapply(res, inherits, logical(1), "try-error")
if (any(errs)) stop("failed: ", paste(responses[errs], collapse = ", "), "\n", res[errs][[1]])
tab <- bind_rows(lapply(res, `[[`, "row"))
diag <- bind_rows(lapply(res, `[[`, "diag"))
write_tsv(tab, file.path(OUT_TABLES, "five_vs_fine_env.tsv"))
write_tsv(diag, file.path(OUT_MODELS, "five_vs_fine_env_diagnostics.tsv"))

print(as.data.frame(tab %>% select(response, n, n_fine, n_broad, dAIC_broad5, dAIC_fine, fine_minus_broad5, nested_ok) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)
cat(sprintf("\nMean dAIC: five classes %.1f, fine %.1f\n", mean(tab$dAIC_broad5), mean(tab$dAIC_fine)))
cat(sprintf("Fine better (>2): %d; tie: %d; five better (<-2): %d; nested violations: %d\n",
            sum(tab$fine_minus_broad5 > 2), sum(abs(tab$fine_minus_broad5) <= 2),
            sum(tab$fine_minus_broad5 < -2), sum(!tab$nested_ok)))
report_convergence(diag)
