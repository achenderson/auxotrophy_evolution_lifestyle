# S10_intracellular_sensitivity.R
#
# Supplementary Figures S28-S29, Supplementary Methods S16: are the core results
# driven by obligate intracellular / dedicated symbiont lineages?
#
#   Part 0  flag intracellular taxa (GTDB lineage via specI), characterise them,
#           burden-bin composition                         cohort: mags
#   Part 1  environment phyloglm (script 03 model) + intercept-only fits, whose
#           alpha gives the half-life comparison           cohort: mags_tree_env
#   Part 2  COG % ~ burden bin, phylolm lambda (Fig 4c model)
#                                                          cohort: mags_tree
#   Part 3  PGLMM auxotrophy identity x leave-one-out burden, log2 enrichment
#           and crossover                                  cohort: mags_tree
#
# Each part fits the model on the cohort ("full") and on the cohort with a
# removal set dropped. This is the only script that drops genomes itself.
#
# REMOVAL SETS
#   old_list  orders, families and genera of obligate intracellular bacteria and
#             dedicated symbionts (listed below). Main set: 101 of 8,249 MAGs at
#             >= 85% completeness.
#   extended  old_list + phylum Patescibacteria + phylum Bdellovibrionota
#             (incl. GTDB-suffixed _C etc.) + class Vampirovibrionia.
#
# FITTING: phyloglm via fit_phyloglm_recorded() (multi-start, logistic_MPLE,
#   btol = 50); phylolm lambda; phyr::pglmm package defaults. Tree rescaled by
#   the height of the full bac120 tree (see paths.R), then pruned.
#
# Environment:
#   AUXO_THRESHOLD = 85 | 95
#   S10_PARTS      = subset of "0123" (default "0123")
#   S10_SETS       = comma list of removal sets (default "old_list,extended")
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript S10_intracellular_sensitivity.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(phyr)
  library(ggrepel)
  library(parallel)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

PARTS   <- strsplit(Sys.getenv("S10_PARTS", "0123"), "")[[1]]
SETS    <- strsplit(Sys.getenv("S10_SETS", "old_list,extended"), ",")[[1]]
N_CORES <- as.integer(Sys.getenv("S10_CORES", "2"))   # brief rule 7: at most 2
BTOL_ENV <- 50
CACHE_DIR <- file.path(OUT_MODELS, "S10_pglmm_cache")
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

LINEAGE_PATH <- "../data/proGenomes3_specI_lineageGTDB.tab"
COG_FRAC_PATH <- "../results/models/cog_fractions.tsv"        # raw %, as in script 05
P_MAGS     <- file.path(COHORT_DIR, "mags.tsv")
P_TREE_C   <- file.path(COHORT_DIR, "mags_tree.tsv")
P_TREE_T   <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
P_ENV_C    <- file.path(COHORT_DIR, "mags_tree_env.tsv")
P_ENV_T    <- file.path(COHORT_DIR, "tree_mags_tree_env.nwk")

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
fig_name <- function(base, set) {
  file.path(OUT_FIGS, if (set == "old_list") paste0(base, ".pdf") else paste0(base, "_", set, ".pdf"))
}

# ===========================================================================
# Part 0 -- flag definition, applied to every cohort
# ===========================================================================
intracellular_orders <- c(
  "Rickettsiales", "Holosporales", "Chlamydiales", "Mycoplasmatales",
  "Entomoplasmatales", "Acholeplasmatales", "Coxiellales", "Legionellales",
  "Francisellales"
)
intracellular_families <- c(
  "Rickettsiaceae", "Anaplasmataceae", "Midichloriaceae",
  "Coxiellaceae", "Chlamydiaceae", "Mycoplasmataceae",
  "Francisellaceae", "Buchneraceae"
)
intracellular_genera <- c(
  "Buchnera", "Wigglesworthia", "Blochmannia", "Blattabacterium",
  "Carsonella", "Sulcia", "Portiera", "Baumannia", "Tremblaya",
  "Moranella", "Hodgkinia", "Zinderia", "Nasuia", "Profftella",
  "Riesia", "Sodalis", "Arsenophonus", "Hamiltonella", "Regiella",
  "Serratia_symbiotica", "Wolbachia", "Rickettsia", "Orientia",
  "Ehrlichia", "Anaplasma", "Neorickettsia", "Coxiella",
  "Chlamydia", "Chlamydophila", "Parachlamydia", "Protochlamydia",
  "Waddlia", "Simkania", "Mycoplasma", "Mycoplasmoides",
  "Mycoplasmopsis", "Metamycoplasma", "Malacoplasma", "Ureaplasma",
  "Spiroplasma", "Phytoplasma", "Liberibacter", "Lawsonia",
  "Orientia", "Piscirickettsia", "Neoehrlichia"
)
# Extended set (see header)
extended_phyla   <- c("Patescibacteria", "Bdellovibrionota")
extended_classes <- c("Vampirovibrionia")

strip_gtdb_suffix <- function(x) str_remove(x, "_[A-Z]+$")

lineage <- read_tsv(LINEAGE_PATH, show_col_types = FALSE)
stopifnot(!anyDuplicated(lineage$specI))

# transmute renames GTDB `class` to tax_class: the cohort's own `class` column
# is the FINE ENVIRONMENT and must not be overwritten.
lineage_flagged <- lineage %>%
  transmute(
    specI,
    tax_phylum = phylum, tax_class = class, tax_order = order,
    tax_family = family, tax_genus = genus,
    genus_base = strip_gtdb_suffix(genus),
    order_base = strip_gtdb_suffix(order)
  ) %>%
  mutate(
    hit_order  = order_base %in% intracellular_orders | tax_order %in% intracellular_orders,
    hit_family = tax_family %in% intracellular_families,
    hit_genus  = genus_base %in% intracellular_genera,
    intracellular = hit_order | hit_family | hit_genus,
    flag_reason = case_when(
      hit_order  ~ paste0("order:",  tax_order),
      hit_family ~ paste0("family:", tax_family),
      hit_genus  ~ paste0("genus:",  tax_genus),
      TRUE       ~ NA_character_
    ),
    hit_extended = strip_gtdb_suffix(tax_phylum) %in% extended_phyla |
                   strip_gtdb_suffix(tax_class)  %in% extended_classes,
    extended = intracellular | hit_extended,
    extended_reason = case_when(
      intracellular ~ flag_reason,
      strip_gtdb_suffix(tax_phylum) %in% extended_phyla ~ paste0("phylum:", tax_phylum),
      strip_gtdb_suffix(tax_class) %in% extended_classes ~ paste0("class:", tax_class),
      TRUE ~ NA_character_
    ),
    # Clades named individually, summarised separately
    named_clades = tax_phylum == "Patescibacteria" |
                   order_base %in% c("Mycoplasmatales", "Acholeplasmatales")
  )

flag_cohort <- function(path) {
  read_tsv(path, show_col_types = FALSE) %>%
    left_join(lineage_flagged, by = "specI") %>%
    mutate(across(c(intracellular, extended, named_clades), ~ replace_na(.x, FALSE)))
}

traits_flagged <- flag_cohort(P_MAGS)
L_cols <- grep("^L\\.", names(traits_flagged), value = TRUE)
stopifnot(length(L_cols) == 16,
          all(rowSums(traits_flagged[, L_cols] == 0) == traits_flagged$sum_auxos))

# Removal sets, as logical columns of the flagged frame
set_col <- c(old_list = "intracellular", extended = "extended")
stopifnot(all(SETS %in% names(set_col)))

n_total <- nrow(traits_flagged)
n_nolin <- sum(is.na(traits_flagged$tax_order))
cat(sprintf("\nMAGs total (mags cohort)   : %d\n", n_total))
cat(sprintf("MAGs without GTDB lineage  : %d\n", n_nolin))
for (s in names(set_col)) {
  nf <- sum(traits_flagged[[set_col[s]]])
  cat(sprintf("Flagged [%-8s]          : %d  (%.2f%%), retained %d\n",
              s, nf, 100 * nf / n_total, n_total - nf))
}
if (sum(traits_flagged$intracellular) == 0)
  stop("No genomes flagged -- check that specI joins correctly to the lineage table.")

if ("0" %in% PARTS) {
  cat("\n=== Part 0: characterisation ===\n")
  burden_bin9 <- function(x) factor(case_when(
    x == 0 ~ "0", x %in% 1:2 ~ "1-2", x %in% 3:4 ~ "3-4", x %in% 5:6 ~ "5-6",
    x %in% 7:8 ~ "7-8", x %in% 9:10 ~ "9-10", x %in% 11:12 ~ "11-12",
    x %in% 13:14 ~ "13-14", TRUE ~ "15-16"),
    levels = c("0","1-2","3-4","5-6","7-8","9-10","11-12","13-14","15-16"))

  summ_rows <- list(); comp_rows <- list()
  flag_cols <- c(set_col, named_clades = "named_clades")
  for (s in names(flag_cols)) {
    fc <- flag_cols[[s]]
    summ_rows[[s]] <- traits_flagged %>%
      group_by(flagged = .data[[fc]]) %>%
      summarise(n = n(), mean_burden = mean(sum_auxos), median_burden = median(sum_auxos),
                mean_genome_Mb = mean(Genome_Size / 1e6, na.rm = TRUE), .groups = "drop") %>%
      mutate(set = s, pct = 100 * n / sum(n), .before = 1)
    comp_rows[[s]] <- traits_flagged %>%
      mutate(sum_auxos_bin = burden_bin9(sum_auxos)) %>%
      group_by(sum_auxos_bin) %>%
      summarise(n_total = n(), n_intracell = sum(.data[[fc]]),
                pct_intracell = 100 * sum(.data[[fc]]) / n(), .groups = "drop") %>%
      mutate(set = s, .before = 1)
  }
  summary_stats   <- bind_rows(summ_rows)
  bin_composition <- bind_rows(comp_rows)
  print(as.data.frame(summary_stats), row.names = FALSE)
  print(as.data.frame(bin_composition %>% filter(set == "old_list")), row.names = FALSE)

  flag_breakdown <- traits_flagged %>% filter(extended) %>%
    count(tax_phylum, tax_order, extended_reason, in_old_list = intracellular, sort = TRUE)
  print(as.data.frame(flag_breakdown), row.names = FALSE)
  env_breakdown <- traits_flagged %>% filter(extended) %>%
    count(in_old_list = intracellular, broadclass, sort = TRUE)
  print(as.data.frame(env_breakdown), row.names = FALSE)

  # Counts in each analysis cohort
  cohort_counts <- map_dfr(c(mags = P_MAGS, mags_tree = P_TREE_C, mags_tree_env = P_ENV_C),
    function(p) { d <- flag_cohort(p)
      tibble(n = nrow(d), old_list = sum(d$intracellular), extended = sum(d$extended),
             named_clades = sum(d$named_clades)) }, .id = "cohort") %>%
    mutate(threshold = THRESHOLD, .before = 1)
  print(as.data.frame(cohort_counts), row.names = FALSE)

  write_tsv(traits_flagged %>% filter(extended) %>%
              dplyr::select(genome, GCF, specI, tax_phylum, tax_class, tax_order,
                            tax_family, tax_genus, flag_reason, extended_reason,
                            in_old_list = intracellular, broadclass, sum_auxos, Genome_Size),
            file.path(OUT_MODELS, "intracellular_flagged_genomes.tsv"))
  write_tsv(bin_composition, file.path(OUT_MODELS, "intracellular_composition.tsv"))
  write_tsv(summary_stats,   file.path(OUT_TABLES, "intracellular_summary_stats.tsv"))
  write_tsv(cohort_counts,   file.path(OUT_TABLES, "intracellular_cohort_counts.tsv"))

  for (s in SETS) {
    bc <- bin_composition %>% filter(set == s)
    p_comp <- ggplot(bc, aes(x = sum_auxos_bin, y = pct_intracell)) +
      geom_col(fill = "#2E4D6F", alpha = 0.85) +
      geom_text(aes(label = sprintf("%d/%d", n_intracell, n_total)),
                vjust = -0.4, size = 3, colour = "grey30") +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank()) +
      labs(title    = "Obligate intracellular taxa by auxotrophy burden",
           subtitle = "Labels show flagged / total genomes in each bin",
           x        = "Number of amino acid auxotrophies",
           y        = "Percent of genomes flagged as intracellular")
    ggsave(fig_name("supp_intracellular_composition", s),
           plot = p_comp, device = cairo_pdf, width = 8, height = 5)
  }
}

datasets <- c("full", SETS)
subset_for <- function(d, ds) if (ds == "full") d else d[!d[[set_col[[ds]]]], , drop = FALSE]

# ===========================================================================
# Part 1 -- environment models + half-lives
# ===========================================================================
# Sum-to-zero tidy with imputed last level, as in script 03, with z, p and per-fit BH.
tidy_env_coefs <- function(fit, response_name, factor_levels) {
  coefs <- summary(fit)$coefficients
  df <- tibble(response = response_name, predictor = rownames(coefs),
               estimate = coefs[, "Estimate"], s_e = coefs[, "StdErr"],
               z_value = coefs[, "z.value"], p_value = 2 * pnorm(-abs(coefs[, "z.value"])))
  idx <- grep("^broadclass", df$predictor)
  if (length(idx) > 0) {
    vc <- vcov(fit)
    beta_last <- -sum(df$estimate[idx]); se_last <- sqrt(sum(vc[idx, idx]))
    z_last <- beta_last / se_last
    df <- bind_rows(df, tibble(response = response_name, predictor = "imputed",
                               estimate = beta_last, s_e = se_last, z_value = z_last,
                               p_value = 2 * pnorm(-abs(z_last))))
  }
  factor_map <- setNames(factor_levels, paste0("broadclass", seq_along(factor_levels)))
  df %>% mutate(predictor = case_when(
      predictor %in% names(factor_map) ~ factor_map[predictor],
      predictor == "imputed"           ~ factor_levels[length(factor_levels)],
      TRUE                             ~ predictor)) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"))
}

if ("1" %in% PARTS) {
  cat("\n=== Part 1: environment models (mags_tree_env) ===\n")
  env_cohort <- flag_cohort(P_ENV_C)
  tree_env   <- rescale_tree_as_submitted(read.tree(P_ENV_T))
  stopifnot(setequal(tree_env$tip.label, env_cohort$GCF))

  prep_env_data <- function(df_in, tree_in) {
    d <- df_in %>% filter(GCF %in% tree_in$tip.label) %>% column_to_rownames("GCF")
    t <- keep.tip(tree_in, rownames(d))
    d <- d[t$tip.label, ]
    list(data = d, tree = t)
  }

  fit_env_one <- function(resp, prep, label) {
    d <- prep$data; t <- prep$tree
    if (resp == "L.Glutamine") {
      d_use <- d[!is.na(d$broadclass) & d$broadclass != "plant", , drop = FALSE]
      levs  <- c("animal", "aquatic", "soil")
    } else {
      d_use <- d
      levs  <- c("animal", "aquatic", "soil", "plant")
    }
    df <- d_use[, c(resp, "broadclass"), drop = FALSE]
    df$broadclass <- factor(df$broadclass, levels = levs)
    df <- df[!is.na(df[[resp]]) & !is.na(df$broadclass), , drop = FALSE]
    if (nlevels(droplevels(df$broadclass)) < 2) {
      message("  [", label, "] ", resp, ": <2 environment levels -- skipped"); return(NULL)
    }
    df$broadclass <- droplevels(df$broadclass)
    levs_use <- levels(df$broadclass)
    contrasts(df$broadclass) <- contr.sum(length(levs_use))
    t_use <- keep.tip(t, rownames(df))
    df    <- df[t_use$tip.label, , drop = FALSE]

    f_full <- as.formula(paste0("`", resp, "` ~ broadclass"))
    f_int  <- as.formula(paste0("`", resp, "` ~ 1"))
    r_full <- fit_phyloglm_recorded(f_full, df, t_use, btol = BTOL_ENV,
                                    label = resp, model = paste0("env_", label))
    r_int  <- fit_phyloglm_recorded(f_int, df, t_use, btol = BTOL_ENV,
                                    label = resp, model = paste0("intercept_", label))
    out <- list(diag = bind_rows(r_full$diag, r_int$diag), fit_full = r_full$fit,
                fit_int = r_int$fit, coefs = NULL, halflife = NULL,
                df = df, tree = t_use, levs = levs_use, f_full = f_full, f_int = f_int)
    if (!is.null(r_full$fit))
      out$coefs <- tidy_env_coefs(r_full$fit, resp, levs_use) %>%
        mutate(dataset = label, btol_warned = r_full$diag$warned)
    if (!is.null(r_int$fit)) {
      a <- r_int$fit$alpha
      out$halflife <- tibble(response = resp, dataset = label, alpha = a,
                             half_life = log(2) / a, n = nrow(df))
    }
    if (!is.null(r_full$fit) && !is.null(r_int$fit))
      out$aic <- tibble(response = resp, dataset = label, n = nrow(df),
                        n_auxotroph = sum(df[[resp]] == 0),
                        AIC_null = AIC(r_int$fit), AIC_env = AIC(r_full$fit),
                        DeltaAIC_env = AIC(r_int$fit) - AIC(r_full$fit))
    out
  }

  env_out <- list()
  for (ds in datasets) {
    prep <- prep_env_data(subset_for(env_cohort, ds), tree_env)
    cat(sprintf("  [%s] %d genomes / %d tips\n", ds, nrow(prep$data), Ntip(prep$tree)))
    print(table(prep$data$broadclass))
    res <- mclapply(responses_ordered, fit_env_one, prep = prep, label = ds,
                    mc.cores = N_CORES, mc.preschedule = FALSE)
    names(res) <- responses_ordered
    bad <- vapply(res, function(r) inherits(r, "try-error"), logical(1))
    if (any(bad)) stop("env fit error: ", paste(names(res)[bad], collapse = ", "),
                       "\n", paste(unlist(res[bad]), collapse = "\n"))
    env_out[[ds]] <- res
    cat(sprintf("  [%s] done\n", ds))
  }

  grab <- function(field) bind_rows(lapply(env_out, function(r) bind_rows(lapply(r, `[[`, field))))
  env_coefs <- grab("coefs"); env_hl <- grab("halflife"); env_aic <- grab("aic")
  env_diag  <- grab("diag")
  write_tsv(env_coefs, file.path(OUT_MODELS, "intracellular_env_coefs_all.tsv"))
  write_tsv(env_aic,   file.path(OUT_MODELS, "intracellular_env_aic_all.tsv"))

  env_compare <- list(); hl_compare <- list(); aic_compare <- list(); env_summary <- list()
  for (s in SETS) {
    ec <- env_coefs %>% filter(dataset %in% c("full", s)) %>%
      mutate(dataset = if_else(dataset == "full", "full", "reduced")) %>%
      filter(predictor %in% c("animal", "aquatic", "soil", "plant")) %>%
      dplyr::select(response, predictor, dataset, estimate, s_e, p_adj) %>%
      pivot_wider(names_from = dataset, values_from = c(estimate, s_e, p_adj)) %>%
      filter(!is.na(estimate_full), !is.na(estimate_reduced)) %>%
      mutate(delta = estimate_reduced - estimate_full,
             or_full = exp(estimate_full), or_reduced = exp(estimate_reduced),
             sign_flip = sign(estimate_full) != sign(estimate_reduced),
             sig_full = p_adj_full < 0.05, sig_reduced = p_adj_reduced < 0.05,
             removal_set = s, .before = 1)
    env_compare[[s]] <- ec
    hl <- env_hl %>% filter(dataset %in% c("full", s)) %>%
      mutate(dataset = if_else(dataset == "full", "full", "reduced")) %>%
      dplyr::select(response, dataset, alpha, half_life) %>%
      pivot_wider(names_from = dataset, values_from = c(alpha, half_life)) %>%
      filter(!is.na(half_life_full), !is.na(half_life_reduced)) %>%
      mutate(delta_hl = half_life_reduced - half_life_full,
             pct_change = 100 * delta_hl / half_life_full, removal_set = s, .before = 1)
    hl_compare[[s]] <- hl
    ac <- env_aic %>% filter(dataset %in% c("full", s)) %>%
      mutate(dataset = if_else(dataset == "full", "full", "reduced")) %>%
      dplyr::select(response, dataset, n, n_auxotroph, DeltaAIC_env) %>%
      pivot_wider(names_from = dataset, values_from = c(n, n_auxotroph, DeltaAIC_env)) %>%
      mutate(removal_set = s, .before = 1)
    aic_compare[[s]] <- ac

    r_env <- cor(ec$estimate_full, ec$estimate_reduced, use = "complete.obs")
    r_hl  <- cor(hl$half_life_full, hl$half_life_reduced, use = "complete.obs")
    env_summary[[s]] <- tibble(
      removal_set = s, n_pairs = nrow(ec), pearson_r = r_env,
      mean_abs_delta = mean(abs(ec$delta)), max_abs_delta = max(abs(ec$delta)),
      sign_flips = sum(ec$sign_flip),
      sig_full = sum(ec$sig_full), sig_reduced = sum(ec$sig_reduced),
      sig_lost = sum(ec$sig_full & !ec$sig_reduced),
      sig_gained = sum(!ec$sig_full & ec$sig_reduced),
      sig_flip_among_sig = sum(ec$sign_flip & (ec$sig_full | ec$sig_reduced)),
      dAIC_env_pos_full = sum(ac$DeltaAIC_env_full > 2),
      dAIC_env_pos_reduced = sum(ac$DeltaAIC_env_reduced > 2),
      hl_pearson_r = r_hl, hl_mean_abs_pct_change = mean(abs(hl$pct_change)),
      hl_max_abs_pct_change = max(abs(hl$pct_change)))

    cat(sprintf("\n[%s] Environment coefficients: r = %.4f; n = %d; mean|d| = %.4f; max|d| = %.4f; sign flips = %d\n",
                s, r_env, nrow(ec), mean(abs(ec$delta)), max(abs(ec$delta)), sum(ec$sign_flip)))
    cat(sprintf("[%s] BH-significant: full %d, reduced %d (lost %d, gained %d)\n",
                s, sum(ec$sig_full), sum(ec$sig_reduced),
                sum(ec$sig_full & !ec$sig_reduced), sum(!ec$sig_full & ec$sig_reduced)))
    cat(sprintf("[%s] Half-lives: r = %.4f; mean |%% change| = %.2f%%\n",
                s, r_hl, mean(abs(hl$pct_change))))
    print(as.data.frame(hl %>% arrange(desc(abs(pct_change)))), row.names = FALSE)
    print(as.data.frame(ac %>% mutate(across(where(is.double), ~ round(.x, 2)))), row.names = FALSE)

    p_env <- ggplot(ec, aes(x = estimate_full, y = estimate_reduced,
                            colour = response, shape = predictor)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
      geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
      geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
      geom_point(size = 2.6, alpha = 0.85) +
      scale_colour_manual(values = auxo_colors, guide = "none") +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank()) +
      labs(title    = "Environment coefficients: all MAGs vs intracellular taxa removed",
           subtitle = sprintf("phyloglm sum-to-zero coefficients; Pearson r = %.4f; dashed = 1:1", r_env),
           x = "Coefficient, all MAGs (log-odds)",
           y = "Coefficient, intracellular removed (log-odds)", shape = "Environment")
    ggsave(fig_name("supp_intracellular_sens_env", s), plot = p_env,
           device = cairo_pdf, width = 8, height = 6)
  }
  # -------------------------------------------------------------------------
  # DIAGNOSTIC - cross-start check.
  # The full and reduced datasets differ by ~1-2% of genomes, so each one's
  # solution is a natural extra starting point for the other. Where a cross-
  # started refit reaches a higher penalised logLik, the multi-start fit was a
  # local optimum and part of the full-vs-reduced "shift" is optimiser noise.
  # The PRIMARY results above are unchanged; this writes a secondary
  # comparison built from the best optimum found per (dataset, AA, model).
  # -------------------------------------------------------------------------
  cat("\n--- Cross-start diagnostic ---\n")
  obj <- function(f) .objective(f)
  best_fit <- env_out   # copy; fits replaced where a cross start is better
  cross_rows <- list()
  for (s in SETS) for (aa in responses_ordered) for (m in c("full", "int")) {
    for (dir in c("full_from_red", "red_from_full")) {
      tgt_ds <- if (dir == "full_from_red") "full" else s
      src_ds <- if (dir == "full_from_red") s else "full"
      tgt <- env_out[[tgt_ds]][[aa]]; src <- env_out[[src_ds]][[aa]]
      if (is.null(tgt) || is.null(src)) next
      fslot <- paste0("fit_", m)
      if (is.null(tgt[[fslot]]) || is.null(src[[fslot]])) next
      if (length(coef(src[[fslot]])) != length(coef(tgt[[fslot]]))) next
      r <- fit_phyloglm_safe(tgt[[paste0("f_", m)]], tgt$df, tgt$tree, btol = BTOL_ENV,
                             start.beta = unname(coef(src[[fslot]])),
                             start.alpha = src[[fslot]]$alpha)
      cur_best <- best_fit[[tgt_ds]][[aa]][[fslot]]
      gain <- obj(r$fit) - obj(tgt[[fslot]])
      if (!is.null(r$fit) && obj(r$fit) > obj(cur_best)) best_fit[[tgt_ds]][[aa]][[fslot]] <- r$fit
      cross_rows[[length(cross_rows) + 1]] <- tibble(
        removal_set = s, response = aa, model = m, direction = dir,
        objective_multistart = obj(tgt[[fslot]]), objective_cross = obj(r$fit), gain = gain)
    }
  }
  cross_df <- bind_rows(cross_rows)
  write_tsv(cross_df, file.path(OUT_MODELS, "intracellular_env_crossstart_check.tsv"))
  cat(sprintf("Cross-started refits better by > 0.5: %d of %d (max gain %.2f)\n",
              sum(cross_df$gain > 0.5, na.rm = TRUE), nrow(cross_df),
              suppressWarnings(max(cross_df$gain, na.rm = TRUE))))
  print(as.data.frame(cross_df %>% filter(gain > 0.5) %>%
                        mutate(across(where(is.double), ~ round(.x, 2)))), row.names = FALSE)

  best_coefs <- bind_rows(lapply(names(best_fit), function(ds) bind_rows(lapply(responses_ordered, function(aa) {
    o <- best_fit[[ds]][[aa]]; if (is.null(o) || is.null(o$fit_full)) return(NULL)
    tidy_env_coefs(o$fit_full, aa, o$levs) %>% mutate(dataset = ds,
      DeltaAIC_env = AIC(o$fit_int) - AIC(o$fit_full), half_life = log(2) / o$fit_int$alpha)
  }))))
  write_tsv(best_coefs, file.path(OUT_MODELS, "intracellular_env_coefs_all_bestopt.tsv"))
  best_summary <- list(); best_compare <- list()
  for (s in SETS) {
    ec <- best_coefs %>% filter(dataset %in% c("full", s)) %>%
      mutate(dataset = if_else(dataset == "full", "full", "reduced")) %>%
      filter(predictor %in% c("animal", "aquatic", "soil", "plant")) %>%
      dplyr::select(response, predictor, dataset, estimate, p_adj) %>%
      pivot_wider(names_from = dataset, values_from = c(estimate, p_adj)) %>%
      filter(!is.na(estimate_full), !is.na(estimate_reduced)) %>%
      mutate(delta = estimate_reduced - estimate_full,
             sign_flip = sign(estimate_full) != sign(estimate_reduced),
             sig_full = p_adj_full < 0.05, sig_reduced = p_adj_reduced < 0.05,
             removal_set = s, .before = 1)
    best_compare[[s]] <- ec
    aa_tab <- best_coefs %>% filter(dataset %in% c("full", s)) %>%
      distinct(response, dataset, DeltaAIC_env, half_life) %>%
      mutate(dataset = if_else(dataset == "full", "full", "reduced")) %>%
      pivot_wider(names_from = dataset, values_from = c(DeltaAIC_env, half_life))
    best_summary[[s]] <- tibble(
      removal_set = s, n_pairs = nrow(ec),
      pearson_r = cor(ec$estimate_full, ec$estimate_reduced),
      mean_abs_delta = mean(abs(ec$delta)), max_abs_delta = max(abs(ec$delta)),
      sign_flips = sum(ec$sign_flip), sig_full = sum(ec$sig_full), sig_reduced = sum(ec$sig_reduced),
      sig_lost = sum(ec$sig_full & !ec$sig_reduced), sig_gained = sum(!ec$sig_full & ec$sig_reduced),
      sig_flip_among_sig = sum(ec$sign_flip & (ec$sig_full | ec$sig_reduced)),
      dAIC_env_pos_full = sum(aa_tab$DeltaAIC_env_full > 2),
      dAIC_env_pos_reduced = sum(aa_tab$DeltaAIC_env_reduced > 2),
      hl_pearson_r = cor(aa_tab$half_life_full, aa_tab$half_life_reduced),
      hl_mean_abs_pct_change = mean(abs(100 * (aa_tab$half_life_reduced / aa_tab$half_life_full - 1))))
  }
  write_tsv(bind_rows(best_compare), file.path(OUT_MODELS, "intracellular_sens_env_bestopt.tsv"))
  write_tsv(bind_rows(best_summary), file.path(OUT_TABLES, "intracellular_sens_env_summary_bestopt.tsv"))
  cat("\nBest-optimum comparison (diagnostic):\n")
  print(as.data.frame(bind_rows(best_summary)), row.names = FALSE)

  write_tsv(bind_rows(env_compare), file.path(OUT_MODELS, "intracellular_sens_env.tsv"))
  write_tsv(bind_rows(hl_compare),  file.path(OUT_MODELS, "intracellular_sens_halflife.tsv"))
  write_tsv(bind_rows(aic_compare), file.path(OUT_MODELS, "intracellular_sens_env_aic.tsv"))
  write_tsv(bind_rows(env_summary), file.path(OUT_TABLES, "intracellular_sens_env_summary.tsv"))

  save_model_bundle(
    models = lapply(env_out, function(r) list(full = lapply(r, `[[`, "fit_full"),
                                              intercept = lapply(r, `[[`, "fit_int"))),
    diagnostics = env_diag, out_dir = OUT_MODELS, name = "S10_env_models",
    inputs = c(P_ENV_C, P_ENV_T, LINEAGE_PATH, "../cohorts/full_tree_height.txt"),
    notes = paste("phyloglm logistic_MPLE btol 50 (multi-start); resp ~ broadclass",
                  "(contr.sum) and resp ~ 1; datasets:", paste(datasets, collapse = ", "),
                  "; Glutamine without plant."))
  report_convergence(env_diag)
}

# ===========================================================================
# Part 2 -- COG % ~ burden bin
# ===========================================================================
if ("2" %in% PARTS) {
  cat("\n=== Part 2: COG burden models (mags_tree) ===\n")
  tree_cohort <- flag_cohort(P_TREE_C)
  tree_mt     <- rescale_tree_as_submitted(read.tree(P_TREE_T))
  stopifnot(setequal(tree_mt$tip.label, tree_cohort$GCF))
  cogf <- read_tsv(COG_FRAC_PATH, show_col_types = FALSE)

  build_cog_data <- function(df_in) {
    df_in %>%
      dplyr::select(genome, GCF, sum_auxos) %>%
      mutate(sum_auxos_bin = case_when(
        sum_auxos == 0 ~ "0", sum_auxos %in% 1:2 ~ "1-2", sum_auxos %in% 3:4 ~ "3-4",
        sum_auxos %in% 5:6 ~ "5-6", sum_auxos %in% 7:8 ~ "7-8",
        sum_auxos %in% 9:10 ~ "9-10", sum_auxos %in% 11:12 ~ "11-12",
        sum_auxos %in% 13:14 ~ "13-14")) %>%
      mutate(sum_auxos_bin = factor(sum_auxos_bin,
               levels = c("0","1-2","3-4","5-6","7-8","9-10","11-12","13-14")),
             sum_auxos_bin = relevel(sum_auxos_bin, ref = "0")) %>%
      left_join(cogf, by = "genome") %>%
      na.omit()        # drops burden 15-16 (outside the bins); COG table is complete
  }
  prep_cog <- function(df_in, tree_in) {
    d <- build_cog_data(df_in)
    cog_cats <- grep("^cog_", names(d), value = TRUE)
    cog_cats <- setdiff(cog_cats, c("cog_Y", "cog_A", "cog_B", "cog_W", "cog_Z"))
    sds <- vapply(cog_cats, function(cc) sd(d[[cc]]), numeric(1))
    mns <- vapply(cog_cats, function(cc) mean(d[[cc]]), numeric(1))
    d <- d %>% mutate(across(all_of(cog_cats), ~ as.numeric(scale(.))))   # within-dataset z
    d <- d %>% filter(GCF %in% tree_in$tip.label) %>% column_to_rownames("GCF")
    t <- keep.tip(tree_in, rownames(d))
    d <- d[t$tip.label, ]
    list(data = d, tree = t, cogs = cog_cats, sd = sds, mean = mns)
  }
  stopifnot(all(tree_cohort$genome %in% cogf$genome))

  run_cog_models <- function(prep, label) {
    out <- mclapply(prep$cogs, function(cog) {
      res <- fit_phylolm_safe(as.formula(paste(cog, "~ sum_auxos_bin")),
                              data = prep$data, phy = prep$tree, model = "lambda")
      dg <- phylolm_diagnostics(res, label = cog, model = paste0("lambda_bin_", label))
      if (is.null(res$fit)) { message("  [", label, "] fail ", cog, ": ", res$messages)
        return(list(diag = dg, coefs = NULL)) }
      cf <- summary(res$fit)$coefficients
      bin_terms <- grep("sum_auxos_bin", rownames(cf), value = TRUE)
      list(diag = dg, coefs = tibble(
        COG = cog, term = bin_terms, bin = str_remove(bin_terms, "sum_auxos_bin"),
        estimate = unname(cf[bin_terms, "Estimate"]),
        estimate_pp = unname(cf[bin_terms, "Estimate"]) * prep$sd[[cog]],
        p_value = unname(cf[bin_terms, "p.value"]), dataset = label))
    }, mc.cores = N_CORES, mc.preschedule = FALSE)
    co <- bind_rows(lapply(out, `[[`, "coefs")) %>%
      mutate(p_adj = p.adjust(p_value, method = "BH"))       # as in script 05 (126 terms)
    list(coefs = co, diag = bind_rows(lapply(out, `[[`, "diag")))
  }

  cog_res <- list()
  for (ds in datasets) {
    prep <- prep_cog(subset_for(tree_cohort, ds), tree_mt)
    cat(sprintf("  [%s] %d genomes, %d COG categories; bins: %s\n", ds, nrow(prep$data),
                length(prep$cogs), paste(levels(droplevels(prep$data$sum_auxos_bin)), collapse = ", ")))
    print(table(prep$data$sum_auxos_bin))
    cog_res[[ds]] <- run_cog_models(prep, ds)
  }
  cog_all  <- bind_rows(lapply(cog_res, `[[`, "coefs"))
  cog_diag <- bind_rows(lapply(cog_res, `[[`, "diag"))
  write_tsv(cog_all,  file.path(OUT_MODELS, "intracellular_cog_coefs_all.tsv"))
  write_tsv(cog_diag, file.path(OUT_MODELS, "intracellular_cog_diagnostics.tsv"))

  bin_order <- c("1-2","3-4","5-6","7-8","9-10","11-12","13-14")
  cog_compare <- list(); cog_summary <- list()
  for (s in SETS) {
    cc <- full_join(
      cog_all %>% filter(dataset == "full") %>%
        dplyr::select(COG, bin, estimate_full = estimate, pp_full = estimate_pp, p_adj_full = p_adj),
      cog_all %>% filter(dataset == s) %>%
        dplyr::select(COG, bin, estimate_reduced = estimate, pp_reduced = estimate_pp, p_adj_reduced = p_adj),
      by = c("COG", "bin")) %>%
      filter(!is.na(estimate_full), !is.na(estimate_reduced)) %>%
      mutate(delta = estimate_reduced - estimate_full,
             sign_flip = sign(estimate_full) != sign(estimate_reduced),
             sig_full = p_adj_full < 0.05, sig_reduced = p_adj_reduced < 0.05,
             removal_set = s, .before = 1)
    cog_compare[[s]] <- cc
    r_cog <- cor(cc$estimate_full, cc$estimate_reduced, use = "complete.obs")
    cog_top <- cc %>% group_by(COG) %>%
      slice_max(order_by = match(bin, bin_order), n = 1, with_ties = FALSE) %>% ungroup()
    r_top <- cor(cog_top$estimate_full, cog_top$estimate_reduced, use = "complete.obs")
    cog_summary[[s]] <- tibble(
      removal_set = s, n_pairs = nrow(cc), pearson_r = r_cog,
      mean_abs_delta_sd = mean(abs(cc$delta)), sign_flips = sum(cc$sign_flip),
      sig_full = sum(cc$sig_full), sig_reduced = sum(cc$sig_reduced),
      sig_lost = sum(cc$sig_full & !cc$sig_reduced), sig_gained = sum(!cc$sig_full & cc$sig_reduced),
      sig_flip_among_sig = sum(cc$sign_flip & (cc$sig_full | cc$sig_reduced)),
      top_bin_r = r_top, top_bin_mean_abs_delta = mean(abs(cog_top$delta)),
      J_top_pp_full = cog_top$pp_full[cog_top$COG == "cog_J"],
      J_top_pp_reduced = cog_top$pp_reduced[cog_top$COG == "cog_J"])
    cat(sprintf("\n[%s] COG burden coefficients: r = %.4f; n = %d; mean|d| (SD) = %.4f; sign flips = %d\n",
                s, r_cog, nrow(cc), mean(abs(cc$delta)), sum(cc$sign_flip)))
    cat(sprintf("[%s] BH-significant: full %d, reduced %d (lost %d, gained %d)\n", s,
                sum(cc$sig_full), sum(cc$sig_reduced),
                sum(cc$sig_full & !cc$sig_reduced), sum(!cc$sig_full & cc$sig_reduced)))
    cat(sprintf("[%s] Top-bin only: r = %.4f, mean |delta| = %.4f\n", s, r_top, mean(abs(cog_top$delta))))
    if (any(cc$sign_flip))
      print(as.data.frame(cc %>% filter(sign_flip) %>%
              dplyr::select(COG, bin, pp_full, pp_reduced, p_adj_full, p_adj_reduced)), row.names = FALSE)

    p_cog <- ggplot(cc, aes(x = estimate_full, y = estimate_reduced, colour = bin)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
      geom_point(size = 2.2, alpha = 0.8) +
      ggrepel::geom_text_repel(data = cog_top, aes(label = str_remove(COG, "^cog_")),
        size = 2.8, colour = "grey30", max.overlaps = 25, show.legend = FALSE) +
      scale_colour_viridis_d(option = "mako", end = 0.85) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank()) +
      labs(title    = "COG burden coefficients: all MAGs vs intracellular taxa removed",
           subtitle = sprintf("phylolm (Pagel's lambda); Pearson r = %.4f; labels = highest bin per COG", r_cog),
           x = "Coefficient, all MAGs (SD units)",
           y = "Coefficient, intracellular removed (SD units)", colour = "Burden bin")
    ggsave(fig_name("supp_intracellular_sens_cog", s), plot = p_cog,
           device = cairo_pdf, width = 8.5, height = 6.5)
  }
  write_tsv(bind_rows(cog_compare), file.path(OUT_MODELS, "intracellular_sens_cog.tsv"))
  write_tsv(bind_rows(cog_summary), file.path(OUT_TABLES, "intracellular_sens_cog_summary.tsv"))
}

# ===========================================================================
# Part 3 -- PGLMM identity x burden
# ===========================================================================
if ("3" %in% PARTS) {
  cat("\n=== Part 3: PGLMM (mags_tree) ===\n")
  tree_cohort <- flag_cohort(P_TREE_C)
  tree_mt     <- rescale_tree_as_submitted(read.tree(P_TREE_T))
  stopifnot(setequal(tree_mt$tip.label, tree_cohort$GCF))

  bin_breaks <- c(-Inf, 1, 3, 5, 7, 9, 11, Inf)
  bin_labels <- c("1", "2-3", "4-5", "6-7", "8-9", "10-11", "12-15")

  prep_pglmm <- function(df_in, tree_in) {
    d <- df_in %>% filter(sum_auxos <= 15) %>%
      filter(GCF %in% tree_in$tip.label) %>% column_to_rownames("GCF")
    d$phylo <- rownames(d)
    t <- keep.tip(tree_in, rownames(d))
    list(data = d, tree = t)
  }

  build_pglmm_data <- function(prep, resp) {
    others <- setdiff(responses_ordered, resp)
    traits_loop <- prep$data %>%
      mutate(Y0 = as.integer(.data[[resp]] == 0),
             other_auxos = rowSums(across(all_of(others), ~ . == 0), na.rm = TRUE)) %>%
      mutate(other_auxos_bin = cut(other_auxos, breaks = bin_breaks,
                                   labels = bin_labels, right = TRUE)) %>%
      filter(!is.na(other_auxos_bin))
    keep_bins <- traits_loop %>% group_by(other_auxos_bin) %>%
      summarise(v = n_distinct(Y0), .groups = "drop") %>%
      filter(v > 1) %>% pull(other_auxos_bin) %>% as.character()
    traits_loop <- traits_loop %>%
      filter(as.character(other_auxos_bin) %in% union(keep_bins, "1")) %>%
      mutate(other_auxos_bin = droplevels(other_auxos_bin))
    if (nlevels(traits_loop$other_auxos_bin) < 2 || !"1" %in% levels(traits_loop$other_auxos_bin))
      return(NULL)
    traits_loop$other_auxos_bin <- relevel(traits_loop$other_auxos_bin, ref = "1")
    traits_loop
  }

  fit_pglmm_cached <- function(key, d, tree_in) {
    cache <- file.path(CACHE_DIR, paste0(key, ".rds"))
    if (file.exists(cache)) {
      res <- readRDS(cache)
      if (identical(res$n, nrow(d)) && identical(res$phylo, sort(d$phylo))) return(res)
    }
    tree_loop <- keep.tip(tree_in, d$phylo)
    msgs <- character(0); t0 <- Sys.time()
    fit <- tryCatch(withCallingHandlers(
      pglmm(Y0 ~ other_auxos_bin + (1 | phylo), data = d, family = "binomial",
            cov_ranef = list(phylo = tree_loop), verbose = FALSE),
      warning = function(w) {
        m <- conditionMessage(w)
        if (!grepl("dgTMatrix|deprecated|veraltet", m)) msgs <<- c(msgs, m)
        invokeRestart("muffleWarning")
      }),
      error = function(e) { msgs <<- c(msgs, paste("ERROR:", conditionMessage(e))); NULL })
    res <- list(B = if (is.null(fit)) NULL else fit$B,
                logLik = if (is.null(fit)) NA_real_ else as.numeric(fit$logLik),
                s2 = if (is.null(fit)) NA_real_ else as.numeric(fit$ss[1]^2),
                convcode = if (is.null(fit)) NA else paste(fit$convcode, collapse = ","),
                global_prev = mean(d$Y0, na.rm = TRUE),
                levels = levels(d$other_auxos_bin),
                secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                messages = msgs, n = nrow(d), phylo = sort(d$phylo))
    saveRDS(res, cache)
    res
  }

  jobs <- list()
  for (ds in datasets) {
    prep <- prep_pglmm(subset_for(tree_cohort, ds), tree_mt)
    cat(sprintf("  PGLMM [%s]: %d genomes / %d tips\n", ds, nrow(prep$data), Ntip(prep$tree)))
    for (resp in responses_ordered) {
      d <- build_pglmm_data(prep, resp)
      if (is.null(d)) { message("  [", ds, "] ", resp, ": insufficient bins -- skipped"); next }
      jobs[[length(jobs) + 1]] <- list(key = paste0(TAG, "_", ds, "_", resp), ds = ds,
                                       resp = resp, d = d, tree = prep$tree)
    }
  }
  cat(sprintf("Fitting %d pglmm models on %d workers (cache: %s)\n", length(jobs), N_CORES, CACHE_DIR))
  t_all <- Sys.time()
  fits <- mclapply(jobs, function(j) {
    r <- fit_pglmm_cached(j$key, j$d, j$tree)
    message(sprintf("  %-9s %-16s %7.1f s", j$ds, j$resp, r$secs))
    r
  }, mc.cores = N_CORES, mc.preschedule = FALSE)
  cat(sprintf("All pglmm fits done in %.1f min\n",
              as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
  bad <- vapply(fits, function(r) inherits(r, "try-error"), logical(1))
  if (any(bad)) stop("pglmm worker error: ", paste(unlist(fits[bad]), collapse = "\n"))

  pg_diag <- bind_rows(map2(fits, jobs, function(r, j) tibble(
    dataset = j$ds, AminoAcid = j$resp, fitted = !is.null(r$B), n = r$n,
    bins = paste(r$levels, collapse = ","), logLik = r$logLik, s2_phylo = r$s2,
    convcode = r$convcode, seconds = r$secs, messages = paste(r$messages, collapse = " | "))))
  write_tsv(pg_diag, file.path(OUT_MODELS, "intracellular_pglmm_diagnostics.tsv"))

  pg_all <- bind_rows(map2(fits, jobs, function(r, j) {
    if (is.null(r$B)) return(NULL)
    intercept <- as.numeric(r$B[1, 1])
    coef_df <- data.frame(term = rownames(r$B), estimate = as.numeric(r$B[, 1]))
    bin_logodds <- sapply(r$levels, function(b) {
      if (b == "1") intercept else {
        idx <- match(paste0("other_auxos_bin", b), coef_df$term)
        intercept + ifelse(is.na(idx), NA_real_, coef_df$estimate[idx])
      }
    })
    tibble(AminoAcid = j$resp, bin = r$levels,
           log2_enrich = log2(plogis(as.numeric(bin_logodds)) / r$global_prev),
           dataset = j$ds)
  }))
  write_tsv(pg_all, file.path(OUT_MODELS, "intracellular_pglmm_enrich_all.tsv"))

  pg_compare <- list(); pg_summary <- list(); pg_cross <- list()
  for (s in SETS) {
    pc <- full_join(
      pg_all %>% filter(dataset == "full") %>% dplyr::select(AminoAcid, bin, enrich_full = log2_enrich),
      pg_all %>% filter(dataset == s) %>% dplyr::select(AminoAcid, bin, enrich_reduced = log2_enrich),
      by = c("AminoAcid", "bin")) %>%
      filter(!is.na(enrich_full), !is.na(enrich_reduced)) %>%
      mutate(AminoAcid = factor(AminoAcid, levels = responses_ordered),
             bin = factor(bin, levels = bin_labels),
             delta = enrich_reduced - enrich_full, removal_set = s, .before = 1)
    pg_compare[[s]] <- pc
    r_pg <- cor(pc$enrich_full, pc$enrich_reduced, use = "complete.obs")
    crossover <- pc %>%
      pivot_longer(c(enrich_full, enrich_reduced), names_to = "dataset", values_to = "enrich") %>%
      arrange(AminoAcid, dataset, bin) %>%
      group_by(AminoAcid, dataset) %>%
      summarise(crossover_bin = {
        idx <- which(enrich > 0)
        if (length(idx) == 0) NA_character_ else as.character(bin[min(idx)])
      }, .groups = "drop") %>%
      pivot_wider(names_from = dataset, values_from = crossover_bin) %>%
      mutate(same = enrich_full == enrich_reduced, removal_set = s, .before = 1)
    pg_cross[[s]] <- crossover
    pg_summary[[s]] <- tibble(removal_set = s, n_pairs = nrow(pc), pearson_r = r_pg,
                              mean_abs_delta_log2 = mean(abs(pc$delta)),
                              enrich_sign_flips = sum(sign(pc$enrich_full) != sign(pc$enrich_reduced)),
                              crossovers_same = sum(crossover$same, na.rm = TRUE),
                              n_aa = nrow(crossover))
    cat(sprintf("\n[%s] PGLMM log2 enrichment: r = %.4f; n = %d; mean|d| = %.4f\n",
                s, r_pg, nrow(pc), mean(abs(pc$delta))))
    cat(sprintf("[%s] Crossover points unchanged for %d / %d amino acids\n",
                s, sum(crossover$same, na.rm = TRUE), nrow(crossover)))
    print(as.data.frame(crossover), row.names = FALSE)

    p_pg <- ggplot(pc, aes(x = enrich_full, y = enrich_reduced,
                           colour = AminoAcid, shape = bin)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
      geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
      geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
      geom_point(size = 2.3, alpha = 0.85) +
      scale_colour_manual(values = auxo_colors, guide = "none") +
      facet_wrap(~ AminoAcid, ncol = 4,
                 labeller = labeller(AminoAcid = function(x) gsub("L\\.", "", x))) +
      theme_minimal(base_size = 10) +
      theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 8)) +
      labs(title    = "PGLMM log2 enrichment: all MAGs vs intracellular taxa removed",
           subtitle = sprintf("Pearson r = %.4f across all AA x bin combinations; dashed = 1:1", r_pg),
           x = "log2 enrichment, all MAGs", y = "log2 enrichment, intracellular removed",
           shape = "Burden bin")
    ggsave(fig_name("supp_intracellular_sens_pglmm", s), plot = p_pg,
           device = cairo_pdf, width = 12, height = 10)
  }
  write_tsv(bind_rows(pg_compare), file.path(OUT_MODELS, "intracellular_sens_pglmm.tsv"))
  write_tsv(bind_rows(pg_cross),   file.path(OUT_MODELS, "intracellular_sens_pglmm_crossover.tsv"))
  write_tsv(bind_rows(pg_summary), file.path(OUT_TABLES, "intracellular_sens_pglmm_summary.tsv"))
}

cat("\nS10 done.\n")
