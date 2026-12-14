# 06_cooccurrence.R
#
# Figure 5 a/b      co-auxotrophy doubles / triples, observed vs expected
# Table S6a         OLS observed ~ expected, by broad environment
# Table S6b         OLS observed ~ expected, by phylum ("_phy" = phylum)
# Figures S16, S17  the same regressions drawn per group (environment / phylum)
#
# COHORT: mags (8,249 at >=85%, 5,512 at >=95%). No tree and no COGs are used
# in this script; Table S6b is a phylum-stratified OLS, not a phylogenetic model.
#
# NULL MODEL: expected = product of the marginal auxotrophy frequencies
# (independence). The margin-preserving (curveball) null is in script S16.
#
# STRATIFICATION: "Global" is the whole cohort, including genomes whose
# environment is "other"; the environment strata are animal / aquatic / soil /
# plant only. Phylum comes from proGenomes3_specI_lineageGTDB.tab, joined by
# specI.
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript 06_cooccurrence.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS

cohort_path  <- file.path(COHORT_DIR, "mags.tsv")
lineage_path <- "../data/proGenomes3_specI_lineageGTDB.tab"

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
traits <- read_tsv(cohort_path, show_col_types = FALSE) %>%
  dplyr::select(GCF, genome, starts_with("L."), class, broadclass, specI)

phylo <- read_tsv(lineage_path, show_col_types = FALSE) %>%
  filter(specI %in% traits$specI) %>%
  dplyr::select(specI, phylum)
traits <- traits %>% left_join(phylo, by = "specI")

stopifnot(sum(startsWith(names(traits), "L.")) == 16)
cat(sprintf("  mags cohort: %d genomes\n", nrow(traits)))
cat("  broadclass:\n"); print(table(traits$broadclass, useNA = "ifany"))
cat(sprintf("  phylum missing: %d\n", sum(is.na(traits$phylum))))

# ---------------------------------------------------------------------------
# Functions
# ---------------------------------------------------------------------------
compute_doubles <- function(df) {
  auxo_fraction <- df %>%
    summarise(across(starts_with("L."), ~mean(.==0))) %>%
    pivot_longer(everything(), names_to="aa", values_to="freq_zero")

  doubles <- combn(auxo_fraction$aa, 2, simplify=FALSE)

  expected <- map_dfr(doubles, \(cols)
    tibble(col1=cols[1], col2=cols[2],
           expected = prod(auxo_fraction$freq_zero[auxo_fraction$aa %in% cols]))
  )

  observed <- map_dfr(doubles, \(cols)
    tibble(col1=cols[1], col2=cols[2],
           observed = df %>%
             filter(if_all(all_of(cols), ~.x==0)) %>%
             summarise(freq=n()/nrow(df)) %>% pull(freq))
  )

  left_join(observed, expected, by=c("col1","col2"))
}

compute_triples <- function(df) {
  auxo_fraction <- df %>%
    summarise(across(starts_with("L."), ~mean(.==0))) %>%
    pivot_longer(everything(), names_to="aa", values_to="freq_zero")

  triples <- combn(auxo_fraction$aa, 3, simplify=FALSE)

  expected <- map_dfr(triples, \(cols)
    tibble(col1=cols[1], col2=cols[2], col3=cols[3],
           expected = prod(auxo_fraction$freq_zero[auxo_fraction$aa %in% cols]))
  )

  observed <- map_dfr(triples, \(cols)
    tibble(col1=cols[1], col2=cols[2], col3=cols[3],
           observed = df %>%
             filter(if_all(all_of(cols), ~.x==0)) %>%
             summarise(freq=n()/nrow(df)) %>% pull(freq))
  )

  left_join(observed, expected, by=c("col1","col2","col3"))
}

prepare_plot_data <- function(group_list, compute_fn){
  map_dfr(names(group_list), function(g){
    compute_fn(group_list[[g]]) %>%
      mutate(group=g)
  })
}

# ---------------------------------------------------------------------------
# Subgroups
# ---------------------------------------------------------------------------
env_groups <- list(
  global  = traits,
  aquatic = traits %>% filter(broadclass=="aquatic"),
  soil    = traits %>% filter(broadclass=="soil"),
  animal  = traits %>% filter(broadclass=="animal"),
  plant   = traits %>% filter(broadclass=="plant")
)
phyla_groups <- list(
  global         = traits,
  Firmicutes_A   = traits %>% filter(phylum=="Firmicutes_A"),
  Proteobacteria = traits %>% filter(phylum=="Proteobacteria"),
  Bacteroidota   = traits %>% filter(phylum=="Bacteroidota")
)

group_sizes <- bind_rows(
  tibble(set = "env",    group = names(env_groups),   n_genomes = map_int(env_groups, nrow)),
  tibble(set = "phylum", group = names(phyla_groups), n_genomes = map_int(phyla_groups, nrow))
)
cat("\nGroup sizes:\n"); print(as.data.frame(group_sizes), row.names = FALSE)

doubles_env <- prepare_plot_data(env_groups,   compute_doubles)
doubles_phy <- prepare_plot_data(phyla_groups, compute_doubles)
triples_env <- prepare_plot_data(env_groups,   compute_triples)
triples_phy <- prepare_plot_data(phyla_groups, compute_triples)

# ---------------------------------------------------------------------------
# Tables S6a / S6b
# ---------------------------------------------------------------------------
sig_stars <- function(p) case_when(
  p < 0.001 ~ "***",
  p < 0.01  ~ "**",
  p < 0.05  ~ "*",
  TRUE      ~ ""
)

fit_regression <- function(df, group_name, pair_type, compute_fn) {
  d <- compute_fn(df)
  if (nrow(d) < 3 || sd(d$expected) == 0) return(NULL)
  fit <- lm(observed ~ expected, data = d)
  sm  <- summary(fit)
  slope <- coef(fit)[["expected"]]
  se_slope <- sm$coefficients["expected", "Std. Error"]
  # t-test: slope vs 1
  t_vs1 <- (slope - 1) / se_slope
  df_res <- sm$df[2]
  p_vs1  <- 2 * pt(abs(t_vs1), df = df_res, lower.tail = FALSE)
  tibble(
    Group        = group_name,
    `Pair type`  = pair_type,
    N            = nrow(d),
    Intercept    = round(coef(fit)[["(Intercept)"]], 5),
    Slope        = round(slope, 4),
    `Std. error (slope)` = round(se_slope, 4),
    `R²`         = round(sm$r.squared, 3),
    `P (slope ≠ 1)` = signif(p_vs1, 3),
    `Sig`        = sig_stars(p_vs1)
  )
}

env_groups_t <- list(
  Global  = env_groups$global,
  Animal  = env_groups$animal,
  Aquatic = env_groups$aquatic,
  Soil    = env_groups$soil,
  Plant   = env_groups$plant
)
phy_groups_t <- list(
  Global         = phyla_groups$global,
  Proteobacteria = phyla_groups$Proteobacteria,
  Firmicutes_A   = phyla_groups$Firmicutes_A,
  Bacteroidota   = phyla_groups$Bacteroidota
)

s6_env <- bind_rows(
  map_dfr(names(env_groups_t), ~fit_regression(env_groups_t[[.x]], .x, "Doubles", compute_doubles)),
  map_dfr(names(env_groups_t), ~fit_regression(env_groups_t[[.x]], .x, "Triples", compute_triples))
)
s6_phy <- bind_rows(
  map_dfr(names(phy_groups_t), ~fit_regression(phy_groups_t[[.x]], .x, "Doubles", compute_doubles)),
  map_dfr(names(phy_groups_t), ~fit_regression(phy_groups_t[[.x]], .x, "Triples", compute_triples))
)

write_tsv(s6_env, file.path(OUT_TABLES, "table_s6a_coauxo_regression_env.tsv"))
write_tsv(s6_phy, file.path(OUT_TABLES, "table_s6b_coauxo_regression_phy.tsv"))
cat("\nTable S6a:\n"); print(as.data.frame(s6_env), row.names = FALSE)
cat("\nTable S6b:\n"); print(as.data.frame(s6_phy), row.names = FALSE)

# ---------------------------------------------------------------------------
# Descriptive summaries (NEW output, no new statistics): per-pair ratios and
# the headline numbers quoted in the text (mean obs/exp, pairs in excess).
# ---------------------------------------------------------------------------
short <- function(x) str_remove(x, "^L\\.")

pairs_all <- bind_rows(
  doubles_env %>% mutate(set = "env"),
  doubles_phy %>% filter(group != "global") %>% mutate(set = "phylum")
) %>%
  mutate(pair = paste(short(col1), short(col2), sep = "-"),
         obs_exp = observed / expected,
         excess  = observed - expected) %>%
  dplyr::select(set, group, pair, col1, col2, observed, expected, obs_exp, excess)

triples_all <- bind_rows(
  triples_env %>% mutate(set = "env"),
  triples_phy %>% filter(group != "global") %>% mutate(set = "phylum")
) %>%
  mutate(triple = paste(short(col1), short(col2), short(col3), sep = "-"),
         obs_exp = observed / expected,
         excess  = observed - expected)

write_tsv(pairs_all,   file.path(OUT_TABLES, "coauxo_doubles_by_group.tsv"))
write_tsv(triples_all, file.path(OUT_TABLES, "coauxo_triples_by_group.tsv"))

summ_pairs <- function(d, type) {
  d %>% group_by(set, group) %>%
    summarise(pair_type = type,
              n_combos = n(),
              mean_obs_exp   = mean(obs_exp, na.rm = TRUE),
              median_obs_exp = median(obs_exp, na.rm = TRUE),
              n_excess   = sum(observed > expected),
              n_deficit  = sum(observed < expected),
              n_expected_zero = sum(expected == 0),
              .groups = "drop")
}
coauxo_summary <- bind_rows(summ_pairs(pairs_all, "Doubles"),
                            summ_pairs(triples_all, "Triples")) %>%
  left_join(group_sizes, by = c("set", "group"))
write_tsv(coauxo_summary, file.path(OUT_TABLES, "coauxo_summary.tsv"))
cat("\nSummary (obs/exp, pairs in excess):\n")
print(as.data.frame(coauxo_summary %>% mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)

cat("\nGlobal doubles, top 10 by excess (observed - expected):\n")
pairs_all %>% filter(group == "global") %>% arrange(desc(excess)) %>% head(10) %>%
  mutate(across(where(is.double), ~ round(.x, 4))) %>%
  dplyr::select(pair, observed, expected, obs_exp, excess) %>%
  as.data.frame() %>% print(row.names = FALSE)

# ---------------------------------------------------------------------------
# Figure 5 a/b.
# coord_cartesian() zooms without dropping points, so the drawn global line
# matches the Table S6 slope.
# ---------------------------------------------------------------------------
phyla_colors <- c(
  "global"         = "grey50",
  "Proteobacteria" = "#637E4A",
  "Firmicutes_A"   = "#CB7456",
  "Bacteroidota"   = "#5B859E"
)
env_colors_si <- c(global = "grey50", animal = "#854B56", aquatic = "#2E4D6F",
                   soil = "#B38711", plant = "#637E4A")

panel_ab <- function(global_df, phy_df, lim, title) {
  phy_only <- phy_df %>% filter(group != "global") %>%
    mutate(group = factor(group, levels = setdiff(names(phyla_colors), "global")))
  ggplot() +
    geom_abline(slope = 1, intercept = 0, color = "grey70", linewidth = 0.5,
                linetype = "dashed") +
    geom_point(data = phy_only, aes(x = expected, y = observed, color = group),
               alpha = 0.5, size = 1.0) +
    geom_smooth(data = global_df, aes(x = expected, y = observed),
                method = "lm", se = FALSE, color = "grey70", linewidth = 1.1,
                fullrange = TRUE) +
    coord_cartesian(xlim = c(0, lim), ylim = c(0, lim)) +  # keeps all points in the line fit
    scale_color_manual(values = phyla_colors[setdiff(names(phyla_colors), "global")],
                       name = "Phylum") +
    labs(title = title, x = "Expected frequency", y = "Observed frequency") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold"))
}

p_a <- panel_ab(doubles_env %>% filter(group == "global"), doubles_phy, .3,
                "Co-auxotrophy: Doubles")
p_b <- panel_ab(triples_env %>% filter(group == "global"), triples_phy, .1,
                "Co-auxotrophy: Triples")
suppressWarnings({
  ggsave(file.path(OUT_FIGS, "fig5_panel_a_doubles.pdf"), p_a, width = 7, height = 6)
  ggsave(file.path(OUT_FIGS, "fig5_panel_b_triples.pdf"), p_b, width = 7, height = 6)
})

# How much the axis limits change the drawn line (diagnostic only)
drawn_slope <- function(d, lim) {
  dd <- d %>% filter(expected >= 0, expected <= lim, observed >= 0, observed <= lim)
  c(n_kept = nrow(dd), slope = unname(coef(lm(observed ~ expected, data = dd))[2]))
}
cat("\nFigure 5 drawn global line after axis clipping (vs Table S6 global slope):\n")
print(rbind(doubles = drawn_slope(doubles_env %>% filter(group == "global"), .3),
            triples = drawn_slope(triples_env %>% filter(group == "global"), .1)))

# SI Figures S16 / S17
supp_lines <- function(dbl, trp, cols, title) {
  bind_rows(
    dbl %>% dplyr::select(expected, observed, group) %>% mutate(pair_type = "Doubles"),
    trp %>% dplyr::select(expected, observed, group) %>% mutate(pair_type = "Triples")
  ) %>%
    mutate(group = factor(group, levels = names(cols))) %>%
    ggplot(aes(expected, observed, color = group)) +
    geom_point(aes(shape = pair_type), alpha = 0.4, size = 0.9) +
    geom_smooth(aes(linetype = pair_type), method = "lm", se = FALSE, linewidth = 1,
                fullrange = TRUE) +
    geom_abline(slope = 1, intercept = 0, color = "grey60", linewidth = 0.4) +
    coord_cartesian(xlim = c(0, .2), ylim = c(0, .3)) +
    scale_color_manual(values = cols, name = "Group") +
    scale_linetype_manual(values = c("Doubles"="dashed","Triples"="solid"), name="Combination") +
    scale_shape_manual(values = c("Doubles"=16,"Triples"=17), name="Combination") +
    labs(title = title, x = "Expected", y = "Observed") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold"))
}
suppressWarnings({
  ggsave(file.path(OUT_FIGS, "supp_fig_i_coauxo_env_lines.pdf"),
         supp_lines(doubles_env, triples_env, env_colors_si,
                    NULL),
         width = 10, height = 8, device = cairo_pdf)
  ggsave(file.path(OUT_FIGS, "supp_fig_j_coauxo_phy_lines.pdf"),
         supp_lines(doubles_phy, triples_phy, phyla_colors,
                    NULL),
         width = 10, height = 8, device = cairo_pdf)
})

# ---------------------------------------------------------------------------
# Save (no phyloglm fits; bundle holds the plot data for provenance)
# ---------------------------------------------------------------------------
save_model_bundle(
  models      = list(doubles_env = doubles_env, doubles_phy = doubles_phy,
                     triples_env = triples_env, triples_phy = triples_phy,
                     s6_env = s6_env, s6_phy = s6_phy),
  diagnostics = group_sizes,
  out_dir     = OUT_MODELS,
  name        = "cooccurrence",
  inputs      = c(cohort_path, lineage_path),
  notes       = paste("OLS observed ~ expected; expected = product of marginals.",
                      "No phylogenetic models; no btol diagnostics apply.")
)
cat("\nNo phyloglm models in this script; report_convergence() not applicable.\n")
cat("Done.\n")
