# 05_cog_vs_burden.R
#
# Figure 4c, Tables S5a / S5b
# COG category representation ~ binned total auxotrophy burden.
#
# For each of 18 COG categories: phylolm (Pagel's lambda) of the z-scored COG
# percentage on a factor of burden bins (0, 1-2, ..., 13-14; ref "0"), BH across
# all 126 bin terms, back-transformed to percentage points ("_pp") with the
# mean/SD used for the z-scaling.
#
# COHORT: mags_tree.
#
# RESPONSE: raw COG percentage (cog_fractions.tsv), z-scored; not CLR. The
# z-scaling constants come from the >= 85% model set and are reused at >= 95%.
# phylolm is a Gaussian model, so the pp coefficients, intercepts and every
# p-value are invariant to this choice.
#
# Genomes with burden 15 or 16 fall outside the bins and are not modelled.
#
# TREE: rescaled by the height of the full bac120 tree (see paths.R).
#
# Run from scripts/:
#   AUXO_THRESHOLD=85 Rscript 05_cog_vs_burden.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(svglite)
})
source("fit_helpers.R")
source("paths.R")   # THRESHOLD, TAG, COHORT_DIR, OUT_MODELS, OUT_TABLES, OUT_FIGS, COG_Z_PATH

# COG_FRAC_PATH comes from paths.R (raw %, see header)
COHORT_PATH   <- file.path(COHORT_DIR, "mags_tree.tsv")
TREE_PATH     <- file.path(COHORT_DIR, "tree_mags_tree.nwk")
SCALE_BASE    <- "../cohorts/c85/mags_tree.tsv"           # z-scaling base, always c85

BIN_LEVELS <- c("0", "1-2", "3-4", "5-6", "7-8", "9-10", "11-12", "13-14")

bin_burden <- function(d) {
  d %>%
    mutate(sum_auxos_bin = case_when(
      sum_auxos == 0        ~ "0",
      sum_auxos %in% 1:2    ~ "1-2",
      sum_auxos %in% 3:4    ~ "3-4",
      sum_auxos %in% 5:6    ~ "5-6",
      sum_auxos %in% 7:8    ~ "7-8",
      sum_auxos %in% 9:10   ~ "9-10",
      sum_auxos %in% 11:12  ~ "11-12",
      sum_auxos %in% 13:14  ~ "13-14"
    )) %>%
    mutate(sum_auxos_bin = factor(sum_auxos_bin, levels = BIN_LEVELS)) %>%
    mutate(sum_auxos_bin = relevel(sum_auxos_bin, ref = "0"))
}

# ---------------------------------------------------------------------------
# 1. Cohort, burden bins, COG fractions
# ---------------------------------------------------------------------------
cohort <- read_tsv(COHORT_PATH, show_col_types = FALSE)
cogf   <- read_tsv(COG_FRAC_PATH, show_col_types = FALSE)

# Burden check: cohort sum_auxos must equal the count of 0-coded responses.
L_cols <- grep("^L\\.", names(cohort), value = TRUE)
stopifnot(length(L_cols) == 16,
          all(rowSums(cohort[, L_cols] == 0) == cohort$sum_auxos))

traits <- cohort %>%
  bin_burden() %>%
  left_join(cogf, by = "genome")

cog_cols <- grep("^cog_", names(traits), value = TRUE)
cog_cols <- setdiff(cog_cols, c("cog_Y", "cog_A", "cog_B", "cog_W", "cog_Z"))
stopifnot(length(cog_cols) == 18)
no_cog <- traits$genome[rowSums(is.na(traits[, cog_cols])) > 0]
if (GENOME_SET == "all" && length(no_cog) <= 6) {
  # Isolates + MAGs set: the 6 isolates without eggNOG annotation are left out
  # (see 01_build_cog_predictors.R).
  cat(sprintf("Leaving out %d isolates without COG annotation\n", length(no_cog)))
  traits <- traits %>% filter(!genome %in% no_cog)
} else if (length(no_cog) > 0)
  stop("Cohort genomes without COG fractions: cohort and cog_fractions.tsv disagree.")

n_all <- nrow(traits)
n_out_of_bins <- sum(is.na(traits$sum_auxos_bin))
traits <- traits %>% filter(!is.na(sum_auxos_bin))
cat(sprintf("  %s mags_tree: %d genomes; %d with burden 15-16 fall outside the bins (dropped); %d modelled\n",
            TAG, n_all, n_out_of_bins, nrow(traits)))

n_per_bin <- traits %>% count(sum_auxos_bin, name = "n", .drop = FALSE) %>%
  mutate(threshold = THRESHOLD, flag_lt20 = n < 20)
cat("\n  n per burden bin:\n"); print(as.data.frame(n_per_bin), row.names = FALSE)
if (any(n_per_bin$flag_lt20)) cat("  WARNING: bins with fewer than 20 genomes\n")

# ---------------------------------------------------------------------------
# 2. z-scaling of the response
#    Constants from the c85 model set, shared by both thresholds.
# ---------------------------------------------------------------------------
scale_set <- read_tsv(SCALE_BASE, show_col_types = FALSE) %>%
  bin_burden() %>% filter(!is.na(sum_auxos_bin)) %>%
  dplyr::select(genome) %>% left_join(cogf, by = "genome")

cog_means_sds <- bind_rows(lapply(cog_cols, function(col) {
  data.frame(COG_ID = col,
             mean   = mean(scale_set[[col]], na.rm = TRUE),
             sd     = sd(scale_set[[col]],   na.rm = TRUE))
}))
stopifnot(max(cog_means_sds$mean) > 1)  # means in %, not z

for (col in cog_cols) {
  ms <- cog_means_sds[cog_means_sds$COG_ID == col, ]
  traits[[col]] <- (traits[[col]] - ms$mean) / ms$sd
}

# ---------------------------------------------------------------------------
# 3. Tree (rescale full-tree height, then prune to the model set)
# ---------------------------------------------------------------------------
tree <- read.tree(TREE_PATH)
tree <- rescale_tree_as_submitted(tree)

traits_phylo <- traits %>% filter(GCF %in% tree$tip.label) %>%
  column_to_rownames("GCF")
stopifnot(nrow(traits_phylo) == nrow(traits))
tree <- keep.tip(tree, rownames(traits_phylo))
cat(sprintf("\n  tree: %d tips (full-tree height %.4f used for rescaling)\n",
            length(tree$tip.label), FULL_TREE_HEIGHT))

# ---------------------------------------------------------------------------
# 4. COG reference map
# ---------------------------------------------------------------------------
cog_ref <- tibble(
  COG_ID = c("cog_J", "cog_K", "cog_L", "cog_D", "cog_V", "cog_T", "cog_M", "cog_N",
             "cog_U", "cog_O", "cog_C", "cog_G", "cog_E", "cog_F", "cog_H", "cog_I",
             "cog_P", "cog_Q"),
  Full_Name = c("Translation", "Transcription", "Replication", "Cell Cycle",
                "Defense", "Signal Trans", "Cell Wall", "Motility",
                "Traffic", "Posttrans Mod", "Energy", "Carbohydrate",
                "Amino Acids", "Nucleotides", "Coenzymes", "Lipids",
                "Inorganic Ions", "Secondary Met")
)

# ---------------------------------------------------------------------------
# 5. Models
# ---------------------------------------------------------------------------
bin_results_list <- list()
intercept_list   <- list()
models <- list()
diags  <- list()

for (cog in cog_cols) {
  message("Modeling ", cog, "...")
  form <- as.formula(paste(cog, "~ sum_auxos_bin"))
  res  <- fit_phylolm_safe(form, data = traits_phylo, phy = tree, model = "lambda")
  diags[[cog]]  <- phylolm_diagnostics(res, label = cog, model = "lambda_bin")
  if (is.null(res$fit)) stop("phylolm failed for ", cog, ": ", res$messages)
  fit <- res$fit
  models[[cog]] <- fit

  coefs <- as.data.frame(summary(fit)$coefficients) %>%
    rownames_to_column("Term") %>%
    mutate(COG_ID = cog)

  intercept_list[[cog]] <- coefs %>%
    filter(Term == "(Intercept)") %>%
    dplyr::select(COG_ID, intercept = Estimate)

  bin_results_list[[cog]] <- coefs %>%
    filter(Term != "(Intercept)")
}

all_results <- bind_rows(bin_results_list) %>%
  mutate(p_adj = p.adjust(`p.value`, method = "BH")) %>%
  mutate(is_significant = p_adj < 0.05)
intercepts <- bind_rows(intercept_list)
diags <- bind_rows(diags)

# ---------------------------------------------------------------------------
# 6. Percentage-point back-transformation
# ---------------------------------------------------------------------------
all_results_pp <- all_results %>%
  left_join(cog_means_sds, by = "COG_ID") %>%
  mutate(Estimate = Estimate * sd,
         StdErr   = StdErr   * sd)

intercepts_pp <- intercepts %>%
  left_join(cog_means_sds, by = "COG_ID") %>%
  mutate(intercept = intercept * sd + mean)

saveRDS(all_results,    file.path(OUT_MODELS, "cog_bin_results.rds"))
saveRDS(intercepts,     file.path(OUT_MODELS, "cog_bin_intercepts.rds"))
saveRDS(all_results_pp, file.path(OUT_MODELS, "cog_bin_results_pp.rds"))
saveRDS(intercepts_pp,  file.path(OUT_MODELS, "cog_bin_intercepts_pp.rds"))
write_tsv(cog_means_sds, file.path(OUT_MODELS, "cog_bin_response_scaling.tsv"))
write_tsv(n_per_bin,     file.path(OUT_TABLES, "cog_bin_n_per_bin.tsv"))

# ---------------------------------------------------------------------------
# 7. Tables S5a / S5b, back-transformed with this run's scaling constants
# ---------------------------------------------------------------------------
sig_stars <- function(p) dplyr::case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                                          p < 0.05 ~ "*", TRUE ~ "")
cog_ref_names <- tibble(
  COG_ID    = c("cog_J","cog_K","cog_L","cog_D","cog_V","cog_T","cog_M","cog_N",
                "cog_U","cog_O","cog_C","cog_G","cog_E","cog_F","cog_H","cog_I",
                "cog_P","cog_Q"),
  Full_Name = c("Translation","Transcription","Replication/Repair","Cell Cycle",
                "Defense","Signal Transduction","Cell Wall","Motility",
                "Intracellular Traffic","Posttrans. Mod.","Energy Production",
                "Carbohydrate Transport","Amino Acid Transport","Nucleotide Transport",
                "Coenzyme Transport","Lipid Transport","Inorganic Ion Transport",
                "Secondary Metabolites")
)
s5_coefs <- all_results_pp %>%
  mutate(Estimate_pp = round(Estimate, 4), StdErr_pp = round(StdErr, 4),
         Bin = str_remove(Term, "sum_auxos_bin"),
         `P adj (BH)` = signif(p_adj, 3), Sig = sig_stars(p_adj)) %>%
  left_join(cog_ref_names, by = "COG_ID") %>%
  dplyr::select(`COG category` = Full_Name, `COG ID` = COG_ID, Bin,
                `Estimate (pp)` = Estimate_pp, `Std. error (pp)` = StdErr_pp,
                `P adj (BH)`, Sig)
s5_intercepts <- intercepts_pp %>%
  mutate(`Intercept (%)` = round(intercept, 3)) %>%
  left_join(cog_ref_names, by = "COG_ID") %>%
  dplyr::select(`COG category` = Full_Name, `COG ID` = COG_ID, `Intercept (%)`)
write_tsv(s5_intercepts, file.path(OUT_TABLES, "table_s5a_cog_bin_intercepts.tsv"))
write_tsv(s5_coefs,      file.path(OUT_TABLES, "table_s5b_cog_bin_coefs.tsv"))

# ---------------------------------------------------------------------------
# 8. Figure 4c
# ---------------------------------------------------------------------------
plot_data <- all_results_pp %>%
  mutate(Bin = str_remove(Term, "sum_auxos_bin")) %>%
  left_join(cog_ref, by = "COG_ID") %>%
  left_join(intercepts_pp %>% dplyr::select(COG_ID, intercept), by = "COG_ID") %>%
  filter(!is.na(Full_Name)) %>%
  mutate(RelChange = (Estimate / intercept) * 100,
         RelSE     = (StdErr   / intercept) * 100,
         Bin = factor(Bin, levels = c("1-2", "3-4", "5-6", "7-8",
                                      "9-10", "11-12", "13-14")))
ref_rows <- intercepts_pp %>%
  left_join(cog_ref, by = "COG_ID") %>%
  filter(!is.na(Full_Name)) %>%
  mutate(Bin = factor("0", levels = levels(plot_data$Bin)),
         RelChange = 0, RelSE = 0, is_significant = TRUE)
plot_data <- bind_rows(
  ref_rows  %>% dplyr::select(COG_ID, Full_Name, Bin, RelChange, RelSE, is_significant),
  plot_data %>% dplyr::select(COG_ID, Full_Name, Bin, RelChange, RelSE, is_significant)
) %>%
  mutate(Bin = factor(Bin, levels = BIN_LEVELS))
baseline_labels <- intercepts_pp %>%
  left_join(cog_ref, by = "COG_ID") %>%
  filter(!is.na(Full_Name)) %>%
  mutate(label = paste0(round(intercept, 1), "%"))

p <- ggplot(plot_data, aes(x = Bin, y = RelChange,
                           fill = RelChange > 0, alpha = is_significant)) +
  geom_col(color = "white", linewidth = 0.1) +
  geom_errorbar(aes(ymin = RelChange - RelSE, ymax = RelChange + RelSE),
                width = 0.3, alpha = 0.3, color = "black") +
  geom_hline(yintercept = 0, linetype = "solid", color = "grey30", linewidth = 0.3) +
  geom_text(data = baseline_labels, aes(x = 0.55, y = 0, label = label),
            inherit.aes = FALSE, vjust = -0.4, hjust = 0, size = 2.2, color = "grey30") +
  facet_wrap(~Full_Name, ncol = 4, scales = "free_y") +
  scale_fill_manual(values = c("TRUE" = "#B3573B", "FALSE" = "#2E4D6F")) +
  scale_alpha_manual(values = c("TRUE" = 1.0, "FALSE" = 0.2)) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"),
        legend.position = "none") +
  labs(title = "COG Fraction Shifts by Auxotrophy Bin",
       subtitle = "Relative change from prototrophic baseline (y = 0, absolute baseline % annotated). Faded = non-significant (BH-corrected).",
       y = "Change from baseline (%)", x = "Auxotrophy Bin")
ggsave(file.path(OUT_FIGS, "high_res_cogs_vs_bins.svg"), p,
       width = 12, height = 15, device = svglite::svglite)

# ---------------------------------------------------------------------------
# 9. Save bundle and report
# ---------------------------------------------------------------------------
save_model_bundle(
  models, diags, OUT_MODELS, "cog_bin",
  inputs = c(COHORT_PATH, TREE_PATH, COG_FRAC_PATH, SCALE_BASE),
  notes  = paste("phylolm lambda, z-scored raw COG % ~ burden bin (ref 0);",
                 "burden 15-16 dropped (outside bins);",
                 "z constants from c85 mags_tree model set;",
                 "tree rescaled by full bac120 height then pruned.")
)

cat("\nLambda per COG:\n")
print(as.data.frame(diags %>% dplyr::select(label, n, optpar, logLik)), row.names = FALSE)

cat("\nCOG J (pp):\n")
print(intercepts_pp %>% filter(COG_ID == "cog_J"))
print(all_results_pp %>% filter(COG_ID == "cog_J") %>%
        dplyr::select(Term, Estimate, StdErr, p_adj))
cat(sprintf("\nSignificant bin terms (BH < 0.05): %d of %d\n",
            sum(all_results$is_significant), nrow(all_results)))
