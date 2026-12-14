# 01_build_cog_predictors.R
#
# Computes the COG compositional predictors once, from the full eggNOG table,
# and writes them to results/models/ for every downstream script to read.
#
# DEFINITIONS
#
#   Usable gene: a row whose COG_category is not exactly "S" (function unknown)
#     and not exactly "-" (unannotated). A gene annotated "SK" is usable: the S
#     is ignored and the K is counted.
#
#   Denominator: the number of usable genes in the genome.
#
#   Numerator: a gene annotated with k categories contributes 1 to EACH of
#     them. So a gene labelled "EK" adds 1 to E and 1 to K.
#
#   Consequence: fractions sum to slightly more than 100% per genome (~109% on
#     this dataset, since 8.9% of usable genes carry more than one category).
#     The CLR transform is invariant to any per-genome multiplicative constant.
#
#   Excluded categories: Y, A, B (eukaryote-specific), W, Z (rare in bacteria).
#     18 categories remain.
#
#   Zero replacement: a fixed 0.001 percent.
#
#   Z-scaling: done once, on this cohort, and used by every downstream script,
#     including the smaller Figure 4b cohort. AIC and the likelihood are
#     invariant to linear rescaling of predictors, so this affects coefficient
#     magnitudes only, not any model comparison.
#
# OUTPUT
#   results/models/cog_fractions.tsv   raw percentages, one row per genome
#   results/models/cog_clr.tsv         CLR-transformed
#   results/models/cog_clr_z.tsv       CLR, z-scaled (used by the models)
#
# The input table is 2.1 GB / 48 million rows, so it is read in chunks and
# aggregated as it goes. Memory stays flat; expect a few minutes.
#
# Run from the scripts/ directory:
#   Rscript 01_build_cog_predictors.R

suppressPackageStartupMessages({
  library(tidyverse)
})

COG_PATH    <- "../data/traits_cog_categories_FULL.tsv"
COHORT_PATH <- "../cohorts/c85/mags_tree.tsv"  # the largest COG-using cohort; ALWAYS c85 (shared by both thresholds)
OUT_DIR     <- "../results/models"
# AUXO_SET=all (isolates + MAGs): build predictors for the
# combined tree cohort into results/models_all/, z-scaled with the constants
# saved by the MAG run, so every MAG's predictor values are unchanged.
GENOME_SET <- Sys.getenv("AUXO_SET", "mags")
if (GENOME_SET == "all") {
  COHORT_PATH <- "../cohorts/c85_all/mags_tree.tsv"
  OUT_DIR     <- "../results/models_all"
  MAG_SCALING <- read_tsv("../results/models/cog_clr_scaling.tsv", show_col_types = FALSE)
}

DROP_CATEGORIES <- c("Y", "A", "B", "W", "Z")
NOT_A_CATEGORY  <- c("S", "-")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Which genomes do we need? Every COG figure uses a subset of mags_tree, so
# aggregating only those keeps this cheap.
# ---------------------------------------------------------------------------
cohort <- read_tsv(COHORT_PATH, show_col_types = FALSE)
keep   <- cohort$genome
cat(sprintf("Cohort: %s  (%d genomes)\n", basename(COHORT_PATH), length(keep)))

# Accumulators, one entry per chunk; combined at the end.
cat_chunks <- list()
tot_chunks <- list()

process_chunk <- function(df, pos) {
  df <- df[df$genome %in% keep, , drop = FALSE]
  if (nrow(df) == 0) return(NULL)

  cc <- df$COG_category
  cc[is.na(cc)] <- "-"

  # Usable gene: the whole label is neither "S" nor "-"
  usable <- !(cc %in% NOT_A_CATEGORY)
  if (!any(usable)) return(NULL)

  g  <- df$genome[usable]
  cc <- cc[usable]

  # Denominator contribution: one per usable gene
  tot_chunks[[length(tot_chunks) + 1L]] <<-
    tibble(genome = g) %>% count(genome, name = "n_genes")

  # Numerator contribution: one per (gene, category), S and - discarded
  letters <- strsplit(cc, "", fixed = TRUE)
  reps    <- lengths(letters)
  long    <- tibble(genome = rep(g, reps), cat = unlist(letters, use.names = FALSE))
  long    <- long[!long$cat %in% NOT_A_CATEGORY, , drop = FALSE]

  cat_chunks[[length(cat_chunks) + 1L]] <<-
    long %>% count(genome, cat, name = "n")

  invisible(NULL)
}

cat("Reading and aggregating in chunks (this is the slow part)\n")
read_tsv_chunked(
  COG_PATH,
  callback   = SideEffectChunkCallback$new(process_chunk),
  chunk_size = 2e6,
  col_types  = cols(genome = col_character(),
                    query = col_skip(),
                    COG_category = col_character()),
  progress   = TRUE
)

cat(sprintf("  chunks processed: %d\n", length(tot_chunks)))

# ---------------------------------------------------------------------------
# Combine
# ---------------------------------------------------------------------------
gene_totals <- bind_rows(tot_chunks) %>%
  group_by(genome) %>% summarise(n_genes = sum(n_genes), .groups = "drop")

cat_counts <- bind_rows(cat_chunks) %>%
  group_by(genome, cat) %>% summarise(n = sum(n), .groups = "drop") %>%
  filter(!cat %in% DROP_CATEGORIES)

cat(sprintf("\ngenomes with counts : %d of %d\n", nrow(gene_totals), length(keep)))
cat(sprintf("categories retained : %d  (%s)\n",
            n_distinct(cat_counts$cat),
            paste(sort(unique(cat_counts$cat)), collapse = "")))

missing <- setdiff(keep, gene_totals$genome)
# Isolates + MAGs set: 6 isolates on the tree have no eggNOG annotation in the
# table and are left out of the COG analyses.
EXPECTED_MISSING_ALL <- c("GCA_001050015.1", "GCA_001050035.1", "GCA_005925325.1",
                          "GCA_005925345.1", "GCA_003667275.1", "GCA_005930475.1")
if (GENOME_SET == "all" && length(missing) > 0 && all(missing %in% EXPECTED_MISSING_ALL)) {
  cat(sprintf("Leaving out %d isolates without COG annotation: %s\n",
              length(missing), paste(missing, collapse = ", ")))
  missing <- character(0)
}
if (length(missing) > 0) {
  stop("No usable COG rows for ", length(missing), " cohort genomes, e.g. ",
       paste(head(missing, 3), collapse = ", "),
       "\n  The cohort and the COG table disagree. Do not proceed.")
}

# ---------------------------------------------------------------------------
# Fractions (percentages)
# ---------------------------------------------------------------------------
frac <- cat_counts %>%
  left_join(gene_totals, by = "genome") %>%
  mutate(fraction = 100 * n / n_genes) %>%
  dplyr::select(genome, cat, fraction) %>%
  pivot_wider(names_from = cat, values_from = fraction,
              names_prefix = "cog_", values_fill = 0)

cog_cols <- setdiff(names(frac), "genome")
frac <- frac %>% arrange(genome)

rowsum <- rowSums(as.matrix(frac[, cog_cols]))
cat(sprintf("\nper-genome fraction sums: mean %.1f%%  range %.1f-%.1f%%\n",
            mean(rowsum), min(rowsum), max(rowsum)))
cat("  (above 100% as expected: multi-category genes count once in the\n")
cat("   denominator and once per category in the numerator)\n")

write_tsv(frac, file.path(OUT_DIR, "cog_fractions.tsv"))

# ---------------------------------------------------------------------------
# CLR, with the fixed zero replacement
# ---------------------------------------------------------------------------
PSEUDOCOUNT <- 0.001   # percent

m  <- as.matrix(frac[, cog_cols])
rownames(m) <- frac$genome

n_zero <- sum(m == 0)
m[m == 0] <- PSEUDOCOUNT
cat(sprintf("\nzero cells replaced : %d of %d (%.2f%%)\n",
            n_zero, length(m), 100 * n_zero / length(m)))
cat(sprintf("replacement value   : %g%% (fixed)\n", PSEUDOCOUNT))

logm <- log(m)
clr  <- sweep(logm, 1, rowMeans(logm), "-")
stopifnot(all(abs(rowSums(clr)) < 1e-8))   # CLR rows sum to zero by construction

clr_tbl <- as_tibble(clr) %>% mutate(genome = rownames(clr)) %>%
  dplyr::select(genome, everything())
write_tsv(clr_tbl, file.path(OUT_DIR, "cog_clr.tsv"))

# ---------------------------------------------------------------------------
# Z-scaling, once, on this cohort
# ---------------------------------------------------------------------------
if (GENOME_SET == "all") {
  stopifnot(identical(MAG_SCALING$cog, colnames(clr)))
  clr_z <- scale(clr, center = MAG_SCALING$clr_mean, scale = MAG_SCALING$clr_sd)
} else {
  clr_z <- scale(clr)
}
z_ctr <- attr(clr_z, "scaled:center")
z_sd  <- attr(clr_z, "scaled:scale")
clr_z <- as.matrix(clr_z)
rownames(clr_z) <- rownames(clr)

clr_z_tbl <- as_tibble(clr_z) %>% mutate(genome = rownames(clr_z)) %>%
  dplyr::select(genome, everything())
write_tsv(clr_z_tbl, file.path(OUT_DIR, "cog_clr_z.tsv"))

# Record the centring and scaling constants: they are what "per 1 SD" means,
# and a reader cannot recover them from the z-scaled table alone.
write_tsv(
  tibble(cog = names(z_ctr), clr_mean = as.numeric(z_ctr), clr_sd = as.numeric(z_sd)),
  file.path(OUT_DIR, "cog_clr_scaling.tsv")
)

cat(sprintf("z-scaled on %d genomes (all %d categories)\n",
            nrow(clr_z), length(cog_cols)))
cat("  scaling constants written to cog_clr_scaling.tsv\n")

cat("\nWrote:\n")
for (f in c("cog_fractions.tsv", "cog_clr.tsv", "cog_clr_z.tsv",
            "cog_clr_scaling.tsv"))
  cat("  ", file.path(OUT_DIR, f), "\n", sep = "")

# ---------------------------------------------------------------------------
# How downstream scripts use this
# ---------------------------------------------------------------------------
cat("\n", strrep("-", 70), "\n", sep = "")
cat("Downstream usage. Join the z-scaled table on `genome` and model it:\n\n")
cat('  clr <- read_tsv("../results/models/cog_clr_z.tsv")\n')
cat('  d   <- cohort %>% left_join(clr, by = "genome")\n')
cat('  cog_cols <- grep("^cog_", names(d), value = TRUE)\n\n')
cat("Do NOT recompute fractions, CLR or z-scores anywhere else, and do not\n")
cat("re-scale within a smaller cohort: the scaling is shared on purpose.\n")
cat(strrep("-", 70), "\n")
