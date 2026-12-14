# paths.R
#
# Resolves every threshold-dependent path from one environment variable, so a
# run at one completeness threshold can never overwrite the other.
#
#   AUXO_THRESHOLD=85  ->  cohorts/c85/  results/c85/{models,tables}  figures/c85/
#   AUXO_THRESHOLD=95  ->  cohorts/c95/  results/c95/{models,tables}  figures/c95/
#
# Threshold-INDEPENDENT outputs (the COG predictors from script 01) stay in
# results/models/ and are shared by both runs (computed once, at c85).
#
# Sourced by every pipeline script; not a pipeline step in itself.

THRESHOLD <- as.integer(Sys.getenv("AUXO_THRESHOLD", "85"))
stopifnot(THRESHOLD %in% c(85, 95))

# Genome set (AUXO_SET): "mags" (default; the paper's main
# analysis) or "all" (isolates + MAGs together, >= 85% only). For "all", the
# cohort files in cohorts/c85_all/ keep the SAME FILE NAMES as the MAG cohorts
# (mags.tsv, mags_tree.tsv, mags_tree_env.tsv) but contain isolates too, so
# every script runs unchanged; see cohorts/c85_all/README.txt.
GENOME_SET <- Sys.getenv("AUXO_SET", "mags")
stopifnot(GENOME_SET %in% c("mags", "all"))
if (GENOME_SET == "all") stopifnot(THRESHOLD == 85)

TAG        <- paste0("c", THRESHOLD, if (GENOME_SET == "all") "_all" else "")
COHORT_DIR <- file.path("../cohorts", TAG)
OUT_MODELS <- file.path("../results", TAG, "models")
OUT_TABLES <- file.path("../results", TAG, "tables")
OUT_FIGS   <- file.path("../figures", TAG)

# COG predictors, computed once (script 01). Never recomputed per threshold.
# The "all" set has its own files covering isolates, z-scaled with the SAME
# constants as the MAG files, so MAG predictor values are identical in both.
COG_DIR       <- if (GENOME_SET == "all") "../results/models_all" else "../results/models"
COG_Z_PATH    <- file.path(COG_DIR, "cog_clr_z.tsv")
COG_FRAC_PATH <- file.path(COG_DIR, "cog_fractions.tsv")

for (.d in c(OUT_MODELS, OUT_TABLES, OUT_FIGS))
  dir.create(.d, showWarnings = FALSE, recursive = TRUE)
rm(.d)

cat(sprintf("[paths] completeness >= %d%%, genome set %s  ->  %s\n", THRESHOLD, GENOME_SET, TAG))

# ---------------------------------------------------------------------------
# Tree rescaling
# ---------------------------------------------------------------------------
# Branch lengths are scaled by the height of the FULL bac120 tree (136,646 tips),
# not of the pruned cohort tree. The cohort trees in cohorts/
# are already pruned, and a pruned tree is shorter (3.125 vs 3.831), so
# rescaling the pruned tree to unit height stretches every branch by 1/0.816
# and shifts alpha, half-lives and phylogenetic correlation accordingly.
# Always use this function, never `edge.length / max(node.depth.edgelength())`.
FULL_TREE_HEIGHT <- as.numeric(readLines("../cohorts/full_tree_height.txt"))
rescale_tree_as_submitted <- function(tree) {
  tree$edge.length <- tree$edge.length / FULL_TREE_HEIGHT
  tree
}
