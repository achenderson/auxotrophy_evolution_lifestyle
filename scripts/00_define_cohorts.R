# 00_define_cohorts.R
#
# Defines, once, the four genome cohorts used by every figure in the paper and
# writes them to cohorts/ as plain TSVs. Every downstream script reads a cohort
# file and does not filter genomes itself.
#
# THE FOUR COHORTS (main analysis: MAGs, completeness >= 85%)
#   all_high_quality  16,398  every high-quality genome, MAGs + isolates
#   mags               8,249  MAGs only; no phylogeny needed
#   mags_tree          6,754  MAGs present in the bac120 phylogeny
#   mags_tree_env      4,562  ...and carrying a named environment label
#
# Each is a strict subset of the one above it. Expected counts are asserted
# below, so the script stops if an input file changes.
#
# Run from the scripts/ directory:
#   Rscript 00_define_cohorts.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
})

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
TRAITS_PATH <- "../data/FINAL_high_qual_auxos_and_env.tsv"
TREE_PATH   <- "../data/fuso_rooted_bac120.nwk"
source("paths.R")   # sets THRESHOLD and COHORT_DIR = ../cohorts/c<threshold>

# The four environment classes that denote a real habitat. "other" pools
# unrelated habitats and is not a meaningful contrast level, so it is excluded
# from any cohort used for an environment model.
ENV_LEVELS <- c("animal", "aquatic", "soil", "plant")

# Expected sizes per completeness threshold. Change these ONLY alongside a
# deliberate, documented change of inputs.
EXPECTED_BY_THRESHOLD <- list(
  "85" = c(all_high_quality = 16398, mags = 8249, mags_tree = 6754, mags_tree_env = 4562),
  "95" = c(all_high_quality = 13481, mags = 5512, mags_tree = 4392, mags_tree_env = 2840)
)
EXPECTED <- EXPECTED_BY_THRESHOLD[[as.character(THRESHOLD)]]
# Isolates + MAGs together (AUXO_SET=all). File names are kept
# (mags*.tsv) so downstream scripts run unchanged; the contents include isolates.
if (GENOME_SET == "all")
  EXPECTED <- c(all_high_quality = 16398, mags = 16398, mags_tree = 12603, mags_tree_env = 7398)

RESPONSES <- c(
  "L.Glutamine", "L.Asparagine", "L.Serine", "L.Lysine",
  "L.Cysteine", "L.Tyrosine", "L.Arginine", "L.Threonine",
  "L.Valine", "L.Leucine", "L.Phenylalanine", "L.Isoleucine",
  "L.Histidine", "L.Methionine", "L.Proline", "L.Tryptophan"
)

dir.create(COHORT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
cat("Reading inputs\n")
traits <- read_tsv(TRAITS_PATH, show_col_types = FALSE)
tree   <- read.tree(TREE_PATH)

cat(sprintf("  %-46s %7d rows\n", basename(TRAITS_PATH), nrow(traits)))
cat(sprintf("  %-46s %7d tips\n", basename(TREE_PATH), length(tree$tip.label)))

stopifnot(all(c("GCF", "genome", "metagenome", "broadclass") %in% names(traits)))
stopifnot(all(RESPONSES %in% names(traits)))

# Auxotrophy burden: the input codes 0 = auxotrophic, 1 = prototrophic.
traits <- traits %>%
  mutate(sum_auxos = rowSums(across(all_of(RESPONSES), ~ .x == 0), na.rm = TRUE))

# ---------------------------------------------------------------------------
# Cohorts, each nested inside the previous one
# ---------------------------------------------------------------------------
cat("\nBuilding cohorts\n")

# The input file is already filtered to >= 85% completeness and <= 2%
# contamination. A higher threshold is applied here and nowhere else.
all_high_quality <- traits %>% filter(as.numeric(Completeness) >= THRESHOLD)

mags <- if (GENOME_SET == "all") all_high_quality else
          all_high_quality %>% filter(metagenome == "YES")

mags_tree <- mags %>% filter(GCF %in% tree$tip.label)

mags_tree_env <- mags_tree %>% filter(broadclass %in% ENV_LEVELS)

cohorts <- list(
  all_high_quality = all_high_quality,
  mags             = mags,
  mags_tree        = mags_tree,
  mags_tree_env    = mags_tree_env
)

# ---------------------------------------------------------------------------
# Assertions -- stop rather than write unexpected cohorts
# ---------------------------------------------------------------------------
cat("\nChecking sizes\n")
problems <- character(0)
for (nm in names(EXPECTED)) {
  got <- nrow(cohorts[[nm]])
  ok  <- got == EXPECTED[[nm]]
  cat(sprintf("  %-18s expected %6d   got %6d   %s\n",
              nm, EXPECTED[[nm]], got, if (ok) "OK" else "MISMATCH"))
  if (!ok) problems <- c(problems, nm)
}

# Nesting must hold, or the cohorts are not what they claim to be.
stopifnot(all(mags$GCF            %in% all_high_quality$GCF))
stopifnot(all(mags_tree$GCF       %in% mags$GCF))
stopifnot(all(mags_tree_env$GCF   %in% mags_tree$GCF))

# GCF must be a unique key: every downstream join and tree match relies on it.
for (nm in names(cohorts)) {
  d <- cohorts[[nm]]
  if (anyDuplicated(d$GCF)) stop("duplicated GCF in cohort ", nm)
}

if (length(problems) > 0) {
  stop("Cohort size mismatch for: ", paste(problems, collapse = ", "),
       "\n  An input file has changed. Investigate BEFORE editing EXPECTED:",
       "\n    - has data/FINAL_high_qual_auxos_and_env.tsv been replaced?",
       "\n    - has the tree been replaced?",
       "\n    - have the broadclass labels changed?",
       "\n  If the change is deliberate, update EXPECTED and say so in the",
       "\n  manifest note, then re-run every downstream script.")
}

# ---------------------------------------------------------------------------
# Write cohort files
# ---------------------------------------------------------------------------
cat("\nWriting cohorts\n")
KEEP <- c("GCF", "genome", "metagenome", "broadclass", "class",
          "Completeness", "Contamination", "Genome_Size", "GC_Content",
          "specI", "sum_auxos", RESPONSES)

for (nm in names(cohorts)) {
  d <- cohorts[[nm]] %>% dplyr::select(any_of(KEEP))
  p <- file.path(COHORT_DIR, paste0(nm, ".tsv"))
  write_tsv(d, p)
  cat(sprintf("  %-28s %6d rows, %2d cols\n", basename(p), nrow(d), ncol(d)))
}

# The pruned tree for the phylogenetic cohorts, so no downstream script has to
# prune it again.
tree_mags <- keep.tip(tree, mags_tree$GCF)
tree_env  <- keep.tip(tree, mags_tree_env$GCF)
write.tree(tree_mags, file.path(COHORT_DIR, "tree_mags_tree.nwk"))
write.tree(tree_env,  file.path(COHORT_DIR, "tree_mags_tree_env.nwk"))
# Height of the FULL tree: branch lengths are rescaled by this, before
# pruning. See rescale_tree_as_submitted() in paths.R.
writeLines(format(max(node.depth.edgelength(tree)), digits = 17),
           "../cohorts/full_tree_height.txt")
if (GENOME_SET == "all") writeLines(c(
  "ISOLATES + MAGs (AUXO_SET=all), completeness >= 85%.",
  "File names are the same as the MAG-only cohorts so that every",
  "script runs unchanged, but the CONTENTS include isolates:",
  "  mags.tsv           = all high-quality genomes (MAGs + isolates)",
  "  mags_tree.tsv      = all genomes in the bac120 tree",
  "  mags_tree_env.tsv  = ...and in one of the four named environments",
  "Use the `metagenome` column to tell MAGs (YES) from isolates (NO)."),
  file.path(COHORT_DIR, "README.txt"))
cat(sprintf("  %-28s %6d tips\n", "tree_mags_tree.nwk", length(tree_mags$tip.label)))
cat(sprintf("  %-28s %6d tips\n", "tree_mags_tree_env.nwk", length(tree_env$tip.label)))

# ---------------------------------------------------------------------------
# Manifest: input checksums, so a stale result is detectable later
# ---------------------------------------------------------------------------
md5_of <- function(p) tryCatch(unname(tools::md5sum(p)), error = function(e) NA_character_)

manifest <- tibble(
  file = c(TRAITS_PATH, TREE_PATH),
  md5  = vapply(c(TRAITS_PATH, TREE_PATH), md5_of, character(1)),
  size = file.size(c(TRAITS_PATH, TREE_PATH))
)
counts <- tibble(cohort = names(cohorts),
                 n = vapply(cohorts, nrow, integer(1)))

writeLines(c(
  "# Cohort manifest",
  paste("generated:", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  paste("R:", R.version.string),
  paste("completeness threshold: >=", THRESHOLD),
  "",
  "## Input files",
  paste0("  ", manifest$file, "  md5=", manifest$md5, "  bytes=", manifest$size),
  "",
  "## Cohort sizes",
  paste0("  ", counts$cohort, " = ", counts$n),
  "",
  "## Environment levels treated as named habitats",
  paste0("  ", paste(ENV_LEVELS, collapse = ", ")),
  "",
  "Every downstream script must read a cohort file from cohorts/ and must not",
  "filter genomes itself. If a figure needs a different set, add a cohort here."
), file.path(COHORT_DIR, "MANIFEST.txt"))

cat("\nWrote ", file.path(COHORT_DIR, "MANIFEST.txt"), "\n", sep = "")
cat("\nDone. All four cohorts match their expected sizes.\n")
