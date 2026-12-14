#!/usr/bin/env Rscript
# =============================================================================
# DEMO: phylogenetic analysis of amino acid auxotrophy
#
# This is a small, self-contained demonstration of the two core statistical
# methods used in the paper, run on a 459-genome example subset that ships with
# this repository (data in demo/example_data/). It does NOT require the large
# input files, cluster access, or the gapseq metabolic-modelling step.
#
# It reproduces, on the example data:
#   (1) the phylogenetic signal of auxotrophy  -> evolutionary half-life
#       (the core quantity behind Figure 2), and
#   (2) the effect of broad environment on auxotrophy, corrected for phylogeny
#       (the phyloglm environment model behind Figure 1 / Table S1).
#
# Trait coding (as produced by the pipeline): 1 = prototroph, 0 = auxotroph.
#
# Usage:  Rscript run_demo.R
# =============================================================================

suppressMessages({
  library(ape)      # tree manipulation
  library(phylolm)  # phyloglm(): phylogenetic logistic regression
})

t_start <- Sys.time()
focal_aa <- "L.Tryptophan"   # a frequently-lost amino acid; change to any of the 16

## ---- 1. Load the example data --------------------------------------------
demo_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
if (length(demo_dir) == 0 || demo_dir == "") demo_dir <- "."
tree   <- read.tree(file.path(demo_dir, "example_data", "example_tree.nwk"))
traits <- read.delim(file.path(demo_dir, "example_data", "example_traits.tsv"),
                     check.names = FALSE, stringsAsFactors = FALSE)

cat(sprintf("Loaded %d genomes across %d environments.\n",
            nrow(traits), length(unique(traits$broadclass))))

## ---- 2. Rescale tree to unit height (as in the pipeline) ------------------
# Ensures the phylogenetic rate alpha and derived half-life are on a comparable
# scale across datasets (Supplementary Methods S2).
tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree))

## ---- 3. Build auxotrophy response and align to tree tips ------------------
rownames(traits) <- traits$GCF
traits <- traits[tree$tip.label, ]                 # align rows to tip order
aux <- 1 - traits[[focal_aa]]                       # 1 = auxotroph, 0 = prototroph
names(aux) <- tree$tip.label
df <- data.frame(aux = aux,
                 broadclass = factor(traits$broadclass),
                 row.names = tree$tip.label)

cat(sprintf("%s: %d auxotrophs / %d genomes (%.1f%% auxotrophic)\n",
            focal_aa, sum(df$aux), nrow(df), 100 * mean(df$aux)))

## ---- 4. Phylogenetic signal: evolutionary half-life -----------------------
# Intercept-only phylogenetic logistic regression. The fitted rate parameter
# alpha is converted to a phylogenetic half-life t_1/2 = ln(2)/alpha, the branch
# length over which phylogenetic correlation in auxotrophy decays to 50%.
fit0 <- phyloglm(aux ~ 1, data = df, phy = tree,
                 method = "logistic_MPLE", btol = 50)
alpha    <- fit0$alpha
halflife <- log(2) / alpha
cat("\n--- Phylogenetic signal ---\n")
cat(sprintf("alpha (phylogenetic rate) : %.4f\n", alpha))
cat(sprintf("evolutionary half-life    : %.4f (fraction of unit tree height)\n", halflife))

## ---- 5. Effect of environment, corrected for phylogeny --------------------
# Sum-to-zero (effect) contrasts: each coefficient is a deviation from the
# grand-mean log-odds of auxotrophy (mirrors scripts/03_*).
options(contrasts = c("contr.sum", "contr.poly"))
fit_env <- phyloglm(aux ~ broadclass, data = df, phy = tree,
                    method = "logistic_MPLE", btol = 50)
env_coefs <- summary(fit_env)$coefficients
cat("\n--- Environment model (phyloglm, sum-to-zero contrasts) ---\n")
print(round(env_coefs[, c("Estimate", "StdErr", "p.value")], 4))

## ---- 6. Save outputs ------------------------------------------------------
out_dir <- file.path(demo_dir, "output")   # reference copies stay in expected_output/
dir.create(out_dir, showWarnings = FALSE)
res <- data.frame(amino_acid = focal_aa,
                  n_genomes = nrow(df),
                  n_auxotrophs = sum(df$aux),
                  alpha = round(alpha, 4),
                  half_life = round(halflife, 4))
write.table(res, file.path(out_dir, "demo_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
cat(sprintf("\nDone in %.1f s. Results written to output/demo_results.tsv\n", elapsed))
