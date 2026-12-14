# predict_auxotrophy.R
#
# Upstream step: calls auxotrophies from one gapseq genome-scale metabolic model
# by flux balance analysis. The results for all genomes are in
# data/FINAL_auxos.csv, so this does not need to be rerun to reproduce the paper.
#
# The baseline is the biomass flux of the model with the exchange bounds saved by
# gapseq. Each compound is then removed in turn by setting the lower bound of its
# exchange reaction (EX_<compound>_e0) to zero, and the flux is optimised again.
# A genome is auxotrophic for a compound if the biomass flux is <= 0.01 per hour.
#
# Requires sybil 2.2.1, dplyr and cplexAPI 22.1.2 with IBM ILOG CPLEX. To use the
# free GLPK solver instead, set AUXO_SOLVER=glpkAPI.
#
# Usage:
#   Rscript predict_auxotrophy.R <model.RDS> <compounds.csv> <output_folder>
# Example, from scripts/upstream/:
#   Rscript predict_auxotrophy.R GCA_000007285.RDS ../../data/compounds_for_auxotrophy.csv out
#
# Output: <output_folder>/<model name>.csv with the biomass flux and the call
# (auxotroph = yes / no) for the full model and for each removed compound.

library("sybil")
library("dplyr")
sybil::SYBIL_SETTINGS("SOLVER", Sys.getenv("AUXO_SOLVER", "cplexAPI"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3)
  stop("Usage: Rscript predict_auxotrophy.R <model.RDS> <compounds.csv> <output_folder>")
target_rds <- args[1]
compounds  <- read.csv(args[2], fill = FALSE)   # columns: Compound.name, Compound.ID
out_dir    <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Processing file:", target_rds, "\n")
full_model <- readRDS(target_rds)
name <- sub("\\.RDS$", "", basename(target_rds))
cpds <- compounds[, 2]

# Baseline biomass flux of the full model
ex <- findExchReact(full_model)
baseline  <- optimizeProb(full_model, algorithm = "fba", retOptSol = FALSE)
objective <- data.frame(id = "full_model", biomass = baseline$obj)

# Remove one compound at a time
for (cpd in cpds) {
  reaction  <- paste0("EX_", cpd, "_e0")
  dropout   <- changeBounds(full_model, ex[reaction], lb = c(0))
  optL      <- optimizeProb(dropout, algorithm = "fba", retOptSol = FALSE)
  objective <- rbind(objective, data.frame(id = cpd, biomass = optL$obj))
}

objective$auxotroph <- ifelse(objective$biomass <= .01, "yes", "no")
objective <- left_join(objective, compounds[, 1:2], by = c("id" = "Compound.ID"))
write.csv(objective, file.path(out_dir, paste0(name, ".csv")))
