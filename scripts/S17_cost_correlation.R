# S17_cost_correlation.R
#
# Tables S9a, S9b: Spearman correlation between the order in which auxotrophies become
# overrepresented (crossover bin, Table S8a) and published biosynthetic costs.
#
# data/amino_acid_costs.tsv holds:
#   akashi_total_P      Akashi & Gojobori 2002, Table 1, total cost (~P, E. coli)
#   kaleta_glucose_ATP  Kaleta et al. 2013, Table 1, ATP consumed from glucose
#
# Each cost is also compared with prevalence among the MAGs in the tree (as in Fig 5c). For crossover, a negative
# rho means costlier amino acids cross over earlier; for prevalence, a positive
# rho means costlier auxotrophies are more common. Crossover bins
# are coarse, so ties are common; intervals are percentile bootstraps.
# Reads finished outputs only. Run from scripts/:
#   Rscript S17_cost_correlation.R

suppressPackageStartupMessages(library(tidyverse))

costs <- read_tsv("../data/amino_acid_costs.tsv", show_col_types = FALSE)
COSTS <- c("akashi_total_P", "kaleta_glucose_ATP")
three <- c(Isoleucine="Ile", Serine="Ser", Tryptophan="Trp", Valine="Val", Arginine="Arg",
           Methionine="Met", Phenylalanine="Phe", Tyrosine="Tyr", Leucine="Leu", Histidine="His",
           Proline="Pro", Threonine="Thr", Cysteine="Cys", Lysine="Lys", Asparagine="Asn",
           Glutamine="Gln")

spearman_ci <- function(x, y, B = 10000) {
  r <- replicate(B, { i <- sample(length(x), replace = TRUE)
                      suppressWarnings(cor(x[i], y[i], method = "spearman")) })
  quantile(r, c(0.025, 0.975), na.rm = TRUE)
}

out <- map_dfr(c("c85", "c95"), function(co) {
  # MAGs in the tree, as in Fig 5c (ranks identical to all MAGs)
  m <- read_tsv(file.path("../cohorts", co, "mags_tree.tsv"), show_col_types = FALSE)
  prev <- m %>% summarise(across(matches("^L\\."), ~ mean(.x == 0))) %>%   # 0 = auxotrophic
    pivot_longer(everything(), names_to = "nm", values_to = "prevalence") %>%
    mutate(aa = three[str_remove(nm, "^L\\.")])
  d <- read_tsv(file.path("../results", co, "tables/table_s8a_crossover_summary.tsv"),
                show_col_types = FALSE) %>%
    mutate(aa = three[str_remove(`Amino acid`, "^L-")]) %>%
    left_join(costs, by = "aa") %>% left_join(prev, by = "aa")
  stopifnot(nrow(d) == 16, !anyNA(d$akashi_total_P), !anyNA(d$prevalence))
  expand_grid(ordering = c("Crossover mid.", "prevalence"), cost = COSTS) %>%
    pmap_dfr(function(ordering, cost) {
      ct <- suppressWarnings(cor.test(d[[ordering]], d[[cost]], method = "spearman", exact = FALSE))
      set.seed(1)  # per row, so each interval does not depend on the other rows
      ci <- spearman_ci(d[[ordering]], d[[cost]])
      tibble(cohort = co, ordering, cost, n = nrow(d), rho = unname(ct$estimate),
             p = ct$p.value, ci_lo = ci[[1]], ci_hi = ci[[2]])
    })
})
print(as.data.frame(out %>% mutate(across(where(is.double), ~ round(.x, 3)))))
write_tsv(out, "../results/tables/cost_crossover_correlation.tsv")
