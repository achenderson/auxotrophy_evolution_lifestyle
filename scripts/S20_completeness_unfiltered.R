# S20_completeness_unfiltered.R
#
# SI figure cited in the main-text Methods (genome quality paragraph): predicted
# auxotrophy count against CheckM2 completeness for all MAGs BEFORE the quality
# filter, motivating the >= 85% completeness / <= 2% contamination threshold.
# MAGs only, because isolates are almost all complete and carry fewer
# auxotrophies, which would confound an all-genome correlation.
#
# Input: ../data/FINAL_auxos.csv (gapseq predictions for all 21,194 genomes,
# before quality filtering; 0 = auxotrophic).
#
# Run from scripts/:  Rscript S20_completeness_unfiltered.R

suppressPackageStartupMessages({ library(tidyverse) })

d <- read_csv("../data/FINAL_auxos.csv", show_col_types = FALSE)
aa <- grep("^L\\.", names(d), value = TRUE)
stopifnot(length(aa) == 16, !anyDuplicated(d$GCF), all(d$metagenome %in% c("YES", "NO")))

mags <- d %>% filter(metagenome == "YES") %>%
  mutate(n_auxo = rowSums(across(all_of(aa), ~ . == 0)),
         band = cut(Completeness, c(70, 80, 85, 90, 95, 98, 100.01), right = FALSE,
                    labels = c("70-80", "80-85", "85-90", "90-95", "95-98", "98-100")))
stopifnot(!anyNA(mags$band))   # no MAG is below 70% complete

ct <- cor.test(mags$Completeness, mags$n_auxo, method = "spearman", exact = FALSE)

s <- mags %>% group_by(band) %>%
  summarise(n = n(), mean = mean(n_auxo), se = sd(n_auxo) / sqrt(n()), .groups = "drop") %>%
  mutate(kept = as.integer(band) >= 3)

p <- ggplot(s, aes(band, mean, fill = kept)) +
  geom_col(width = 0.75) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_text(aes(y = mean + se, label = format(n, big.mark = ",")), vjust = -0.5, size = 3) +
  geom_vline(xintercept = 2.5, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "#2E4D6F"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "CheckM2 completeness (%)", y = "Mean auxotrophies per MAG (of 16)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

dir.create("../figures/unfiltered", showWarnings = FALSE)
ggsave("../figures/unfiltered/supp_completeness_unfiltered.pdf", p, width = 6.5, height = 4.2,
       device = cairo_pdf)
ggsave("../figures/unfiltered/supp_completeness_unfiltered.png", p, width = 6.5, height = 4.2, dpi = 120)
write_tsv(s, "../results/tables/completeness_unfiltered_bands.tsv")

cat(sprintf("MAGs n = %d; Spearman rho = %.3f, P = %.2g\n", nrow(mags), ct$estimate, ct$p.value))
cat(sprintf("contamination > 2%%: %d MAGs\n", sum(mags$Contamination > 2)))
print(s)
