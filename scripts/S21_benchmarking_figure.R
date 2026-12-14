# S21_benchmarking_figure.R
#
# Supplementary Figure S1: gapseq auxotrophy predictions against experimentally
# phenotyped strains (Ramoneda et al. 2023; Starke et al. 2025).
# A duplicated genome is removed (see below).
#
# Input: ../data/supp_validation_data.tsv (one row per strain x amino acid;
# auxotroph = gapseq call, auxo_lab = lab phenotype; 1 = auxotrophic).
#
# Run from scripts/:  Rscript S21_benchmarking_figure.R

suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

val_data <- read_tsv("../data/supp_validation_data.tsv", show_col_types = FALSE)
# One genome (GCF_000011065) appears twice in the compiled file, with identical
# rows for every amino acid; keep one copy (4,046 -> 4,028 observations).
n_raw <- nrow(val_data)
val_data <- distinct(val_data)
stopifnot(!anyDuplicated(val_data[c("genome", "Compound.name")]))
cat(sprintf("Benchmark: %d rows, %d after removing duplicates; %d genomes\n",
            n_raw, nrow(val_data), n_distinct(val_data$genome)))

# Panel A: auxotrophy frequency (lab phenotype)
plot_data <- val_data %>%
  group_by(Compound.name) %>%
  summarise(percent_auxo = mean(auxo_lab, na.rm = TRUE)) %>%
  mutate(Compound.name = fct_reorder(Compound.name, percent_auxo, .desc = TRUE))

p_bar <- ggplot(plot_data, aes(x = Compound.name, y = percent_auxo)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  labs(title = "A. Lab-validated auxotrophy frequencies",
       x = "Amino acid", y = "Frequency of auxotrophy") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank())

# Panel B: confusion matrix (gapseq prediction vs lab phenotype)
p_conf <- as.data.frame(table(Prediction = val_data$auxotroph,
                              Truth      = val_data$auxo_lab)) %>%
  mutate(Truth      = factor(Truth,      levels = c(0, 1), labels = c("Prototroph", "Auxotroph")),
         Prediction = factor(Prediction, levels = c(1, 0), labels = c("Auxotroph", "Prototroph"))) %>%
  ggplot(aes(x = Truth, y = Prediction, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = Freq), colour = "white", size = 6, fontface = "bold") +
  scale_fill_gradient(low = "gray40", high = "steelblue") +
  labs(title = "B. Confusion matrix: gapseq vs lab",
       x = "Lab phenotype", y = "gapseq prediction") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")

val_data %>%
  summarise(n_observations = n(),
            n_prototroph_lab = sum(auxo_lab == 0), n_auxotroph_lab = sum(auxo_lab == 1),
            Accuracy = mean(auxotroph == auxo_lab),
            TP = sum(auxotroph == 1 & auxo_lab == 1), FP = sum(auxotroph == 1 & auxo_lab == 0),
            TN = sum(auxotroph == 0 & auxo_lab == 0), FN = sum(auxotroph == 0 & auxo_lab == 1),
            Sensitivity = TP / (TP + FN), Specificity = TN / (TN + FP)) %>%
  print(width = Inf)

dir.create("../figures/benchmarking", showWarnings = FALSE)
ggsave("../figures/benchmarking/supp_benchmarking.pdf", p_bar / p_conf,
       width = 8, height = 10, device = cairo_pdf)
