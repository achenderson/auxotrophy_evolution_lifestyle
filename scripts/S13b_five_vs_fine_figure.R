# S13b_five_vs_fine_figure.R
#
# Supplementary Figure S10: environment dAIC under five broad versus fine labels, on
# identical genomes. Reads the table written by S13_five_vs_fine_env.R.
#
# Run from scripts/:  AUXO_THRESHOLD=85 Rscript S13b_five_vs_fine_figure.R

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
})
source("paths.R")

tab <- read_tsv(file.path(OUT_TABLES, "five_vs_fine_env.tsv"), show_col_types = FALSE)
stopifnot(nrow(tab) == 16, all(tab$nested_ok))

long <- tab %>%
  mutate(AA = sub("^L\\.", "", response)) %>%
  select(AA, dAIC_broad5, dAIC_fine) %>%
  pivot_longer(-AA, names_to = "labels", values_to = "dAIC") %>%
  mutate(labels = factor(recode(labels,
                                dAIC_broad5 = "Broad (5 classes)",
                                dAIC_fine   = "Fine (11-13 classes)"),
                         levels = c("Broad (5 classes)", "Fine (11-13 classes)")),
         AA = factor(AA, levels = sub("^L\\.", "", tab$response)))

p <- ggplot(long, aes(AA, dAIC, fill = labels)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c("Broad (5 classes)" = "#2E4D6F",
                               "Fine (11-13 classes)" = "#9DB4CC")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = expression(Delta*"AIC (intercept-only " - " environment model)"),
       fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top",
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(OUT_FIGS, "supp_five_vs_fine_env_aic.pdf"), p,
       width = 8, height = 4.5, device = cairo_pdf)
ggsave(file.path(OUT_FIGS, "supp_five_vs_fine_env_aic.png"), p,
       width = 8, height = 4.5, dpi = 150)
cat("mean dAIC broad", round(mean(tab$dAIC_broad5), 1),
    "fine", round(mean(tab$dAIC_fine), 1),
    "fine > broad:", sum(tab$fine_minus_broad5 > 0), "of 16\n")
