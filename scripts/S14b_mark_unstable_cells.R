# S14b_mark_unstable_cells.R
# Adds a "Sign stable" column to Table S3 and redraws the
# Fig 4a heatmap with sign-unstable cells outlined (an opposite-sign solution
# within 1.92 penalised log-likelihood units; see S14).
# Run from scripts/ after 04 and S14:  AUXO_THRESHOLD=85 Rscript S14b_mark_unstable_cells.R
suppressPackageStartupMessages(library(tidyverse))
source("paths.R")
u <- readRDS(file.path(OUT_MODELS, "univariate_cog_results.rds"))
st <- read_tsv(file.path(OUT_TABLES, "cog_sign_stability.tsv"), show_col_types = FALSE) %>%
  transmute(Response = response, Predictor = predictor, flips_near)
h <- u %>% mutate(Response = as.character(Response)) %>% left_join(st, by = c("Response", "Predictor"))
stopifnot(!anyNA(h$flips_near))
if (is.factor(u$Response)) h$Response <- factor(h$Response, levels = levels(u$Response))
tab <- read_tsv(file.path(OUT_TABLES, "table_s3_univariate_cog.tsv"), show_col_types = FALSE) %>% select(-any_of("Sign stable"))
key <- h %>% transmute(`Amino acid` = sub("^L[.]", "", as.character(Response)), `COG category` = as.character(Full_Name),
                       `Sign stable` = if_else(flips_near, "no", "yes"))
tab <- left_join(tab, key, by = c("Amino acid", "COG category")); stopifnot(!anyNA(tab$`Sign stable`))
write_tsv(tab, file.path(OUT_TABLES, "table_s3_univariate_cog.tsv"))
lim <- max(abs(h$LogOdds), na.rm = TRUE)
p <- ggplot(h, aes(Response, Full_Name)) +
  geom_tile(aes(fill = LogOdds), color = "white", linewidth = 0.1) +
  geom_tile(data = filter(h, flips_near), fill = NA, color = "black", linewidth = 0.7, width = 0.92, height = 0.92) +
  geom_text(aes(label = ifelse(P_adj >= 0.05, "X", "")), color = "grey30", size = 3, alpha = 0.6) +
  scale_fill_gradient2(low = "#2E4D6F", mid = "white", high = "#B3573B", midpoint = 0, name = "Log-Odds",
                       limits = c(-lim, lim), breaks = c(-lim, 0, lim), labels = function(x) round(x, 1)) +
  facet_grid(Broad_Class ~ ., scales = "free_y", space = "free_y") + theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 9), axis.text.y = element_text(size = 9),
        strip.text.y = element_text(angle = 0, face = "bold", size = 10), panel.grid = element_blank()) +
  labs(title = sprintf("Genomic predictors of auxotrophy (%s)", TAG),
       subtitle = "X = not significant after BH; outline = sign not stable to optimiser start",
       x = "Amino Acid", y = "COG Functional Category")
ggsave(file.path(OUT_FIGS, "fig4a_cog_heatmap.pdf"), p, width = 10, height = 8)
ggsave(file.path(OUT_FIGS, "fig4a_cog_heatmap.png"), p, width = 10, height = 8, dpi = 130)
cat(sprintf("%s: %d cells outlined; Table S3 has %d 'no'\n", TAG, sum(h$flips_near), sum(tab$`Sign stable` == "no")))
