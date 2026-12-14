# S12_concordance_figures.R
#
# One concordance figure per SI sensitivity section: every headline estimate
# from the main analysis (MAGs, >= 85% completeness) plotted against the same
# estimate from a sensitivity analysis, with a 1:1 line.
#
#   SI section A: MAGs >= 95% completeness        (results/c95)
#   SI section B: isolates + MAGs, >= 85%          (results/c85_all)
#
# Panels (only those available for a section are drawn):
#   a  phylogenetic half-life per amino acid               (script 02)
#   b  R2_phylo per amino acid                              (script 03)
#   c  environment effects, as log-odds of AUXOTROPHY       (script 03)
#      The models are fitted on the raw column (1 = prototroph), so the stored
#      estimates are log-odds of prototrophy; they are negated here so that a
#      positive value means more auxotrophy, as in Figure 3b.
#   d  COG shift with burden, percentage points             (script 05)
#   e  co-auxotrophy observed/expected per amino acid pair  (script 06, log scale)
#
# Reads finished outputs only; fits nothing. Run from scripts/:
#   Rscript S12_concordance_figures.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

MAIN    <- "../results/c85"
SECTION <- c(c95 = "../results/c95", c85_all = "../results/c85_all")
LABEL   <- c(c95 = "MAGs, \u2265 95% completeness",
             c85_all = "Isolates + MAGs, \u2265 85% completeness")
AXIS_MAIN <- "main analysis (MAGs, \u2265 85%)"
AXIS_SENS <- c(c95 = "MAGs, \u2265 95%", c85_all = "isolates + MAGs, \u2265 85%")
OUT_DIR <- "../figures/concordance"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

COL_AGREE    <- "#2a78d6"   # reference palette slot 1
COL_DISAGREE <- "#eb6834"   # reference palette slot 2
INK_2        <- "#52514e"

rd <- function(p) read_tsv(p, show_col_types = FALSE)

# --- extractors: each returns tibble(key, value) for one results directory ---
get_halflife <- function(d) rd(file.path(d, "tables/halflife.tsv")) %>%
  transmute(key = AminoAcid, value = half_life)

get_r2phylo <- function(d) rd(file.path(d, "models/r2_fulldata.tsv")) %>%
  transmute(key = AminoAcid, value = R2_phylo)

get_env <- function(d) rd(file.path(d, "models/phyloglm_environment_predicts_auxos.tsv")) %>%
  filter(predictor != "(Intercept)") %>%
  transmute(key = paste(response, predictor), value = -estimate)   # -> auxotrophy

get_cog <- function(d) rd(file.path(d, "tables/table_s5b_cog_bin_coefs.tsv")) %>%
  transmute(key = paste(`COG ID`, Bin), value = `Estimate (pp)`)

get_cooc <- function(d) rd(file.path(d, "tables/coauxo_doubles_by_group.tsv")) %>%
  filter(group == "global") %>%
  transmute(key = pair, value = obs_exp)

PANELS <- list(
  list(id = "halflife", f = get_halflife, signed = FALSE, log = FALSE,
       title = "Phylogenetic half-life", unit = "units of tree depth"),
  list(id = "r2phylo",  f = get_r2phylo,  signed = FALSE, log = FALSE,
       title = expression(R^2~"explained by phylogeny"), unit = "per amino acid"),
  list(id = "env",      f = get_env,      signed = TRUE,  log = FALSE,
       title = "Environment effects", unit = "log-odds of auxotrophy vs mean"),
  list(id = "cog",      f = get_cog,      signed = TRUE,  log = FALSE,
       title = "COG shift with burden", unit = "percentage points vs bin 0"),
  list(id = "cooc",     f = get_cooc,     signed = FALSE, log = TRUE,
       title = "Co-auxotrophy", unit = "observed / expected, per pair")
)

concord_panel <- function(p, main_dir, sens_dir, letter, ylab) {
  m <- tryCatch(p$f(main_dir), error = function(e) NULL)
  s <- tryCatch(p$f(sens_dir), error = function(e) NULL)
  if (is.null(m) || is.null(s)) return(NULL)
  d <- inner_join(m, s, by = "key", suffix = c("_main", "_sens")) %>%
    filter(is.finite(value_main), is.finite(value_sens))
  if (p$log) d <- d %>% filter(value_main > 0, value_sens > 0)
  d <- d %>% mutate(agree = if (p$signed) sign(value_main) == sign(value_sens) else TRUE,
                    agree = factor(if_else(agree, "same sign", "sign differs"),
                                   levels = c("same sign", "sign differs")))

  xm <- if (p$log) log(d$value_main) else d$value_main
  xs <- if (p$log) log(d$value_sens) else d$value_sens
  r  <- cor(xm, xs)
  lab <- sprintf("r = %.2f\nn = %d", r, nrow(d))
  if (p$signed) lab <- sprintf("%s\nsame sign %d/%d", lab, sum(d$agree == "same sign"), nrow(d))

  lims <- range(c(d$value_main, d$value_sens))
  g <- ggplot(d, aes(value_main, value_sens)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.4) +
    { if (p$signed) list(geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3),
                         geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3)) } +
    geom_point(aes(colour = agree, shape = agree), size = 1.8, alpha = 0.85) +
    scale_colour_manual(values = c("same sign" = COL_AGREE, "sign differs" = COL_DISAGREE),
                        drop = FALSE, name = NULL) +
    scale_shape_manual(values = c("same sign" = 16, "sign differs" = 17),
                       drop = FALSE, name = NULL) +
    annotate("text", x = lims[1], y = lims[2], label = lab, hjust = 0, vjust = 1,
             size = 2.9, colour = INK_2, lineheight = 0.95) +
    labs(title = p$title, subtitle = p$unit,
         x = AXIS_MAIN, y = ylab, tag = letter) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 9),
          plot.subtitle = element_text(colour = INK_2, size = 7.5),
          axis.title = element_text(colour = INK_2, size = 8),
          plot.tag = element_text(face = "bold", size = 10))
  g <- if (p$log) g + scale_x_log10() + scale_y_log10() + coord_fixed()
       else g + coord_fixed(xlim = lims, ylim = lims)
  # Only signed panels can disagree in sign; the others carry no legend.
  if (!p$signed) g <- g + guides(colour = "none", shape = "none")
  list(plot = g, data = d %>% mutate(panel = p$id))
}

for (sec in names(SECTION)) {
  res <- list(); k <- 0
  for (p in PANELS) {
    out <- concord_panel(p, MAIN, SECTION[[sec]], letters[k + 1], AXIS_SENS[[sec]])
    if (is.null(out)) { cat(sprintf("  [%s] panel %s: not available, skipped\n", sec, p$id)); next }
    k <- k + 1; res[[p$id]] <- out
  }
  plots <- lapply(res, `[[`, "plot")
  fig <- wrap_plots(plots, ncol = 3, guides = "collect") +
    plot_annotation(title = paste("Concordance with the main analysis:", LABEL[[sec]]),
                    subtitle = "Each point is one estimate; the grey line is 1:1.",
                    theme = theme(plot.title = element_text(face = "bold", size = 11),
                                  plot.subtitle = element_text(colour = INK_2, size = 8.5))) &
    theme(legend.position = "bottom")
  # cairo_pdf / ragg so the "\u2265" glyph renders
  ggsave(file.path(OUT_DIR, paste0("concordance_", sec, ".pdf")), fig, width = 9, height = 6.8,
         device = cairo_pdf)
  ggsave(file.path(OUT_DIR, paste0("concordance_", sec, ".png")), fig, width = 9, height = 6.8,
         dpi = 200, device = ragg::agg_png)
  write_tsv(bind_rows(lapply(res, `[[`, "data")),
            file.path(OUT_DIR, paste0("concordance_", sec, "_data.tsv")))
  cat(sprintf("[%s] %d panels -> %s\n", sec, length(plots),
              file.path(OUT_DIR, paste0("concordance_", sec, ".pdf"))))
}
