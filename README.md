# Amino acid auxotrophy is a feature of a distinct bacterial lifestyle across environments

Analysis code and processed data for the manuscript (Henderson et al.). The
pipeline starts from gapseq auxotrophy predictions for 21,194 genomes, applies
the quality filters, and produces every statistic, figure and table in the main
text and Supplementary Information.

## Requirements

- R 4.4.2 with: tidyverse 2.0.0 (ggplot2 3.5.2, dplyr 1.1.4, readr 2.1.5, tidyr 1.3.1),
  ape 5.8.1, phylolm 2.6.5, phyr 1.1.0, rr2 1.1.1, vegan 2.7.1, pROC 1.19.0.1,
  broom 1.0.7, patchwork 1.3.2, ggrepel 0.9.6, scales 1.3.0, ragg 1.3.3, svglite 2.2.2
- Python 3 (standard library only) for `SI/make_si_tables.py`

The model-fitting scripts (03, 04, S02, S06, S07, S07b, S09, S10) take hours
to days on a laptop; most use two cores.

## Demo

To check that the core methods run before starting the full pipeline, run
`Rscript run_demo.R` from `demo/` (R with ape and phylolm only; under a second
on a laptop). It fits a phylogenetic half-life and an environment model on a
459-genome example subset; reference output to compare against is in
`demo/expected_output/`. See `demo/README.md`.

## Layout

```
data/       input data (see below)
cohorts/    the genome sets used by every analysis, written once by script 00
scripts/    the pipeline; run every script from inside scripts/
results/    output tables (.tsv); model objects (.rds) are not tracked
figures/    output figures
SI/         make_si_tables.py: builds the LaTeX for Tables S1-S8 from results/
demo/       small self-contained demo (459 genomes, runs in seconds; see demo/README.md)
```

Outputs are kept apart by completeness threshold and genome set:

| Setting | Environment variables | Cohort, results and figures folders |
|---|---|---|
| Main analysis: MAGs, completeness ≥ 85% | `AUXO_THRESHOLD=85` (default) | `c85/` |
| MAGs, completeness ≥ 95% | `AUXO_THRESHOLD=95` | `c95/` |
| Isolates and MAGs, completeness ≥ 85% | `AUXO_THRESHOLD=85 AUXO_SET=all` | `c85_all/` |

`results/default_start/` holds the single-start phyloglm fits of the original
submission, kept for comparison with the multi-start fits now reported (set
`AUXO_MULTISTART=0` to reproduce them).

## Data

| File | Contents |
|---|---|
| `FINAL_auxos.csv` | gapseq auxotrophy predictions and CheckM2 quality for all 21,194 genomes, before filtering (0 = auxotrophic) |
| `FINAL_high_qual_auxos_and_env.tsv` | the 16,398 genomes that pass the quality filters, with environment labels |
| `fuso_rooted_bac120.nwk` | GTDB bac120 phylogeny, rooted |
| `filtered_bac120metadata.tsv` | GTDB metadata for the genomes |
| `proGenomes3_specI_lineageGTDB.tab` | GTDB lineage for each proGenomes3 specI cluster |
| `supp_validation_data.tsv` | gapseq predictions and laboratory phenotypes for the benchmark strains |
| `mag_validation_data_v2.tsv` | gapseq predictions for simulated MAGs and their source genomes |
| `amino_acid_costs.tsv` | published biosynthetic costs (Akashi & Gojobori 2002; Kaleta et al. 2013) |
| `compounds_for_auxotrophy.csv` | compounds removed one at a time when calling auxotrophies (upstream step) |
| `traits_cog_categories_FULL.tsv` | eggNOG COG annotations per gene (2 GB; **on Figshare only**, see below) |

The COG table is only read by script 01. Its outputs (`results/models/` and
`results/models_all/`) are included, so every later script runs without it.

## Upstream step: metabolic models and auxotrophy calls

The auxotrophy predictions were made once, on an HPC cluster, and are provided
in `data/`, so this step does not need to be rerun. For each genome, a model was
built from its predicted proteins with gapseq v1.2 (commit e3210c0f):

```
gapseq doall <genome_proteins.faa>
```

Auxotrophies were then called from each model by flux balance analysis with
`scripts/upstream/predict_auxotrophy.R` (R 4.3.1, sybil 2.2.1, cplexAPI 22.1.2
with IBM ILOG CPLEX):

```
Rscript predict_auxotrophy.R <model.RDS> ../../data/compounds_for_auxotrophy.csv <output_folder>
```

## Running the pipeline

From `scripts/`, with `R` set to your `Rscript`:

```
AUXO_THRESHOLD=85 $R 00_define_cohorts.R        # also 95, and 85 with AUXO_SET=all
AUXO_THRESHOLD=85 $R 01_build_cog_predictors.R  # needs the Figshare COG table
AUXO_THRESHOLD=85 $R 02_prevalence_and_halflife.R
AUXO_THRESHOLD=85 $R S06_r2_jackknife.R         # before 03: 03 draws the Fig 3 error bars from it
AUXO_THRESHOLD=85 $R 03_environment_models.R
AUXO_THRESHOLD=85 $R 04_cog_models.R
AUXO_THRESHOLD=85 $R 05_cog_vs_burden.R
AUXO_THRESHOLD=85 $R 06_cooccurrence.R
AUXO_THRESHOLD=85 $R S02_pglmm_identity_and_count.R
```

Then the sensitivity scripts (S-prefix) in any order, except where a script's
header names one it reads (e.g. S04 after 03; S07b, S11_pglmm_robustness and
S17 after S02; S13b after S13; S14b after 04 and S14; S16b after S16; S19 after
02-04). Repeat with `AUXO_THRESHOLD=95` and `AUXO_SET=all` before S12, which
compares the three settings. `run_multistart_rerun.sh` reruns every phyloglm
script with predictors, at both thresholds. Each script's header states its
inputs, outputs and run command.

## Where each figure and table comes from

Main analysis (`c85`) unless stated.

| Figure / table | Script |
|---|---|
| Figure 1; Figure 2 (half-lives) | `02_prevalence_and_halflife.R` |
| Figure 2b (observed decay) | `S18b_fig2b_observed_decay.R` |
| Figure 3; Tables S1a, S1b | `03_environment_models.R` |
| Figure 3 error bars; Table S2; Figure S7 | `S06_r2_jackknife.R` |
| Figure 4a, 4b; Tables S3, S4 | `04_cog_models.R`, then `S14b_mark_unstable_cells.R` |
| Figure 4c; Tables S5a, S5b | `05_cog_vs_burden.R` |
| Figure 5a, 5b; Tables S6a, S6b; Figures S16, S17 | `06_cooccurrence.R` |
| Figure 5c; Tables S7, S8a, S8b | `S02_pglmm_identity_and_count.R` |
| Publication panels for all main-text data figures (1b-c, 2b-c, 3, 4, 5; one shared style, final print size) | `S22_revised_main_figures.R` |
| Tables S9a, S9b (biosynthetic cost) | `S17_cost_correlation.R` |
| Figure S1 | `S21_benchmarking_figure.R` |
| Figures S2, S5, S9, S11, S21, S22 | `S19_legacy_supp_figures.R` |
| Figure S3 | `S11_mag_validation.R` |
| Figure S4 | `S01_completeness_sensitivity.R` |
| Figure S6 | `S18_observed_decay.R` |
| Figure S8 | `S08_null_permutation.R` (redraw only: `S08b_redraw_null_figure.R`) |
| Figure S10 | `S13_five_vs_fine_env.R`, then `S13b_five_vs_fine_figure.R` |
| Figure S12 | `S09_cog_beyond_genome_size.R` (redraw only: `S09b_redraw_figure.R`) |
| Figures S13-S15 | `S05_loco_cog_directional.R` |
| Figure S18 | `S16_cooccurrence_margin_null.R`, then `S16b_margin_null_figure.R` |
| Figure S19 | `S07b_genome_size_pglmm_current_bins.R` |
| Figure S20 | `S20_completeness_unfiltered.R` |
| Figure S23 | `S04_loco_env_auc.R` |
| Figure S24 | `S07_genome_size_sensitivity.R` |
| Figure S25 | `S11_pglmm_robustness.R` |
| Figures S26, S27 | `S12_concordance_figures.R` (needs the `c95` and `c85_all` runs) |
| Figures S28, S29 | `S10_intracellular_sensitivity.R`; co-occurrence recount: `S10b_intracellular_cooccurrence.R` |
| Sign-stability diagnostics (Supplementary Methods S10) | `S14_cog_sign_stability.R`, `S15_env_sign_stability.R` |

`S03_fine_env_sensitivity.R` is the original fine-versus-broad environment
comparison, replaced in the SI by S13/S13b; it is kept for the record.
`fit_helpers.R` (multi-start phyloglm fitting and convergence diagnostics) and
`paths.R` (output folders, tree rescaling) are sourced by the other scripts.

## Figshare

The repository, together with `data/traits_cog_categories_FULL.tsv`
(gzipped), is deposited on Figshare:
[doi:10.6084/m9.figshare.32542221](https://doi.org/10.6084/m9.figshare.32542221).
To run the pipeline, unzip the repository, gunzip the COG table and place it
in `data/`.

## Licence

MIT; see `LICENSE`.
