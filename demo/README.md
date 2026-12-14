# Demo

A small, self-contained demonstration of the paper's core statistical analysis,
runnable in seconds on a normal desktop computer. It requires **only R and two
R packages** — no cluster, no large input files, and no metabolic-modelling
(gapseq) step. Its purpose is to let a reader verify that the analysis code runs
and produces the expected kind of output; the full results in the paper are
reproduced by the numbered scripts in `../scripts/` on the complete dataset.

## What it does

Using a 459-genome example subset that ships in `example_data/`, the demo runs
the two core methods used throughout the paper:

1. **Phylogenetic signal → evolutionary half-life.** An intercept-only
   phylogenetic logistic regression (`phyloglm`, `logistic_MPLE`) is fitted to
   tryptophan auxotrophy across the example phylogeny. The fitted rate parameter
   α is converted to a phylogenetic half-life *t₁/₂ = ln(2)/α* — the core
   quantity behind Figure 2.
2. **Effect of environment, corrected for phylogeny.** A `phyloglm` model of
   auxotrophy as a function of broad environment (sum-to-zero contrasts) — the
   model behind Figure 3a and Table S1.

The example subset is a random sample of MAGs (500 requested, 459 after tree
pruning) drawn evenly from the four broad environment classes; trait coding
matches the pipeline (`1 = prototroph, 0 = auxotroph`). It is intended to
demonstrate functionality, so its numbers are illustrative and are **not** the
paper's reported estimates.

## System requirements

- **OS:** any platform that runs R (verified on Ubuntu 24.04; developed on macOS
  and Linux). No non-standard hardware required.
- **Software:** R (≥ 4.1) with two packages:
  - [`ape`](https://cran.r-project.org/package=ape) (tree manipulation)
  - [`phylolm`](https://cran.r-project.org/package=phylolm) (phylogenetic
    logistic regression)
- **Verified with:** R 4.4.2, ape 5.8.1, phylolm 2.6.5 (macOS, Apple silicon), the
  versions used for the paper.

## Installation

```r
install.packages(c("ape", "phylolm"))
```

Typical install time on a normal desktop with R already present: **1–3 minutes**
(longer only if the packages must compile from source).

## Running the demo

From this `demo/` directory:

```bash
Rscript run_demo.R
```

Expected run time on a normal desktop: **under 1 second** (the model fits are
small). To try a different amino acid, edit the `focal_aa` variable at the top of
`run_demo.R` (any of the 16 columns, e.g. `"L.Histidine"`).

## Expected output

The script prints a summary to the console and writes
`output/demo_results.tsv`. A reference copy of both the console output
(`expected_output/demo_console_output.txt`) and the results table is included so
you can confirm your run matches. The run is deterministic, so you should see:

```
L.Tryptophan: 163 auxotrophs / 459 genomes (35.5% auxotrophic)

--- Phylogenetic signal ---
alpha (phylogenetic rate) : 2.5999
evolutionary half-life    : 0.2666 (fraction of unit tree height)

--- Environment model (phyloglm, sum-to-zero contrasts) ---
            Estimate StdErr p.value
(Intercept)  -0.5699 0.3203  0.0752
broadclass1   1.1337 0.2443  0.0000
broadclass2   0.2305 0.1887  0.2219
broadclass3  -1.0034 0.2314  0.0000
```

`demo_results.tsv`:

| amino_acid | n_genomes | n_auxotrophs | alpha | half_life |
|---|---|---|---|---|
| L.Tryptophan | 459 | 163 | 2.5999 | 0.2666 |

## Files

```
demo/
├── README.md                       this file
├── run_demo.R                      the demo script (commented)
├── example_data/
│   ├── example_tree.nwk            459-tip pruned, example phylogeny
│   └── example_traits.tsv          auxotrophy + environment for those genomes
└── expected_output/
    ├── demo_results.tsv            reference results table
    └── demo_console_output.txt     reference console output
```
