"""Build the SI tables (tables.tex) from the final result TSVs.

Reads   results/c85/tables/table_s*.tsv and results/c85/models/r2_*.tsv
        (written by scripts 03-06, S02, S06)
Writes  SI/tables.tex (Tables S1-S8), or the path in $SI_TABLES_OUT

Sign conventions:
  * phyloglm is fitted on the raw column (1 = prototroph), so table_s1a/s1b hold
    log-odds of PROTOTROPHY. Estimates and z are negated here so that every
    table is on the auxotrophy scale, as SI Methods S2 states.
  * table_s3 already negates the log-odds (LogOdds = -Estimate) but not z, so
    only z is negated here.
  * table_s7 (pglmm) is fitted on 1 = auxotrophic, so it is left as is.

Run:  python3 SI/make_si_tables.py   (from the repository root)
"""
import csv
import math
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SRC = REPO / "results/c85/tables"
OUT = Path(os.environ.get("SI_TABLES_OUT", REPO / "SI/tables.tex"))

AA_ORDER = ["Glutamine", "Asparagine", "Serine", "Lysine", "Cysteine", "Tyrosine",
            "Arginine", "Threonine", "Valine", "Leucine", "Phenylalanine",
            "Isoleucine", "Histidine", "Methionine", "Proline", "Tryptophan"]


def read(name):
    with open(SRC / f"{name}.tsv", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    return rows[0], rows[1:]


def tex(s):
    s = str(s)
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"),
                 ("_", r"\_"), ("#", r"\#")]:
        s = s.replace(a, b)
    return s


def num(s, digits=None):
    """Format a numeric string; keep non-numbers as they are."""
    if s in ("", "NA"):
        return "" if s == "" else "NA"
    try:
        x = float(s)
    except ValueError:
        return tex(s)
    if x == 0 and digits is None and "e" not in s.lower():
        return s
    if digits is not None:
        return f"{x:.{digits}f}"
    return tex(s)


def pval(s):
    """P values: scientific below 1e-3, with an underflow floor."""
    if s in ("", "NA"):
        return s
    x = float(s)
    if x == 0:
        return r"$<10^{-300}$"
    if x < 1e-3:
        m, e = f"{x:.2e}".split("e")
        return rf"${m} \times 10^{{{int(e)}}}$"
    return f"{x:.3g}"


def neg(s):
    if s in ("", "NA"):
        return s
    x = -float(s)
    d = len(s.split(".")[1]) if "." in s and "e" not in s.lower() else 3
    return f"{x:.{d}f}"


def aa_short(s):
    return s.replace("L-", "").replace("L.", "")


def longtable(label, caption, headers, rows, colspec, note=None, size=r"\scriptsize",
              colsep="4pt", landscape=False):
    n = len(headers)
    head = " & ".join(rf"\textbf{{{h}}}" for h in headers) + r" \\"
    # landscape (pdflscape) for tables too wide for a portrait page
    out = [r"\clearpage"] + ([r"\begin{landscape}"] if landscape else []) + [
           rf"{{\setlength{{\tabcolsep}}{{{colsep}}}{size}",
           rf"\begin{{longtable}}{{{colspec}}}",
           rf"\caption{{\textbf{{{label}.}} {caption}}} \\",
           r"\toprule", head, r"\midrule", r"\endfirsthead",
           rf"\multicolumn{{{n}}}{{l}}{{\textit{{\ldots continued}}}} \\",
           r"\toprule", head, r"\midrule", r"\endhead",
           r"\midrule", rf"\multicolumn{{{n}}}{{r}}{{\textit{{Continued on next page}}}} \\",
           r"\endfoot", r"\bottomrule"]
    if note:
        out.append(rf"\multicolumn{{{n}}}{{p{{0.95\linewidth}}}}{{\footnotesize {note}}} \\")
    out.append(r"\endlastfoot")
    out += [" & ".join(r) + r" \\" for r in rows]
    out += [r"\end{longtable}", "}"] + ([r"\end{landscape}"] if landscape else []) + [""]
    return "\n".join(out)


SIG_NOTE = (r"Significance: *** $P < 0.001$, ** $P < 0.01$, * $P < 0.05$ "
            r"(Benjamini--Hochberg adjusted).")
parts = []

# ---- S1a / S1b: environment models --------------------------------------
for name, label, what in [("table_s1a_env_intercepts", "Table S1a", "intercepts"),
                          ("table_s1b_env_coefs", "Table S1b", "environment coefficients")]:
    h, rows = read(name)
    body = []
    for r in rows:
        aa, pred, est, se, z, p, padj, sig = r
        body.append([tex(aa), tex(pred), neg(est), se, neg(z), pval(p), pval(padj), sig])
    extra = ("" if label.endswith("a") else
             " Coefficients use sum-to-zero coding: each is the difference in log-odds between "
             "one environment and the mean of the four (Figure 3a). Glutamine has no "
             "plant-associated auxotrophs, so its model has three environments.")
    parts.append(longtable(
        label,
        f"Phylogenetic logistic regression of auxotrophy on broad environment class "
        f"(\\texttt{{phyloglm}}, logistic\\_MPLE; $n = 4{{,}}562$ MAGs, 4{{,}}478 for glutamine): "
        f"{what}, on the log-odds scale of auxotrophy (positive = more auxotrophy).{extra}",
        ["Amino acid", "Term", "Estimate", "SE", "$z$", "$P$", "$P$ adj.", "Sig."],
        body, "llrrrrrl", SIG_NOTE))

# ---- S2: R2 partitioning -------------------------------------------------
# Point estimates from the final full-data fits (r2_fulldata.tsv, as Figure 3b);
# SEs from the jackknife (r2_jackknife_ci.tsv). table_s2b_r2_partitioning.tsv predates
# the final multi-start refit and is no longer used. Row order (rarest first) kept from it.
import csv as _csv
def _tsv(path):
    with open(path) as fh:
        return list(_csv.DictReader(fh, delimiter="\t"))
_full = {r["AminoAcid"]: r for r in _tsv(REPO / "results/c85/models/r2_fulldata.tsv")}
_se = {(r["AminoAcid"], r["component"]): float(r["se"])
       for r in _tsv(REPO / "results/c85/models/r2_jackknife_ci.tsv")}
_h, _rows = read("table_s2b_r2_partitioning")
body = []
for r in _rows:
    aa = "L." + r[0].replace("L-", "")
    f = _full[aa]
    tot, ph, env = float(f["R2_total"]), float(f["R2_phylo"]), float(f["R2_env_unique"])
    body.append([aa_short(r[0]), f"{tot:.3f} ({_se[(aa, 'R2_total')]:.3f})", f"{ph:.3f}",
                 f"{env:.3f} ({_se[(aa, 'R2_env')]:.3f})",
                 f"{100 * float(f['R2_env_unique_raw']) / float(f['R2_total_raw']):.1f}"])
parts.append(longtable(
    "Table S2",
    r"Variance in auxotrophy explained by phylogeny and environment (likelihood-based "
    r"$R^2_{\text{lik}}$; Figure 3b). $R^2_{\text{total}}$: full model (environment and "
    r"phylogeny); $R^2_{\text{phylo}}$: intercept-only phylogenetic model; "
    r"$R^2_{\text{env}}$: $R^2_{\text{total}} - R^2_{\text{phylo}}$. Standard errors from a "
    r"delete-one-GTDB-class jackknife (15 classes with $\geq 50$ MAGs). Amino acids ordered "
    r"by auxotrophy frequency (rarest first).",
    [r"Amino acid", r"$R^2_{\text{total}}$ (SE)", r"$R^2_{\text{phylo}}$",
     r"$R^2_{\text{env}}$ (SE)", r"$R^2_{\text{env}}$, \% of total"],
    body, "lrrrr", size=r"\small"))

# ---- S3: univariate COG models ---------------------------------------------
h, rows = read("table_s3_univariate_cog")
body = []
for r in rows:
    aa, cog, cls, lo, se, z, p, padj, sig, warn, verdict, n, stable = r
    body.append([tex(aa), tex(cog), tex(cls), lo, se, neg(z), pval(p), pval(padj), "" if sig == "NA" else sig,
                 "yes" if stable == "yes" else "no"])
parts.append(longtable(
    "Table S3",
    r"Univariate phylogenetic logistic regressions of auxotrophy on each COG category "
    r"(\texttt{phyloglm}, logistic\_MPLE; $n = 6{,}754$ MAGs). Log-odds of auxotrophy per "
    r"1 SD of the CLR-transformed COG fraction (positive = more auxotrophy; Figure 4a). All "
    r"fits are interior to the bound on the linear predictor. Sign stable: whether the "
    r"coefficient keeps its sign across optimiser starts.",
    ["Amino acid", "COG category", "Class", "Log-odds", "SE", "$z$", "$P$", "$P$ adj.",
     "Sig.", "Sign stable"],
    body, "lllrrrrrlc", SIG_NOTE, landscape=True))

# ---- S4: joint models (Figure 4b) --------------------------------------------
h, rows = read("table_s4_multivariate_aic")
body = []
for r in rows:
    aa, n, naux, e0, eg, dd, c0, cg, full, interior = r
    body.append([tex(aa), n, naux, e0, eg, c0, cg, full, "yes" if interior == "TRUE" else "no"])
parts.append(longtable(
    "Table S4",
    r"Environment and COG composition as predictors of auxotrophy: $\Delta$AIC from "
    r"phylogenetic logistic regressions fitted to the same 4{,}562 MAGs (4{,}478 for "
    r"glutamine). Each $\Delta$AIC is AIC(reduced) $-$ AIC(larger model); positive values "
    r"mean the added block improves fit. ``Given'' columns are the Figure 4b quantities: "
    r"the cost of removing one block from the full model. Interior: whether all four fits "
    r"stay inside the bound on the linear predictor. \texttt{phyloglm} reports AIC from the unpenalised "
    r"log-likelihood at the penalised estimates, so a $\Delta$AIC can fall below the minimum "
    r"possible for maximum-likelihood fits; this happens for lysine (environment given COGs, "
    r"$-20.8$; Supplementary Methods S5.2).",
    ["Amino acid", "$n$", "$n$ aux.", r"Env.\ alone", r"Env.\ given COGs",
     r"COGs alone", r"COGs given env.", "Full", "Interior"],
    body, "lrrrrrrrc", colsep="2.5pt"))

# ---- S5a / S5b: COG vs burden ----------------------------------------------
h, rows = read("table_s5a_cog_bin_intercepts")
parts.append(longtable(
    "Table S5a",
    r"COG composition and auxotrophy burden (\texttt{phylolm}, Pagel's $\lambda$; "
    r"$n = 6{,}644$ MAGs with 0--14 auxotrophies): percentage of protein-coding genes in each COG category in "
    r"fully prototrophic genomes (bin 0, the reference).",
    ["COG category", "COG", r"Intercept (\%)"],
    [[tex(a), tex(b), c] for a, b, c in rows], "llr", size=r"\small"))
h, rows = read("table_s5b_cog_bin_coefs")
parts.append(longtable(
    "Table S5b",
    r"COG composition and auxotrophy burden: change in each COG category's share of "
    r"protein-coding genes (percentage points) relative to fully prototrophic genomes, per "
    r"burden bin (Figure 4c).",
    ["COG category", "COG", "Bin", "Estimate (pp)", "SE (pp)", "$P$ adj.", "Sig."],
    [[tex(a), tex(b), tex(c), d, e, pval(f), g] for a, b, c, d, e, f, g in rows],
    "lllrrrl", SIG_NOTE))

# ---- S6a / S6b: co-auxotrophy regressions -------------------------------
for name, label, by in [("table_s6a_coauxo_regression_env", "Table S6a", "environment class"),
                        ("table_s6b_coauxo_regression_phy", "Table S6b", "phylum")]:
    h, rows = read(name)
    parts.append(longtable(
        label,
        rf"Co-auxotrophy, observed against expected under independence (product of "
        rf"marginals), by {by}: ordinary least-squares regression across amino acid pairs "
        rf"(doubles) or triples. $P$ tests slope $= 1$; pairs share amino acids, so these "
        rf"$P$ values are anti-conservative (Supplementary Methods S7.2; for a "
        rf"margin-preserving null see S7.3). These regressions are descriptive; they do not "
        rf"account for relatedness among genomes."
        + (" Firmicutes\\_A is the GTDB name of the phylum called Bacillota in Figure 5." if label.endswith("b") else ""),
        ["Group", "Combination", "$N$", "Intercept", "Slope", "SE (slope)", "$R^2$",
         r"$P$ (slope $\neq 1$)", "Sig."],
        [[tex(r[0]), tex(r[1]), r[2], r[3], r[4], r[5], r[6], pval(r[7]), r[8]] for r in rows],
        "llrrrrrrl", size=r"\small"))

# ---- S7: PGLMM burden coefficients -------------------------------------------
h, rows = read("table_s7_pglmm_coefs")
body = []
for r in rows:
    aa, term, est, se, z, chi, df, p, padj, sig = r
    term = term.replace("other_auxos_bin", "Bin ")
    body.append([tex(aa), tex(term), est, se, z, chi, df, pval(p), pval(padj), sig])
parts.append(longtable(
    "Table S7",
    r"Auxotrophy for each amino acid against the number of other auxotrophies "
    r"(\texttt{phyr::pglmm}, binomial; $n = 6{,}730$ MAGs, 6{,}488 for tryptophan, whose "
    r"monomorphic 13+ bin was dropped). Coefficients are log-odds of "
    r"auxotrophy relative to bin 0 (no other auxotrophies). The likelihood-ratio test (LRT) "
    r"is model-level, against an intercept-only model; df is 6 where a monomorphic bin was "
    r"dropped (Supplementary Methods S8.3).",
    ["Amino acid", "Term", "Estimate", "SE", "$z$", r"LRT $\chi^2$", "df", "LRT $P$",
     r"$P$ adj.", "Sig."],
    body, "llrrrrrrrl", SIG_NOTE))

# ---- S8a / S8b: enrichment profiles -------------------------------------------
h, rows = read("table_s8a_crossover_summary")
parts.append(longtable(
    "Table S8a",
    r"Summary of auxotrophy enrichment profiles (Figure 5c). $\Delta$AIC: full bin model "
    r"against the intercept-only PGLMM. Enrichment fold-range: highest over lowest "
    r"predicted loss probability across bins. Crossover bin: first bin in which the log2 "
    r"enrichment reaches zero, i.e.\ the auxotrophy is at least as common as across all "
    r"MAGs; mid.\ is the bin midpoint (Supplementary Methods S8.4).",
    ["Amino acid", r"$\Delta$AIC", "Fold-range", "Crossover bin", "Mid.", "Burden pattern"],
    [[aa_short(a), b, c, tex(d), e, tex(f)] for a, b, c, d, e, f in rows],
    "lrrlrl", size=r"\small"))
h, rows = read("table_s8b_enrichment_profiles")
parts.append(longtable(
    "Table S8b",
    r"Predicted probability of auxotrophy by number of other auxotrophies (bin), with the "
    r"global prevalence among the 6{,}754 MAGs in the phylogeny and the enrichment ratio "
    r"(predicted / global) and its log2 (Figure 5c).",
    ["Amino acid", "Bin", "Pred. prob.", "Global prev.", "Enrichment ratio", "Log2 enrichment"],
    [[tex(a), tex(b), c, d, e, f] for a, b, c, d, e, f in rows], "llrrrr", size=r"\small"))

parts.append(r"\clearpage" "\n" r"\input{table_s9a_cost_correlation.tex}" "\n"
             r"\input{table_s9b_cost_values.tex}" "\n")

OUT.write_text("% Generated by SI/make_si_tables.py -- do not edit by hand.\n\n"
               + "\n".join(parts))
print(f"wrote {OUT}")
