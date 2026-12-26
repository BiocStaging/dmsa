# dmsa — Directional Methylation Set Analysis

<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![R >= 4.6.0](https://img.shields.io/badge/R-%3E%3D4.6.0-blue.svg)](https://cran.r-project.org/)
<!-- badges: end -->

**DMSA asks a directional question of a set of CpG probes: does this gene's — or
this biological system's — methylation move in the direction that raises or
lowers its expression?** It then names the gene responsible while paying the
multiplicity toll, and it computes each unit's answer from that unit's own
probes alone.

That last property is not incidental. Most set-based methylation engines compute
a unit's p-value partly from the other probes the analyst happened to load, so
the same finding moves when the analysis set changes — a failure mode we name
and measure as **p-dancing** (`dmsa_pdance()`). DMSA's unit statistics are
invariant to it.

---

## What DMSA does

Directional Methylation Set Analysis (DMSA) is an R package for gene-set and
system-level analysis of DNA methylation array data. Before aggregating, DMSA
aligns each probe's effect to that probe's predicted consequence for gene
expression, so probes predicted to raise expression and probes predicted to
lower it are no longer averaged against each other. Each unit's statistic is
computed from that unit's own probes alone, and multiplicity is corrected only
within level-local families. In a benchmark where opposing effects cancelled
under conventional aggregation, DMSA reached 84% power against 7-8% for camera,
fry and over-representation alternatives, and reported the correct biological
direction in 100% of its detections. Where the question was instead whether a
whole panel was associated, DMSA's pooled score stayed silent while globaltest
correctly rejected.

---

## Why alignment matters

A CpG in a promoter and a CpG in a gene body carry opposite expression
consequences for the same change in methylation. Averaging them discards the
signal. At a 50/50 promoter/body composition the methylation-scale mean cancels
exactly, and every direction-blind engine is null **by construction** rather
than by weakness.

DMSA aligns each probe to its predicted expression consequence before
aggregating:

```
m_j  =  d_j  ×  w_g  ×  (2 p₊ − 1)
```

where `d_j ∈ {−1, +1}` is the probe's methylation-to-expression direction,
`w_g` the gene's curated polarity with respect to its system's activation tone,
and `p₊` the confidence in the direction call.

In the locked benchmark, DMSA holds power .83–.86 flat across the empirically
reported promoter/body range while direction-blind competitors track the ratio
and bottom out at the nominal rate; DMSA reports the correct expression-scale
direction in 100% of its detections at every ratio.

---

## Installation

DMSA needs **R 4.6.0 or later and Bioconductor 3.24 or later**. `dmsa` itself
declares R (>= 4.3.0), but it imports the companion package `cpgdirection`,
which supplies the pair-level direction calls, and `cpgdirection` and its data
package `cpgdirectionData` require R (>= 4.6.0). The direction data come from
ExperimentHub, which does not serve them to Bioconductor 3.23: an installation
still on 3.23 installs the packages but finds no data. `BiocManager::version()`
shows which one you have, and `BiocManager::install(version = "3.24")` moves a
3.23 installation up. Until the three packages are released on Bioconductor,
install them from GitHub in this order:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("teindor/cpgdirectionData")
BiocManager::install("teindor/cpgdirection")
BiocManager::install("teindor/dmsa", build_vignettes = TRUE)
```

To install one fixed release rather than the current code, name its tag:

```r
BiocManager::install("teindor/dmsa@v0.99.44", build_vignettes = TRUE)
```

Each release is also archived on Zenodo
([10.5281/zenodo.22023957](https://doi.org/10.5281/zenodo.22023957), all
versions).

The other imports (`data.table`, `SummarizedExperiment`, `withr`) are installed
with the package. `gt`, `lme4`, `lmerTest`, `MASS`, `nnet` and the `Gviz` stack
are optional and used only where noted.

**Direction calls ship with the package.** Hand `dmsa_align()` a plain vector
of CpG identifiers and it takes both the direction calls and the probe-to-gene
mapping from a bundled map, so nothing has to be obtained first. Two layers are
bundled — `"blood"` and `"epithelium"` — because direction is tissue-specific:
of the probe-gene pairs both layers call, about a third disagree in sign, and
each layer calls genes the other declines to call. Choose by what the sample is
made of (adult saliva is ~82% immune → blood; neonatal buccal is .89–1.00
epithelial → epithelium). `dmsa_directions()` shows what a layer knows before
you commit. Every alignment records which map and version produced it.

Supplying your own table still works — any data.frame with `d` and `p_plus`.
The companion package [`cpgdirection`](https://github.com/teindor/cpgdirection)
([10.5281/zenodo.22024185](https://doi.org/10.5281/zenodo.22024185)) remains
the complete resource: 3.3 million CpG-gene pairs, the further tissues, the
brain bridge and the SMR causal layer.

---

## Your first analysis in five minutes

One paste, simulated data, nothing to download. A gene has twelve probes; six
are predicted to raise expression when methylated and six to lower it, so on
the methylation scale they cancel.

```r
library(dmsa)

set.seed(1)
n <- 300L                      # participants
K <- 12L                       # probes in the gene
f <- rnorm(n)                  # the latent process the gene tracks
d <- rep(c(1, -1), each = K / 2)
M <- sapply(seq_len(K), function(j) d[j] * 0.55 * f + sqrt(1 - 0.55^2) * rnorm(n))
colnames(M) <- sprintf("cg%04d", seq_len(K))
dat <- data.frame(y = 0.35 * f + rnorm(n), cv = rnorm(n))

# Direction-blind: average the probes, test the average
summary(lm(rowMeans(M) ~ y + cv, data = dat))$coefficients["y", ]

# DMSA: align each probe to its predicted expression direction, then test
direction <- data.frame(cpg = colnames(M), d = d,
                        p_plus = ifelse(d > 0, 0.9, 0.1))
al  <- dmsa_align(direction, genes = rep("GENE1", K), level = "gene")
res <- dmsa_triangulate(M = M, data = dat, rhs = c("y", "cv"), term = "y",
                        units = rep("GENE1", K), alignment = al,
                        B = 499, seed = 1)
res[, c("unit", "n_probes", "concordance", "direction",
        "p_coherence", "p_composite", "p_omnibus")]
```

The direction-blind estimate sits near zero; the aligned test recovers the
signal from the same data. `vignette("dmsa")` walks through this example step
by step, and `vignette("pipelines")` starts from minfi, sesame, ChAMP, meffil
and ewastools output (`dmsa_import()`).

---

## The two-call interface

Declare the design once, then run it.

```r
library(dmsa)

frame <- dmsa_frame(
  data        = dat,                     # participants × (outcomes, covariates)
  methylation = meth,                    # participants × probes
  systems     = c("hpa", "oxytocin"),    # short names; see dmsa_systems()
  module      = TRUE,                    # system > module > gene > probe
  outcomes    = "attachment_anxiety",
  covariates  = "contract",              # sex, age, cell fractions, ctrlSVs, chip
  B           = 1999
)

frame                                    # prints the design + every autofix applied
res <- dmsa_report(frame)                # figures, tables, summary.md under outdir
```

### The selection set

`systems =` takes short names from the bundled selection set — the curated
`system > module > gene > probe` cascade that declares which probes form which
unit. **Everything below the chosen system defaults to full**: `"hpa"` takes all
8 modules, 49 genes and 538 CpGs the set assigns to the HPA axis.

```r
dmsa_systems()                                  # 30 systems and their short names
dmsa_select(systems = c("hpa", "oxytocin"))     # inspect before running
dmsa_select(systems = "hpa", modules = "2.6")   # narrow a level if you must
```

Short names, ids, full names and unique prefixes all resolve; ambiguity errors
rather than guesses. Bringing your own panel is a CSV in the same shape —
`dmsa_sets_template()` writes the schema, `dmsa_sets_check()` validates it,
`dmsa_sets()` loads it. Full instructions in
[`SELECTION_SETS.md`](SELECTION_SETS.md).

Module labels in the bundled set are literature-audited, and the audit travels
with the result: `dmsa_evidence()` gives the evidence tier, the membership flags
and the citation keys behind each module, and the counts print with the frame and
in `summary.md`. A module-level finding is only as good as the module's
definition, so the definition's evidence is reported next to it.

```r
dmsa_evidence(frame, which = "flagged")
```

### The test drive

`dmsa_frame()` runs a full test drive before anything else: numeric coercion
with a per-column loss report, a QR rank audit that drops aliased columns **by
name**, a block audit with equal-size permutation strata, a hard error when
fewer than ~2¹⁰ distinct permutations exist, and a B = 49 pilot with a printed
ETA. Every action lands in `frame$corrections` and is repeated in the report.

### Three lenses, one permutation stream

Each unit is tested three ways on a single shared permutation stream:

| lens | what it rewards |
|---|---|
| **coherence** | cross-probe sign agreement — a gene whose probes all point one way |
| **composite** | a block shift detected by the averaging statistic |
| **diffuse** | a confidence-weighted quadratic, thin signal spread across many probes |

An ACAT omnibus combines them. The three are three views of one problem, and a
hit along one path is the architecture, not a loophole.

### Level-local families

Correction happens **inside** level-local families — systems, then the genes of
a named system, then the probes of a surviving gene — by maxT with step-down.
This is what lets DMSA name a member without the toll that a flat correction
across every gene in the panel would impose.

### Weighting engines

```r
dmsa_triangulate(..., weighting = "combined")   # default
dmsa_triangulate(..., weighting = "flat")       # exact reproducibility reference
dmsa_triangulate(..., weighting = "reliability")
```

`reliability` weights each aligned probe by its item-rest correlation with the
rest of its unit, computed from **methylation alone** so the permutation null
stays exact and weighting changes power rather than type-I error. `combined`
fuses flat and reliability on one shared permutation stream, standardising each
statistic by its own permutation null before combination. `flat` is the
original equal-weight engine and reproduces the published anchors exactly.

**Which to use.** `combined` is the default because the shape of a real signal
is not known in advance: on real cohort data neither flat nor reliability
dominated — reliability gained on concentrated single-gene signals and lost on
diffuse system-level ones — so hedging keeps every finding. That insurance is
not free. In simulation, where the signal shape *is* known, flat weighting needs
fewer participants than combined in every cell tested: 326 against 337 for a
twelve-gene family, 472 against 764 for a three-system family. If you have
reason to believe your signal is coherent, `weighting = "flat"` will find it
with a smaller sample. If you don't, pay the premium.

---

## Other entry points

| function | purpose |
|---|---|
| `dmsa_change()` | longitudinal two-wave mDMSA: time × S × E ≡ ΔS × E |
| `dmsa_pdance()` | set-selection sensitivity — engine-agnostic p-dancing diagnostic |
| `dmsa_scores()` | aligned unit scores without inference |
| `dmsa_test()` | a single unit, one call |
| `dmsa_tree()` | the level-local cascade on its own |
| `dmsa_directions()` | the bundled direction calls, by tissue layer |
| `dmsa_reference_csv()` | build or check a direction/polarity reference |
| `dmsa_sets()` / `dmsa_select()` | the selection cascade and a selection from it |
| `dmsa_systems()` | the systems available, with their short names |
| `dmsa_evidence()` | module-level evidence tier, flags and citations |
| `dmsa_sets_template()` / `dmsa_sets_check()` | build and validate your own set |
| `dmsa_polarity()` | the gene-to-system signs, with a source on every row |
| `dmsa_polarity_review()` | the rows a human still has to decide, and only those |
| `dmsa_polarity_check()` | the sign invariants: anchors, one-sidedness, sub-process drift |
| `dmsa_polarity_fetch()` | draft signs for your own panel from GO, OmniPath, TRRUST, SIGNOR |

Run `help(package = "dmsa")` for the full index (83 exported functions).

---

## Reproducing the paper

See [`REPRODUCE.md`](REPRODUCE.md). In brief:

- `inst/benchmark/` — the locked simulation contest (panels A–C, cross-check),
  one harness, fairness contract enforced.
- `inst/scripts/` — the sample-size sweeps: `dmsa_nsweep_v5_mac.R` (DMSA
  engines) and `dmsa_nsweep_v6_competitors_mac.R` (competitors, calibrated).

Real-participant data are **not** in this repository. Project Alpha methylation
and phenotype data are held under IRB approval (Reichman University 5-2020,
Israel Ministry of Health Helsinki Committee) and are available under the terms
described in the manuscript's data availability statement.

---

## Citation

See [`CITATION.cff`](CITATION.cff), or:

> Ein-Dor, T. (2026). *dmsa: Directional Methylation Set Analysis*.
> Zenodo. https://doi.org/10.5281/zenodo.22023957

That is the **concept DOI**: it always resolves to the current release, so a
citation made through it does not go stale. Each release also has a DOI of its
own, listed on that Zenodo record.

---

## License

MIT © 2026 Tsachi Ein-Dor. See [`LICENSE`](LICENSE).
