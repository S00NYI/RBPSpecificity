<p align="center">
  <img src="man/figures/logo.png" alt="RBPSpecificity" height="200" />
</p>

<!-- badges: start -->
[![R-CMD-check](https://img.shields.io/badge/R%20CMD%20check-passing-brightgreen)](https://github.com/S00NYI/RBPSpecificity)
[![License: GPL-3](https://img.shields.io/badge/License-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R Version](https://img.shields.io/badge/R-%3E%3D%204.3-blue)](https://cran.r-project.org/)
<!-- badges: end -->

**RBPSpecificity** provides tools to calculate Specificity and Sensitivity metrics for RNA-binding proteins from enrichment data.

## Installation

### From Bioconductor

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("RBPSpecificity")
```

### From GitHub

```r
if (!requireNamespace("pak", quietly = TRUE))
    install.packages("pak")

pak::pak("S00NYI/RBPSpecificity")
```

## Updates

New in version 1.1.1. These changes are in Bioconductor devel and will be in the next Bioconductor release (3.25). Bioconductor 3.24 has version 1.0.0.

- **Any genome with a BSgenome package**: `motifEnrichment()` accepts a `BSgenome` object, or the name of any installed BSgenome build (e.g. `"danRer11"`) or package (e.g. `"BSgenome.Drerio.UCSC.danRer11"`). The human and mouse shortcuts (`"hg38"`, `"mm39"`, ...) still work.
- **Chromosome selection**: new `chromosomes` argument: `"standard"` (default), `"all"` (also keep scaffolds and unplaced contigs), or a vector of names such as `c("chr1", "chrX")`.
- **Chromosome name matching**: peak chromosome names are matched to the genome's naming style (e.g. Ensembl `"1"`/`"MT"` to UCSC `"chr1"`/`"chrM"`), so these peaks are no longer dropped.
- **Peak filtering summary**: a table of how many peaks each filtering step removed is printed and stored in `attr(result, "filter_summary")`.

## Quick Start

```r
library(RBPSpecificity)

# Prepare enrichment data (requires MOTIF and Score columns in [0, 1] range)
enrichment <- data.frame(
  MOTIF = c("UUUUU", "UUUUC", "UUUUG"),
  Score = c(0.95, 0.45, 0.40)
)

# Calculate Specificity
specificity_value <- returnSpecificity(enrichment)

# Calculate Sensitivity
sensitivity_value <- returnSensitivity(enrichment, output_type = "number")
sensitivity_matrix <- returnSensitivity(enrichment, output_type = "matrix")

# Visualize
plotSpecificity(enrichment)
plotSensitivity(enrichment)
```

## Features

- **Specificity** - Quantify binding specificity from enrichment distributions
- **Sensitivity** - Measure sensitivity to single nucleotide changes
- **De novo enrichment** - Calculate k-mer enrichment directly from CLIP peaks
- **Any genome with a BSgenome package** - Pass a `BSgenome` object or an installed build name (`species_or_build`)
- **Chromosome selection** (`chromosomes`) - Standard chromosomes, all chromosomes, or a list of names, with automatic matching of naming styles
- **Peak filtering summary** - Peaks removed at each step, stored in `attr(result, "filter_summary")`
- **Visualization** - Distribution plots and sensitivity profiles

## Available Functions

### `motifEnrichment`
Main workflow function to calculate K-mer enrichment.
- **coordinates**: data frame or GRanges containing genomic coordinates.
- **species_or_build**: a BSgenome object, or the name of an installed genome: a shortcut ("hg19", "hg38", "mm9", "mm10", "mm39"), a BSgenome build (e.g. "danRer11"), or a BSgenome package name (e.g. "BSgenome.Drerio.UCSC.danRer11").
- **K**: integer K-mer length (e.g. 5).
- **extension**: numeric vector `c(five_prime, three_prime)` indicating shifting of 5' and 3' ends. Positive extends, negative trims (default: `c(0,0)`).
- **method**: enrichment model: "anr" (default, any number of repetitions, conditional Binomial test) or "zoops" (zero-or-one occurrence per sequence, Hypergeometric test).
- **bkg_iter**: number of background iterations for local shift (default: 100).
- **bkg_min_dist**: min shift distance for background (default: 500).
- **bkg_max_dist**: max shift distance for background (default: 1000).
- **scramble_bkg**: logical, scramble background sequences to control for nucleotide composition (default: FALSE).
- **nucleic_acid_type**: "DNA" or "RNA" (default: "DNA").
- **chromosomes**: "standard" (default), "all" (also keep scaffolds and unplaced contigs), or a vector of chromosome names, e.g. `c("chr1", "chrX")`. Peak chromosome names are matched to the genome's naming style (e.g. "1" to "chr1"), and a table of how many peaks each filtering step removed is printed and stored in `attr(result, "filter_summary")`.

### `returnSpecificity`
Calculate Specificity.
- **motif_enrichment**: result from `motifEnrichment`.
- **motif**: target motif (default: top scoring).
- **return_type**: "specific" (default) or "all".

### `returnSensitivity`
Calculate Sensitivity.
- **motif_enrichment**: result from `motifEnrichment`.
- **motif**: reference motif (default: top scoring).
- **return_type**: "specific" (default) or "all".
- **output_type**: "matrix" (default) or "number".
- **sensitivity_method**: calculation method (default: "1_minus_norm_score").

### `plotSpecificity`
Visualize Specificity value on score distribution.
- **motif_enrichment**: result from `motifEnrichment`.
- **motif**: target motif (default: top scoring).
- **bins**: histogram bins (default: 50).

### `plotSensitivity`
Visualize Sensitivity matrix.
- **motif_enrichment**: result from `motifEnrichment`.
- **motif**: reference motif (default: top scoring).

> **Note**: `returnSpecificity()`, `returnSensitivity()`, `plotSpecificity()`, and `plotSensitivity()` accept any data frame with `MOTIF` and `Score` columns. Pre-computed enrichment data from RBNS, RNACompete, or other sources can be used directly without running `motifEnrichment()`, as long as the input is formatted with the correct column names and `Score` values are normalized to a [0, 1] scale.

## Enrichment Calculation

`motifEnrichment()` calculates k-mer enrichment from sequencing results such as peak files from CLIP experiments.

### Motif Occurrence Models

From peak sequences, k-mer enrichment is calculated using one of two motif occurrence models via the `method` parameter:

- **ANR (Any Number of Repetitions)** — Default. Counts every occurrence of a motif within each sequence, retaining multiplicity information. A sequence with 5× UGUGU contributes 5 to the UGUGU count. Enrichment significance is evaluated using a **conditional binomial test** on aggregate occurrence counts, under the assumption that occurrences are Poisson-distributed.

- **ZOOPS (Zero-or-One Occurrence Per Sequence)** — Treats each sequence as a binary outcome: motif present (≥1 occurrence) or absent. A sequence with 5× UGUGU contributes the same as one with 1× UGUGU. Enrichment significance is evaluated using the **cumulative hypergeometric distribution**.

ANR is sensitive to motif multiplicity and cooperative binding hotspots, whereas ZOOPS is robust to repetitive elements and compositional noise. Due to these differing statistical assumptions, ANR and ZOOPS rankings and significance scores are expected to diverge, particularly for motifs with high multiplicity or repetitive backgrounds.

### Background Correction

To correct for motif, sequence, and nucleotide bias in the genomic background, `motifEnrichment()` also calculates background enrichment:

1. Background regions are generated by locally shifting peak coordinates within a configurable distance range (default: ±500–1000 bp, set via `bkg_min_dist` and `bkg_max_dist`). This preserves local genomic and transcript context — if a peak is in a 3'UTR, the background is also in/near that 3'UTR, controlling for regional composition biases.

2. The shifting process is repeated `bkg_iter` times (default: 100) and background k-mer counts are averaged across iterations for robust estimation.

3. Background k-mer enrichment is calculated using the same model (ANR or ZOOPS) as the peak sequences.

4. Background enrichment is subtracted from peak enrichment to produce the corrected enrichment score.

5. Optionally, background sequences can be scrambled (`scramble_bkg = TRUE`, default: FALSE) to control for nucleotide composition while removing sequence-specific motif signals.

### Output

The enrichment difference (target − background) is computed for each k-mer, then min-max normalized across all k-mers to [0, 1] to produce the `Score` column. This `Score` is the primary metric consumed by `returnSpecificity()` and `returnSensitivity()`. The output also includes `log2FC` and `padj` (BH-adjusted p-values) as supplementary columns.

## Documentation

See the [package vignette](vignettes/RBPSpecificity.Rmd) for detailed examples covering:

1. Pre-computed enrichment data (e.g. RBNS or RNACompete)
2. De novo enrichment from CLIP peaks
3. Multi-RBP comparison
4. Visualization options
5. Other genomes and chromosome selection

For detailed usage, see **Figure_Scripts** folder in:
https://github.com/S00NYI/BITS_Specificity (uses an earlier version, RBPSpecificity 0.99.0)

## Related Packages

**RBPSpecificity** works alongside [RBPEqBind](https://github.com/S00NYI/RBPEqBind), which simulates competitive RBP binding using equilibrium kinetics. Together, these packages enable:

- Calculating specificity metrics from experimental data (RBPSpecificity)
- Simulating competitive binding scenarios (RBPEqBind)

## Citation

If you use RBPSpecificity in your research, please cite:

> Yi, S., Singh, S.S., Ye, X. et al. Inherent specificity and variation sensitivity as quantitative metrics for RNA binding proteins. Genome Biol (2026). https://doi.org/10.1186/s13059-026-04352-z

\* The results in this manuscript were made with RBPSpecificity 0.99.0. Later versions renamed the main functions (now `returnSpecificity()` and `returnSensitivity()`), but give the same results.

## AI Usage Disclosure

This package's Bioconductor review remediation, API refactoring, and test suite expansion were developed in collaboration with Google Antigravity. The genome and chromosome filtering updates in version 1.1.1 were developed in collaboration with Claude Code.
For the original R implementation of RBP specificity analysis, see Figure_Scripts folder in the [BITS_Specificity repository](https://github.com/S00NYI/BITS_Specificity).

## Further Reading

1. Kjosmoen, T. & Ryen, T. (2009). [Exploring the Combinatorics of Motif Alignments](https://www.semanticscholar.org/paper/Exploring-the-Combinatorics-of-Motif-Alignments-Kjosmoen-Ryen/8a9546c437dad20983fefdeb7222d7ec65a04176). *Semantic Scholar*.

2. Jayaram, N., Bhowmick, P., & Martin, A.C.R. (2021). [Computational Methods for Identification of Regulatory Elements in Genomic Sequences](https://link.springer.com/protocol/10.1007/978-1-0716-1307-8_3). *Methods in Molecular Biology*.

3. Oregon State University. [Chapter 2: Sequence Motifs — Applied Bioinformatics](https://open.oregonstate.education/appliedbioinformatics/chapter/chapter-2-sequence-motifs/).

4. University of Wisconsin–Madison, BMI 776. [Motif Modeling (Lecture Notes)](https://www.biostat.wisc.edu/bmi776/lectures/motif-modeling.pdf).
