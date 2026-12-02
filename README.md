# iGSEA

`iGSEA` is the improved Gene Set Enrichment Analysis implementation used in
the accompanying manuscript. It provides permutation-free, bidirectional
enrichment scoring for bulk, single-cell, and spatial transcriptomic data.

## Installation

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_github("Fanglabyaominghui/iGSEA")
```

## Main functions

- `iGSEA()`: two-group gene set enrichment analysis.
- `iGSEA_preranked()`: enrichment analysis from a pre-ranked gene list.
- `iGSEA.single()` and `iGSEA.single.parallel()`: single-cell or spatial
  single-sample scoring.
- `iGSEA.deseq()` and `iGSEA.deseq.stat()`: DESeq2-based workflows.

## Example

```r
library(iGSEA)

# See the function-level help and the manuscript Methods for input details.
?iGSEA
?iGSEA_preranked
?iGSEA.single
```

The analysis scripts associated with the manuscript are maintained in
[`Fanglabyaominghui/iGSEA-paper-code`](https://github.com/Fanglabyaominghui/iGSEA-paper-code).

## Archival DOI

- Version 0.1.1: [10.5281/zenodo.24743966](https://doi.org/10.5281/zenodo.24743966)
- All versions: [10.5281/zenodo.24743965](https://doi.org/10.5281/zenodo.24743965)

## License

GPL-3.
