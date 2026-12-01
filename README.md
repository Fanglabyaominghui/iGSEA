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

## License

GPL-3.
