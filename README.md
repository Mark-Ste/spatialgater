
<img src="man/figures/spatialgater_hex.png" align="right" width="110"/>

# spatialgater

<!-- badges: start -->

[![R-CMD-check](https://github.com/Mark-Ste/spatialgater/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Mark-Ste/spatialgater/actions/workflows/R-CMD-check.yaml)
[![License:
GPL-3](https://img.shields.io/badge/License-GPL--3-blue.svg)](LICENSE.md)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

<!-- badges: end -->

`spatialgater` is a Shiny app for gating cells from
[`SpatialExperiment`](https://bioconductor.org/packages/SpatialExperiment)
objects by interactively drawing polygons. Selected cells can be
exported as CSV and/or written back as **logical gate columns** in
`colData(spe)` (add-only) per `(sample_id, cell_id)`. Drawn gates are
auto-saved to disk and restored on relaunch. A **Find similar cells**
button propagates a gated pattern across the sample to detect cells
with equivalent phenotype and neighborhood composition.

<img src="man/figures/sg_overview.png" align="center"/>

## Installation

``` r
# install.packages("remotes")
remotes::install_github("Mark-Ste/spatialgater")
```

### System requirements for `sf`

`spatialgater` imports `sf`, which needs GDAL/GEOS/PROJ on your system.

- **Ubuntu/Debian**

  ``` bash
  sudo apt update
  sudo apt install -y libudunits2-dev libgdal-dev libgeos-dev libproj-dev
  ```

- **macOS (Homebrew)**

  ``` bash
  brew install gdal proj geos
  ```

- **Windows**: prebuilt binaries typically work; see the `sf` README if
  not.

Other runtime imports: `SpatialExperiment`, `leaflet`, `leaflet.extras`,
`htmlwidgets`, `S4Vectors`, `SummarizedExperiment`, `shiny`, `magrittr`.

## Quick start

``` r
library(spatialgater)

# Load the test dataset shipped with the package
data(spatialgater_test)

# Launch the app
spatialgater(
  spatialgater_test,
  cell_id    = "ObjectNumber",
  color_by   = "celltype",
  sample_id  = "sample_id"
  )
```

**Workflow:**

1.  Select a sample.

    <img src="man/figures/sg_selectsample.png" align="left"/>
    <br clear="all" />

2.  Draw one or more polygons.

    <img src="man/figures/sg_drawpoly.png" align="left"/>
    <br clear="all" />

3.  Enter custom **Gated tissue region name**.  

4.  **Export IDs to spe** sets `colData(spe)$<gate>` to `TRUE` for
    selected cells in the current sample (add-only).  

5.  **Download CSV** exports the current selection.  

6.  **Clear gates** removes drawn polygons for the active sample (it
    does not undo prior exports).  

7.  On app close, the updated `spe` is assigned back (if
    `auto_write_back = TRUE`).

Drawn polygons are appended to `<spe_name>_gates.log` in the working
directory and re-drawn automatically the next time the same object is
opened. **Clear gates** also deletes the active sample’s entries from
the log.

### Find similar cells

After gating, **Find similar cells** fits a logistic regression
(`stats::glm`) on the gated cells (positives) versus all other cells in
the sample. Predictors are the cell’s own phenotype and the phenotype
composition of its `k` nearest spatial neighbors; raw coordinates are
not used. Gated cells keep black rings; cells above the **Similarity
threshold** get orange rings and join the current selection for export.
The threshold (default 0.5) updates the rings live; **Neighbors k**
(default 10) re-trains from the gated cells — smaller `k` resolves fine
structures such as tumor borders, larger `k` broader ones such as
follicles. Requires at least 10 gated cells and `BiocNeighbors` for
samples with more than 10,000 cells.

### Custom export

Provide `on_export` (optional) to handle export yourself and disable
auto write-back to `spe`:

``` r
spatialgater(
  spatialgater_test,
  cell_id    = "ObjectNumber",
  color_by   = "celltype",
  sample_id  = "sample_id",
  auto_write_back = FALSE,
  on_export = function(ids, gate_name, sample_value) {
    entry <- data.frame(sample = sample_value, gate = gate_name, n = length(ids))
    fn <- "gating_log.csv"
    if (file.exists(fn)) {
      write.table(entry, fn, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
    } else {
    write.csv(entry, fn, row.names = FALSE)
    }
  }
)
```

## Contributing

Issues and suggestions welcome! Please open issue
<https://github.com/Mark-Ste/spatialgater/issues>

## Disclosure

Large language model assistance (Claude Sonnet 4.6, Gemini 3.5 Flash, Kimi K3) was used during development and proofreading of this package.

## Citation

If you use `spatialgater`, please cite the paper

    Steiner, M, Drothler, S, Höpner JP, Geisberger R, Zaborsky N. spatialgater: A shiny webtool for in situ gating of cells in SpatialExperiments. bioRxiv 2025. 10.26.684544; doi: https://doi.org/10.1101/2025.10.26.684544

## Authors

[Markus Steiner](https://github.com/Mark-Ste) mark.steiner ‘at’
ext.salk.at  
[Stephan Drothler](https://github.com/sDrothler-SALK) s.drothler ‘at’
ext.salk.at
