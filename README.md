# fastesm <img src="man/figures/logo.png" align="right" height="138" alt="fastesm hex logo" />

**Website:** [kkougiou.github.io/fastesm](https://kkougiou.github.io/fastesm/) · [Get started](https://kkougiou.github.io/fastesm/articles/fastesm.html) · [Reference](https://kkougiou.github.io/fastesm/reference/index.html) · [Benchmarks](https://kkougiou.github.io/fastesm/BENCHMARKS.html) · [ESM-verse Hub](https://kkougiou.github.io/esmverse/)

`fastesm` provides a modular, compiled C++17 / OpenMP workflow for Ensembles of Small Models (ESMs), designed for modelling rare and data-limited species across multi-GCM climate scenarios and multi-taxon floras. It brings data preparation, predictor screening, spatial cross-validation, 12 bivariate learners, spatial null testing, explainability, extrapolation diagnostics, dispersal simulation, range cubes, and ODMAP v1.0 reporting into one shared-fold interface.

## Start Here: Core Workflow

For a first model, follow these seven steps in order (walked through end-to-end in [Get started](https://kkougiou.github.io/fastesm/articles/fastesm.html)):

| Step | Function | Role |
| :--- | :--- | :--- |
| 1. Check inputs | `esm_preflight()` | Verify raster alignment, CRS, and occurrence coordinates. |
| 2. Sample background | `esm_sample_pseudoabs()` | Define the accessible area and record the sampling design. |
| 3. Screen predictors | `esm_select_predictors()` | Prune collinear variables or run forward feature selection. |
| 4. Fit models | `esm_fit()` / `esm_fit_multi()` | Fit bivariate learners on shared spatial or environmental folds. |
| 5. Evaluate & explain | `esm_evaluate()`, `esm_shapley()` | Inspect out-of-fold accuracy, thresholds, and predictor contributions. |
| 6. Project scenarios | `esm_project()`, `esm_aoa()` | Project across scenarios and flag extrapolation risk. |
| 7. Map uncertainty | `esm_uncertainty_map()` | Quantify variation across scenarios or model components. |

## Workflow Architecture

<a href="https://kkougiou.github.io/fastesm/reference/figures/fastesm_architecture.svg" target="_blank" rel="noopener" title="Open full-resolution vector schematic in a new tab">
<img src="man/figures/fastesm_architecture.svg" class="esm-hero-diagram" alt="Modular six-stage workflow architecture of fastesm 2.4.0 showing data preparation, cross-validation, 12 bivariate learners, explainability, projection and novelty diagnostics, niche dynamics, dispersal, and ODMAP v1.0 export" width="100%" />
</a>

## Installation

Install from R-universe (**R >= 4.4.0**; pre-built binaries avoid local compilation):

```r
install.packages("fastesm", repos = c(
  "https://kkougiou.r-universe.dev", "https://cloud.r-project.org"
))
```

<details>
<summary>Alternative installation (GitHub source, platform tools, and release archives)</summary>

**GitHub source (once public; install siblings in order):**

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
cran <- "https://cloud.r-project.org"
remotes::install_github("kkougiou/bivrfexact@main", repos = cran, upgrade = "never")
remotes::install_github("kkougiou/fastnulls@main", repos = cran, upgrade = "never")
remotes::install_github("kkougiou/fastesm@main", repos = cran, upgrade = "never")
```

**Source-build tools:** Windows requires Rtools matching your R version; macOS requires Xcode Command Line Tools and matching GNU Fortran (`gfortran`); Linux requires R development headers, `make`, a C++17 compiler, Fortran, and GDAL/GEOS/PROJ/UDUNITS libraries for `terra` and `sf`.

**Archived release tarballs (`fastesm 2.4.0`):** Download the `R CMD build` source archives from the [GitHub releases](https://github.com/kkougiou/fastesm/releases) or Zenodo records, verify checksums, install CRAN prerequisites first, and install in dependency order:

```r
install.packages(c("Rcpp", "digest", "ranger", "sf", "terra"), repos = "https://cloud.r-project.org")
install.packages("path/to/bivrfexact_1.1.0.tar.gz", repos = NULL, type = "source")
install.packages("path/to/fastnulls_1.2.0.tar.gz", repos = NULL, type = "source")
install.packages("path/to/fastesm_2.4.0.tar.gz", repos = NULL, type = "source")
```

</details>

## Minimal Example

Fit a spatially cross-validated bivariate Random Forest ESM on a 24 x 24 km synthetic landscape and plot projected suitability:

```r
library(fastesm)

r <- terra::rast(nrows = 24L, ncols = 24L, xmin = 0, xmax = 24000,
                 ymin = 0, ymax = 24000, crs = "EPSG:3035")
xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
e1 <- as.numeric(scale(xy[, 1L]))
e2 <- as.numeric(scale(xy[, 2L]))
env <- c(terra::setValues(r, e1), terra::setValues(r, e2),
         terra::setValues(r, exp(-(e1^2 + e2^2)) * 1500))
names(env) <- c("temp", "prec", "elevation")

set.seed(1)
p_occ <- stats::plogis(2.2 * e1 - 1.5 * e2)
pres <- xy[sample.int(nrow(xy), 35L, prob = p_occ), ]
ds <- esm_sample_pseudoabs(pres, env, n_pa = 100L, seed = 1L)
folds <- esm_make_folds(ds, method = "spatial_block", k = 4L, seed = 1L)
fit <- esm_fit(ds, folds = folds, algorithm = "rf", num_trees = 100L,
               cv_num_trees = 50L, seed = 1L, n_threads = 1L)
proj <- esm_project(fit, scenarios = list(baseline = env), n_threads = 1L)
suit_r <- terra::setValues(r, proj$suitability[, 1L])
terra::plot(suit_r, main = "Projected ESM suitability")
points(pres, pch = 21, bg = "#9C1C30", col = "white", cex = 1.1)
```

<img src="man/figures/fastesm_quickstart_preview.svg" alt="Projected bivariate Random Forest ESM suitability surface produced by the minimal fastesm example on the 24 x 24 km synthetic landscape, with 35 presence points overlaid across high-suitability eastern and southern flanks" width="85%" />

*Projected suitability surface (`suit_r`) and simulated occurrences (`pres`) from the example above (`ggplot2` rendering; `terra::plot()` displays the same surface in base graphics).*

## Ecosystem & Benchmarks

`fastesm` builds directly upon the ecological modelling foundations of `ecospat`, `biomod2`, `flexsdm`, `CAST`, `blockCV`, `collinear`, `usdm`, `enmpa`, `ENMTools`, `ntbox`, `CENFA`, `RRgeo`, `terra`, and `sf`, and is designed to complement and interoperate with them. Standalone diagnostics such as `esm_calc_shape()`, `esm_aoa()`, `esm_sfbi()`, and `esm_proc()` also accept standard R vectors, matrices, and `SpatRaster` inputs directly.

Reproducible runtime, memory, and numerical agreement benchmarks (including cases where lightweight R learners are comparable or faster) are documented in [BENCHMARKS.md](BENCHMARKS.md). Full software acknowledgements and primary references live in [REFERENCES.md](REFERENCES.md) and can be exported from any result object via `esmverse::esmverse_cite()`.

## Documentation

- [Package website](https://kkougiou.github.io/fastesm/) · [Get started: fit an ensemble of small models](https://kkougiou.github.io/fastesm/articles/fastesm.html)
- [1. Data preparation, accessible area M, and pseudo-absences](https://kkougiou.github.io/fastesm/articles/01-data-prep-m-and-pseudoabsences.html)
- [2. Cross-validation, multi-learner ESMs, nulls, and Shapley](https://kkougiou.github.io/fastesm/articles/02-cv-multilearner-esms-and-explainability.html)
- [3. Multi-scenario projection, extrapolation, and range cubes](https://kkougiou.github.io/fastesm/articles/03-projection-extrapolation-and-cubes.html)
- [4. Niche dynamics, dispersal, ODMAP v1.0, and prediction scales](https://kkougiou.github.io/fastesm/articles/04-niche-dispersal-odmap-and-scales.html)
- [Function Reference](https://kkougiou.github.io/fastesm/reference/index.html) · [Changelog](https://kkougiou.github.io/fastesm/news/index.html) · [Benchmarks](https://kkougiou.github.io/fastesm/BENCHMARKS.html) · [References](REFERENCES.md)

## Data Attribution & Licence

Example Crete topography loaded via `esmverse::crete_load_env()` uses modified Copernicus data; all species occurrences, phylogenies, climate projections, and reserve polygons in examples and articles are simulated teaching datasets.

produced using Copernicus WorldDEM™-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.

The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM™-90.

GPL-3 covers the package code. The Copernicus licence governs the elevation data and their derivatives. If you grant others the right to distribute the original or modified data or communicate them to the public, you must bind them to Article 6(a)–(d), including the applicable source and liability notices and the prohibition on implying official endorsement.

Licensed under **GNU GPL v3.0 only** (`GPL-3` / SPDX `GPL-3.0-only`). See `inst/COPYRIGHTS` for third-party notices.
