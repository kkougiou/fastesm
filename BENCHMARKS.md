# fastesm 2.4.0 Benchmarks

`fastesm` compiles bivariate Ensemble of Small Models (ESM; Breiner et al., 2015, 2018) fitting and prediction evaluators, interventional Shapley decompositions, per-cell raster variance partitioning, and spatial-statistical diagnostics in C++17 with OpenMP, while building directly on established community learners (`ranger`, `randomForest`, `mgcv`, `nnet`, `gbm`, `maxnet`, `earth`, `kernlab`) and ecological frameworks (`biomod2`, `ecospat`, `flexsdm`, `CAST`, `usdm`, `enmpa`, `sdm`, `tidysdm`).

**Benchmark data and scripts**

The four scripts listed below in `inst/benchmarks/` illustrate local workloads. The underlying multi-package measurements and peak memory logs are not bundled with this package.

The comparisons below use the **ESM-verse v2.4.0 benchmark suite** (Windows x86-64, C++17 / OpenMP with GCC 14.3.0) or clearly labelled archived v1.0.0 baseline runs for additional learners and spatial diagnostics. Every row distinguishes strictly between **equal-work** comparisons (identical fitted models, folds, or exact mathematical formulas evaluated on identical inputs) and **task-output** workflows (end-to-end pipelines that differ in raster I/O, sampling design, or learner defaults).

## 1. Locked v2.4.0 Equal-Work 1T Microbenchmarks & Peak RSS

The v2.4.0 benchmark rows below enforce strict equal single-threaded (`1T` vs `1T`) work on identical folds, feature sets, and query grids, alongside isolated full-process Peak RSS:

| Workload (Strict 1T vs 1T Equal Work) | Upstream Peer | Reps (Native / Peer) | Native Median | Peer Median | 1T Speedup | Peak RSS (Native / Peer) | `max abs diff` vs Peer |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Compiled GBM ESM prediction (15 pairs, 60k queries) | `gbm` (1T) | 25 / 10 | 0.21 s | 4.02 s | **19.36x** | 464.12 / 444.27 MB (`0.96x`) | `4.44e-16` |
| Compiled GAM ESM prediction (15 pairs, 60k queries) | `mgcv` (1T) | 25 / 10 | 0.16 s | 1.68 s | **10.28x** | 463.73 / 468.96 MB (`1.01x`) | `7.22e-16` |
| Native C++17 MaxNet LQP fitting (15 pairs x 4 folds) | `maxnet` ref (1T) | 10 / 5 | 0.39 s | 3.10 s | **7.94x** | 451.96 / 559.82 MB (`1.24x`) | `3.33e-16` |
| Native C++17 RF ESM fitting (15 pairs x 4 folds) | `ranger` ref (1T) | 10 / 5 | 0.77 s | 3.02 s | **3.94x** | 536.21 / 557.64 MB (`1.04x`) | `0.00e+00` |
| Native C++17 Firth GLM fitting (15 pairs x 4 folds) | Firth GLM ref (1T) | 25 / 10 | 0.11 s | 0.23 s | **1.99x** | 420.69 / 445.37 MB (`1.06x`) | `0.00e+00` |
| Compiled MaxNet ESM prediction (15 pairs, 60k queries) | `maxnet` (1T) | 25 / 10 | 0.21 s | 0.39 s | **1.92x** | 463.64 / 516.31 MB (`1.11x`) | `7.77e-16` |

*Exact-state parity & 8T native-fitting scaling:*
- **Exact-state parity (`18/18` + `9/9`):** All `18/18` exact-state parity suites (`9` `bivrfexact` cases across predictor scales `0.001` to `1e6` + `9` `fastesm` compiled learners `rf`, `glm`, `gam`, `ann`, `gbm`, `maxnet`, `mars`, `svm`, `sre`) and all `9/9` multi-learner 25,000-cell x 4-scenario projection suites pass with `max |diff| <= 2.22e-15`, exact `NA` masks, and exact `1T == 8T` bit-identity.
- **Native fitting 3-replicate 1T & 8T scaling (`n_train = 440`, 15 pairs x 4 folds):**
  - `maxnet` LQP: `0.39 s` 1T (**`8.27x`** vs `3.25 s` reference), `0.42 s` 8T (**`7.72x`**), OOF `max |diff| = 3.33e-16`, `auc_abs_diff = 0`, `1T == 8T` exact.
  - `rf`: `0.79 s` 1T (**`3.90x`** vs `3.08 s` reference), `0.82 s` 8T (**`3.75x`**), OOF `max |diff| = 0`, `auc_abs_diff = 0`, `1T == 8T` exact.
  - `firth_glm`: `0.11 s` 1T (**`1.87x`** vs `0.21 s` reference), `0.05 s` 8T (**`4.21x`**; `2.26x` internal OpenMP gain), OOF `max |diff| = 0`, `auc_abs_diff = 0`, `1T == 8T` exact.
  - *(Transparent scaling note: at `n_train = 440` with 15 pairs x 4 folds, single-threaded native `rf` and `maxnet` already finish in `0.39 s` to `0.79 s`, so OpenMP barrier overhead makes `8T` marginally longer than `1T` for those two short fitting loops, while `firth_glm` scales cleanly to `4.21x` at `8T`. Compiled RF projection benchmarks from the same v2.4.0 benchmark suite (`551.81x` IMOS `n = 240`, `157.06x` Fenwick `n = 5,000`, `62.42x` 15-pair equal-forest RF, and `124.63x` Greece 1-km 500-tree equal-forest RF) are detailed in [`bivrfexact` Benchmarks](https://kkougiou.github.io/bivrfexact/BENCHMARKS.html).)*

## 2. Archived Greece 1-km Showcase & Large-Grid Diagnostics (v1.0.0 Baseline)

Primary sources: archived v1.0.0 runs (the national grid comparison, rows 2, 3, 4, 11; the large-grid study; and the oracle checks), covering multi-species end-to-end 1-km workflows, Mahalanobis `Shape` novelty, and per-cell variance partitioning.

| Task | Upstream Peer | Scope & Estimator | Peer 1T | `fastesm` 1T | `fastesm` 8T | Speedup (1T / 8T) | Verified Agreement |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| Bivariate downsampled RF ESM (3 spp x 15 pairs x 5 CV + 3 scens, 208k cells, 500 trees) | `ranger` (identical CV + Somers' D, also 322.56 s at 8T, matched 8T/8T = 37.68x) | Equal work (single run) | 1,381.53 s | 10.86 s | 8.56 s | 127.2x / 161.4x (peer 1T) | `r = 1.0000`; IMOS `max abs diff = 6.66e-16` |
| Bivariate downsampled RF ESM (3 spp x 15 pairs x 5 CV + 3 scens, 208k cells, 500 trees) | `randomForest` (identical CV + Somers' D) | Separate fits (single run) | 95.82 s | 10.86 s | 8.56 s | 8.82x / 11.2x | Mean spatial `r = 0.936`, distinct from identical-forest prediction |
| End-to-end 1-km RF ESM (1 sp x 15 pairs x 5 CV x 3 `SpatRaster` scens) | `ecospat` + `biomod2` | Task output (single run) | 109.51 s | 7.79 s | 6.24 s | 14.1x / 17.6x | Spatial `r = 0.901` (downsampled vs default RF) |
| Mahalanobis `Shape` extrapolation (3 spp x 208,032 cells x 6 vars) | `flexsdm::extra_eval` | Equal work (10-run mean for `fastesm`) | 4.13 s | 0.586 s | 0.286 s | 7.05x / 14.4x | `max abs diff = 2.27e-12` |
| Per-cell Type-II ANOVA variance partitioning (250k cells x 36 surfaces) | `stats::lm` + `drop1` | Equal work (peer extrapolated from 3.42 s / 1k cells; `fastesm` median) | 855.0 s | 0.49 s | 0.33 s | 1,745x / 2,591x | `max abs error = 2.13e-13`; `1T == 8T` |

## 3. Archived Nine-Algorithm Equal-Work Projection Parity (25,000 Cells x 4 Scenarios)

Primary source: archived multi-learner projection study (replicate medians comparing full `esm_project()` wrapper calls against raw native `predict()` on identical fitted bivariate pairs across all nine compiled learners, including wrapper-floor disclosure). Note that in the locked v2.4.0 multi-learner parity run, `glm` also tightens from `7.78e-09` to `4.44e-16` (`9/9` learners `<= 2.22e-15`).

| Learner | Retained Pairs | Upstream Peer (1T Median) | `fastesm` 1T Median | `fastesm` 8T Median | Speedup (1T / 8T) | `max abs diff` (v1.0.0 / v2.4.0 multi-learner) | `1T == 8T` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `rf` (`ranger` + `bivrfexact`) | 5 | 13.46 s | 0.26 s | 0.22 s | 51.8x / 61.2x | `4.44e-16` / `4.44e-16` | Exact |
| `svm` (`kernlab`) | 6 | 35.18 s | 2.17 s | 0.43 s | 16.2x / 81.8x | `2.78e-16` / `2.22e-15` | Exact |
| `gbm` (`gbm`) | 5 | 2.42 s | 0.19 s | 0.15 s | 12.7x / 16.1x | `4.44e-16` / `4.44e-16` | Exact |
| `gam` (`mgcv`) | 6 | 1.34 s | 0.17 s | 0.14 s | 7.88x / 9.57x | `8.88e-16` / `8.88e-16` | Exact |
| `ann` (`nnet`) | 5 | 0.64 s | 0.23 s | 0.16 s | 2.78x / 4.00x | `3.33e-16` / `3.33e-16` | Exact |
| `maxnet` (`maxnet`) | 5 | 0.31 s | 0.21 s | 0.14 s | 1.48x / 2.21x | `5.55e-16` / `5.55e-16` | Exact |
| `glm` (`stats::glm`) | 5 | 0.22 s | 0.17 s | 0.16 s | 1.29x / 1.38x | `7.78e-09` / `4.44e-16` | Exact |
| `mars` (`earth`) | 5 | 0.14 s | 0.19 s | 0.14 s | 0.74x / 1.00x | `3.33e-16` / `3.33e-16` | Exact |
| `sre` (R quantile box) | 6 | 0.02 s | 0.15 s | 0.14 s | 0.13x / 0.14x | `2.78e-17` / `2.78e-17` | Exact |

*Overhead-floor disclosure:* `esm_project()` performs thresholding, range-size change summaries, and run-metadata assembly (~0.14 s fixed R wrapper floor on 25,000 cells x 4 scenarios). Consequently, low-overhead arithmetic and spline learners (`sre`, `mars`) are wrapper-overhead-dominated at 25,000 cells (`0.13x` to `1.00x`), whereas compute-bound learners (`rf`, `svm`, `gbm`, `gam`, `ann`) scale cleanly (`4.00x` to `81.8x` at 8T) with 100% `1T == 8T` bit-identity.

## 4. Interventional Shapley & Novelty Diagnostic Verification

- **Interventional Shapley:** Across all nine compiled learners (`rf`, `glm`, `gam`, `ann`, `gbm`, `maxnet`, `mars`, `svm`, `sre`), `esm_shapley()` matches `kernelshap::permshap()` within `max|diff| <= 2.08e-16`, efficiency error `<= 1.11e-16`, and exact `1T == 8T` bit-identity (`9/9` passed).
- **Extrapolation & shift attribution:** All ten verification checks (`ExDet` Type 1 / Type 2 / Schur MOD, `MESS`, Mahalanobis/Euclidean `Shape`, `esm_explain_shift()` zone accuracy `1.00` and efficiency error `0`) pass with exact `1T == 8T` agreement.

Reproducible local benchmark scripts are bundled in `inst/benchmarks/` (`benchmark_fastesm.R`, `benchmark_fastesm_multialgo.R`, `benchmark_fastesm_realdata.R`, `benchmark_fastesm_crosspkg.R`).

## Attribution

Every algorithm, diagnostic, and public benchmark dataset belongs to its upstream authors and packages (`flexsdm`, `ecospat`, `biomod2`, `CAST`, `usdm`, `enmpa`, `disdat`, `ranger`, `randomForest`, `mgcv`, `nnet`, `gbm`, `maxnet`, `earth`, `kernlab`, `kernelshap`). When publishing work built with `fastesm`, cite the corresponding upstream packages alongside the primary methodological references via `esmverse::esmverse_cite()`.
