# fastesm 2.4.0

* Added metric Delaunay alpha-hull support (`method = "alpha_hull"`, plus `eoo_hull = "alpha"` inside `method = "hybrid_eoo"`) to `esm_accessible_area()` via `sf::st_triangulate()` with zero new package dependencies (Burgman & Fox, 2003; Edelsbrunner et al., 1983).
* Standardised descriptive, self-explanatory naming across niche, dispersal, predictor-screening, pseudo-absence, and extrapolation interfaces: `esm_cnfa()`, `esm_phylo_impute_niche()`, `esm_restrict_projection()`, and `esm_infer_target_absences()`; cellular-automaton dispersal engines `"radial_maturity"`, `"moore_weighted"`, and `"radial_suitability"`; predictor screening `"enet_rf_consensus"`; pseudo-absence strategies `"sre_env_kmeans"`, `"geo_excl_kmeans"`, `"geo_sre_joint_kmeans"`, `"geo_mahal_kmeans"`, `"sre_env_grid"`, and `"env_grid_balanced"`; null generator `"distance_matched"`; and `esm_calc_shape(metric = c("euclidean", "mahalanobis", "gower"))`.
* Updated methodological citations across documentation and null-model helpers, including `Guillaumot et al. (2021, SDMPlay)`, `Merckx et al. (2011)`, and `Raes & ter Steege (2007)` for `method = "visited_sites"`, and `Velazco et al. (2022, flexsdm)` for stratified exclusion pseudo-absence methods.
* Random forests fitted with `ranger` now draw equal numbers from the two classes under down-sampling, following Valavi et al. (2021).
* `training_backend = "auto"` selects compiled C++17 training for supported numeric down-sampled Random Forests (verified against `ranger`), batched Firth logistic regression, and MaxNet LQP with cloglog predictions. Use `"reference"` to force the reference R trainer. Each task records its trainer and the reason for any fallback.
* Added `esm_favourability()`, `esm_cohort_bh()`, `esm_batch_run()`, `esm_null_models()`, and `esm_plot_eval_strip()` for prevalence-free favourability calibration, multiple-testing control, batch fitting, null comparisons, and evaluation summaries.
* `esm_proc()` now attaches `esmverse_meta_v1` recorded metadata and documents its finite resampling tail proportion `(n_le_1 + 1) / (n_ok + 1)`.
* Reuse validated `precomputed_folds`, inspect `eval_scope`, and specify habitat-mask units in `esm_mask_habitat()`. Bit-packed `esm_cube` archives now verify integrity on read and interrupted batch runs can resume from atomic checkpoints.

# fastesm 2.3.0

- Batch eligible RF accumulated local effects across predictor pairs and reuse weighted bin summaries.
- ODMAP extraction uses recorded workflow stages and leaves unsupported fields for the user to fill.

# fastesm 2.2.0

- Added Firth logistic regression, penalised Poisson point processes and regularised quadratic niche models for bivariate ESMs. The three learners support exact two-player Shapley attribution and one-dimensional accumulated local effects.
- Fits report their prediction scale as probability, intensity or niche distance. Evaluation omits probability calibration on the latter two scales. Projection thresholds must match the fitted scale.
- Point-process projections and out-of-fold evaluation default to environmental intensity. Set `include_offset = TRUE` to include the known sampling effort. Quadratic niche models default to ellipsoid distance and can also return posterior probabilities.
- Null tests score held-out predictions directly. Parallel fitting shares predictors across task pairs, and niche exposure and mixed-type predictions process data in tiles.
- Balanced full-SDM SVM refits give presences and pseudo-absences equal total weight. Observation weights have mean one. The numerical change applies when class balancing is enabled.

# fastesm 2.1.1

- Updated package citation and attribution metadata.

# fastesm 2.1.0

- Added `esm_niche_exposure()` for aligned niche-relative climate exposure, including temporal-shift diagnostics.
- Reused marginal GAM bases across pairs within each training fold and accelerated the Gaussian overlap calculation in SVM Shapley attribution.

# fastesm 2.0.0

- Spatial and environmental null engines are provided by `fastnulls`. The ESM null-test workflow continues to call those engines.

# fastesm 1.1.0

- Added optional clamping, extrapolation checks and mixed-type Gower novelty diagnostics for transfer projections.
- Extended calibration summaries, ensemble scoring and variance partitioning.
- Added a posteriori restrictions for multi-species predictions, target-group backgrounds and indicative area-of-habitat masks.

# fastesm 1.0.0

- Added Shapley attribution, accumulated local effects and temporal shift attribution across the supported bivariate learners.
- Added per-cell variance partitioning, spatial null tests and standardised recorded metadata for fitted models and results.
