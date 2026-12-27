# Separate Single-Algorithm Fitting, Multi-Algorithm Suites, and Consensus Ensembling with Explicit Factor Fallback

Status: accepted

Extending `fastesm` from RF-only ESMs to seven algorithms (`rf`, `glm`, `gam`, `ann`, `gbm`, `maxnet`, `sre`) requires preserving 100% backward compatibility for existing `esm_fit()` callers while enabling multi-algorithm consensus modelling (`weighted_mean`, `mean`, `median`, `committee`, `mean_thr`, `mean_sup`) across evaluation, projection, uncertainty, permutation importance, response curves, and ODMAP export.

We decided that `esm_fit(..., algorithm = "rf")` remains strictly single-algorithm and returns an `"esm_fit"` object (default `"rf"`), while `esm_fit_multi()` fits a shared-fold `"esm_multi_fit"` suite across multiple algorithms and `esm_ensemble()` combines it into an `"esm_ensemble"` object accepted directly by downstream functions (`esm_evaluate()`, `esm_project()`, `esm_uncertainty_map()`, `esm_varimp_perm()`, `esm_plot_pdp()`, `esm_plot_bpdp()`, `esm_extract_odmap()`). For non-RF algorithms, all continuous bivariate pairs compile to exact C++17 OpenMP evaluators (`engine_used = "cpp_exact"`), whereas any pair containing a categorical factor routes cleanly to its upstream native R predictor with explicit provenance (`engine_used = "native_factor_fallback"`).

## Considered Options

- **Overload `esm_fit(algorithm = c("rf", "glm", ...))` to return either `"esm_fit"` or `"esm_ensemble"`**: Rejected because polymorphic return types break type predictability and couple fitting to consensus-rule choice, forcing expensive refits just to compare `weighted_mean` vs `committee` or `median`.
- **Re-implement categorical dummy/contrast encoding across six non-RF C++ engines**: Rejected because ecological ESM predictors are predominantly continuous, and native R prediction preserves exact upstream contrast/level semantics for rare categorical pairs without duplicating formula/contrast machinery in C++.

## Consequences

- Existing `v0.5.x` `esm_fit()` scripts run unchanged with identical outputs.
- Users can fit once via `esm_fit_multi()` and instantaneously compare multiple consensus rules via `esm_ensemble()` without refitting base learners.
- Categorical predictors remain supported across all seven algorithms with zero silent approximation and explicit per-pair engine recorded metadata.
