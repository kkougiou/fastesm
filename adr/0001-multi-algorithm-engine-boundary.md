# Keep `bivrfexact` Tree-Only and House Non-RF Bivariate Engines in `fastesm`

Status: accepted

`bivrfexact` serves standalone Random Forest users as a minimal, zero-legacy, single-required-dependency (`Rcpp`) exact 2D tree-partition engine. Expanding `bivrfexact` with non-tree algorithms (`GLM`, `GAM`, `ANN`, `GBM`, `MaxEnt`, `SRE`) would erode its single-purpose identity and pull optional modelling dependencies (`mgcv`, `nnet`, `gbm`, `maxnet`) into its check and documentation surface.

We decided to keep `bivrfexact` strictly focused on exact bivariate Random Forest compilation and projection, while housing all compiled C++17 non-RF bivariate evaluators (`GLM`, `GAM`, `ANN`, `GBM`, `MaxEnt`, `SRE`) inside `fastesm` with `gbm` and `maxnet` declared strictly optional in `Suggests` (`mgcv` and `nnet` are bundled recommended R packages).

## Considered Options

- **Add non-RF engines into `bivrfexact`**: Rejected because `bivrfexact` is intentionally a lean, single-dependency exact bivariate RF partition package rather than a general multi-algorithm SDM engine.
- **Create a fourth ESM-verse package**: Rejected because a fourth package fragments installation, CI bootstrapping, documentation links, and CRAN submission overhead without providing a meaningful standalone user boundary beyond `fastesm`.

## Consequences

- `bivrfexact` preserves its exact 1-required-dependency footprint and clean CRAN profile.
- `fastesm` owns the unified multi-algorithm ESM abstraction (`esm_fit()`, `esm_fit_multi()`, `esm_ensemble()`) and compiles continuous bivariate models for all seven algorithms (`RF` via `bivrfexact`; `GLM`, `GAM`, `ANN`, `GBM`, `MaxEnt`, `SRE` via `fastesm`'s C++17 OpenMP kernels) with zero legacy spatial dependencies.
