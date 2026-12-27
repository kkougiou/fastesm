# ESM-verse (`fastesm` / `bivrfexact` / `fastbiodiv`)

Domain vocabulary for multi-algorithm Ensembles of Small Models (ESMs), spatial cross-validation, extrapolation diagnostics, and community macroecology assembly across the ESM-verse package trio.

## Language

### Modelling and Ensemble Architecture

**Bivariate Base Learner**:
A single two-predictor species distribution model calibrated for one predictor pair within one pseudo-absence replicate using one modelling algorithm (`rf`, `glm`, `gam`, `ann`, `gbm`, `maxnet`, or `sre`).
_Avoid_: Submodel, component model, mini-SDM

**Single-Algorithm ESM**:
A weighted ensemble combining all positively weighted bivariate base learners calibrated with a single algorithm across predictor pairs and pseudo-absence replicates.
_Avoid_: Base ensemble, mono-ESM

**Multi-Algorithm ESM Suite**:
A collection of single-algorithm ESMs trained on the exact same dataset, predictor set, and cross-validation folds so their out-of-fold predictions and spatial projections are directly comparable.
_Avoid_: Model bank, algorithm list

**Consensus Ensemble**:
A second-stage multi-algorithm suitability surface or prediction vector combining two or more single-algorithm ESMs under an explicit consensus rule (`weighted_mean`, `mean`, `median`, `committee`, `mean_thr`, or `mean_sup`).
_Avoid_: Meta-model, super-ensemble, stacked ESM

**Consensus Rule**:
The aggregation operator used to merge suitability predictions across algorithms, including performance-weighted averaging, unweighted averaging, median, committee averaging of binary predictions, thresholded mean, and above-threshold mean.
_Avoid_: Blending mode, merge method

**Pair-Fold Slot**:
An independent calibration unit defined by one pseudo-absence replicate, one predictor pair, and one cross-validation split (or the full-replicate calibration set).
_Avoid_: Task unit, fit chunk

**Native Factor Fallback**:
Explicit dispatch of a bivariate base learner containing a categorical predictor to its upstream native predictor when the compiled continuous evaluator only handles numeric axes, recorded transparently in model recorded metadata.
_Avoid_: Silent fallback, slow path

### Sampling, Validation and Novelty

**Thinning Selection Criterion**:
A deterministic rule choosing one spatial or environmental occurrence thinning distance from a candidate set by balancing spatial autocorrelation reduction against retained occurrence count.
_Avoid_: Filter score, thinning picker

**Heuristic Spatial Block Selection**:
The `spatial_block_opt` option selects among candidate grid resolutions using a `fastesm` multi-objective heuristic following `flexsdm` spatial-blocking conventions. It balances its recorded environmental, class-balance and supported spatial summaries; it does not establish a global optimum. Unsupported Moran statistics remain `NA`.
_Avoid_: Best grid, block tune

**Baseline-Referenced Shape Novelty**:
A dimensionless multivariate extrapolation distance from each projected cell to the calibration domain, scaled relative to the mean distance of calibration points to their centroid (either Euclidean or Mahalanobis).
_Avoid_: Extrapolation index, novelty score

**Temporal Scenario Interpolation**:
Linear per-cell environmental or suitability interpolation across annual time steps between two reference climate periods.
_Avoid_: Time slicing, yearly raster blend

### Diagnostics and Community Assembly

**Permutation Variable Importance**:
The drop in predictive correlation or discrimination when a single predictor is randomly permuted while holding all other predictors fixed, averaged across replicates.
_Avoid_: Feature rank, variable score

**Partial Dependence Surface**:
The univariate `esm_plot_pdp()` averages responses over calibration background rows. The two-predictor `esm_plot_bpdp()` instead produces a conditional surface with other numeric predictors fixed at medians and factors at modes; it is not a background-averaged bivariate PDP. Evaluation strips similarly fix non-focal predictors at documented reference values.
_Avoid_: Effect curve, marginal plot

**Spatial Uncertainty Surface**:
A per-cell measure of prediction spread across bootstrap or replicate ESM projections (e.g., standard deviation or inter-quantile range).
_Avoid_: Error map, variance layer

**Probability Ranking Rule (SESAM PRR)**:
A macroecological community-assembly rule converting continuous stacked species suitability maps into binary site-by-species assemblages by selecting, in each cell, the `S` highest-suitability species matching a predicted or summed species richness constraint.
_Avoid_: Richness thresholding, top-k stacking

## Wave 3 gated engines

- **MARS** (`mars`): earth binomial multivariate adaptive regression splines. Continuous bivariate hinge-product bases compile in fastesm.
- **SVM** (`svm`): kernlab binary C-SVC with an RBF kernel and fitted sigmoid probability calibration. Continuous bivariate support-vector evaluation compiles in fastesm.
- Both retain upstream categorical prediction with `native_factor_fallback` recorded metadata. The California empirical gate admits these two engines; XGBoost failed and is not supported.

## Wave 3 tuning and temporal comparisons

- **Shared-fold tuning:** algorithm-specific candidate models evaluated using the same supplied calibration records and CV folds. Scores are model-selection summaries, not independent validation of the selected candidate.
- **Boyce-TSS score:** `(CBI + MaxTSS) / 2`. Negative CBI values are retained; an undefined component makes the combined score undefined.
- **Evaluation strip:** predictions over a focal predictor grid while other predictors remain at documented reference values. Optional quartile conditioning envelopes are descriptive, not confidence intervals.
- **Niche unfilling:** a proportion with the baseline niche as denominator. Stability and expansion use the future niche denominator and may be stacked together; unfilling is displayed separately.
- **Baseline-pooled endemism weights:** inverse taxon or branch ranges estimated once across the baseline domain and reused for temporal comparison. A future feature absent throughout the baseline has an undefined weight; affected endemism metrics are `NA` and flagged, while SR/PD remain available.

## Wave 4 evolutionary rates, disparity and cross-package benchmarking

**Tip Diversification Rate (`DR` statistic):** the inverse of equal-splits evolutionary distinctiveness, $DR_i = (\sum_j l_j 2^{-(j-1)})^{-1}$, with branch index $j=1$ at the terminal branch and increasing towards the root (Jetz et al. 2012). Cell values summarise co-occurring species' tip rates.
_Avoid_: Speciation score, tip speed.

**Tree-Scope Reference (`full` versus `pruned`):** `full` retains the complete supplied phylogeny when computing tip metrics; `pruned` prunes once to all species in the input assemblage object. Neither mode prunes separately for each cell.
_Avoid_: Raw tree mode, subset tree.

**Phenotypic Disparity:** a named summary of continuous trait spread. The `epm` multivariate definition is the sum of sample trait variances. Mean pairwise Euclidean distance and mean distance to the cell centroid are distinct, explicitly named alternatives.
_Avoid_: Trait scatter, morpho-score.

**Moving-Window Disparity Turnover:** species partial disparities are measured about the centroid of the complete supplied trait table. Cell contributions are divided by total trait-table disparity; turnover is their sample standard deviation across the focal cell and occupied neighbours (Title et al. 2022). This is distinct from a focal-to-pooled local-variance ratio.
_Avoid_: Spatial trait diff, disparity delta.

**Multisite Spatial Sørensen:** taxonomic or branch-weighted dissimilarity of all assemblages in a moving window, including the focal cell. This explicit `epm_multisite` mode is distinct from the default mean of focal-to-neighbour pairwise dissimilarities. In this mode, `sim` retains standard Simpson turnover and `nes` retains residual nestedness; epm 1.1.6 uses the reverse names for these two components.

**Benchmark Work Scope (`equal work` versus `task output`):** `equal work` compares matched operations on identical fitted models, grids or randomisation budgets. `task output` identifies workflow comparisons with extra I/O, outputs or different model/null-model structures. Numerical agreement applies only to the named common output; it does not establish equivalence of different workflows.
_Avoid_: Apples-to-apples tag, raw speedup.

**Deferred Mean Branch Length:** `mean_branch_length` has no accepted Wave 4 formula and is not an available metric.
