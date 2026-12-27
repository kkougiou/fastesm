#' Fit an In-Memory Bivariate Ensemble of Small Models (ESM)
#'
#' Fits all \eqn{R \times \binom{p}{2}} bivariate species distribution models
#' across pseudo-absence replicates \eqn{r = 1 \dots R} and predictor pairs in
#' memory (zero temporary files), computes cross-validated out-of-fold (OOF)
#' predictions and OOF-derived per-model weights, compiles all retained
#' positively weighted continuous models into a compiled C++17 OpenMP bundle
#' (`bivrfexact` `"biv_esm_bundle"` for `algorithm = "rf"`, or `fastesm`
#' `"esm_biv_bundle"` for `"glm"`, `"gam"`, `"ann"`, `"gbm"`, `"maxnet"`, and
#' `"sre"`, `"mars"`, and `"svm"`), and records baseline calibration environmental references for
#' `Shape` novelty and range guardrails.
#'
#' @details
#' For `algorithm = "rf"` (the default, 100\% backward-compatible with earlier
#' releases), all bivariate Random Forests compile via
#' `bivrfexact::as_biv_esm_bundle()`. For the eight compiled non-RF algorithms
#' (`"glm"`, `"gam"`, `"ann"`, `"gbm"`, `"maxnet"`, `"sre"`, `"mars"`, `"svm"`), every continuous
#' bivariate pair compiles to an exact C++17 OpenMP evaluator
#' (`engine_used = "cpp_exact"`), while any pair containing a categorical factor
#' routes transparently to its exact upstream native R predictor
#' (`engine_used = "native_factor_fallback"`), recorded in `$provenance`.
#'
#' @param dataset An `"esm_dataset"` object from [esm_sample_pseudoabs()].
#' @param vars Optional character vector of predictor names or an
#'   `"esm_varselect"` object from [esm_select_predictors()]. Must contain at
#'   least 2 predictors. Defaults to all predictors in `dataset$env_data`.
#' @param folds Optional `"esm_folds"` object from [esm_make_folds()]. If `NULL`,
#'   defaults to `esm_make_folds(dataset, method = "spatial_block", seed = seed)`.
#' @param algorithm Bivariate modelling algorithm: `"rf"` (default; Random
#'   Forest via `ranger`/`randomForest` + `bivrfexact`), `"glm"` (exact C++17
#'   Cholesky-IRLS binomial GLM), `"gam"` (`mgcv::gam` compiled piecewise-cubic
#'   1D smooths), `"ann"` (`nnet::nnet` compiled feed-forward network), `"gbm"`
#'   (`gbm::gbm` compiled 2D IMOS prefix-sum grid with automatic tree-walk
#'   fallback), `"maxnet"` (`maxnet::maxnet` compiled clamped feature
#'   evaluator), or `"sre"` (exact Surface Range Envelope quantile box matching
#'   `biomod2::bm_SRE()`), `"mars"` (`earth` hinge-product basis with binomial
#'   GLM response), `"svm"` (`kernlab` radial-basis binary probability SVM),
#'   `"firth_glm"` (Jeffreys-penalised binomial GLM), `"ppm"` (penalised
#'   Poisson point process), or `"qda"` (regularised niche distance or
#'   quadratic discriminant posterior).
#' @param backend RF backend when `algorithm = "rf"`: `"ranger"` (default, fast
#'   C++ probability forest with `respect.unordered.factors = "partition"`) or
#'   `"randomForest"`. Ignored for non-RF algorithms.
#' @param algo_args Optional named list of algorithm-specific hyperparameters
#'   for non-RF algorithms:
#'   - `glm`: `poly` (`1` or `2`, default `2`), `inter` (`TRUE`/`FALSE`, default `TRUE`), `ridge` (default `0`).
#'     Positive `ridge` requires numeric predictors and penalises slopes.
#'   - `firth_glm`: `poly` (default `2L`), `inter` (default `TRUE`), `maxit`
#'     (default `50L`), `maxstep` (default `5`), and `tol` (default `1e-8`).
#'     Use \code{poly = 1L, inter = FALSE} for bivariate linear main effects.
#'   - `ppm`: `poly = 2L`, `inter = TRUE`, `lambda = 1e-2` and
#'     `alpha = 0` by default. An `alpha` greater than zero uses `glmnet`.
#'     Supply one positive `quad_weights` value and one finite
#'     `log_effort_offset` per dataset row. Either may be supplied on
#'     `dataset`, with default values of 1 and 0, respectively. Effort
#'     enters the likelihood. Prediction and evaluation include it
#'     when `include_offset = TRUE` (default `FALSE`).
#'   - `qda`: `mode = "ellipsoid_distance"` returns
#'     `exp(-0.5 * D^2)` from the presence centroid. Use
#'     `mode = "posterior"` for two-class posterior probabilities.
#'     `shrink = 0.1` and `eigen_floor = 1e-6` regularise the covariance.
#'   - `gam`: `k` (default `4L`), `bs` (`"cr"`, `"tp"`, `"bs"`, `"ps"`, default `"cr"`), `method` (default `"REML"`).
#'   - `ann`: `size` (default `5L`), `decay` (default `0.01`), `maxit` (default `200L`), `skip` (default `FALSE`), `entropy` (default `TRUE`).
#'   - `gbm`: `n_trees` (default `200L`), `interaction_depth` (default `3L`), `shrinkage` (default `0.05`), `n_minobsinnode` (default `5L`), `bag_fraction` (default `0.75`), `max_grid_cells` (default `2e6`).
#'   - `maxnet`: `classes` (default `"lqhp"`), `regmult` (default `1.0`), `clamp` (default `TRUE`), `pred_type` (default `"cloglog"`).
#'   - `sre`: `quant` (default `0.025`).
#'   - `mars`: `degree` (`1` or `2`, default `2`), optional `nprune` and `penalty`.
#'   - `svm`: `C` (default `1`), `sigma` (default `0.5`), `scaled` (default `TRUE`), `tol` (default `0.001`).
#' @param training_backend With one R worker, `"auto"` selects verified C++17
#'   trainers for numeric down-sampled ranger probability forests (ranger
#'   0.18.0), Firth logistic regression and MaxNet with `classes = "lqp"`
#'   and cloglog predictions. Other configurations use reference training.
#'   Use `"reference"` to force the reference trainer or `"native"` to request
#'   native training with the same fallback rules. `provenance$training_tasks`
#'   records the requested and actual trainers and any fallback reason.
#' @param training_cache Optional dedicated environment for reusing raw numeric
#'   predictor order across fits. Training transformations remain fold-specific.
#' @param .batch_fit Internal flag requiring usable out-of-fold predictions for
#'   every pair eligible for batch weighting or equal fallback.
#' @param precomputed_folds Optional [esm_make_folds()] result validated against
#'   ordered records, PA assignments, split states, design and fold seed.
#'   Supply either this argument or `folds`. The fit seed remains independent.
#' @param class_balance Class-imbalance strategy: `"downsampled"` (default;
#'   balanced sampling for RF data,
#'   and deterministic `0.5/0.5` class weighting for non-RF `"glm"`/`"gam"`/`"ann"`/`"gbm"`/`"mars"`/`"svm"`),
#'   `"equal_weight"` (`0.5/0.5` total presence/PA case weights), or `"none"`.
#'   With `"downsampled"`, both RF backends have an effective prior of 0.50.
#'   Each `ranger` tree samples both classes with replacement, drawing the
#'   minority count per class by default, even when class sizes match.
#'   Earlier fits may have unequal draws. Inspect `$provenance$training_prior`.
#'   (`"maxnet"` and `"sre"` use their native presence-background / presence-only
#'   formulations. `"ppm"` uses the supplied quadrature weights and effort.
#'   `"qda"` uses class balance for the priors in posterior mode.)
#' @param weighting Per-(pair, replicate) OOF ensemble weight criterion:
#'   `"somers_d"` (default: `max(2 * AUC_OOF - 1, 0)`), `"max_tss"`, `"cbi"`,
#'   or `"equal"`.
#' @param weight_aggregation How held-out performance determines pair weights:
#'   `"pooled_oof"` (default) scores the observation-level pooled OOF predictions;
#'   `"mean_fold"` averages per-split validation AUC, maximum TSS, or CBI before
#'   applying the weight transformation. For Somers' D this is
#'   `max(2 * mean(fold_auc, na.rm = TRUE) - 1, 0)`.
#' @param min_weight Strict lower threshold for retaining a bivariate model
#'   (default `0`; models with `weight <= min_weight` are dropped).
#' @param zero_weight_policy Behaviour if zero models exceed `min_weight`:
#'   `"equal_fallback"` (default, warns and assigns equal weight `1` to all
#'   models) or `"error"`.
#' @param num_trees Number of trees per full-data bivariate RF model
#'   (default `1000L`, `algorithm = "rf"` only).
#' @param cv_num_trees Optional number of trees per CV split fit (defaults to
#'   `num_trees`, `algorithm = "rf"` only).
#' @param mtry Number of candidate variables per split in each bivariate RF
#'   (default `1L`, `algorithm = "rf"` only).
#' @param min_node_size Minimum terminal node size (default `5L`,
#'   `algorithm = "rf"` only).
#' @param sample_fraction Optional bootstrap/subsample fraction in `(0, 1]`
#'   for `ranger` (default `NULL` leaves counts unscaled). For down-sampling,
#'   multiply the minority count by the fraction (minimum fraction 0.05)
#'   and round to the nearest integer, ties to even, with at least one draw.
#' @param shape_vars Continuous predictors stored in `$cal_env` for baseline
#'   `Shape` novelty: `"active"` (default, continuous predictors present in at
#'   least one retained model) or `"all_selected"` (all continuous predictors in
#'   `vars`). Categorical predictors are excluded from Euclidean `Shape` and
#'   logged in `$provenance$shape_excluded_categorical`.
#' @param keep_raw_models Logical; if `TRUE`, retains raw model objects in
#'   `$raw_models` for exact parity testing (default `FALSE`).
#' @param n_threads Number of threads per model fit (default `1L` to prevent
#'   nested oversubscription inside worker pools).
#' @param n_workers Integer number of parallel PSOCK workers used to fit
#'   independent `(replicate, pair)` or `(replicate, pair, fold)` tasks
#'   simultaneously (default `1L`). When `n_workers > 1L`, inner `n_threads`
#'   per worker is pinned to `1L` with deterministic per-slot seeds so results
#'   are bit-for-bit identical to `n_workers = 1L` (including 3-state buffered CV).
#' @param parallel_granularity Parallel work-unit granularity when
#'   `n_workers > 1L`: `"auto"` (default; uses `"pair_fold"` when
#'   `n_workers > n_rep * n_pairs` and `n_splits > 1L`, otherwise `"pair"`),
#'   `"pair"` (one task per `(replicate, pair)`), or `"pair_fold"` (fine-grained
#'   tasks per `(replicate, pair, split)` followed by full-model fits).
#' @param seed Deterministic integer seed (default `1L`).
#' @param weight_aggregation How held-out performance determines pair weights:
#'   `"pooled_oof"` (default) or `"mean_fold"`.
#' @param oof_only Logical; if `TRUE`, skips full-data bivariate model fits,
#'   in-sample predictions, and compiled projection bundles (`$bundle = NULL`)
#'   while keeping CV fits (`cv_num_trees`), pair weights, and pooled OOF
#'   predictions bit-for-bit identical to `oof_only = FALSE` (default `FALSE`).
#'   Intended for fast OOF-only null-model replicates.
#'
#' @details
#' **Weight aggregation:** Pooled-OOF weighting extends the pooled evaluation
#'   approach of Collart & Guisan (2023) to pair weights. This deliberately differs
#'   from `ecospat 4.1.4`, which averages per-run validation scores. Select
#'   `weight_aggregation = "mean_fold"` for legacy comparisons; `biomod2`
#'   prediction quantisation and score rounding can still produce small differences.
#'   Both modes use only held-out predictions and retain `min_weight = 0`.
#'   `$pair_weights$auc_oof`, `$somers_d`, and `$max_tss` remain pooled summaries;
#'   `$weight` follows the selected aggregation. Undefined split scores are omitted;
#'   all-undefined scores give weight zero. If all pairs are dropped, the existing
#'   equal-weight fallback is recorded as `$provenance$fallback_equal`.
#'   For GLMs, `$glm_stop_status` lists the stopping reason for each pair's
#'   full fit and each CV split, including `"not_run"` for skipped fits.
#'   `$firth_stop_status` also records the fitted polynomial and rank fallback.
#'   For Firth fits, `"downsampled"` uses deterministic weights with equal
#'   total mass in each class and mean case weight one.
#'   `$provenance$n_total_biv_models` counts all pair-by-replicate slots,
#'   and `$provenance$n_models_above_min_weight` counts those above the
#'   selection threshold before any equal-weight fallback.
#'
#' **Compiled evaluator semantics:** Continuous learners compile fitted model
#' coefficients or tree structures into native C++17 evaluators matching their
#' upstream reference predictors (`ranger`, `randomForest`, `stats::glm`,
#' `mgcv::gam`, `nnet::nnet`, `gbm::gbm`, `maxnet::maxnet`, `earth::earth`,
#' `kernlab::ksvm`) to rounding precision at ordinary predictor scales. The
#' compiled SVM computes Gaussian distances from coordinate differences to
#' retain precision with large unscaled predictors. Consistent with
#' raster SDM missing-data handling, compiled GBM evaluation maps non-finite
#' query inputs (`NaN`, `+/-Inf`) to `NA`. It does not route `NaN` through
#' `gbm::predict.gbm()` missing-node surrogates or `+Inf` to the right branch.
#'
#' @return An object of class `"esm_fit"` containing `$algorithm`, `$bundle`
#'   (`"biv_esm_bundle"` for `"rf"` or `"esm_biv_bundle"` for non-RF),
#'   `$prediction_scale` (canonical response scale), `$oof_ens` (deduplicated
#'   observation-level pooled OOF predictions), `$insample_ens` (deduplicated
#'   in-sample predictions),
#'   `$oof_by_rep`, `$pair_weights`, `$var_contrib`, `$cal_env`, `$cal_ranges`,
#'   `$factor_levels`, `$vars`, `$active_vars`, `$y`, `$pa_table`, `$folds`,
#'   `$raw_models`, and `$provenance`. For full-data fits,
#'   `$provenance$training_prior` records class counts, effective class masses
#'   when known, and equal-weight fallback status for each retained pair and
#'   replicate. See `esm_favourability()` for response-scale restrictions.
#' @references
#' Firth, D. (1993). Bias reduction of maximum likelihood estimates.
#' *Biometrika*, 80(1), 27-38. <https://doi.org/10.1093/biomet/80.1.27>.
#'
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming
#' limitations of modelling rare species by using ensembles of small models.
#' *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#'
#' Breiner, F. T., Nobis, M. P., Bergamini, A. & Guisan, A. (2018). Optimizing
#' ensembles of small models for predicting the distribution of species with few
#' occurrences. *Methods in Ecology and Evolution*, 9(4), 802-808.
#' <https://doi.org/10.1111/2041-210X.12957>.
#'
#' Valavi, R., Elith, J., Lahoz-Monfort, J. J. & Guillera-Arroita, G. (2021).
#' Modelling species presence-only data with random forests. *Ecography*,
#' 44(12), 1731-1742. <https://doi.org/10.1111/ecog.05615>. (Down-sampled
#' Random Forest.)
#'
#' Wright, M. N. & Ziegler, A. (2017). ranger: A fast implementation of random
#' forests for high dimensional data in C++ and R. *Journal of Statistical
#' Software*, 77(1), 1-17. <https://doi.org/10.18637/jss.v077.i01>.
#'
#' Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R*
#' (2nd ed.). Chapman and Hall/CRC. <https://doi.org/10.1201/9781315370279>.
#' (R package `mgcv`.)
#'
#' Venables, W. N. & Ripley, B. D. (2002). *Modern Applied Statistics with S*
#' (4th ed.). Springer New York. <https://doi.org/10.1007/978-0-387-21706-2>.
#' (R package `nnet`.)
#'
#' Phillips, S. J., Anderson, R. P., Dudík, M., Schapire, R. E. & Blair, M. E.
#' (2017). Opening the black box: an open-source release of Maxent.
#' *Ecography*, 40(7), 887-893. <https://doi.org/10.1111/ecog.03049>. (R package
#' `maxnet`.)
#'
#' Berman, M. & Turner, T. R. (1992). Approximating point process likelihoods
#' with GLIM. *Applied Statistics*, 41(1), 31-38.
#' <https://doi.org/10.2307/2347614>.
#' @export
esm_fit <- function(dataset,
                    vars = NULL,
                    folds = NULL,
                    algorithm = c("rf", "glm", "gam", "ann", "gbm", "maxnet", "sre",
                                  "mars", "svm", "firth_glm", "ppm", "qda"),
                    backend = c("ranger", "randomForest"),
                    algo_args = list(),
                    class_balance = c("downsampled", "equal_weight", "none"),
                    weighting = c("somers_d", "max_tss", "cbi", "equal"),
                    min_weight = 0,
                    zero_weight_policy = c("equal_fallback", "error"),
                    num_trees = 1000L,
                    cv_num_trees = NULL,
                    mtry = 1L,
                    min_node_size = 5L,
                    sample_fraction = NULL,
                    shape_vars = c("active", "all_selected"),
                    keep_raw_models = FALSE,
                    n_threads = 1L,
                    n_workers = 1L,
                    parallel_granularity = c("auto", "pair", "pair_fold"),
                    seed = 1L,
                    weight_aggregation = c("pooled_oof", "mean_fold"),
                    oof_only = FALSE,
                    precomputed_folds = NULL,
                    .batch_fit = FALSE,
                    training_backend = c("auto", "reference", "native"),
                    training_cache = NULL) {
  training_backend <- match.arg(training_backend)
  if (!is.null(training_cache) && !is.environment(training_cache)) stop("Use an environment for training_cache.")
  if (is.null(training_cache)) training_cache <- new.env(parent = emptyenv())
  training_tasks <- list()
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  }
  if (!is.logical(oof_only) || length(oof_only) != 1L || is.na(oof_only)) {
    stop("`oof_only` must be TRUE or FALSE.", call. = FALSE)
  }
  algorithm            <- match.arg(algorithm)
  backend              <- match.arg(backend)
  class_balance        <- match.arg(class_balance)
  weighting            <- match.arg(weighting)
  weight_aggregation   <- match.arg(weight_aggregation)
  zero_weight_policy   <- match.arg(zero_weight_policy)
  shape_vars           <- match.arg(shape_vars)
  parallel_granularity <- match.arg(parallel_granularity)
  if (!is.list(algo_args)) stop("`algo_args` must be a named list.", call. = FALSE)

  .fesm_check_algo_pkg(algorithm)
  if (algorithm == "qda") algo_args <- .fesm_qda_controls(algo_args)
  ppm_controls <- if (algorithm == "ppm") .fesm_ppm_controls(algo_args) else NULL
  prediction_scale <- .fesm_prediction_scale(algorithm, algo_args)
  num_trees <- max(10L, as.integer(num_trees))
  cv_trees  <- if (is.null(cv_num_trees)) num_trees else max(10L, as.integer(cv_num_trees))
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  vs_prov <- NULL
  if (inherits(vars, "esm_varselect")) {
    vs_prov <- vars$provenance
    vars <- vars$selected_vars
  } else if (is.null(vars)) {
    vars <- names(dataset$env_data)
  }
  vars <- intersect(as.character(vars), names(dataset$env_data))
  if (length(vars) < 2L) {
    stop("At least 2 predictors are required to fit a bivariate ESM.", call. = FALSE)
  }

  folds <- .resolve_folds(dataset, folds, precomputed_folds)
  if (is.null(folds)) {
    folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
  }
  if (!inherits(folds, "esm_folds")) {
    stop("`folds` must be an `esm_folds` object.", call. = FALSE)
  }

  env_all   <- dataset$env_data[, vars, drop = FALSE]
  y_all     <- as.integer(dataset$y)
  pa_table  <- dataset$pa_table
  n_obs     <- nrow(env_all)
  ppm_obs   <- if (algorithm == "ppm") .fesm_ppm_observations(algo_args, dataset, n_obs) else NULL
  if (algorithm %in% c("ppm", "qda") && !all(vapply(env_all, is.numeric, logical(1)))) {
    stop("PPM and QDA require numeric predictors.", call. = FALSE)
  }
  if (algorithm == "ppm") {
    # Keep row metadata in the shared predictor bank, and keep it available for refits.
    refit_algo_args <- c(ppm_controls, ppm_obs)
    algo_args <- ppm_controls
  } else {
    refit_algo_args <- algo_args
  }
  n_rep     <- folds$n_replicates
  rep_names <- names(folds$calib_list)

  # Internal opt-in split-prediction caching for null tests (eliminates 2nd CV refit)
  keep_split_preds <- isTRUE(attr(dataset, ".fesm_keep_split_preds"))
  eval_env_raw     <- attr(dataset, ".fesm_eval_env_data")
  eval_env_all     <- NULL
  eval_env_sig     <- NULL
  if (keep_split_preds && !is.null(eval_env_raw)) {
    eval_env_all <- eval_env_raw[, vars, drop = FALSE]
    eval_env_sig <- .fesm_digest_hex(eval_env_all)
  }

  # Ensure consistent factor levels across the entire dataset upfront
  factor_levels <- list()
  for (v in vars) {
    if (is.factor(env_all[[v]]) || is.character(env_all[[v]])) {
      env_all[[v]] <- as.factor(env_all[[v]])
      factor_levels[[v]] <- levels(env_all[[v]])
      if (!is.null(eval_env_all)) {
        eval_env_all[[v]] <- factor(as.character(eval_env_all[[v]]), levels = factor_levels[[v]])
      }
    }
  }
  if (algorithm == "glm") {
    ridge_glm <- .fesm_validate_glm_ridge(algo_args$ridge, all(vapply(env_all, is.numeric, logical(1))))
  }

  pairs <- utils::combn(vars, 2L, simplify = FALSE)
  n_pairs <- length(pairs)
  pair_labels <- vapply(pairs, function(p) paste(p, collapse = "__"), character(1))

  n_total <- n_rep * n_pairs
  pw_rows <- vector("list", n_total)
  oof_by_rep <- vector("list", n_rep)
  names(oof_by_rep) <- rep_names

  full_models <- vector("list", n_total)
  full_weights <- numeric(n_total)
  full_rep_id  <- integer(n_total)
  full_pair_id <- integer(n_total)
  insample_by_rep <- if (isTRUE(oof_only)) NULL else vector("list", n_rep)
  split_cache_by_rep <- if (keep_split_preds) vector("list", n_rep) else NULL

  # Pre-extract per-replicate row indices and design subsets once
  rep_data <- vector("list", n_rep)
  max_splits <- 1L
  for (r in seq_len(n_rep)) {
    cm   <- folds$calib_list[[r]]
    st   <- .fesm_fold_state_mat(folds, r)
    rows <- attr(cm, "row_idx")
    if (is.null(rows)) rows <- which(pa_table[, r])
    max_splits <- max(max_splits, ncol(cm))
    rep_data[[r]] <- list(
      cm       = cm,
      st       = st,
      rows     = rows,
      x_rep    = env_all[rows, , drop = FALSE],
      eval_rep = if (!is.null(eval_env_all)) eval_env_all[rows, , drop = FALSE] else NULL,
      y_rep    = y_all[rows],
      nr       = length(rows)
    )
    if (algorithm == "ppm") {
      rep_data[[r]]$ppm <- lapply(ppm_obs, function(x) x[rows])
    }
    if (algorithm == "gam") {
      rep_data[[r]]$gam_bases <- .fesm_fold_gam_bases(
        rep_data[[r]]$x_rep, rep_data[[r]]$y_rep, st, algo_args
      )
    }
    if (keep_split_preds) {
      ns_r <- ncol(cm)
      split_cache_by_rep[[r]] <- list(
        te_preds      = vector("list", ns_r),
        tr_pres_preds = vector("list", ns_r),
        eval_te_preds = if (!is.null(eval_env_all)) vector("list", ns_r) else NULL
      )
    }
  }

  # Keep mixed predictor sets and parallel R workers on the reference path.
  reference_trainer <- switch(algorithm, rf = backend, gam = "mgcv", ann = "nnet",
                              mars = "earth", svm = "kernlab", algorithm)
  route_reason <- if (training_backend == "reference") {
    "reference requested"
  } else if (n_workers != 1L) {
    "multiple R workers"
  } else if (!all(vapply(env_all, is.numeric, TRUE))) {
    "non-numeric predictors"
  } else if (!algorithm %in% c("rf", "firth_glm", "maxnet")) {
    "reference learner"
  } else if (algorithm == "rf" && backend != "ranger") {
    "RF backend is not ranger"
  } else if (algorithm == "rf" && class_balance != "downsampled") {
    "RF requires down-sampling"
  } else if (n_threads > 12L) {
    "thread count outside verified range"
  } else if (isTRUE(keep_raw_models) && !isTRUE(oof_only)) {
    "upstream model requested"
  } else if (!all(is.finite(as.matrix(env_all)))) {
    "non-finite predictors"
  }
  try_native <- is.null(route_reason)
  # Route eligible RF fits through bivrfexact::bivrf_fit_exact() on PSOCK workers too,
  # keeping 1W == 2W bit-identical across libc++ (macOS) and libstdc++ (Linux/Windows).
  worker_rf_native <- (algorithm == "rf") &&
    (training_backend != "reference") &&
    identical(backend, "ranger") &&
    identical(class_balance, "downsampled") &&
    !isTRUE(keep_raw_models) &&
    all(vapply(env_all, is.numeric, TRUE)) &&
    all(is.finite(as.matrix(env_all)))
  worker_used_native <- FALSE
  worker_native_reason <- route_reason

  # Unified single-model fit + predict helper dispatching RF vs non-RF cleanly
  fit_biv_model <- function(x_df, y_vec, trees_use, inner_threads, sl_seed,
                            is_cv = FALSE, gam_basis = NULL, fitting_args = algo_args,
                            rows_fit = NULL, replicate_id = NA_integer_, pair_id = NA_integer_,
                            fold_id = 0L, rf_query = NULL) {
    native <- list(model = NULL, reason = route_reason)
    cache_hits <- 0L
    if (try_native) {
      order_map <- NULL
      if (algorithm == "rf" && all(vapply(x_df, is.numeric, TRUE))) {
        order_map <- .fesm_pair_order(training_cache, env_all, rows_fit, names(x_df), x_df)
        cache_hits <- order_map$hits
      }
      native <- .fesm_native_pair(algorithm, x_df, y_vec, fitting_args, class_balance,
        sl_seed, inner_threads, !is_cv && isTRUE(keep_raw_models), backend, trees_use,
        mtry, min_node_size, sample_fraction, order_map,
        query = if (algorithm == "rf" && !is_cv) x_df else rf_query, is_cv = is_cv)
    }
    if (!use_workers && !use_cpp_batch_cv) {
      used <- !is.null(native$model)
      effective <- if (used) native$model$actual else reference_trainer
      training_tasks[[length(training_tasks) + 1L]] <<- data.frame(
        replicate = replicate_id, pair = pair_id, fold = fold_id, seed = sl_seed,
        requested = training_backend, actual = effective, native = used, reason = native$reason,
        n_train = nrow(x_df), order_hits = cache_hits,
        threads = if (used) native$actual_threads else if (algorithm == "rf") inner_threads else 1L,
        stringsAsFactors = FALSE)
    }
    if (!is.null(native$model)) return(native$model)
    if (algorithm == "rf") {
      .fastesm_fit_rf(
        x_df = x_df, y = y_vec,
        backend = backend, class_balance = class_balance,
        num_trees = trees_use, mtry = mtry, min_node_size = min_node_size,
        sample_fraction = sample_fraction,
        n_threads = inner_threads, seed = sl_seed,
        oob_error = !isTRUE(is_cv),
        compute_importance = !isTRUE(is_cv)
      )
    } else {
      .fesm_fit_biv_nonrf(
        algorithm = algorithm, x_df = x_df, y = y_vec,
        class_balance = class_balance, algo_args = fitting_args, seed = sl_seed,
        keep_raw_model = (!isTRUE(is_cv)) && isTRUE(keep_raw_models),
        gam_basis = gam_basis
      )
    }
  }
  pred_biv_model <- function(mod, newdata, inner_threads) {
    if (algorithm == "rf") {
      .fastesm_pred_rf(mod, newdata, n_threads = inner_threads)
    } else {
      .fesm_pred_biv_nonrf(mod, newdata)
    }
  }

  score_slot_oof <- function(r, j, pv, y_rep, oof_j, split_scores, metrics = NULL) {
    auc_j <- if (is.null(metrics)) .fastesm_auc(y_rep, oof_j) else metrics$auc
    sd_j  <- if (is.finite(auc_j)) max(2 * auc_j - 1, 0) else 0
    mt_j  <- if (is.null(metrics)) .fastesm_max_tss(y_rep, oof_j) else list(max_tss = metrics$tss, thr = metrics$thr)
    tss_j <- mt_j$max_tss
    thr_j <- mt_j$thr
    w_j <- switch(weighting,
      somers_d = sd_j,
      max_tss  = if (is.finite(tss_j)) max(tss_j, 0) else 0,
      cbi      = {
        cv <- .fastesm_cbi(oof_j[y_rep == 1L], oof_j[y_rep == 0L])$cbi
        if (is.finite(cv)) max(cv, 0) else 0
      },
      equal    = 1.0
    )
    if (weight_aggregation == "mean_fold") {
      w_j <- .fesm_mean_fold_weight(split_scores, weighting)
    }
    # Native null draws use the same scores and threshold rule as the row path.
    if (compact_oof) {
      threshold <- if (is.finite(thr_j)) thr_j else 0.5
      return(list(w_j = w_j, pw_row = c(auc_j, sd_j, tss_j, threshold)))
    }
    list(
      w_j = w_j,
      pw_row = data.frame(
        replicate = rep_names[r],
        pair_id   = j,
        var1      = pv[1L],
        var2      = pv[2L],
        pair      = pair_labels[j],
        auc_oof   = auc_j,
        somers_d  = sd_j,
        max_tss   = tss_j,
        thr_msss  = if (is.finite(thr_j)) thr_j else 0.5,
        weight    = w_j,
        retained  = is.finite(w_j) && w_j > min_weight,
        stringsAsFactors = FALSE
      )
    )
  }

  eff_w <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
  gran_used <- if (eff_w <= 1L) {
    "serial"
  } else if (parallel_granularity == "auto") {
    if (eff_w > n_total && max_splits > 1L) "pair_fold" else "pair"
  } else {
    parallel_granularity
  }

  use_cpp_batch_cv <- (eff_w <= 1L) && (algorithm %in% c("glm", "sre")) && (length(factor_levels) == 0L)

  slot_specs <- lapply(seq_len(n_total), function(slot) {
    r <- (slot - 1L) %/% n_pairs + 1L
    j <- (slot - 1L) %% n_pairs + 1L
    list(slot = slot, r = r, j = j)
  })

  use_workers <- eff_w > 1L &&
    (n_total > 1L || (gran_used == "pair_fold" && max_splits > 1L))
  grid <- try_native && algorithm == "firth_glm"
  # Named input vectors may supply custom data.frame row names.
  compact_oof <- grid && isTRUE(oof_only) && is.null(names(vars)) && is.null(names(rep_names))
  # Internal single-learner plan for a caller that already owns a PSOCK pool.
  # Each slot retains its original pair id, seeds and complete CV membership.
  gam_plan <- algorithm == "gam" && inherits(training_cache, "fesm_gam_plan") &&
    !use_workers
  if (grid) {
    controls <- .fesm_firth_controls(algo_args)
  } else if (use_workers) {
    n_tasks_max <- if (gran_used == "pair_fold") n_total * max_splits else n_total
    eff_w <- min(eff_w, n_tasks_max)
    cl <- parallel::makeCluster(eff_w)
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    .fesm_init_psock_cluster(cl)

    # Export one read-only predictor bank to each PSOCK process. Task messages
    # carry only slot, replicate, pair and fold indices.
    parallel::clusterCall(cl, .fesm_worker_cache_set, key = "biv_predictors",
                          value = list(replicates = rep_data, pairs = pairs))

    if (gran_used == "pair_fold") {
      # Stage A: parallel (slot, split) CV tasks with exact deterministic seeds & 3-state st!
      cv_tasks <- list()
      for (sl in seq_len(n_total)) {
        sp <- slot_specs[[sl]]
        rd <- rep_data[[sp$r]]
        for (s in seq_len(ncol(rd$cm))) {
          tr <- which(rd$st[, s] == 1L)
          te <- which(rd$st[, s] == 0L)
          if (length(te) == 0L || sum(rd$y_rep[tr] == 1L) < 1L || sum(rd$y_rep[tr] == 0L) < 1L) next
          cv_tasks[[length(cv_tasks) + 1L]] <- list(
            slot = sl, s = s, r = sp$r, j = sp$j, train = tr, test = te
          )
        }
      }
      cv_worker <- function(tk, algorithm, backend, algo_args, class_balance,
                            cv_trees, mtry, min_node_size, sample_fraction, seed,
                            weighting, weight_aggregation, keep_split_preds,
                            try_native_rf = FALSE) {
        ns <- asNamespace("fastesm")
        bank <- ns$.fesm_worker_cache$biv_predictors
        rd <- bank$replicates[[tk$r]]
        pv <- bank$pairs[[tk$j]]
        train_data <- rd$x_rep[tk$train, pv, drop = FALSE]
        train_y <- rd$y_rep[tk$train]
        sl_seed <- ns$.fesm_tuple_seed(seed, "biv_cv", tk$r, tk$j, tk$s)
        used_native <- FALSE
        native_reason <- NA_character_
        direct <- NULL
        pres <- NULL
        if (algorithm == "rf" && isTRUE(try_native_rf)) {
          query <- rd$x_rep[tk$test, pv, drop = FALSE]
          if (isTRUE(keep_split_preds)) {
            pres <- tk$train[train_y == 1L]
            query <- rbind(query, rd$x_rep[pres, pv, drop = FALSE])
            if (!is.null(rd$eval_rep)) query <- rbind(query, rd$eval_rep[tk$test, pv, drop = FALSE])
          }
          q_ok <- all(is.finite(as.matrix(query)))
          native <- ns$.fesm_native_pair(
            "rf", train_data, train_y, algo_args, class_balance,
            sl_seed, 1L, FALSE, backend, cv_trees, mtry, min_node_size,
            sample_fraction, NULL, query = if (q_ok) query else NULL, is_cv = q_ok
          )
          if (!is.null(native$model)) {
            used_native <- TRUE
            mod_cv <- native$model
            if (q_ok) direct <- mod_cv$direct_probability
          } else {
            native_reason <- native$reason
            mod_cv <- ns$.fastesm_fit_rf(
              x_df = train_data, y = train_y, backend = backend,
              class_balance = class_balance, num_trees = cv_trees, mtry = mtry,
              min_node_size = min_node_size, sample_fraction = sample_fraction,
              n_threads = 1L, seed = sl_seed,
              oob_error = FALSE, compute_importance = FALSE
            )
          }
        } else if (algorithm == "rf") {
          mod_cv <- ns$.fastesm_fit_rf(
            x_df = train_data, y = train_y, backend = backend,
            class_balance = class_balance, num_trees = cv_trees, mtry = mtry,
            min_node_size = min_node_size, sample_fraction = sample_fraction,
            n_threads = 1L, seed = sl_seed,
            oob_error = FALSE, compute_importance = FALSE
          )
        } else {
          mod_cv <- ns$.fesm_fit_biv_nonrf(
            algorithm = algorithm, x_df = train_data, y = train_y,
            class_balance = class_balance, seed = sl_seed,
            algo_args = ns$.fesm_fold_algo_args(algo_args, rd, tk$train),
            keep_raw_model = FALSE, gam_basis = rd$gam_bases[[tk$s]][pv]
          )
        }
        if (!is.null(direct)) {
          n_te <- length(tk$test)
          pr_te <- direct[seq_len(n_te)]
          pr_tr_pres <- if (isTRUE(keep_split_preds)) direct[n_te + seq_along(pres)] else NULL
          pr_eval_te <- if (isTRUE(keep_split_preds) && !is.null(rd$eval_rep)) {
            direct[n_te + length(pres) + seq_len(n_te)]
          } else NULL
        } else {
          pred_fn <- if (algorithm == "rf") {
            function(nd) ns$.fastesm_pred_rf(mod_cv, nd, n_threads = 1L)
          } else {
            function(nd) ns$.fesm_pred_biv_nonrf(mod_cv, nd)
          }
          pr_te <- pred_fn(rd$x_rep[tk$test, pv, drop = FALSE])
          pr_tr_pres <- if (isTRUE(keep_split_preds)) {
            pred_fn(rd$x_rep[tk$train[train_y == 1L], pv, drop = FALSE])
          } else NULL
          pr_eval_te <- if (isTRUE(keep_split_preds) && !is.null(rd$eval_rep)) {
            pred_fn(rd$eval_rep[tk$test, pv, drop = FALSE])
          } else NULL
        }
        split_score <- if (weight_aggregation == "mean_fold") {
          ns$.fesm_fold_metric(rd$y_rep[tk$test], pr_te, weighting)
        } else NA_real_
        list(slot = tk$slot, r = tk$r, j = tk$j, split = tk$s, te = tk$test,
             pr_te = pr_te, pr_tr_pres = pr_tr_pres, pr_eval_te = pr_eval_te,
             split_score = split_score, glm_cv_status = mod_cv$stop_status,
             used_native = used_native, native_reason = native_reason)
      }
      environment(cv_worker) <- baseenv()
      cv_res <- if (length(cv_tasks) > 0L) {
        parallel::parLapply(
          cl, cv_tasks, cv_worker,
          algorithm = algorithm, backend = backend, algo_args = algo_args,
          class_balance = class_balance, cv_trees = cv_trees, mtry = mtry,
          min_node_size = min_node_size, sample_fraction = sample_fraction, seed = seed,
          weighting = weighting, weight_aggregation = weight_aggregation,
          keep_split_preds = keep_split_preds, try_native_rf = worker_rf_native
        )
      } else list()
      if (worker_rf_native && length(cv_res) > 0L) {
        cv_nat <- vapply(cv_res, function(cr) isTRUE(cr$used_native), logical(1))
        worker_used_native <- all(cv_nat)
        if (!worker_used_native) {
          fb_r <- cv_res[[which(!cv_nat)[1L]]]$native_reason
          if (!is.na(fb_r) && nzchar(fb_r)) worker_native_reason <- fb_r
        }
      }

      oof_sums <- lapply(slot_specs, function(sp) numeric(length(rep_data[[sp$r]]$y_rep)))
      oof_cnts <- lapply(slot_specs, function(sp) integer(length(rep_data[[sp$r]]$y_rep)))
      split_scores <- lapply(slot_specs, function(sp) rep(NA_real_, ncol(rep_data[[sp$r]]$cm)))
      glm_cv_status <- if (algorithm %in% c("glm", "firth_glm")) {
        lapply(slot_specs, function(sp) rep("not_run", ncol(rep_data[[sp$r]]$cm)))
      } else NULL
      for (cr in cv_res) {
        fin_te <- is.finite(cr$pr_te)
        if (any(fin_te)) {
          oof_sums[[cr$slot]][cr$te[fin_te]] <- oof_sums[[cr$slot]][cr$te[fin_te]] + cr$pr_te[fin_te]
          oof_cnts[[cr$slot]][cr$te[fin_te]] <- oof_cnts[[cr$slot]][cr$te[fin_te]] + 1L
        }
        split_scores[[cr$slot]][cr$split] <- cr$split_score
        if (algorithm %in% c("glm", "firth_glm")) glm_cv_status[[cr$slot]][cr$split] <- cr$glm_cv_status
        if (keep_split_preds) {
          sc_r <- split_cache_by_rep[[cr$r]]
          if (is.null(sc_r$te_preds[[cr$split]])) {
            sc_r$te_preds[[cr$split]] <- matrix(NA_real_, nrow = length(cr$pr_te), ncol = n_pairs)
            sc_r$tr_pres_preds[[cr$split]] <- matrix(NA_real_, nrow = length(cr$pr_tr_pres), ncol = n_pairs)
            if (!is.null(sc_r$eval_te_preds)) {
              sc_r$eval_te_preds[[cr$split]] <- matrix(NA_real_, nrow = length(cr$pr_eval_te), ncol = n_pairs)
            }
          }
          sc_r$te_preds[[cr$split]][, cr$j] <- cr$pr_te
          sc_r$tr_pres_preds[[cr$split]][, cr$j] <- cr$pr_tr_pres
          if (!is.null(sc_r$eval_te_preds)) sc_r$eval_te_preds[[cr$split]][, cr$j] <- cr$pr_eval_te
          split_cache_by_rep[[cr$r]] <- sc_r
        }
      }

      slot_res <- vector("list", n_total)
      full_tasks <- list()
      for (sl in seq_len(n_total)) {
        sp <- slot_specs[[sl]]
        y_rep <- rep_data[[sp$r]]$y_rep
        nr <- length(y_rep)
        oof_j <- rep(NA_real_, nr)
        has_o <- oof_cnts[[sl]] > 0L
        oof_j[has_o] <- oof_sums[[sl]][has_o] / oof_cnts[[sl]][has_o]
        sc <- score_slot_oof(sp$r, sp$j, pairs[[sp$j]], y_rep, oof_j, split_scores[[sl]])
        slot_res[[sl]] <- list(
          slot = sl, r = sp$r, j = sp$j, oof_j = oof_j,
          ins_j = if (isTRUE(oof_only)) NULL else rep(NA_real_, nr), mod_full = NULL,
          w_j = sc$w_j, pw_row = sc$pw_row, glm_cv_status = glm_cv_status[[sl]]
        )
        if (!isTRUE(oof_only) && is.finite(sc$w_j) && sc$w_j > min_weight) {
          full_tasks[[length(full_tasks) + 1L]] <- sp
        }
      }

      # Stage B: parallel full-data model fits for positively weighted slots
      if (length(full_tasks) > 0L) {
        full_worker <- function(sp, algorithm, backend, algo_args, class_balance,
                                num_trees, mtry, min_node_size, sample_fraction, seed,
                                keep_raw_models, try_native_rf = FALSE) {
          ns <- asNamespace("fastesm")
          bank <- ns$.fesm_worker_cache$biv_predictors
          rd <- bank$replicates[[sp$r]]
          pv <- bank$pairs[[sp$j]]
          xp <- rd$x_rep[, pv, drop = FALSE]
          sl_seed <- ns$.fesm_tuple_seed(seed, "biv_full", sp$r, sp$j)
          used_native <- FALSE
          native_reason <- NA_character_
          if (algorithm == "rf" && isTRUE(try_native_rf)) {
            native <- ns$.fesm_native_pair(
              "rf", xp, rd$y_rep, algo_args, class_balance,
              sl_seed, 1L, isTRUE(keep_raw_models), backend, num_trees, mtry,
              min_node_size, sample_fraction, NULL, query = xp, is_cv = FALSE
            )
            if (!is.null(native$model)) {
              used_native <- TRUE
              mod_full <- native$model
              ins_j <- mod_full$direct_probability
            } else {
              native_reason <- native$reason
              mod_full <- ns$.fastesm_fit_rf(
                x_df = xp, y = rd$y_rep, backend = backend,
                class_balance = class_balance, num_trees = num_trees, mtry = mtry,
                min_node_size = min_node_size, sample_fraction = sample_fraction,
                n_threads = 1L, seed = sl_seed
              )
              ins_j <- ns$.fastesm_pred_rf(mod_full, xp, n_threads = 1L)
            }
          } else if (algorithm == "rf") {
            mod_full <- ns$.fastesm_fit_rf(
              x_df = xp, y = rd$y_rep, backend = backend,
              class_balance = class_balance, num_trees = num_trees, mtry = mtry,
              min_node_size = min_node_size, sample_fraction = sample_fraction,
              n_threads = 1L, seed = sl_seed
            )
            ins_j <- ns$.fastesm_pred_rf(mod_full, xp, n_threads = 1L)
          } else {
            mod_full <- ns$.fesm_fit_biv_nonrf(
              algorithm = algorithm, x_df = xp, y = rd$y_rep,
              class_balance = class_balance, seed = sl_seed,
              algo_args = ns$.fesm_fold_algo_args(algo_args, rd),
              keep_raw_model = isTRUE(keep_raw_models)
            )
            ins_j <- ns$.fesm_pred_biv_nonrf(mod_full, xp)
          }
          if (algorithm == "rf" && identical(backend, "ranger") && !isTRUE(keep_raw_models)) {
            vi <- mod_full$variable.importance[pv]
            sampling <- attr(mod_full, ".fesm_sampling")
            mod_full <- bivrfexact::compile_biv_rf(mod_full, positive_class = "1")
            attr(mod_full, ".fesm_sampling") <- sampling
            attr(mod_full, ".fesm_var_imp") <- vi
          }
          list(slot = sp$slot, mod_full = mod_full, ins_j = ins_j,
               used_native = used_native, native_reason = native_reason)
        }
        environment(full_worker) <- baseenv()
        full_res <- parallel::parLapply(
          cl, full_tasks, full_worker,
          algorithm = algorithm, backend = backend, algo_args = algo_args,
          class_balance = class_balance, num_trees = num_trees, mtry = mtry,
          min_node_size = min_node_size, sample_fraction = sample_fraction, seed = seed,
          keep_raw_models = keep_raw_models, try_native_rf = worker_rf_native
        )
        for (fr in full_res) {
          slot_res[[fr$slot]]$mod_full <- fr$mod_full
          slot_res[[fr$slot]]$ins_j    <- fr$ins_j
        }
        if (worker_rf_native && length(full_res) > 0L) {
          full_nat <- vapply(full_res, function(fr) isTRUE(fr$used_native), logical(1))
          worker_used_native <- worker_used_native && all(full_nat)
          if (!all(full_nat)) {
            fb_r <- full_res[[which(!full_nat)[1L]]]$native_reason
            if (!is.na(fb_r) && nzchar(fb_r)) worker_native_reason <- fb_r
          }
        }
      }
    } else {
      # Coarse parallel (replicate, pair) slot workers
      worker_fn <- function(sl_spec, algorithm, backend, algo_args, class_balance,
                            cv_trees, num_trees, mtry, min_node_size, sample_fraction,
                            weighting, min_weight, seed, rep_names, pair_labels, weight_aggregation,
                            oof_only = FALSE, keep_raw_models = FALSE, keep_split_preds = FALSE,
                            try_native_rf = FALSE) {
        ns <- asNamespace("fastesm")
        bank <- ns$.fesm_worker_cache$biv_predictors
        r <- sl_spec$r
        j <- sl_spec$j
        rd <- bank$replicates[[r]]
        pv <- bank$pairs[[j]]
        xp <- rd$x_rep[, pv, drop = FALSE]
        eval_xp <- if (!is.null(rd$eval_rep)) rd$eval_rep[, pv, drop = FALSE] else NULL
        y_rep <- rd$y_rep
        cm <- rd$cm
        st <- rd$st
        nr <- length(y_rep)
        ns_r <- ncol(cm)
        oof_sum <- numeric(nr); oof_cnt <- integer(nr)
        split_scores <- rep(NA_real_, ns_r)
        glm_cv_status <- if (algorithm %in% c("glm", "firth_glm")) rep("not_run", ns_r) else NULL
        sp_te <- if (isTRUE(keep_split_preds)) vector("list", ns_r) else NULL
        sp_tp <- if (isTRUE(keep_split_preds)) vector("list", ns_r) else NULL
        sp_ev <- if (isTRUE(keep_split_preds) && !is.null(eval_xp)) vector("list", ns_r) else NULL
        slot_native <- isTRUE(try_native_rf)
        slot_reason <- NA_character_
        for (s in seq_len(ns_r)) {
          tr <- which(st[, s] == 1L); te <- which(st[, s] == 0L)
          if (length(te) == 0L || sum(y_rep[tr] == 1L) < 1L || sum(y_rep[tr] == 0L) < 1L) next
          sl_seed <- ns$.fesm_tuple_seed(seed, "biv_cv", r, j, s)
          direct <- NULL
          pres <- NULL
          if (algorithm == "rf" && isTRUE(try_native_rf)) {
            query <- xp[te, , drop = FALSE]
            if (isTRUE(keep_split_preds)) {
              pres <- tr[y_rep[tr] == 1L]
              query <- rbind(query, xp[pres, , drop = FALSE])
              if (!is.null(eval_xp)) query <- rbind(query, eval_xp[te, , drop = FALSE])
            }
            q_ok <- all(is.finite(as.matrix(query)))
            native <- ns$.fesm_native_pair(
              "rf", xp[tr, , drop = FALSE], y_rep[tr], algo_args, class_balance,
              sl_seed, 1L, FALSE, backend, cv_trees, mtry, min_node_size,
              sample_fraction, NULL, query = if (q_ok) query else NULL, is_cv = q_ok
            )
            if (!is.null(native$model)) {
              mod_cv <- native$model
              if (q_ok) direct <- mod_cv$direct_probability
            } else {
              slot_native <- FALSE
              if (is.na(slot_reason)) slot_reason <- native$reason
              mod_cv <- ns$.fastesm_fit_rf(
                x_df = xp[tr, , drop = FALSE], y = y_rep[tr],
                backend = backend, class_balance = class_balance,
                num_trees = cv_trees, mtry = mtry, min_node_size = min_node_size,
                sample_fraction = sample_fraction, n_threads = 1L, seed = sl_seed,
                oob_error = FALSE, compute_importance = FALSE
              )
            }
          } else if (algorithm == "rf") {
            mod_cv <- ns$.fastesm_fit_rf(
              x_df = xp[tr, , drop = FALSE], y = y_rep[tr],
              backend = backend, class_balance = class_balance,
              num_trees = cv_trees, mtry = mtry, min_node_size = min_node_size,
              sample_fraction = sample_fraction, n_threads = 1L, seed = sl_seed,
              oob_error = FALSE, compute_importance = FALSE
            )
          } else {
            mod_cv <- ns$.fesm_fit_biv_nonrf(
              algorithm = algorithm, x_df = xp[tr, , drop = FALSE], y = y_rep[tr],
              class_balance = class_balance, seed = sl_seed,
              algo_args = ns$.fesm_fold_algo_args(algo_args, rd, tr),
              keep_raw_model = FALSE, gam_basis = rd$gam_bases[[s]][pv]
            )
          }
          if (algorithm %in% c("glm", "firth_glm")) glm_cv_status[s] <- mod_cv$stop_status
          if (!is.null(direct)) {
            pr_te <- direct[seq_along(te)]
            if (isTRUE(keep_split_preds)) {
              sp_te[[s]] <- pr_te
              sp_tp[[s]] <- direct[length(te) + seq_along(pres)]
              if (!is.null(sp_ev)) sp_ev[[s]] <- direct[length(te) + length(pres) + seq_along(te)]
            }
          } else {
            pred_fn <- if (algorithm == "rf") {
              function(nd) ns$.fastesm_pred_rf(mod_cv, nd, n_threads = 1L)
            } else {
              function(nd) ns$.fesm_pred_biv_nonrf(mod_cv, nd)
            }
            pr_te <- pred_fn(xp[te, , drop = FALSE])
            if (isTRUE(keep_split_preds)) {
              sp_te[[s]] <- pr_te
              sp_tp[[s]] <- pred_fn(xp[tr[y_rep[tr] == 1L], , drop = FALSE])
              if (!is.null(sp_ev)) sp_ev[[s]] <- pred_fn(eval_xp[te, , drop = FALSE])
            }
          }
          fin_te <- is.finite(pr_te)
          if (any(fin_te)) {
            oof_sum[te[fin_te]] <- oof_sum[te[fin_te]] + pr_te[fin_te]
            oof_cnt[te[fin_te]] <- oof_cnt[te[fin_te]] + 1L
          }
          if (weight_aggregation == "mean_fold") {
            split_scores[s] <- ns$.fesm_fold_metric(y_rep[te], pr_te, weighting)
          }
        }
        oof_j <- rep(NA_real_, nr)
        has_o <- oof_cnt > 0L
        oof_j[has_o] <- oof_sum[has_o] / oof_cnt[has_o]
        auc_j <- ns$.fastesm_auc(y_rep, oof_j)
        sd_j  <- if (is.finite(auc_j)) max(2 * auc_j - 1, 0) else 0
        mt_j  <- ns$.fastesm_max_tss(y_rep, oof_j)
        tss_j <- mt_j$max_tss; thr_j <- mt_j$thr
        w_j <- switch(weighting,
          somers_d = sd_j,
          max_tss  = if (is.finite(tss_j)) max(tss_j, 0) else 0,
          cbi      = {
            cv <- ns$.fastesm_cbi(oof_j[y_rep == 1L], oof_j[y_rep == 0L])$cbi
            if (is.finite(cv)) max(cv, 0) else 0
          },
          equal    = 1.0
        )
        if (weight_aggregation == "mean_fold") {
          w_j <- ns$.fesm_mean_fold_weight(split_scores, weighting)
        }
        mod_full <- NULL; ins_j <- if (isTRUE(oof_only)) NULL else rep(NA_real_, nr)
        if (!isTRUE(oof_only) && is.finite(w_j) && w_j > min_weight) {
          sl_seed <- ns$.fesm_tuple_seed(seed, "biv_full", r, j)
          if (algorithm == "rf" && isTRUE(try_native_rf)) {
            native <- ns$.fesm_native_pair(
              "rf", xp, y_rep, algo_args, class_balance,
              sl_seed, 1L, isTRUE(keep_raw_models), backend, num_trees, mtry,
              min_node_size, sample_fraction, NULL, query = xp, is_cv = FALSE
            )
            if (!is.null(native$model)) {
              mod_full <- native$model
              ins_j <- mod_full$direct_probability
            } else {
              slot_native <- FALSE
              if (is.na(slot_reason)) slot_reason <- native$reason
              mod_full <- ns$.fastesm_fit_rf(
                x_df = xp, y = y_rep, backend = backend,
                class_balance = class_balance, num_trees = num_trees, mtry = mtry,
                min_node_size = min_node_size, sample_fraction = sample_fraction,
                n_threads = 1L, seed = sl_seed
              )
              ins_j <- ns$.fastesm_pred_rf(mod_full, xp, n_threads = 1L)
            }
          } else if (algorithm == "rf") {
            mod_full <- ns$.fastesm_fit_rf(
              x_df = xp, y = y_rep, backend = backend,
              class_balance = class_balance, num_trees = num_trees, mtry = mtry,
              min_node_size = min_node_size, sample_fraction = sample_fraction,
              n_threads = 1L, seed = sl_seed
            )
            ins_j <- ns$.fastesm_pred_rf(mod_full, xp, n_threads = 1L)
          } else {
            mod_full <- ns$.fesm_fit_biv_nonrf(
              algorithm = algorithm, x_df = xp, y = y_rep,
              class_balance = class_balance, seed = sl_seed,
              algo_args = ns$.fesm_fold_algo_args(algo_args, rd),
              keep_raw_model = isTRUE(keep_raw_models)
            )
            ins_j <- ns$.fesm_pred_biv_nonrf(mod_full, xp)
          }
          if (algorithm == "rf" && identical(backend, "ranger") && !isTRUE(keep_raw_models)) {
            vi <- mod_full$variable.importance[pv]
            sampling <- attr(mod_full, ".fesm_sampling")
            mod_full <- bivrfexact::compile_biv_rf(mod_full, positive_class = "1")
            attr(mod_full, ".fesm_sampling") <- sampling
            attr(mod_full, ".fesm_var_imp") <- vi
          }
        }
        list(
          slot = sl_spec$slot, r = r, j = j, oof_j = oof_j, ins_j = ins_j,
          mod_full = mod_full, w_j = w_j, glm_cv_status = glm_cv_status,
          sp_te = sp_te, sp_tp = sp_tp, sp_ev = sp_ev,
          used_native = slot_native, native_reason = slot_reason,
          pw_row = data.frame(
            replicate = rep_names[r], pair_id = j, var1 = pv[1L], var2 = pv[2L],
            pair = pair_labels[j], auc_oof = auc_j, somers_d = sd_j, max_tss = tss_j,
            thr_msss = if (is.finite(thr_j)) thr_j else 0.5, weight = w_j,
            retained = is.finite(w_j) && w_j > min_weight, stringsAsFactors = FALSE
          )
        )
      }
      environment(worker_fn) <- baseenv()
      slot_res <- parallel::parLapply(
        cl, slot_specs, worker_fn,
        algorithm = algorithm, backend = backend, algo_args = algo_args,
        class_balance = class_balance, cv_trees = cv_trees, num_trees = num_trees,
        mtry = mtry, min_node_size = min_node_size, sample_fraction = sample_fraction,
        weighting = weighting, min_weight = min_weight, seed = seed,
        rep_names = rep_names, pair_labels = pair_labels,
        weight_aggregation = weight_aggregation,
        oof_only = oof_only, keep_raw_models = keep_raw_models,
        keep_split_preds = keep_split_preds, try_native_rf = worker_rf_native
      )
      if (worker_rf_native && length(slot_res) > 0L) {
        sl_nat <- vapply(slot_res, function(sr) isTRUE(sr$used_native), logical(1))
        worker_used_native <- all(sl_nat)
        if (!worker_used_native) {
          fb_r <- slot_res[[which(!sl_nat)[1L]]]$native_reason
          if (!is.na(fb_r) && nzchar(fb_r)) worker_native_reason <- fb_r
        }
      }
      if (keep_split_preds) {
        for (sr in slot_res) {
          sc_r <- split_cache_by_rep[[sr$r]]
          for (s in seq_along(sr$sp_te)) {
            if (is.null(sr$sp_te[[s]])) next
            if (is.null(sc_r$te_preds[[s]])) {
              sc_r$te_preds[[s]] <- matrix(NA_real_, nrow = length(sr$sp_te[[s]]), ncol = n_pairs)
              sc_r$tr_pres_preds[[s]] <- matrix(NA_real_, nrow = length(sr$sp_tp[[s]]), ncol = n_pairs)
              if (!is.null(sc_r$eval_te_preds)) {
                sc_r$eval_te_preds[[s]] <- matrix(NA_real_, nrow = length(sr$sp_ev[[s]]), ncol = n_pairs)
              }
            }
            sc_r$te_preds[[s]][, sr$j] <- sr$sp_te[[s]]
            sc_r$tr_pres_preds[[s]][, sr$j] <- sr$sp_tp[[s]]
            if (!is.null(sc_r$eval_te_preds)) sc_r$eval_te_preds[[s]][, sr$j] <- sr$sp_ev[[s]]
          }
          split_cache_by_rep[[sr$r]] <- sc_r
        }
      }
    }
  } else if (use_cpp_batch_cv) {
    # Fast compiled C++17 batch CV for all-numeric GLM and SRE (0.0 ULP exact)
    v1_idx0 <- vapply(pairs, function(p) match(p[1L], vars) - 1L, integer(1))
    v2_idx0 <- vapply(pairs, function(p) match(p[2L], vars) - 1L, integer(1))
    cb_code <- if (identical(class_balance, "none")) 1L else 0L
    if (algorithm == "glm") {
      poly_use  <- if (is.null(algo_args$poly)) 2L else as.integer(algo_args$poly)
      if (!(poly_use %in% c(1L, 2L))) stop("GLM `poly` must be 1 or 2.", call. = FALSE)
      inter_use <- if (is.null(algo_args$inter)) TRUE else isTRUE(algo_args$inter)
    } else {
      quant_use <- if (is.null(algo_args$quant)) 0.025 else as.numeric(algo_args$quant)
      if (!is.finite(quant_use) || quant_use < 0 || quant_use >= 0.5) {
        stop("SRE `quant` must be in [0, 0.5).", call. = FALSE)
      }
    }

    slot_res <- vector("list", n_total)
    for (r in seq_len(n_rep)) {
      rd <- rep_data[[r]]
      nr <- rd$nr
      ns_r <- ncol(rd$cm)
      X_rep <- as.matrix(rd$x_rep)
      storage.mode(X_rep) <- "double"
      y_num <- as.numeric(rd$y_rep)
      st_int <- rd$st
      storage.mode(st_int) <- "integer"
      eval_X_rep <- if (keep_split_preds && !is.null(rd$eval_rep)) {
        em <- as.matrix(rd$eval_rep)
        storage.mode(em) <- "double"
        em
      } else NULL

      cv_batch <- if (algorithm == "glm") {
        fit_cv_biv_glm_cpp(
          X = X_rep, y = y_num, state_mat = st_int,
          v1_idx0 = v1_idx0, v2_idx0 = v2_idx0,
          class_balance_code = cb_code, poly = poly_use, inter = inter_use,
          max_iter = 50L, tol = 1e-12, ridge = ridge_glm,
          return_split_te = (weight_aggregation == "mean_fold"),
          keep_split_preds = keep_split_preds, eval_X = eval_X_rep,
          n_threads = n_threads
        )
      } else {
        fit_cv_biv_sre_cpp(
          X = X_rep, y = y_num, state_mat = st_int,
          v1_idx0 = v1_idx0, v2_idx0 = v2_idx0,
          quant = quant_use,
          return_split_te = (weight_aggregation == "mean_fold"),
          keep_split_preds = keep_split_preds, eval_X = eval_X_rep,
          n_threads = n_threads
        )
      }

      if (keep_split_preds) {
        split_cache_by_rep[[r]] <- list(
          te_preds      = cv_batch$split_te_preds,
          tr_pres_preds = cv_batch$split_tr_pres_preds,
          eval_te_preds = if (!is.null(eval_X_rep)) cv_batch$split_eval_te_preds else NULL
        )
      }

      te_y_list <- if (weight_aggregation == "mean_fold") {
        lapply(seq_len(ns_r), function(s) rd$y_rep[st_int[, s] == 0L])
      } else NULL

      pos_js <- integer(0)
      for (j in seq_len(n_pairs)) {
        sl <- (r - 1L) * n_pairs + j
        oof_j <- as.numeric(cv_batch$oof_mat[, j])
        split_scores <- rep(NA_real_, ns_r)
        if (weight_aggregation == "mean_fold") {
          for (s in seq_len(ns_r)) {
            m_te <- cv_batch$split_te_preds[[s]]
            if (!is.null(m_te)) {
              split_scores[s] <- .fesm_fold_metric(te_y_list[[s]], as.numeric(m_te[, j]), weighting)
            }
          }
        }
        sc <- score_slot_oof(r, j, pairs[[j]], rd$y_rep, oof_j, split_scores)
        slot_res[[sl]] <- list(
          slot = sl, r = r, j = j, oof_j = oof_j,
          ins_j = if (isTRUE(oof_only)) NULL else rep(NA_real_, nr),
          mod_full = NULL, w_j = sc$w_j, pw_row = sc$pw_row,
          glm_cv_status = if (algorithm == "glm") cv_batch$stop_status[, j] else NULL
        )
        if (!isTRUE(oof_only) && is.finite(sc$w_j) && sc$w_j > min_weight) {
          pos_js <- c(pos_js, j)
        }
      }

      if (!isTRUE(oof_only) && length(pos_js) > 0L) {
        n1_f <- sum(rd$y_rep == 1L)
        n0_f <- sum(rd$y_rep == 0L)
        if (n1_f < 1L || (algorithm != "sre" && n0_f < 1L)) {
          stop("Cannot fit bivariate model: training data lacks presences or pseudo-absences.", call. = FALSE)
        }
        vm_rep <- lapply(seq_along(vars), function(vi) matrix(X_rep[, vi], nrow = nr, ncol = 1L))
        if (algorithm == "glm") {
          w_full <- .fesm_case_weights(rd$y_rep, class_balance)
          beta_mat <- fit_biv_glm_batch_cpp(
            X = X_rep, y = y_num, w_case = w_full,
            v1_idx0 = v1_idx0[pos_js], v2_idx0 = v2_idx0[pos_js],
            poly = poly_use, inter = inter_use, max_iter = 50L, tol = 1e-12,
            ridge = ridge_glm, n_threads = n_threads
          )
          ins_mat <- predict_biv_glm_esm_cpp(
            vm_rep, beta_mat, v1_idx0[pos_js], v2_idx0[pos_js],
            rep(1.0, length(pos_js)), numeric(0),
            poly = poly_use, inter = inter_use,
            agg_mode = 0L, return_sd = FALSE, return_pair_mat = TRUE,
            n_threads = n_threads
          )$pair_mat
          for (idx_p in seq_along(pos_js)) {
            j <- pos_js[idx_p]
            sl <- (r - 1L) * n_pairs + j
            slot_res[[sl]]$mod_full <- structure(list(
              algorithm = "glm", vars = pairs[[j]], engine_used = "cpp_exact",
              compiled = list(beta = as.numeric(beta_mat[idx_p, ]), poly = poly_use, inter = inter_use),
              raw_model = NULL, stop_status = attr(beta_mat, "stop_status")[[idx_p]]
            ), class = "fesm_biv_model")
            slot_res[[sl]]$ins_j <- as.numeric(ins_mat[, idx_p])
          }
        } else {
          occ_idx <- which(rd$y_rep == 1L)
          q_lo <- numeric(length(vars)); q_hi <- numeric(length(vars))
          for (vi in seq_along(vars)) {
            qv <- as.numeric(stats::quantile(X_rep[occ_idx, vi], probs = c(quant_use, 1.0 - quant_use), na.rm = TRUE))
            q_lo[vi] <- qv[1L]; q_hi[vi] <- qv[2L]
          }
          b_mat <- cbind(q_lo[v1_idx0[pos_js] + 1L], q_hi[v1_idx0[pos_js] + 1L],
                         q_lo[v2_idx0[pos_js] + 1L], q_hi[v2_idx0[pos_js] + 1L])
          ins_mat <- predict_biv_sre_esm_cpp(
            vm_rep, b_mat, v1_idx0[pos_js], v2_idx0[pos_js],
            rep(1.0, length(pos_js)), numeric(0),
            agg_mode = 0L, return_sd = FALSE, return_pair_mat = TRUE,
            n_threads = n_threads
          )$pair_mat
          for (idx_p in seq_along(pos_js)) {
            j <- pos_js[idx_p]
            sl <- (r - 1L) * n_pairs + j
            slot_res[[sl]]$mod_full <- structure(list(
              algorithm = "sre", vars = pairs[[j]], engine_used = "cpp_exact",
              compiled = list(bounds = as.numeric(b_mat[idx_p, ]), quant = quant_use),
              raw_model = NULL
            ), class = "fesm_biv_model")
            slot_res[[sl]]$ins_j <- as.numeric(ins_mat[, idx_p])
          }
        }
      }
    }
  } else {
    run_slot <- function(sl_spec) {
      r <- sl_spec$r
      j <- sl_spec$j
      rd <- rep_data[[r]]
      pv <- pairs[[j]]
      xp <- rd$x_rep[, pv, drop = FALSE]
      eval_xp <- if (!is.null(rd$eval_rep)) rd$eval_rep[, pv, drop = FALSE] else NULL
      y_rep <- rd$y_rep
      cm <- rd$cm
      st <- rd$st
      nr <- length(y_rep)
      ns_r <- ncol(cm)
      oof_sum <- numeric(nr); oof_cnt <- integer(nr)
      split_scores <- rep(NA_real_, ns_r)
      glm_cv_status <- if (algorithm %in% c("glm", "firth_glm")) rep("not_run", ns_r) else NULL
      sp_te <- if (keep_split_preds) vector("list", ns_r) else NULL
      sp_tp <- if (keep_split_preds) vector("list", ns_r) else NULL
      sp_ev <- if (keep_split_preds && !is.null(eval_xp)) vector("list", ns_r) else NULL
      for (s in seq_len(ns_r)) {
        tr <- which(st[, s] == 1L); te <- which(st[, s] == 0L)
        if (length(te) == 0L || sum(y_rep[tr] == 1L) < 1L || sum(y_rep[tr] == 0L) < 1L) next
        query <- NULL
        if (algorithm == "rf" && try_native) {
          query <- xp[te, , drop = FALSE]
          if (keep_split_preds) {
            pres <- tr[y_rep[tr] == 1L]
            query <- rbind(query, xp[pres, , drop = FALSE])
            if (!is.null(eval_xp)) query <- rbind(query, eval_xp[te, , drop = FALSE])
          }
        }
        mod_cv <- fit_biv_model(xp[tr, , drop = FALSE], y_rep[tr], cv_trees, n_threads,
                                .fesm_tuple_seed(seed, "biv_cv", r, j, s), is_cv = TRUE,
                                gam_basis = rd$gam_bases[[s]][pv],
                                fitting_args = .fesm_fold_algo_args(algo_args, rd, tr),
                                rows_fit = rd$rows[tr], replicate_id = r, pair_id = j, fold_id = s,
                                rf_query = query)
        if (algorithm %in% c("glm", "firth_glm")) glm_cv_status[s] <- mod_cv$stop_status
        direct <- if (!is.null(query)) mod_cv$direct_probability
        if (!is.null(direct)) {
          pr_te <- direct[seq_along(te)]
          if (keep_split_preds) {
            sp_te[[s]] <- pr_te
            sp_tp[[s]] <- direct[length(te) + seq_along(pres)]
            if (!is.null(sp_ev)) sp_ev[[s]] <- direct[length(te) + length(pres) + seq_along(te)]
          }
        } else {
          pr_te <- pred_biv_model(mod_cv, xp[te, , drop = FALSE], n_threads)
          if (keep_split_preds) {
            sp_te[[s]] <- pr_te
            sp_tp[[s]] <- pred_biv_model(mod_cv, xp[tr[y_rep[tr] == 1L], , drop = FALSE], n_threads)
            if (!is.null(sp_ev)) sp_ev[[s]] <- pred_biv_model(mod_cv, eval_xp[te, , drop = FALSE], n_threads)
          }
        }
        fin_te <- is.finite(pr_te)
        if (any(fin_te)) {
          oof_sum[te[fin_te]] <- oof_sum[te[fin_te]] + pr_te[fin_te]
          oof_cnt[te[fin_te]] <- oof_cnt[te[fin_te]] + 1L
        }
        if (weight_aggregation == "mean_fold") {
          split_scores[s] <- .fesm_fold_metric(y_rep[te], pr_te, weighting)
        }
      }
      oof_j <- rep(NA_real_, nr)
      has_o <- oof_cnt > 0L
      oof_j[has_o] <- oof_sum[has_o] / oof_cnt[has_o]
      sc <- score_slot_oof(r, j, pv, y_rep, oof_j, split_scores)
      mod_full <- NULL; ins_j <- if (isTRUE(oof_only)) NULL else rep(NA_real_, nr)
      if (!isTRUE(oof_only) && is.finite(sc$w_j) && sc$w_j > min_weight) {
        mod_full <- fit_biv_model(xp, y_rep, num_trees, n_threads,
                                  .fesm_tuple_seed(seed, "biv_full", r, j), is_cv = FALSE,
                                  fitting_args = .fesm_fold_algo_args(algo_args, rd),
                                  rows_fit = rd$rows, replicate_id = r, pair_id = j)
        ins_j <- if (inherits(mod_full, "bivrf_native")) {
          mod_full$direct_probability
        } else pred_biv_model(mod_full, xp, n_threads)
      }
      list(
        slot = sl_spec$slot, r = r, j = j, oof_j = oof_j, ins_j = ins_j,
        mod_full = mod_full, w_j = sc$w_j, pw_row = sc$pw_row, glm_cv_status = glm_cv_status,
        sp_te = sp_te, sp_tp = sp_tp, sp_ev = sp_ev
      )
    }
    slot_res <- if (gam_plan) NULL else lapply(slot_specs, run_slot)
  }

  # Only the deterministic fit assembly is deferred. Sampling and fold validation
  # have already completed in the caller's original RNG context.
  finish_fit <- function(results = NULL, actual_threads = 1L, draws = 1L, versions = NULL) {
    if (grid) {
      batch <- .fesm_firth_slots(results, rep_data, slot_specs, pairs, score_slot_oof,
        weight_aggregation, weighting, keep_split_preds, oof_only, min_weight,
        controls, class_balance, seed, actual_threads)
      slot_res <- batch$slots
      training_tasks <- list(batch$tasks)
    }
    if (keep_split_preds && !use_workers && !use_cpp_batch_cv) {
      for (sr in slot_res) {
        sc_r <- split_cache_by_rep[[sr$r]]
        for (s in seq_along(sr$sp_te)) {
          if (is.null(sr$sp_te[[s]])) next
          if (is.null(sc_r$te_preds[[s]])) {
            sc_r$te_preds[[s]] <- matrix(NA_real_, nrow = length(sr$sp_te[[s]]), ncol = n_pairs)
            sc_r$tr_pres_preds[[s]] <- matrix(NA_real_, nrow = length(sr$sp_tp[[s]]), ncol = n_pairs)
            if (!is.null(sc_r$eval_te_preds)) {
              sc_r$eval_te_preds[[s]] <- matrix(NA_real_, nrow = length(sr$sp_ev[[s]]), ncol = n_pairs)
            }
          }
          sc_r$te_preds[[s]][, sr$j] <- sr$sp_te[[s]]
          sc_r$tr_pres_preds[[s]][, sr$j] <- sr$sp_tp[[s]]
          if (!is.null(sc_r$eval_te_preds)) sc_r$eval_te_preds[[s]][, sr$j] <- sr$sp_ev[[s]]
        }
        split_cache_by_rep[[sr$r]] <- sc_r
      }
    }
    for (r in seq_len(n_rep)) {
      nr <- rep_data[[r]]$nr
      oof_by_rep[[r]] <- list(
        row_idx = rep_data[[r]]$rows,
        oof_mat = matrix(NA_real_, nrow = nr, ncol = n_pairs, dimnames = list(NULL, pair_labels))
      )
      if (!isTRUE(oof_only)) {
        insample_by_rep[[r]] <- matrix(NA_real_, nrow = nr, ncol = n_pairs, dimnames = list(NULL, pair_labels))
      }
    }

    for (sr in slot_res) {
      sl <- sr$slot; r <- sr$r; j <- sr$j
      oof_by_rep[[r]]$oof_mat[, j] <- sr$oof_j
      if (!isTRUE(oof_only)) {
        insample_by_rep[[r]][, j]  <- sr$ins_j
      }
      if (!is.null(sr$mod_full)) {
        full_models[[sl]]          <- sr$mod_full
      }
      full_weights[sl]             <- sr$w_j
      full_rep_id[sl]              <- r
      full_pair_id[sl]             <- j
      pw_rows[[sl]]                <- sr$pw_row
    }

    pw_df <- if (compact_oof) {
      .fesm_firth_oof_table(pw_rows, full_rep_id, full_pair_id, rep_names,
                            pairs, pair_labels, full_weights, min_weight)
    } else {
      do.call(rbind, pw_rows)
    }
    eligible <- rep(TRUE, n_total)
    if (algorithm == "firth_glm") {
      firth_eligible <- vapply(slot_res, function(slot) {
        any(is.finite(slot$oof_j)) && !identical(slot$mod_full$stop_status, "rank_deficient")
      }, logical(1L))
      if (!any(firth_eligible)) stop("No Firth pair has usable out-of-fold predictions.", call. = FALSE)
      eligible <- firth_eligible
    } else if (isTRUE(.batch_fit)) {
      eligible <- .batch_eligible(slot_res)
    }
    if (any(!eligible)) {
      full_weights[!eligible] <- 0
      pw_df$weight[!eligible] <- 0
      pw_df$retained[!eligible] <- FALSE
    }
    fallback_equal <- FALSE
    kept_slots <- which(eligible & is.finite(full_weights) & full_weights > min_weight)
    n_models_above_min_weight <- length(kept_slots)

    if (length(kept_slots) == 0L) {
      if (zero_weight_policy == "error") {
        stop(sprintf("No bivariate %s models exceeded `min_weight`.", toupper(algorithm)), call. = FALSE)
      }
      warning("All bivariate models had weight <= min_weight; falling back to equal weights (1.0).",
              call. = FALSE)
      fallback_equal <- TRUE
      kept_slots <- which(eligible)
      full_weights[kept_slots] <- 1.0
      pw_df$weight[kept_slots] <- 1.0
      pw_df$retained[kept_slots] <- TRUE
      if (!isTRUE(oof_only) && grid) {
        slot_res <- .fesm_firth_refit(slot_res, kept_slots, rep_data, pairs, controls, class_balance, n_threads)
        fallback_tasks <- .fesm_firth_tasks(slot_res[kept_slots], rep_data, seed, actual_threads, full_only = TRUE)
        training_tasks <- c(training_tasks, list(fallback_tasks))
        for (sl in kept_slots) {
          full_models[[sl]] <- slot_res[[sl]]$mod_full
          insample_by_rep[[full_rep_id[sl]]][, full_pair_id[sl]] <- slot_res[[sl]]$ins_j
        }
      } else if (!isTRUE(oof_only)) {
        for (sl in kept_slots) {
          r <- full_rep_id[sl]
          j <- full_pair_id[sl]
          rows <- oof_by_rep[[r]]$row_idx
          xp <- env_all[rows, pairs[[j]], drop = FALSE]
          mod_full <- fit_biv_model(xp, y_all[rows], num_trees, n_threads,
                                    .fesm_tuple_seed(seed, "biv_full", r, j), is_cv = FALSE,
                                    fitting_args = .fesm_fold_algo_args(algo_args, rep_data[[r]]),
                                    rows_fit = rows, replicate_id = r, pair_id = j)
          full_models[[sl]] <- mod_full
          insample_by_rep[[r]][, j] <- if (inherits(mod_full, "bivrf_native")) {
            mod_full$direct_probability
          } else pred_biv_model(mod_full, xp, n_threads)
        }
      }
    }

    if (algorithm == "firth_glm" && !isTRUE(oof_only)) {
      rejected <- vapply(full_models[kept_slots], function(model) {
        identical(model$stop_status, "rank_deficient")
      }, logical(1L))
      if (any(rejected)) {
        full_weights[kept_slots[rejected]] <- 0
        pw_df$weight[kept_slots[rejected]] <- 0
        pw_df$retained[kept_slots[rejected]] <- FALSE
        kept_slots <- kept_slots[!rejected]
        if (!length(kept_slots)) stop("Firth linear main effects are rank deficient for every pair.", call. = FALSE)
      }
    }

    # Compute deduplicated pooled OOF & in-sample ensemble vectors across PA replicates (C++ 0.0 ULP)
    oof_wsum <- numeric(n_obs)
    oof_wtot <- numeric(n_obs)
    ins_wsum <- if (isTRUE(oof_only)) NULL else numeric(n_obs)
    ins_wtot <- if (isTRUE(oof_only)) NULL else numeric(n_obs)

    for (r in seq_len(n_rep)) {
      rows <- oof_by_rep[[r]]$row_idx
      om   <- oof_by_rep[[r]]$oof_mat
      sl_r <- which(full_rep_id == r & seq_len(n_total) %in% kept_slots)
      if (length(sl_r) == 0L) next
      j_r  <- full_pair_id[sl_r]
      w_r  <- full_weights[sl_r]
      W_r  <- sum(w_r)
      has_dup_rows <- anyDuplicated(rows) > 0L

      pred_o_vec <- weighted_row_mean_na_cpp(om[, j_r, drop = FALSE], w_r)
      ok_o <- !is.na(pred_o_vec)
      if (any(ok_o)) {
        if (!has_dup_rows) {
          u_ok <- rows[ok_o]
          oof_wsum[u_ok] <- oof_wsum[u_ok] + pred_o_vec[ok_o] * W_r
          oof_wtot[u_ok] <- oof_wtot[u_ok] + W_r
        } else {
          for (i in which(ok_o)) {
            u <- rows[i]
            oof_wsum[u] <- oof_wsum[u] + pred_o_vec[i] * W_r
            oof_wtot[u] <- oof_wtot[u] + W_r
          }
        }
      }
      if (!isTRUE(oof_only)) {
        im <- insample_by_rep[[r]]
        pred_i_vec <- weighted_row_mean_na_cpp(im[, j_r, drop = FALSE], w_r)
        ok_i <- !is.na(pred_i_vec)
        if (any(ok_i)) {
          if (!has_dup_rows) {
            u_ok <- rows[ok_i]
            ins_wsum[u_ok] <- ins_wsum[u_ok] + pred_i_vec[ok_i] * W_r
            ins_wtot[u_ok] <- ins_wtot[u_ok] + W_r
          } else {
            for (i in which(ok_i)) {
              u <- rows[i]
              ins_wsum[u] <- ins_wsum[u] + pred_i_vec[i] * W_r
              ins_wtot[u] <- ins_wtot[u] + W_r
            }
          }
        }
      }
    }

    oof_ens <- ifelse(oof_wtot > 0, oof_wsum / oof_wtot, NA_real_)
    insample_ens <- if (isTRUE(oof_only)) rep(NA_real_, n_obs) else ifelse(ins_wtot > 0, ins_wsum / ins_wtot, NA_real_)

    # Variable importance shares across retained bivariate models
    vi_imp   <- stats::setNames(numeric(length(vars)), vars)
    vi_wsum  <- stats::setNames(numeric(length(vars)), vars)
    vi_npair <- stats::setNames(integer(length(vars)), vars)
    has_model_imp <- FALSE
    for (sl in kept_slots) {
      mod <- full_models[[sl]]
      w   <- full_weights[sl]
      pv  <- pairs[[full_pair_id[sl]]]
      vi_wsum[pv]  <- vi_wsum[pv] + w
      vi_npair[pv] <- vi_npair[pv] + 1L

      if (!isTRUE(oof_only)) {
        raw_imp <- if (!is.null(attr(mod, ".fesm_var_imp"))) {
          has_model_imp <- TRUE
          attr(mod, ".fesm_var_imp")[pv]
        } else if (inherits(mod, c("ranger", "bivrf_native"))) {
          has_model_imp <- TRUE
          mod$variable.importance[pv]
        } else if (inherits(mod, "randomForest") && !is.null(mod$importance)) {
          has_model_imp <- TRUE
          col_g <- if ("MeanDecreaseGini" %in% colnames(mod$importance)) "MeanDecreaseGini" else ncol(mod$importance)
          mod$importance[pv, col_g]
        } else {
          c(1, 1)
        }
        raw_imp[!is.finite(raw_imp) | raw_imp < 0] <- 0
        s_imp <- sum(raw_imp)
        share <- if (s_imp > 0) raw_imp / s_imp else c(0.5, 0.5)
        vi_imp[pv] <- vi_imp[pv] + w * share
      }
    }
    tot_imp <- sum(vi_imp)
    tot_ws  <- sum(vi_wsum)
    imp_pct_out <- if (isTRUE(oof_only)) {
      rep(NA_real_, length(vars))
    } else if (tot_imp > 0) {
      100 * as.numeric(vi_imp) / tot_imp
    } else {
      rep(0, length(vars))
    }
    var_contrib <- data.frame(
      variable           = vars,
      importance_pct     = imp_pct_out,
      weight_share_pct   = if (tot_ws > 0)  100 * as.numeric(vi_wsum) / tot_ws else rep(0, length(vars)),
      n_retained_models  = as.integer(vi_npair),
      stringsAsFactors   = FALSE
    )
    ord_vc <- if (isTRUE(oof_only)) {
      order(var_contrib$weight_share_pct, decreasing = TRUE)
    } else {
      order(var_contrib$importance_pct, decreasing = TRUE)
    }
    var_contrib <- var_contrib[ord_vc, , drop = FALSE]
    rownames(var_contrib) <- NULL
    if (isTRUE(oof_only)) attr(var_contrib, "oof_only") <- TRUE

    # Compile all retained (pair, replicate) full models into ONE unified bundle!
    kept_models_list <- full_models[kept_slots]
    kept_w_vec <- full_weights[kept_slots]

    if (isTRUE(oof_only)) {
      bundle      <- NULL
      engine_vec  <- rep("oof_only_uncompiled", length(kept_slots))
      n_cpp_exact <- 0L
      n_native_fb <- 0L
    } else if (algorithm == "rf") {
      kept_models_clean <- lapply(kept_models_list, function(m) {
        if (!is.null(attr(m, ".fesm_var_imp"))) attr(m, ".fesm_var_imp") <- NULL
        m
      })
      all_precompiled <- all(vapply(kept_models_clean, inherits, logical(1), "biv_rf_compiled"))
      bundle <- bivrfexact::as_biv_esm_bundle(
        models         = kept_models_clean,
        weights        = kept_w_vec,
        vars           = vars,
        positive_class = "1",
        compile        = !all_precompiled
      )
      bundle$prediction_scale <- prediction_scale
      engine_vec <- rep("bivrfexact_exact", length(kept_slots))
      n_cpp_exact <- length(kept_slots)
      n_native_fb <- 0L
    } else {
      bundle <- .fesm_compile_biv_bundle(
        models        = kept_models_list,
        weights       = kept_w_vec,
        vars          = vars,
        algorithm     = algorithm,
        factor_levels = factor_levels
      )
      bundle$prediction_scale <- prediction_scale
      engine_vec  <- bundle$engine_used
      n_cpp_exact <- bundle$n_cpp_exact
      n_native_fb <- bundle$n_native_fb
    }
    pw_df$engine_used <- NA_character_
    pw_df$engine_used[kept_slots] <- engine_vec

    # Calibration reference for Shape novelty (deduplicated union of baseline presences + PAs)
    active_vars <- unique(unlist(pairs[unique(full_pair_id[kept_slots])], use.names = FALSE))
    cand_shape <- if (shape_vars == "active") active_vars else vars
    is_num_cand <- vapply(env_all[cand_shape], is.numeric, logical(1))
    shape_num_vars <- cand_shape[is_num_cand]
    shape_excl_cat <- cand_shape[!is_num_cand]

    cal_env <- if (length(shape_num_vars) > 0L) {
      as.matrix(env_all[, shape_num_vars, drop = FALSE])
    } else {
      matrix(numeric(0), nrow = n_obs, ncol = 0L)
    }
    cal_env_full <- env_all[, cand_shape, drop = FALSE]

    all_num_vars <- vars[vapply(env_all[vars], is.numeric, logical(1))]
    cal_ranges <- if (length(all_num_vars) > 0L) {
      data.frame(
        variable = all_num_vars,
        min      = vapply(all_num_vars, function(v) min(env_all[[v]], na.rm = TRUE), numeric(1)),
        max      = vapply(all_num_vars, function(v) max(env_all[[v]], na.rm = TRUE), numeric(1)),
        mean     = vapply(all_num_vars, function(v) mean(env_all[[v]], na.rm = TRUE), numeric(1)),
        sd       = vapply(all_num_vars, function(v) stats::sd(env_all[[v]], na.rm = TRUE), numeric(1)),
        stringsAsFactors = FALSE, row.names = NULL
      )
    } else {
      data.frame(variable = character(0), min = numeric(0), max = numeric(0),
                 mean = numeric(0), sd = numeric(0), stringsAsFactors = FALSE)
    }

    cb_eff <- if (algorithm == "rf") {
      class_balance
    } else if (algorithm == "ppm") {
      "quadrature"
    } else if (algorithm == "qda" && algo_args$mode == "ellipsoid_distance") {
      "presence_only"
    } else if (algorithm == "maxnet") {
      realized_mx <- unique(stats::na.omit(vapply(kept_models_list, function(m) {
        if (is.list(m) && !is.null(m$class_balance_effective)) {
          as.character(m$class_balance_effective)[1L]
        } else {
          NA_character_
        }
      }, character(1))))
      if (length(realized_mx) > 0L) {
        if (all(realized_mx == "downsampled")) {
          "downsampled_presence_background"
        } else if (any(realized_mx == "downsampled")) {
          "mixed_downsampled_native_presence_background"
        } else {
          "native_presence_background"
        }
      } else if (identical(class_balance, "downsampled")) {
        "downsampled_presence_background"
      } else {
        "native_presence_background"
      }
    } else if (algorithm == "sre") {
      "presence_only"
    } else if (class_balance == "downsampled") {
      "equal_weight"
    } else {
      class_balance
    }

    prov <- list(
      stage                      = "fit_esm",
      upstream                   = list(dataset = dataset$provenance, varselect = vs_prov, folds = folds$provenance),
      algorithm                  = algorithm,
      backend                    = if (algorithm == "rf") backend else switch(algorithm, mars = "earth", svm = "kernlab", algorithm),
      backend_version            = if (is.null(versions)) .fesm_algo_pkg_version(algorithm, backend = backend) else versions$fastesm,
      bivrfexact_version         = if (is.null(versions)) as.character(utils::packageVersion("bivrfexact")) else versions$bivrfexact,
      algo_args                  = algo_args,
      class_balance              = class_balance,
      class_balance_effective    = cb_eff,
      weighting                  = weighting,
      weight_aggregation         = weight_aggregation,
      fallback_equal             = fallback_equal,
      min_weight                 = min_weight,
      fallback_equal_weights     = fallback_equal,
      parallel_granularity       = gran_used,
      num_trees                  = if (algorithm == "rf") num_trees else NA_integer_,
      cv_num_trees               = if (algorithm == "rf") cv_trees else NA_integer_,
      mtry                       = if (algorithm == "rf") as.integer(mtry) else NA_integer_,
      min_node_size              = if (algorithm == "rf") as.integer(min_node_size) else NA_integer_,
      n_predictors               = length(vars),
      predictors                 = vars,
      active_predictors          = active_vars,
      n_replicates               = n_rep,
      n_total_biv_models         = n_total,
      n_retained_biv_models      = length(kept_slots),
      n_cpp_exact                = as.integer(n_cpp_exact),
      n_native_factor_fallback   = as.integer(n_native_fb),
      shape_vars_policy          = shape_vars,
      shape_vars                 = shape_num_vars,
      shape_excluded_categorical = shape_excl_cat,
      oof_only                   = isTRUE(oof_only),
      seed                       = as.integer(seed)
    )

    if (!isTRUE(oof_only)) {
      prov$training_prior <- .training_prior(
        rep_data, rep_names, full_rep_id[kept_slots], full_pair_id[kept_slots],
        kept_models_list, algorithm, class_balance, fallback_equal
      )
    }
    raw_store <- if (isTRUE(keep_raw_models) && !isTRUE(oof_only)) {
      raw_list <- if (algorithm == "rf") kept_models_list else lapply(kept_models_list, function(m) m$raw_model)
      list(models = raw_list, weights = kept_w_vec)
    } else NULL

    prov$training_backend <- training_backend
    if (use_workers || use_cpp_batch_cv) {
      w_actual <- if (use_workers && worker_used_native) "bivrf_fit_exact_cpp" else reference_trainer
      w_reason <- if (use_workers && worker_used_native) NA_character_ else if (use_workers) worker_native_reason else route_reason
      prov$training_tasks <- .fesm_reference_tasks(
        slot_res, rep_data, full_models, seed, training_backend, w_actual, w_reason
      )
      if (use_workers && worker_used_native && NROW(prov$training_tasks) > 0L) {
        prov$training_tasks$native <- TRUE
      }
    } else {
      prov$training_tasks <- if (compact_oof) batch$tasks else do.call(rbind, training_tasks)
    }
    if (algorithm == "rf") {
      prov$rf_direct <- NROW(prov$training_tasks) > 0L && all(prov$training_tasks$native)
    }
    if (grid) {
      prov$training_tasks$requested <- training_backend
      prov$firth_batch <- list(draws = draws, cv_tasks = sum(prov$training_tasks$fold > 0L),
                               threads = actual_threads, actual = "firth_grid_cpp")
    }
    out_fit <- structure(
      list(
        algorithm       = algorithm,
        prediction_scale = prediction_scale,
        bundle          = bundle,
        oof_ens         = oof_ens,
        insample_ens    = insample_ens,
        oof_by_rep      = oof_by_rep,
        pair_weights    = pw_df,
        var_contrib     = var_contrib,
        cal_env         = cal_env,
        cal_env_full    = cal_env_full,
        cal_data        = env_all,
        cal_ranges      = cal_ranges,
        factor_levels   = factor_levels,
        vars            = vars,
        active_vars     = active_vars,
        y               = y_all,
        pa_table        = pa_table,
        folds           = folds,
        raw_models      = raw_store,
        cal_coords      = dataset$coords,
        refit_args      = list(
          vars = vars, algorithm = algorithm, backend = backend,
          algo_args = refit_algo_args, class_balance = class_balance,
          weighting = weighting, min_weight = min_weight,
          weight_aggregation = weight_aggregation,
          zero_weight_policy = zero_weight_policy,
          num_trees = num_trees, cv_num_trees = cv_trees, mtry = mtry,
          min_node_size = min_node_size, sample_fraction = sample_fraction,
          shape_vars = shape_vars, keep_raw_models = keep_raw_models,
          parallel_granularity = parallel_granularity, training_backend = training_backend
        ),
        shape_cache_env = new.env(parent = emptyenv()),
        provenance      = prov
      ),
      class = "esm_fit"
    )
    if (algorithm %in% c("glm", "firth_glm")) {
      status <- pw_df[, c("replicate", "pair_id", "pair", "retained")]
      status$full_fit <- if (isTRUE(oof_only)) {
        rep("not_run", n_total)
      } else {
        vapply(full_models, function(model) model$stop_status %||% "not_run", character(1))
      }
      status$cv_splits <- lapply(slot_res, `[[`, "glm_cv_status")
      if (algorithm == "firth_glm") {
        status$poly <- vapply(full_models, function(model) model$firth_poly %||% NA_integer_, integer(1L))
        status$inter <- vapply(full_models, function(model) model$firth_inter %||% NA, logical(1L))
        status$rank_fallback <- vapply(full_models, function(model) model$firth_fallback %||% NA, logical(1L))
        status$max_adjusted_score <- vapply(full_models, function(model) model$firth_max_score %||% NA_real_, numeric(1L))
        out_fit$firth_stop_status <- status
      } else {
        out_fit$glm_stop_status <- status
      }
      out_fit$provenance$n_models_above_min_weight <- n_models_above_min_weight
    }
    if (keep_split_preds) {
      out_fit$.fesm_split_cache <- list(
        by_rep       = split_cache_by_rep,
        eval_env_sig = eval_env_sig
      )
    }
    .fesm_attach_meta(
      out_fit,
      function_name = "esm_fit",
      algorithm     = algorithm,
      engine_used   = if (isTRUE(oof_only)) "oof_only" else if (algorithm == "rf") paste0("bivrfexact_", backend) else if (n_native_fb > 0L) "mixed_cpp_native" else "cpp_exact",
      n_threads     = max(1L, as.integer(n_threads)),
      seed          = as.integer(seed),
      weighting     = weighting,
      versions      = versions,
      parity_ref    = paste(prov$backend, prov$backend_version)
    )
  }
  if (gam_plan) {
    run <- function(index) {
      training_tasks <<- list()
      slot <- run_slot(slot_specs[[index]])
      list(slot = slot, tasks = training_tasks)
    }
    assemble <- function(results) {
      slots <- lapply(results, function(x) x$slot)
      if (!identical(unname(vapply(slots, function(x) x$slot, 1L)), seq_len(n_total))) {
        stop("Missing or reordered GAM slots.", call. = FALSE)
      }
      slot_res <<- unname(slots)
      training_tasks <<- unlist(lapply(results, function(x) x$tasks),
                                recursive = FALSE, use.names = FALSE)
      finish_fit()
    }
    return(list(run = run, assemble = assemble, count = n_total))
  }
  if (!grid) return(finish_fit())
  request <- .fesm_firth_request(rep_data, vars, controls, class_balance,
    keep_split_preds || weight_aggregation == "mean_fold", n_threads, finish_fit)
  if (isTRUE(oof_only) && inherits(training_cache, "fesm_firth_defer")) return(request)
  .fesm_firth_execute(list(request))[[1L]]
}

#' @export
print.esm_fit <- function(x, ...) {
  alg <- if (!is.null(x$algorithm)) x$algorithm else "rf"
  cat(sprintf("<esm_fit> algorithm='%s' | backend='%s' | class_balance='%s' | weighting='%s'\n",
              alg, x$provenance$backend, x$provenance$class_balance_effective %||% x$provenance$class_balance,
              x$provenance$weighting))
  cat(sprintf("  %d/%d bivariate models retained across %d PA replicate(s) (%d predictors; %d cpp_exact, %d fallback)\n",
              x$provenance$n_retained_biv_models, x$provenance$n_total_biv_models,
              x$provenance$n_replicates, x$provenance$n_predictors,
              x$provenance$n_cpp_exact %||% x$provenance$n_retained_biv_models,
              x$provenance$n_native_factor_fallback %||% 0L))
  cat(sprintf("  weight_aggregation=%s\n", x$provenance$weight_aggregation %||% "pooled_oof"))
  if (isTRUE(x$provenance$fallback_equal) || isTRUE(x$provenance$fallback_equal_weights)) {
    cat("  fallback_equal=TRUE: all pairs were restored with equal weights.\n")
  }
  invisible(x)
}
