# Multi-Algorithm ESM Suite & Second-Stage Consensus Ensembling (Wave 2 / v0.6.0)

#' Fit a Shared-Fold Multi-Algorithm Bivariate ESM Suite
#'
#' Calibrates single-algorithm Ensembles of Small Models (ESMs) across multiple
#' modelling algorithms on the exact same `"esm_dataset"`, predictor set, and
#' cross-validation `"esm_folds"` so out-of-fold discrimination metrics and
#' multi-scenario projections are directly comparable. Pass the returned
#' `"esm_multi_fit"` directly to [esm_ensemble()] to compare consensus rules
#' without refitting any base learners.
#'
#' @param dataset An `"esm_dataset"` object from [esm_sample_pseudoabs()].
#' @param algorithms Character vector of algorithms to fit. Defaults to
#'   `c("rf", "glm", "gam", "ann")` (requiring zero extra CRAN installs beyond
#'   base/recommended packages and `fastesm` imports). Any subset of
#'   `c("rf", "glm", "gam", "ann", "gbm", "maxnet", "sre")` is supported;
#'   `"gbm"` and `"maxnet"` require their optional suggested packages.
#' @param vars Optional predictor vector or `"esm_varselect"` object (shared
#'   identically across all algorithms).
#' @param folds Optional `"esm_folds"` object (shared identically across all
#'   algorithms; generated once via `esm_make_folds()` if `NULL`).
#' @param algo_args Optional named list of per-algorithm hyperparameter lists
#'   (e.g., `list(glm = list(poly = 2, inter = TRUE), gam = list(k = 4, bs = "cr"),
#'   gbm = list(n_trees = 200))`).
#' @param backend RF backend for `"rf"` (`"ranger"` or `"randomForest"`).
#' @param class_balance Class-imbalance strategy forwarded to [esm_fit()].
#' @param weighting Within-algorithm bivariate OOF weighting criterion forwarded
#'   to [esm_fit()].
#' @param weight_aggregation Pair-weight aggregation passed to [esm_fit()].
#' @param sfbi_method SFBI evaluation method forwarded to [esm_evaluate()] for
#'   per-algorithm summaries (`"gam"` default, `"kde"` / `"kde_pe_proxy"`, or
#'   `"none"` to skip SFBI).
#' @param min_weight Minimum bivariate pair weight forwarded to [esm_fit()].
#' @param zero_weight_policy Fallback policy when zero bivariate models pass
#'   `min_weight`.
#' @param num_trees,cv_num_trees,mtry,min_node_size,sample_fraction Random
#'   Forest settings forwarded to [esm_fit()] when `"rf"` is included.
#' @param shape_vars Baseline `Shape` predictor policy (`"active"` or
#'   `"all_selected"`).
#' @param keep_raw_models Logical; retain raw model objects inside each fit.
#' @param n_threads,n_workers,parallel_granularity Parallelism settings
#'   forwarded to [esm_fit()].
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_multi_fit"` containing `$fits` (named list
#'   of `"esm_fit"` objects), `$evals` (named list of `"esm_eval"` objects),
#'   `$summary` (comparative OOF performance `data.frame`), `$algorithms`,
#'   `$prediction_scale` (named by algorithm), `$vars`, `$folds`, `$y`, `$pa_table`, `$cal_env`, `$cal_ranges`,
#'   `$factor_levels`, and `$provenance`.
#' @references
#' Breiner, F. T., Nobis, M. P., Bergamini, A. & Guisan, A. (2018). Optimizing
#' ensembles of small models for predicting the distribution of species with few
#' occurrences. *Methods in Ecology and Evolution*, 9(4), 802-808.
#' <https://doi.org/10.1111/2041-210X.12957>.
#'
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' @examples
#' set.seed(42)
#' n <- 120
#' env <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
#' y <- rbinom(n, 1L, stats::plogis(1.1 * env$x1 - 0.8 * env$x2))
#' ds <- structure(
#'   list(
#'     y = y,
#'     coords = data.frame(x = runif(n), y = runif(n)),
#'     env_data = env,
#'     pa_table = matrix(
#'       TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")
#'     ),
#'     provenance = list(stage = "sample_pseudoabs")
#'   ),
#'   class = "esm_dataset"
#' )
#' folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
#' mf <- esm_fit_multi(ds, algorithms = c("glm", "sre"), folds = folds,
#'                     sfbi_method = "kde", seed = 1L)
#' mf
#' @export
esm_fit_multi <- function(dataset,
                          algorithms = c("rf", "glm", "gam", "ann"),
                          vars = NULL,
                          folds = NULL,
                          algo_args = list(),
                          backend = c("ranger", "randomForest"),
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
                          sfbi_method = c("gam", "kde", "kde_pe_proxy", "none")) {
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  n_workers <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
  supported <- .fesm_supported_algorithms()
  algorithms <- unique(tolower(as.character(algorithms)))
  bad <- setdiff(algorithms, supported)
  if (length(bad) > 0L || length(algorithms) == 0L) {
    stop(sprintf(
      "Unsupported algorithm(s): %s. Choose from: %s.",
      paste(bad, collapse = ", "), paste(supported, collapse = ", ")
    ), call. = FALSE)
  }
  for (alg in algorithms) .fesm_check_algo_pkg(alg)

  backend              <- match.arg(backend)
  class_balance        <- match.arg(class_balance)
  weighting            <- match.arg(weighting)
  weight_aggregation   <- match.arg(weight_aggregation)
  zero_weight_policy   <- match.arg(zero_weight_policy)
  shape_vars           <- match.arg(shape_vars)
  parallel_granularity <- match.arg(parallel_granularity)
  sfbi_method          <- match.arg(sfbi_method)

  if (is.null(folds)) {
    folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
  }
  if (!inherits(folds, "esm_folds")) {
    stop("`folds` must be an `esm_folds` object.", call. = FALSE)
  }

  fits  <- vector("list", length(algorithms))
  evals <- vector("list", length(algorithms))
  names(fits)  <- algorithms
  names(evals) <- algorithms

  sum_rows <- vector("list", length(algorithms))
  for (i in seq_along(algorithms)) {
    alg <- algorithms[i]
    a_args <- if (!is.null(algo_args[[alg]]) && is.list(algo_args[[alg]])) algo_args[[alg]] else list()
    fit_i <- esm_fit(
      dataset = dataset, vars = vars, folds = folds,
      algorithm = alg, backend = backend, algo_args = a_args,
      class_balance = class_balance, weighting = weighting,
      weight_aggregation = weight_aggregation,
      min_weight = min_weight, zero_weight_policy = zero_weight_policy,
      num_trees = num_trees, cv_num_trees = cv_num_trees, mtry = mtry,
      min_node_size = min_node_size, sample_fraction = sample_fraction,
      shape_vars = shape_vars, keep_raw_models = keep_raw_models,
      n_threads = n_threads, n_workers = n_workers,
      parallel_granularity = parallel_granularity, seed = seed
    )
    ev_i <- esm_evaluate(fit_i, sfbi_method = sfbi_method)
    fits[[alg]]  <- fit_i
    evals[[alg]] <- ev_i
    m <- ev_i$metrics
    sum_rows[[i]] <- data.frame(
      algorithm   = alg,
      AUC         = m$AUC,
      Somers_D    = m$Somers_D,
      MaxTSS      = m$MaxTSS,
      CBI         = m$CBI,
      SBI         = m$SBI,
      Threshold   = m$Threshold,
      n_retained  = fit_i$provenance$n_retained_biv_models,
      n_cpp_exact = fit_i$provenance$n_cpp_exact,
      n_native_fb = fit_i$provenance$n_native_factor_fallback,
      stringsAsFactors = FALSE
    )
  }

  summary_df <- do.call(rbind, sum_rows)
  rownames(summary_df) <- NULL
  ref_fit <- fits[[1L]]

  # Share immutable reference SEXPs across algorithm fits (zero redundant RAM copies)
  if (length(fits) > 1L) {
    for (alg in algorithms[-1L]) {
      f_i <- fits[[alg]]
      if (identical(f_i$cal_data,   ref_fit$cal_data))   f_i$cal_data   <- ref_fit$cal_data
      if (identical(f_i$cal_coords, ref_fit$cal_coords)) f_i$cal_coords <- ref_fit$cal_coords
      if (identical(f_i$folds,      ref_fit$folds))      f_i$folds      <- ref_fit$folds
      if (identical(f_i$pa_table,   ref_fit$pa_table))   f_i$pa_table   <- ref_fit$pa_table
      if (identical(f_i$y,          ref_fit$y))          f_i$y          <- ref_fit$y
      if (identical(f_i$cal_ranges, ref_fit$cal_ranges)) f_i$cal_ranges <- ref_fit$cal_ranges
      fits[[alg]] <- f_i
    }
  }

  out_mf <- structure(
    list(
      fits          = fits,
      evals         = evals,
      summary       = summary_df,
      algorithms    = algorithms,
      prediction_scale = vapply(fits, .fesm_fit_prediction_scale, character(1)),
      vars          = ref_fit$vars,
      folds         = folds,
      y             = ref_fit$y,
      pa_table      = ref_fit$pa_table,
      cal_env       = ref_fit$cal_env,
      cal_ranges    = ref_fit$cal_ranges,
      factor_levels = ref_fit$factor_levels,
      provenance    = list(
        stage      = "fit_esm_multi",
        weight_aggregation = weight_aggregation,
        algorithms = algorithms,
        upstream   = ref_fit$provenance$upstream,
        seed       = as.integer(seed)
      )
    ),
    class = "esm_multi_fit"
  )
  .fesm_attach_meta(
    out_mf,
    function_name = "esm_fit_multi",
    algorithm     = algorithms,
    engine_used   = "multi_algorithm_esm",
    n_threads     = max(1L, as.integer(n_threads)),
    seed          = as.integer(seed),
    weighting     = weighting,
    parity_ref    = .fesm_parity_ver(c("ecospat", "biomod2"))
  )
}

#' @export
print.esm_multi_fit <- function(x, ...) {
  cat(sprintf("<esm_multi_fit> %d algorithms (%s) | %d predictors | %d observations\n",
              length(x$algorithms), paste(x$algorithms, collapse = ", "),
              length(x$vars), length(x$y)))
  print(x$summary[, c("algorithm", "AUC", "Somers_D", "MaxTSS", "CBI", "n_retained", "n_cpp_exact")],
        row.names = FALSE, digits = 3)
  invisible(x)
}

#' @method summary esm_multi_fit
#' @export
summary.esm_multi_fit <- function(object, ...) {
  object$summary
}

# Internal consensus aggregator operating on a list of aligned matrices (or vectors)
#' @noRd
.fesm_combine_consensus <- function(pred_list,
                                    method,
                                    weights,
                                    thresholds,
                                    return_sd = FALSE) {
  A <- length(pred_list)
  is_mat <- is.matrix(pred_list[[1L]])
  nr <- if (is_mat) nrow(pred_list[[1L]]) else length(pred_list[[1L]])
  nc <- if (is_mat) ncol(pred_list[[1L]]) else 1L
  cn <- if (is_mat) colnames(pred_list[[1L]]) else NULL
  tot <- nr * nc

  mat <- matrix(NA_real_, nrow = tot, ncol = A)
  for (a in seq_len(A)) mat[, a] <- as.numeric(pred_list[[a]])
  if (!.fesm_has_probability_values(mat)) {
    stop("Ensemble predictions must be on the [0, 1] scale.", call. = FALSE)
  }

  w <- as.numeric(weights)
  w[!is.finite(w) | w < 0] <- 0.0
  thr <- as.numeric(thresholds)

  any_na <- rowSums(!is.finite(mat)) > 0L
  out_v <- rep(NA_real_, tot)
  sd_v  <- if (isTRUE(return_sd)) rep(NA_real_, tot) else NULL
  ok <- !any_na

  if (any(ok)) {
    M <- mat[ok, , drop = FALSE]
    if (method == "weighted_mean") {
      wsum <- sum(w)
      mu <- if (wsum > 0) as.numeric(M %*% w) / wsum else rowMeans(M)
      out_v[ok] <- mu
      if (isTRUE(return_sd)) {
        d <- M - mu
        sd_v[ok] <- if (wsum > 0) sqrt(pmax(0.0, as.numeric((d * d) %*% w) / wsum)) else sqrt(pmax(0.0, rowMeans(d * d)))
      }
    } else if (method == "mean") {
      mu <- rowMeans(M)
      out_v[ok] <- mu
      if (isTRUE(return_sd)) {
        d <- M - mu
        sd_v[ok] <- sqrt(pmax(0.0, rowMeans(d * d)))
      }
    } else if (method == "median") {
      out_v[ok] <- apply(M, 1L, stats::median)
      if (isTRUE(return_sd)) {
        mu <- rowMeans(M)
        d <- M - mu
        sd_v[ok] <- sqrt(pmax(0.0, rowMeans(d * d)))
      }
    } else if (method == "committee") {
      B <- sweep(M, 2L, thr, `>=`) * 1.0
      mu <- rowMeans(B)
      out_v[ok] <- mu
      if (isTRUE(return_sd)) {
        d <- B - mu
        sd_v[ok] <- sqrt(pmax(0.0, rowMeans(d * d)))
      }
    } else if (method == "mean_thr") {
      M_thr <- M
      for (a in seq_len(A)) {
        below <- M_thr[, a] < thr[a]
        M_thr[below, a] <- 0.0
      }
      mu <- rowMeans(M_thr)
      out_v[ok] <- mu
      if (isTRUE(return_sd)) {
        d <- M_thr - mu
        sd_v[ok] <- sqrt(pmax(0.0, rowMeans(d * d)))
      }
    } else if (method == "mean_sup") {
      # Superior-only algorithms (already pre-filtered in esm_ensemble, or weighted >= mean)
      mu <- rowMeans(M)
      out_v[ok] <- mu
      if (isTRUE(return_sd)) {
        d <- M - mu
        sd_v[ok] <- sqrt(pmax(0.0, rowMeans(d * d)))
      }
    }
  }

  out_obj <- if (is_mat) matrix(out_v, nrow = nr, ncol = nc, dimnames = list(NULL, cn)) else out_v
  if (isTRUE(return_sd)) {
    sd_obj <- if (is_mat) matrix(sd_v, nrow = nr, ncol = nc, dimnames = list(NULL, cn)) else sd_v
    return(list(predictions = out_obj, sd = sd_obj))
  }
  out_obj
}

#' Build a Multi-Algorithm Consensus Ensemble from an `esm_multi_fit`
#'
#' Combines two or more single-algorithm `"esm_fit"` models (from
#' [esm_fit_multi()] or a named list of `"esm_fit"` objects trained on the same
#' dataset) into a second-stage `"esm_ensemble"` consensus object using one of
#' six published ensemble rules (`"weighted_mean"`, `"mean"`, `"median"`,
#' `"committee"`, `"mean_thr"`, `"mean_sup"`). The resulting `"esm_ensemble"` is
#' accepted directly by [esm_evaluate()], [esm_project()], [esm_varimp_perm()],
#' [graphics::plot()] with `type = "pdp"` or `"bpdp"`, [esm_uncertainty_map()], and
#' [esm_extract_odmap()].
#'
#' @param multi_fit An `"esm_multi_fit"` from [esm_fit_multi()], or a named list
#'   of `"esm_fit"` objects trained on the exact same dataset.
#'   Member predictions must be on `[0, 1]`. Use `"cloglog"` or `"logistic"`
#'   Maxnet output for ensemble members.
#' @param method Consensus combination rule:
#'   - `"weighted_mean"` (default): performance-weighted average across retained
#'     algorithms (`flexsdm::fit_ensemble(..., ens_method = "meanw")`,
#'     `biomod2::EMwmean`).
#'   - `"mean"`: unweighted mean across retained algorithms (`biomod2::EMmean`).
#'   - `"median"`: unweighted median across retained algorithms
#'     (`biomod2::EMmedian`).
#'   - `"committee"`: committee averaging; proportion of retained algorithms
#'     predicting `>= threshold` (`biomod2::EMca`).
#'   - `"mean_thr"`: mean after zeroing predictions below each algorithm's
#'     threshold (`flexsdm::fit_ensemble(..., ens_method = "meanthr")`).
#'   - `"mean_sup"`: unweighted mean across superior algorithms whose OOF weight
#'     is `>= mean(weights)` (`flexsdm::fit_ensemble(..., ens_method = "meansup")`).
#' @param weighting Algorithm-level OOF performance criterion for
#'   `"weighted_mean"`, `"mean_sup"`, and `min_weight` filtering: `"somers_d"`
#'   (default), `"max_tss"`, `"cbi"`, or `"equal"`.
#' @param threshold_method Threshold criterion used per algorithm for
#'   `"committee"` and `"mean_thr"` (`"optimal_composite"`, `"msss"`,
#'   `"equal_ss"`, `"max_kappa"`, `"p05"`, `"p10"`, `"min_pres"`).
#' @param min_weight Strict lower threshold for retaining an algorithm
#'   (default `0`).
#' @param zero_weight_policy Behaviour if zero algorithms exceed `min_weight`:
#'   `"equal_fallback"` (default) or `"error"`.
#'
#' @return An object of class `"esm_ensemble"` with `$prediction_scale` set to
#'   `"probability"`, accepted directly by
#'   [esm_evaluate()], [esm_project()], [esm_varimp_perm()], [graphics::plot()],
#'   [esm_uncertainty_map()], and [esm_extract_odmap()].
#' @references
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' @examples
#' set.seed(42)
#' n <- 120
#' env <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
#' y <- rbinom(n, 1L, stats::plogis(1.1 * env$x1 - 0.8 * env$x2))
#' ds <- structure(
#'   list(
#'     y = y,
#'     coords = data.frame(x = runif(n), y = runif(n)),
#'     env_data = env,
#'     pa_table = matrix(
#'       TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")
#'     ),
#'     provenance = list(stage = "sample_pseudoabs")
#'   ),
#'   class = "esm_dataset"
#' )
#' folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
#' mf <- esm_fit_multi(ds, algorithms = c("glm", "sre"), folds = folds,
#'                     sfbi_method = "kde", seed = 1L)
#' ens <- esm_ensemble(mf, method = "weighted_mean")
#' ev <- esm_evaluate(ens, sfbi_method = "kde")
#' ev$metrics[, c("AUC", "MaxTSS")]
#' @export
esm_ensemble <- function(multi_fit,
                         method = c("weighted_mean", "mean", "median",
                                    "committee", "mean_thr", "mean_sup"),
                         weighting = c("somers_d", "max_tss", "cbi", "equal"),
                         threshold_method = c("optimal_composite", "msss",
                                              "equal_ss", "max_kappa",
                                              "p05", "p10", "min_pres"),
                         min_weight = 0,
                         zero_weight_policy = c("equal_fallback", "error")) {
  method             <- match.arg(method)
  weighting          <- match.arg(weighting)
  threshold_method   <- match.arg(threshold_method)
  zero_weight_policy <- match.arg(zero_weight_policy)

  if (inherits(multi_fit, "esm_multi_fit")) {
    fits_in <- multi_fit$fits
  } else if (is.list(multi_fit) && length(multi_fit) >= 1L &&
             all(vapply(multi_fit, inherits, logical(1), "esm_fit"))) {
    fits_in <- multi_fit
    if (is.null(names(fits_in))) {
      names(fits_in) <- vapply(fits_in, function(f) f$algorithm %||% "rf", character(1))
    }
  } else {
    stop("`multi_fit` must be an `esm_multi_fit` or a named list of `esm_fit` objects.", call. = FALSE)
  }

  scales <- unique(vapply(fits_in, .fesm_fit_prediction_scale, character(1)))
  if (length(scales) != 1L) {
    stop("Cannot combine fits with different `prediction_scale` values: ",
         paste(scales, collapse = ", "), ".", call. = FALSE)
  }
  if (scales != "probability") {
    stop("Consensus methods require `prediction_scale = 'probability'`.", call. = FALSE)
  }

  alg_names <- names(fits_in)
  n_alg <- length(fits_in)
  ref <- fits_in[[1L]]
  for (i in seq_len(n_alg)) {
    current <- fits_in[[i]]
    if (.fesm_uses_unbounded_maxnet(current) ||
        !.fesm_has_probability_values(current$oof_ens) ||
        !.fesm_has_probability_values(current$insample_ens)) {
      stop("Ensemble predictions must be on the [0, 1] scale.", call. = FALSE)
    }
    fields <- c("y", "vars", "pa_table", "folds")
    for (field in fields) {
      if (!identical(fits_in[[i]][[field]], ref[[field]])) {
        stop(sprintf("Constituent fits must have identical aligned `%s`.", field), call. = FALSE)
      }
    }
    calibration <- if (!is.null(ref$cal_data)) "cal_data" else "cal_env"
    if (is.null(ref[[calibration]]) ||
        !identical(fits_in[[i]][[calibration]], ref[[calibration]])) {
      stop("Constituent fits must have identical calibration data and observation order.", call. = FALSE)
    }
    if (!is.null(current$cal_data) && !is.null(current$cal_env)) {
      columns <- colnames(current$cal_env)
      if (is.null(columns) || !all(columns %in% names(current$cal_data))) {
        stop("Constituent cal_env columns must identify calibration predictors.", call. = FALSE)
      }
      expected <- as.matrix(current$cal_data[, columns, drop = FALSE])
      storage.mode(expected) <- "double"
      observed <- current$cal_env
      storage.mode(observed) <- "double"
      if (!identical(unname(observed), unname(expected))) {
        stop("Constituent cal_env values must align exactly with cal_data.", call. = FALSE)
      }
    }
    if (!identical(is.finite(fits_in[[i]]$oof_ens), is.finite(ref$oof_ens))) {
      stop("Constituent fits must share identical finite OOF support.", call. = FALSE)
    }
  }

  # Score each algorithm on pooled OOF predictions
  raw_w   <- numeric(n_alg)
  alg_thr <- numeric(n_alg)
  names(raw_w)   <- alg_names
  names(alg_thr) <- alg_names

  for (i in seq_len(n_alg)) {
    fi <- fits_in[[i]]
    ev <- esm_evaluate(fi, threshold_method = threshold_method, sfbi_method = "none")
    m  <- ev$metrics
    raw_w[i] <- switch(weighting,
      somers_d = if (is.finite(m$Somers_D)) max(m$Somers_D, 0) else 0,
      max_tss  = if (is.finite(m$MaxTSS))   max(m$MaxTSS, 0)   else 0,
      cbi      = if (is.finite(m$CBI))      max(m$CBI, 0)      else 0,
      equal    = 1.0
    )
    thr_v <- ev$thresholds[[threshold_method]]
    alg_thr[i] <- if (is.finite(thr_v)) as.numeric(thr_v) else 0.5
  }

  keep <- which(is.finite(raw_w) & raw_w > min_weight)
  fallback_eq <- FALSE
  if (length(keep) == 0L) {
    if (zero_weight_policy == "error") {
      stop("No algorithms exceeded `min_weight` in `esm_ensemble()`.", call. = FALSE)
    }
    warning("No algorithms exceeded `min_weight`; falling back to equal algorithm weights.", call. = FALSE)
    fallback_eq <- TRUE
    raw_w[] <- 1.0
    keep <- seq_len(n_alg)
  }

  # For mean_sup: retain only algorithms with weight >= mean(retained weights)
  if (method == "mean_sup" && length(keep) > 1L) {
    mw <- mean(raw_w[keep])
    sup_keep <- keep[raw_w[keep] >= mw - 1e-12]
    if (length(sup_keep) > 0L) keep <- sup_keep
  }

  fits_kept <- fits_in[keep]
  w_kept    <- raw_w[keep]
  thr_kept  <- alg_thr[keep]
  algs_kept <- alg_names[keep]

  oof_list <- lapply(fits_kept, `[[`, "oof_ens")
  ins_list <- lapply(fits_kept, `[[`, "insample_ens")

  oof_ens <- .fesm_combine_consensus(oof_list, method = method, weights = w_kept,
                                     thresholds = thr_kept, return_sd = FALSE)
  ins_ens <- .fesm_combine_consensus(ins_list, method = method, weights = w_kept,
                                     thresholds = thr_kept, return_sd = FALSE)

  # Weighted average of variable contributions across retained algorithms
  w_norm <- if (sum(w_kept) > 0) w_kept / sum(w_kept) else rep(1 / length(w_kept), length(w_kept))
  vi_acc <- stats::setNames(numeric(length(ref$vars)), ref$vars)
  ws_acc <- stats::setNames(numeric(length(ref$vars)), ref$vars)
  for (i in seq_along(fits_kept)) {
    vc <- fits_kept[[i]]$var_contrib
    idx_v <- match(ref$vars, vc$variable)
    vi_acc <- vi_acc + w_norm[i] * ifelse(is.na(idx_v), 0, vc$importance_pct[idx_v])
    ws_acc <- ws_acc + w_norm[i] * ifelse(is.na(idx_v), 0, vc$weight_share_pct[idx_v])
  }
  var_contrib <- data.frame(
    variable         = ref$vars,
    importance_pct   = as.numeric(vi_acc),
    weight_share_pct = as.numeric(ws_acc),
    n_algorithms     = rep(length(fits_kept), length(ref$vars)),
    stringsAsFactors = FALSE
  )
  var_contrib <- var_contrib[order(var_contrib$importance_pct, decreasing = TRUE), , drop = FALSE]
  rownames(var_contrib) <- NULL

  alg_table <- data.frame(
    algorithm = alg_names,
    weight    = as.numeric(raw_w),
    threshold = as.numeric(alg_thr),
    retained  = seq_len(n_alg) %in% keep,
    stringsAsFactors = FALSE
  )

  # Share immutable reference SEXPs across retained/input fits
  ref_kept <- fits_kept[[1L]]
  if (length(fits_in) > 1L) {
    for (i in seq_along(fits_in)) {
      if (identical(fits_in[[i]]$cal_data,   ref_kept$cal_data))   fits_in[[i]]$cal_data   <- ref_kept$cal_data
      if (identical(fits_in[[i]]$cal_coords, ref_kept$cal_coords)) fits_in[[i]]$cal_coords <- ref_kept$cal_coords
      if (identical(fits_in[[i]]$folds,      ref_kept$folds))      fits_in[[i]]$folds      <- ref_kept$folds
      if (identical(fits_in[[i]]$pa_table,   ref_kept$pa_table))   fits_in[[i]]$pa_table   <- ref_kept$pa_table
      if (identical(fits_in[[i]]$y,          ref_kept$y))          fits_in[[i]]$y          <- ref_kept$y
    }
    fits_kept <- fits_in[keep]
    ref_kept  <- fits_kept[[1L]]
  }
  # Union of continuous shape variables across retained algorithms (never drop active vars from ref_kept)
  active_vars <- unique(unlist(lapply(fits_kept, `[[`, "active_vars"), use.names = FALSE))
  if (!is.null(ref_kept$cal_data) && is.data.frame(ref_kept$cal_data)) {
    active_num_vars <- active_vars[active_vars %in% names(ref_kept$cal_data) &
                                     vapply(active_vars, function(v) v %in% names(ref_kept$cal_data) && is.numeric(ref_kept$cal_data[[v]]), logical(1))]
    if (length(active_num_vars) > 0L) {
      ens_cal_env <- as.matrix(ref_kept$cal_data[, active_num_vars, drop = FALSE])
      storage.mode(ens_cal_env) <- "double"
    } else {
      ens_cal_env <- ref_kept$cal_env
    }
  } else {
    # Fallback union of cal_env columns across retained fits
    ce_cols <- unique(unlist(lapply(fits_kept, function(fi) colnames(fi$cal_env)), use.names = FALSE))
    if (length(ce_cols) > 0L) {
      col_list <- stats::setNames(lapply(ce_cols, function(cn) {
        for (fi in fits_kept) {
          if (!is.null(fi$cal_env) && cn %in% colnames(fi$cal_env)) return(fi$cal_env[, cn])
        }
        NULL
      }), ce_cols)
      col_list <- Filter(Negate(is.null), col_list)
      ens_cal_env <- do.call(cbind, col_list)
      storage.mode(ens_cal_env) <- "double"
    } else {
      ens_cal_env <- ref_kept$cal_env
    }
  }

  out_ens <- structure(
    list(
      fits            = fits_kept,
      input_fits      = fits_in,
      algorithms      = algs_kept,
      prediction_scale = scales,
      method          = method,
      weights         = w_kept,
      alg_thresholds  = thr_kept,
      alg_table       = alg_table,
      oof_ens         = oof_ens,
      insample_ens    = ins_ens,
      var_contrib     = var_contrib,
      cal_env         = ens_cal_env,
      cal_data        = ref_kept$cal_data,
      cal_ranges      = ref_kept$cal_ranges,
      factor_levels   = ref_kept$factor_levels,
      vars            = ref_kept$vars,
      active_vars     = active_vars,
      y               = ref_kept$y,
      pa_table        = ref_kept$pa_table,
      folds           = ref_kept$folds,
      shape_cache_env = new.env(parent = emptyenv()),
      provenance      = list(
        stage                  = "fit_esm_ensemble",
        upstream               = ref_kept$provenance$upstream,
        method                 = method,
        weighting              = weighting,
        threshold_method       = threshold_method,
        min_weight             = min_weight,
        zero_weight_policy     = zero_weight_policy,
        fallback_equal_weights = fallback_eq,
        algorithms_input       = alg_names,
        algorithms_retained    = algs_kept,
        weights                = as.numeric(w_kept),
        alg_thresholds         = as.numeric(thr_kept),
        predictors             = ref_kept$vars,
        active_predictors      = active_vars,
        shape_vars             = colnames(ens_cal_env),
        n_replicates           = ref_kept$provenance$n_replicates
      )
    ),
    class = "esm_ensemble"
  )
  .fesm_attach_meta(
    out_ens,
    function_name = "esm_ensemble",
    algorithm     = algs_kept,
    engine_used   = paste0("consensus_", method),
    n_threads     = 1L,
    seed          = NA_integer_,
    weighting     = weighting,
    parity_ref    = .fesm_parity_ver(c("ecospat", "biomod2"))
  )
}

#' @export
print.esm_ensemble <- function(x, ...) {
  cat(sprintf("<esm_ensemble> method='%s' | weighting='%s' | %d/%d algorithm(s) retained\n",
              x$method, x$provenance$weighting, length(x$algorithms), nrow(x$alg_table)))
  print(x$alg_table, row.names = FALSE, digits = 3)
  invisible(x)
}

# Internal helper: validate calibration bounds for univariate clamping
#' @noRd
.fesm_validate_clamp_bounds <- function(fit) {
  if (inherits(fit, "esm_ensemble")) {
    for (fi in fit$fits) .fesm_validate_clamp_bounds(fi)
    return(invisible(TRUE))
  }
  if (inherits(fit, "esm_fit")) {
    if (identical(fit$algorithm, "sre")) return(invisible(TRUE))
    cat_vars <- names(fit$factor_levels %||% list())
    num_vars <- setdiff(fit$vars, cat_vars)
    if (length(num_vars) == 0L) return(invisible(TRUE))
    cr <- fit$cal_ranges
    if (is.null(cr) || !is.data.frame(cr) || !all(c("variable", "min", "max") %in% names(cr))) {
      stop("`clamp = 'univariate'` requires `fit$cal_ranges` with `variable`, `min`, and `max`.", call. = FALSE)
    }
    miss <- setdiff(num_vars, cr$variable)
    if (length(miss) > 0L) {
      stop(sprintf("`clamp = 'univariate'` missing calibration bounds for numeric predictor(s): %s",
                   paste(miss, collapse = ", ")), call. = FALSE)
    }
    sub_cr <- cr[match(num_vars, cr$variable), , drop = FALSE]
    if (any(!is.finite(sub_cr$min) | !is.finite(sub_cr$max))) {
      stop("`clamp = 'univariate'` encountered non-finite calibration bounds in `fit$cal_ranges`.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Internal helper: return a clamped copy of env_data strictly for prediction
# Never mutates caller objects; SRE is explicitly exempt to prevent 0 -> 1 boundary flips.
#' @noRd
.fesm_clamp_env_copy <- function(env_data, fit) {
  if (inherits(fit, "esm_fit") && identical(fit$algorithm, "sre")) {
    return(env_data)
  }
  .fesm_validate_clamp_bounds(fit)
  cr <- fit$cal_ranges
  if (is.null(cr) || nrow(cr) == 0L) return(env_data)
  cat_vars <- names(fit$factor_levels %||% list())

  if (is.data.frame(env_data)) {
    out <- env_data
    for (i in seq_len(nrow(cr))) {
      v <- as.character(cr$variable[i])
      if (!(v %in% names(out)) || (v %in% cat_vars) || !is.numeric(out[[v]])) next
      lo <- as.numeric(cr$min[i])
      hi <- as.numeric(cr$max[i])
      if (is.finite(lo) && is.finite(hi)) {
        x <- out[[v]]
        fin <- is.finite(x)
        if (any(fin)) {
          x[fin] <- pmin(pmax(x[fin], lo), hi)
          out[[v]] <- x
        }
      }
    }
    return(out)
  }

  # var_mats list of matrices
  out <- env_data
  for (i in seq_len(nrow(cr))) {
    v <- as.character(cr$variable[i])
    if (!(v %in% names(out)) || (v %in% cat_vars)) next
    m <- out[[v]]
    if (!is.numeric(m)) next
    lo <- as.numeric(cr$min[i])
    hi <- as.numeric(cr$max[i])
    if (is.finite(lo) && is.finite(hi)) {
      mc <- m
      fin <- is.finite(mc)
      if (any(fin)) {
        mc[fin] <- pmin(pmax(mc[fin], lo), hi)
        out[[v]] <- mc
      }
    }
  }
  out
}

# Shared internal chunk predictor supporting esm_fit (RF + non-RF) AND esm_ensemble!
#' @noRd
.fesm_predict_any_chunk <- function(fit,
                                    env_data,
                                    engine = "auto",
                                    n_threads = 1L,
                                    agg = "mean",
                                    pair_thresholds = NULL,
                                    return_sd = FALSE,
                                    clamp = c("none", "univariate", "unconstrained")) {
  clamp <- match.arg(clamp)
  if (inherits(fit, "esm_fit")) {
    env_use <- if (identical(clamp, "univariate")) .fesm_clamp_env_copy(env_data, fit) else env_data
    mx_ov <- if (identical(clamp, "unconstrained") && identical(fit$algorithm, "maxnet")) FALSE else NULL
    if (inherits(fit$bundle, "biv_esm_bundle")) {
      return(bivrfexact::predict_biv_esm(
        bundle             = fit$bundle,
        env_data           = env_use,
        auto_cache_columns = TRUE,
        scale              = 1.0,
        threshold          = NULL,
        engine             = engine,
        n_threads          = n_threads,
        agg                = agg,
        pair_thresholds    = pair_thresholds,
        return_sd          = isTRUE(return_sd),
        return_stats       = FALSE
      ))
    }
    if (inherits(fit$bundle, "esm_biv_bundle")) {
      return(.fesm_predict_biv_bundle(
        bundle                = fit$bundle,
        env_data              = env_use,
        scale                 = 1.0,
        agg                   = agg,
        pair_thresholds       = pair_thresholds,
        return_sd             = isTRUE(return_sd),
        n_threads             = n_threads,
        maxnet_clamp_override = mx_ov
      ))
    }
    stop("Unsupported `$bundle` class inside `esm_fit`.", call. = FALSE)
  }

  if (inherits(fit, "esm_ensemble")) {
    if (identical(clamp, "univariate")) .fesm_validate_clamp_bounds(fit)
    preds <- lapply(fit$fits, function(fi) {
      .fesm_predict_any_chunk(
        fit = fi, env_data = env_data, engine = engine,
        n_threads = n_threads, agg = "mean", pair_thresholds = NULL,
        return_sd = FALSE, clamp = clamp
      )
    })
    return(.fesm_combine_consensus(
      pred_list  = preds,
      method     = fit$method,
      weights    = fit$weights,
      thresholds = fit$alg_thresholds,
      return_sd  = isTRUE(return_sd)
    ))
  }

  stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
}
