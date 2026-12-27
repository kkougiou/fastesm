#' Exact Pairwise Shapley Explanations for Small-Model Ensembles
#'
#' Explains fitted predictions by summing exact two-player contributions across
#' retained bivariate models. Supports all nine algorithms and linear consensus
#' ensembles, weighted backgrounds, background bootstrap intervals and comparisons
#' among explicitly named reference backgrounds.
#'
#' @param object An `esm_fit` or linear `esm_ensemble` (`mean` or `weighted_mean`).
#' @param background Reference `data.frame` or `SpatRaster`, or a named list of
#'   references for background comparison. Complete positive-weight rows are used.
#'   Raster backgrounds are read in full; no implicit background subsampling occurs.
#' @param newdata Query `data.frame` or `SpatRaster`. Defaults to `background`, or
#'   the first reference in comparison mode. Predictor names and factor levels
#'   follow the fitted object; missing or unseen query levels yield missing outputs.
#' @param background_weights Optional non-negative weights aligned to reference
#'   rows or raster cells. Comparison mode also accepts a named list of weights.
#' @param scale `"response"` uses the fitted response evaluator; `"link"` uses
#'   each bivariate model's pre-response score. RF and SRE have no supported link
#'   scale. Ensemble link explanations average component link scores.
#' @param return_interactions Return each retained pair's weighted full interaction
#'   contrast, `f(x1,x2) - E[f(x1,X2)] - E[f(X1,x2)] + E[f(X1,X2)]`.
#' @param background_boot Zero (default), or at least two multinomial background
#'   resamples. Draws use deterministic xoshiro256** streams shared across models.
#' @param ci_level Coverage of percentile background-bootstrap intervals.
#' @param seed Non-negative integer bootstrap seed.
#' @param chunk_rows Positive number of raster rows per query block.
#' @param n_threads Positive number of OpenMP threads.
#' @param filename Optional raster output filename. Raster results stream as
#'   double-precision GeoTIFFs; absent a filename, a file in terra's temporary directory is used.
#'   Comparison mode appends each reference name to this filename.
#' @param overwrite Allow replacing an existing raster output file.
#' @param type Interventional (default) or pairwise conditional attribution.
#' @param cond_method Adaptive Gaussian KDE or exact one-dimensional kNN.
#' @param bw_mult Positive multiplier for the weighted Gaussian bandwidth.
#' @param k_min Minimum KDE neighbourhood size; default
#'   `max(15L, ceiling(0.02 * n_bg))`, capped at the background size.
#' @param k_nn Number of nearest neighbours, with the same default as `k_min`.
#' @param clamp Extrapolation clamping mode (`"none"`, `"univariate"`, or
#'   `"unconstrained"`), matching [esm_project()] so local attributions align
#'   with projected clamping semantics (disabling `maxnet` feature clamping when
#'   `"unconstrained"`).
#'
#' @details The background distribution defines the comparison underlying every
#' attribution. The fitted models remain fixed. Interventional point estimates
#' integrate the supplied empirical background exactly, without Monte Carlo
#' approximation. The joint empirical background defines the baseline, including
#' when its predictors are correlated. Local efficiency uses the actual evaluated
#' prediction, not a reconstruction substituted for that prediction.
#'
#' Compiled numeric pairs reuse background terms and query predictions across
#' bootstrap draws. Factor pairs use exact native predictions in R. RF-only fits
#' delegate to [bivrfexact::bivrf_shapley()]. Mixed consensus bootstrap draws reuse
#' background, query and mixed predictions from [bivrfexact::predict_biv_rf()].
#' Common resampled weights combine member attributions before uncertainty is
#' computed, retaining cross-model covariance.
#' Intervals describe background sampling uncertainty, not fitted-model uncertainty.
#'
#' Conditional pair games use sorted one-dimensional Gaussian weights with
#' log-sum-exp stabilisation, a kNN bandwidth floor and four-bandwidth truncation,
#' or an exact kNN window. Factor axes use exact level strata; an absent reference
#' level falls back to the marginal expectation and reports weight-concentration
#' ESS zero. `ess` is the inverse sum of squared normalised weights
#' (`1 / sum(w^2)`). It measures weight concentration and cannot establish empirical
#' environmental support. Adaptive bandwidths keep distant finite queries
#' estimable so `ess` can approach `n_bg` far outside calibration support.
#' Always interpret `ess` alongside the paired empirical-support diagnostics
#' `cond_bandwidth_ratio` (`d_k / h_fixed`; `0` for present factor levels, `Inf`
#' for absent levels) and `cond_log_density` (fixed-bandwidth log Gaussian
#' kernel mass, or log stratum weight for factor levels, `-Inf` for absent
#' levels), which degrade monotonically under extrapolation. Per-variable
#' summaries take the minimum `ess`, maximum `cond_bandwidth_ratio`, and minimum
#' `cond_log_density` over contributing pairs.
#' Conditional allocations are exact for this estimated pair game, not a claim
#' of an exact multivariate conditional distribution or a causal interpretation.
#'
#' Named backgrounds produce pairwise global-importance Spearman and Kendall
#' correlations, predictor rank changes, mean absolute local-attribution changes
#' and dominant-driver flip rates on the same query rows. These are descriptive
#' background-sensitivity comparisons, not counterfactual searches or causal effects.
#'
#' @return An `esm_shapley` list with `shapley`, `baseline`, `pred`,
#'   `global_importance`, optional `interactions`, and `metadata`. Local fields are
#'   matrices/vectors for tables and aligned `SpatRaster`s for raster queries.
#'   Bootstrap results add `shapley_se`, `shapley_ci_lo`, `shapley_ci_hi` and matching
#'   global-importance SE/CI columns. Conditional results also contain `ess`
#'   (weight-concentration effective sample size), `cond_bandwidth_ratio`
#'   (`d_k / h_fixed`), and `cond_log_density` (fixed-bandwidth log kernel mass).
#'   A named background list returns an
#'   `esm_shapley_comparison` with `by_background` and a long `contrast` table.
#' @references
#' Lundberg, S. M. & Lee, S.-I. (2017). A unified approach to interpreting model
#' predictions. *Advances in Neural Information Processing Systems*, 30,
#' 4765-4774.
#' <https://proceedings.neurips.cc/paper/2017/hash/8a20a8621978632d76c43dfd28b67767-Abstract.html>.
#'
#' Albini, E., Long, J., Dervovic, D. & Magazzeni, D. (2022). Counterfactual
#' Shapley Additive Explanations. *2022 ACM Conference on Fairness,
#' Accountability, and Transparency*, 1054-1070.
#' <https://doi.org/10.1145/3531146.3533168>.
#' @export
esm_shapley <- function(object, background, newdata = NULL,
                         background_weights = NULL, scale = c("response", "link"),
                         return_interactions = FALSE, background_boot = 0L,
                         ci_level = 0.95, seed = 1L, chunk_rows = 256L,
                         n_threads = 1L, filename = NULL, overwrite = FALSE,
                         type = c("interventional", "conditional"),
                         cond_method = c("kde", "knn"), bw_mult = 1.0,
                         k_min = NULL, k_nn = NULL,
                         clamp = c("none", "univariate", "unconstrained")) {
  scale <- match.arg(scale)
  type <- match.arg(type)
  cond_method <- match.arg(cond_method)
  clamp <- match.arg(clamp)
  schema <- .fesm_explain_object(object, scale, clamp = clamp)
  if (!.fesm_explain_integer(background_boot) || background_boot == 1L) {
    stop("`background_boot` must be zero or an integer of at least two.", call. = FALSE)
  }
  if (!.fesm_explain_integer(seed) || !.fesm_explain_integer(chunk_rows, 1L) ||
      !.fesm_explain_integer(n_threads, 1L)) stop("Invalid seed, chunk_rows or n_threads.", call. = FALSE)
  n_threads <- .fesm_resolve_threads(n_threads)
  if (!is.numeric(ci_level) || length(ci_level) != 1L || !is.finite(ci_level) ||
      ci_level <= 0 || ci_level >= 1) stop("`ci_level` must lie strictly between zero and one.", call. = FALSE)
  for (value in list(return_interactions, overwrite)) {
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop("Logical flags must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(filename) && (!is.character(filename) || length(filename) != 1L || is.na(filename) || !nzchar(filename))) {
    stop("`filename` must be NULL or one non-empty path.", call. = FALSE)
  }
  if (is.list(background) && !is.data.frame(background)) {
    comp_res <- .fesm_shapley_comparison(object, background, newdata, background_weights,
      list(scale = scale, return_interactions = return_interactions,
        background_boot = background_boot, ci_level = ci_level, seed = seed,
        chunk_rows = chunk_rows, n_threads = n_threads, filename = filename, overwrite = overwrite,
        type = type, cond_method = cond_method, bw_mult = bw_mult, k_min = k_min, k_nn = k_nn,
        clamp = clamp))
    comp_res$metadata$prediction_scale <- schema$prediction_scale
    return(.fesm_attach_meta(
      comp_res,
      function_name = "esm_shapley",
      algorithm     = schema$algorithms,
      engine_used   = if (type == "conditional") paste0("shapley_conditional_", cond_method) else "shapley_interventional",
      n_threads     = as.integer(n_threads),
      seed          = if (background_boot > 0L) as.integer(seed) else NA_integer_,
      parity_ref    = .fesm_parity_ver(c("bivrfexact", "kernelshap"))
    ))
  }
  if (is.null(newdata)) newdata <- background
  raster_query <- inherits(newdata, "SpatRaster")
  if (!raster_query && !is.null(filename)) stop("`filename` requires raster queries.", call. = FALSE)
  reference <- .fesm_explain_background(background, background_weights, schema)
  conditional <- .fesm_explain_conditional_config(type, cond_method, bw_mult, k_min, k_nn,
    nrow(reference$data))
  query <- if (raster_query) newdata else .fesm_explain_table(newdata, schema, apply_clamp = TRUE)
  # Honor univariate clamping on RF raster queries by routing through the chunked
  # clamping raster evaluator (.fesm_shapley_raster) when clamp == "univariate".
  if (inherits(object, "esm_fit") && object$algorithm == "rf" &&
      (!raster_query || !identical(clamp, "univariate"))) {
    result <- bivrfexact::bivrf_shapley(object$bundle,
      background = reference$data, newdata = query, background_weights = reference$weights,
      return_interactions = return_interactions, background_boot = background_boot,
      ci_level = ci_level, seed = seed, chunk_rows = chunk_rows, n_threads = n_threads,
      filename = filename, overwrite = overwrite, wopt = list(datatype = "FLT8S"),
      type = type, cond_method = cond_method, bw_mult = bw_mult, k_min = k_min, k_nn = k_nn)
    if (raster_query) {
      names(result$shapley) <- schema$vars
      for (field in c("shapley_se", "shapley_ci_lo", "shapley_ci_hi", "ess",
                      "cond_bandwidth_ratio", "cond_log_density")) {
        if (!is.null(result[[field]])) names(result[[field]]) <- paste0(field, "_", schema$vars)
      }
    }
    result$metadata$scale <- scale
    result$metadata$type <- type
    result$metadata$clamp <- clamp
    result$metadata$algorithm <- "rf"
    result$metadata$background_boot <- as.integer(background_boot)
    result$metadata$background_rows <- reference$rows
    class(result) <- "esm_shapley"
    return(.fesm_attach_meta(
      result,
      function_name = "esm_shapley",
      algorithm     = "rf",
      engine_used   = if (type == "conditional") paste0("bivrf_shapley_conditional_", cond_method) else "bivrf_shapley_interventional",
      n_threads     = as.integer(n_threads),
      seed          = if (background_boot > 0L) as.integer(seed) else NA_integer_,
      parity_ref    = .fesm_parity_ver(c("bivrfexact", "kernelshap"))
    ))
  }
  counts <- fesm_background_counts_cpp(reference$weights, as.integer(background_boot), as.integer(seed))
  prepared <- .fesm_explain_prepare(schema, reference$data, reference$weights, counts, scale, conditional)
  accumulator <- .fesm_explain_accumulator(schema$vars, background_boot)
  if (raster_query) {
    streamed <- .fesm_shapley_raster(prepared, query, schema, accumulator,
      return_interactions, ci_level, chunk_rows, n_threads, filename, overwrite)
    local <- streamed$local
    accumulator <- streamed$accumulator
    baseline <- streamed$baseline
    n_query <- terra::ncell(query)
  } else {
    raw <- .fesm_explain_block(prepared, query, return_interactions, n_threads)
    accumulator <- .fesm_explain_accumulate(accumulator, raw)
    local <- c(list(shapley = raw$shapley, pred = raw$pred,
      interactions = raw$interactions), .fesm_explain_local_extra(raw, ci_level))
    baseline <- raw$baseline
    n_query <- nrow(query)
  }
  result <- c(list(shapley = local$shapley, baseline = baseline, pred = local$pred,
    global_importance = .fesm_explain_global(accumulator, ci_level),
    interactions = local$interactions,
    metadata = list(n_queries = n_query, n_valid = accumulator$count,
      n_bg = nrow(reference$data), background_rows = reference$rows,
      n_models = sum(vapply(prepared$nodes, function(node) node$n_models, integer(1))),
      algorithm = schema$algorithms, prediction_scale = schema$prediction_scale,
      scale = scale, type = type, clamp = clamp,
      background_boot = as.integer(background_boot),
      max_efficiency_err = accumulator$max_efficiency_err)),
    local[intersect(names(local), c("shapley_se", "shapley_ci_lo", "shapley_ci_hi", "ess",
                                    "cond_bandwidth_ratio", "cond_log_density"))])
  if (!is.null(conditional)) result$metadata$conditional <- conditional
  if (background_boot > 0L) {
    result$metadata$ci_level <- ci_level
    result$metadata$seed <- as.integer(seed)
  }
  .fesm_attach_meta(
    structure(result, class = "esm_shapley"),
    function_name = "esm_shapley",
    algorithm     = schema$algorithms,
    engine_used   = if (type == "conditional") paste0("shapley_conditional_", cond_method) else "shapley_interventional",
    n_threads     = as.integer(n_threads),
    seed          = if (background_boot > 0L) as.integer(seed) else NA_integer_,
    parity_ref    = .fesm_parity_ver(c("bivrfexact", "kernelshap"))
  )
}

.fesm_shapley_raster <- function(prepared, query, schema, accumulator,
                                  interactions, ci_level, chunk_rows,
                                  n_threads, filename, overwrite) {
  if (!all(schema$vars %in% names(query))) stop("Query raster is missing model predictors.", call. = FALSE)
  input <- query[[schema$vars]]
  terra::readStart(input)
  on.exit(try(terra::readStop(input), silent = TRUE), add = TRUE)
  output <- NULL
  open <- FALSE
  on.exit(if (open) try(terra::writeStop(output), silent = TRUE), add = TRUE)
  target <- if (is.null(filename)) tempfile("esm-shapley-", tmpdir = terra::terraOptions(print = FALSE)$tempdir, fileext = ".tif") else filename
  fields <- list()
  baseline <- NA_real_
  for (row in seq.int(1L, terra::nrow(input), by = chunk_rows)) {
    rows <- min(chunk_rows, terra::nrow(input) - row + 1L)
    block <- terra::readValues(input, row = row, nrows = rows, dataframe = TRUE)
    block <- .fesm_explain_table(block, schema, apply_clamp = TRUE)
    raw <- .fesm_explain_block(prepared, block, interactions, n_threads)
    extra <- .fesm_explain_local_extra(raw, ci_level)
    local <- c(list(shapley = raw$shapley, pred = matrix(raw$pred, ncol = 1L)),
      if (interactions) list(interactions = raw$interactions), extra)
    values <- do.call(cbind, unname(local))
    if (is.null(output)) {
      layer_names <- character()
      offset <- 0L
      for (name in names(local)) {
        width <- ncol(local[[name]])
        fields[[name]] <- offset + seq_len(width)
        labels <- if (name == "pred") "pred" else if (name == "shapley") schema$vars else
          paste0(name, "_", colnames(local[[name]]))
        layer_names <- c(layer_names, labels)
        offset <- offset + width
      }
      output <- terra::rast(input[[1L]], nlyrs = ncol(values))
      names(output) <- make.unique(layer_names)
      terra::writeStart(output, filename = target, overwrite = overwrite, wopt = list(datatype = "FLT8S"))
      open <- TRUE
    }
    terra::writeValues(output, values, start = row, nrows = rows)
    accumulator <- .fesm_explain_accumulate(accumulator, raw)
    baseline <- raw$baseline
  }
  terra::writeStop(output)
  open <- FALSE
  disk <- terra::rast(target)
  local <- lapply(fields, function(columns) disk[[columns]])
  if (!interactions) local$interactions <- NULL
  list(local = local, accumulator = accumulator, baseline = baseline)
}

#' @export
print.esm_shapley <- function(x, ...) {
  if (inherits(x, "esm_shapley_comparison")) {
    cat(sprintf("<esm_shapley_comparison> %d reference backgrounds\n", length(x$by_background)))
    print(x$contrast, row.names = FALSE)
  } else {
    cat(sprintf("<esm_shapley> %s scale | %d queries | %d background rows\n",
      x$metadata$scale, x$metadata$n_queries, x$metadata$n_bg))
    cat(sprintf("Baseline: %.6g | maximum efficiency error: %.3g\n", x$baseline, x$metadata$max_efficiency_err))
    print(x$global_importance, row.names = FALSE)
  }
  invisible(x)
}

#' @rdname esm_shapley
#' @param x An `esm_shapley` result.
#' @param background_name Reference to display from a comparison result.
#' @param base_size Base font size.
#' @param ... Additional arguments reserved for S3 compatibility.
#' @export
plot.esm_shapley <- function(x, ..., background_name = NULL, base_size = 11) {
  .need_ggplot2()
  if (inherits(x, "esm_shapley_comparison")) {
    if (is.null(background_name)) background_name <- names(x$by_background)[1L]
    if (!background_name %in% names(x$by_background)) stop("Unknown background_name.", call. = FALSE)
    x <- x$by_background[[background_name]]
  }
  data <- x$global_importance
  data$predictor <- factor(data$predictor, levels = rev(data$predictor))
  .data <- ggplot2::.data
  ggplot2::ggplot(data, ggplot2::aes(x = .data[["mean_abs_shap"]], y = .data[["predictor"]])) +
    ggplot2::geom_col(fill = "#315E77", width = 0.7) +
    ggplot2::labs(x = paste0("Mean absolute Shapley value (", x$metadata$scale, ")"), y = NULL) +
    ggplot2::theme_minimal(base_size = base_size)
}