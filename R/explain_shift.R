# Temporal arithmetic is separate from the chosen novelty reference.
.fesm_shift_attributions <- function(interventional, conditional, present, future,
                                     interactions, n_threads) {
  valid <- stats::complete.cases(present) & stats::complete.cases(future)
  present[!valid, ] <- NA
  future[!valid, ] <- NA
  before <- .fesm_explain_block(interventional, present, interactions, n_threads)
  after <- .fesm_explain_block(interventional, future, interactions, n_threads)
  conditioned <- .fesm_explain_block(conditional, future, interactions, n_threads)
  if (!identical(before$baseline, after$baseline)) stop("Shared-background baseline changed between time slices.", call. = FALSE)
  delta <- after$shapley - before$shapley
  delta_prediction <- after$pred - before$pred
  divergence <- rowSums(abs(after$shapley - conditioned$shapley)) / 2
  flip <- rep(NA, nrow(future))
  support <- rep(NA_real_, nrow(future))
  bw_ratio_max <- rep(NA_real_, nrow(future))
  log_dens_min <- rep(NA_real_, nrow(future))
  if (any(valid)) {
    flip[valid] <- max.col(abs(after$shapley[valid, , drop = FALSE]), ties.method = "first") !=
      max.col(abs(conditioned$shapley[valid, , drop = FALSE]), ties.method = "first")
    support[valid] <- apply(conditioned$ess[valid, , drop = FALSE], 1L, function(values) {
      if (all(is.na(values))) NA_real_ else min(values, na.rm = TRUE)
    })
    bw_ratio_max[valid] <- apply(conditioned$cond_bandwidth_ratio[valid, , drop = FALSE], 1L, function(values) {
      if (all(is.na(values))) NA_real_ else max(values, na.rm = TRUE)
    })
    log_dens_min[valid] <- apply(conditioned$cond_log_density[valid, , drop = FALSE], 1L, function(values) {
      if (all(is.na(values))) NA_real_ else min(values, na.rm = TRUE)
    })
  }
  local <- list(delta_pred = delta_prediction, delta_shapley = delta,
    d_ic = divergence, driver_flip = flip, ess_min = support,
    cond_bandwidth_ratio_max = bw_ratio_max, cond_log_density_min = log_dens_min)
  if (interactions) {
    before_conditioned <- .fesm_explain_block(conditional, present, TRUE, n_threads)
    local$delta_conditional <- conditioned$shapley - before_conditioned$shapley
    local$delta_interactions <- after$interactions - before$interactions
    local$delta_conditional_interactions <- conditioned$interactions - before_conditioned$interactions
  }
  list(local = local, valid = valid, baseline = before$baseline,
    max_efficiency_err = if (any(valid)) max(abs(rowSums(delta[valid, , drop = FALSE]) - delta_prediction[valid])) else 0)
}

.fesm_shift_zone_levels <- function() c("Analogue", "Type2_Combinatorial", "Type1_Univariate")

.fesm_shift_summary_new <- function() {
  zones <- .fesm_shift_zone_levels()
  data.frame(zone = zones, n = integer(length(zones)), delta_pred = 0,
    d_ic = 0, driver_flip = 0, ess_min = 0, ess_n = integer(length(zones)))
}

.fesm_shift_summary_add <- function(summary, local, zones) {
  for (index in seq_len(nrow(summary))) {
    selected <- which(!is.na(zones) & zones == index & is.finite(local$delta_pred))
    summary$n[index] <- summary$n[index] + length(selected)
    for (field in c("delta_pred", "d_ic", "driver_flip")) {
      summary[index, field] <- summary[index, field] + sum(local[[field]][selected])
    }
    support <- local$ess_min[selected]
    support <- support[is.finite(support)]
    summary$ess_min[index] <- summary$ess_min[index] + sum(support)
    summary$ess_n[index] <- summary$ess_n[index] + length(support)
  }
  summary
}

.fesm_shift_summary_finish <- function(summary) {
  data.frame(zone = summary$zone, n = summary$n,
    mean_delta_pred = ifelse(summary$n > 0L, summary$delta_pred / summary$n, NA_real_),
    mean_d_ic = ifelse(summary$n > 0L, summary$d_ic / summary$n, NA_real_),
    driver_flip_rate = ifelse(summary$n > 0L, summary$driver_flip / summary$n, NA_real_),
    mean_ess_min = ifelse(summary$ess_n > 0L, summary$ess_min / summary$ess_n, NA_real_))
}
.fesm_shift_stream <- function(present, future, schema, interventional, conditional,
                               evaluate_novelty, interactions, chunk_rows, n_threads) {
  present <- present[[schema$vars]]
  future <- future[[schema$vars]]
  terra::readStart(present)
  on.exit(try(terra::readStop(present), silent = TRUE), add = TRUE)
  terra::readStart(future)
  on.exit(try(terra::readStop(future), silent = TRUE), add = TRUE)
  target <- tempfile("esm-shift-", tmpdir = terra::terraOptions(print = FALSE)$tempdir, fileext = ".tif")
  output <- NULL
  open <- FALSE
  on.exit(if (open) try(terra::writeStop(output), silent = TRUE), add = TRUE)
  fields <- list()
  summary <- .fesm_shift_summary_new()
  error <- 0
  valid_count <- 0L
  baseline <- NA_real_
  for (row in seq.int(1L, terra::nrow(present), by = chunk_rows)) {
    rows <- min(chunk_rows, terra::nrow(present) - row + 1L)
    before <- .fesm_explain_table(terra::readValues(present, row = row, nrows = rows, dataframe = TRUE), schema)
    after <- .fesm_explain_table(terra::readValues(future, row = row, nrows = rows, dataframe = TRUE), schema)
    before_pred <- .fesm_explain_clamp_df(before, schema)
    after_pred <- .fesm_explain_clamp_df(after, schema)
    block <- .fesm_shift_attributions(interventional, conditional, before_pred, after_pred, interactions, n_threads)
    after[!block$valid, ] <- NA
    novelty <- evaluate_novelty(after, row, rows)
    local <- c(block$local, novelty)
    summary <- .fesm_shift_summary_add(summary, block$local, novelty$zone)
    error <- max(error, block$max_efficiency_err)
    valid_count <- valid_count + sum(block$valid)
    baseline <- block$baseline
    matrices <- lapply(local, function(value) if (is.matrix(value)) value else matrix(value, ncol = 1L))
    values <- do.call(cbind, unname(matrices))
    if (is.null(output)) {
      offset <- 0L
      layer_names <- character()
      for (name in names(matrices)) {
        width <- ncol(matrices[[name]])
        fields[[name]] <- offset + seq_len(width)
        suffix <- colnames(matrices[[name]])
        labels <- if (is.null(suffix)) name else paste0(name, "_", suffix)
        layer_names <- c(layer_names, labels)
        offset <- offset + width
      }
      output <- terra::rast(present[[1L]], nlyrs = ncol(values))
      names(output) <- make.unique(layer_names)
      terra::writeStart(output, filename = target, wopt = list(datatype = "FLT8S"))
      open <- TRUE
    }
    terra::writeValues(output, values, start = row, nrows = rows)
  }
  terra::writeStop(output)
  open <- FALSE
  disk <- terra::rast(target)
  list(local = lapply(fields, function(columns) disk[[columns]]), baseline = baseline,
    summary = .fesm_shift_summary_finish(summary), n_valid = valid_count,
    max_efficiency_err = error)
}
#' @export
print.esm_explain_shift <- function(x, ...) {
  cat(sprintf("<esm_explain_shift> %s scale | %d paired queries | %d valid\n",
    x$metadata$scale, x$metadata$n_queries, x$metadata$n_valid))
  cat(sprintf("Shared baseline: %.6g | maximum temporal efficiency error: %.3g\n",
    x$baseline, x$metadata$max_temporal_efficiency_err))
  print(x$zone_summary, row.names = FALSE)
  invisible(x)
}

#' @rdname esm_explain_shift
#' @param x An `esm_explain_shift` result.
#' @param base_size Base font size.
#' @param ... Additional arguments reserved for S3 compatibility.
#' @export
plot.esm_explain_shift <- function(x, ..., base_size = 11) {
  .need_ggplot2()
  data <- x$zone_summary[x$zone_summary$n > 0L, , drop = FALSE]
  if (!nrow(data)) stop("No valid ExDet-classified queries are available for the zone plot.", call. = FALSE)
  data$zone <- factor(data$zone, levels = rev(.fesm_shift_zone_levels()))
  .data <- ggplot2::.data
  ggplot2::ggplot(data, ggplot2::aes(x = .data[["mean_d_ic"]], y = .data[["zone"]])) +
    ggplot2::geom_col(fill = "#315E77", width = 0.7) +
    ggplot2::labs(x = paste0("Mean interventional-conditional divergence (", x$metadata$scale, ")"),
      y = NULL, caption = "Future attribution divergence; means over valid paired rows or cells.") +
    ggplot2::theme_minimal(base_size = base_size)
}
# Prepare once so AOA's reference distances and threshold are not recalculated
# for each raster block. Public routines retain their established estimators.
.fesm_shift_novelty <- function(reference, future, metrics, chunk_rows, n_threads) {
  variables <- names(reference)[vapply(reference, is.numeric, logical(1))]
  if (length(metrics) && !length(variables)) {
    stop("Novelty diagnostics require continuous numeric predictors; use novelty_metrics = character() for attribution only.", call. = FALSE)
  }
  calibration <- reference[, variables, drop = FALSE]
  raster <- inherits(future, "SpatRaster")
  aoa <- NULL
  aoa_tmp_file <- NULL
  cache <- new.env(parent = emptyenv())
  if ("aoa" %in% metrics) {
    arguments <- list(train = calibration, newdata = future, vars = variables,
      weights = rep(1, length(variables)), folds = NULL, chunk_rows = chunk_rows,
      n_threads = n_threads)
    if (raster) {
      aoa_tmp_file <- tempfile("esm-shift-aoa-", tmpdir = terra::terraOptions(print = FALSE)$tempdir, fileext = ".tif")
      arguments$filename <- aoa_tmp_file
      arguments$wopt <- list(datatype = "FLT8S")
    }
    aoa <- do.call(esm_aoa, arguments)
  }
  evaluate <- function(query, row = NULL, rows = NULL) {
    n_query <- nrow(query)
    valid <- stats::complete.cases(query)
    local <- list(zone = rep(NA_integer_, n_query))
    numeric_query <- query[, variables, drop = FALSE]
    if ("shape" %in% metrics) local$Shape <- esm_calc_shape(calibration, numeric_query,
      cache_env = cache, metric = "euclidean", n_threads = n_threads)
    if ("exdet" %in% metrics) {
      # Empty data frames have no rows for the legacy novelty input validator.
      if (n_query) {
        result <- esm_calc_exdet(calibration, numeric_query, n_threads = n_threads)
        local$ExDet <- as.numeric(result$exdet)
        local$NT1 <- as.numeric(result$nt1)
        local$NT2 <- as.numeric(result$nt2)
        local$zone <- match(result$class, c("Analogous", "Type2_Correlation", "Type1_Univariate"))
      } else {
        local$ExDet <- local$NT1 <- local$NT2 <- numeric()
      }
    }
    if ("aoa" %in% metrics) {
      if (raster) {
        values <- terra::readValues(aoa$raster, row = row, nrows = rows, mat = TRUE)
        local$DI <- values[, 1L]
        local$AOA <- values[, 2L]
      } else {
        local$DI <- aoa$DI
        local$AOA <- aoa$AOA
      }
    }
    for (field in names(local)) local[[field]][!valid] <- NA
    local
  }
  metadata <- list(reference = "shared_background", n_bg = nrow(reference),
    vars = variables, omitted_categorical_vars = setdiff(names(reference), variables),
    metrics = metrics, zone_classifier = if ("exdet" %in% metrics) "ExDet" else "none",
    shape_metric = if ("shape" %in% metrics) "euclidean" else NULL,
    exdet_ridge = if ("exdet" %in% metrics) 1e-8 else NULL)
  if (!is.null(aoa)) metadata$aoa <- list(calibration = "leave_one_out", predictor_weights = "uniform",
    weights = aoa$weights, threshold = aoa$threshold, d_bar = aoa$d_bar,
    scale_center = aoa$scale_center, scale_sd = aoa$scale_sd)
  list(evaluate = evaluate, aoa_raster = if (raster && !is.null(aoa)) aoa$raster else NULL,
    aoa_file = aoa_tmp_file, metadata = metadata)
}

.fesm_shift_result <- function(local, baseline, summary, metadata, raster) {
  zone <- local$zone
  if (raster) {
    levels(zone) <- data.frame(value = seq_along(.fesm_shift_zone_levels()), zone = .fesm_shift_zone_levels())
    names(zone) <- "zone"
  } else zone <- factor(.fesm_shift_zone_levels()[zone], levels = .fesm_shift_zone_levels())
  novelty <- list()
  if (!is.null(local$Shape)) novelty$Shape <- local$Shape
  if (!is.null(local$ExDet)) {
    novelty_class <- local$zone
    labels <- c("Analogous", "Type2_Correlation", "Type1_Univariate")
    if (raster) {
      levels(novelty_class) <- data.frame(value = seq_along(labels), novelty_class = labels)
      names(novelty_class) <- "ExDet_class"
    } else novelty_class <- labels[novelty_class]
    novelty$ExDet <- list(exdet = local$ExDet, nt1 = local$NT1, nt2 = local$NT2, class = novelty_class)
  }
  if (!is.null(local$AOA)) novelty$AOA <- list(DI = local$DI, AOA = local$AOA)
  fields <- c("delta_pred", "delta_shapley", "d_ic", "driver_flip", "ess_min",
    "cond_bandwidth_ratio_max", "cond_log_density_min",
    "delta_conditional", "delta_interactions", "delta_conditional_interactions")
  structure(c(local[intersect(fields, names(local))], list(baseline = baseline,
    novelty = novelty, zone = zone, zone_summary = summary, metadata = metadata)), class = "esm_explain_shift")
}

#' Explain Temporal Prediction and Attribution Shifts
#'
#' Decomposes aligned present-to-future prediction changes using a shared empirical
#' background, and compares interventional and conditional future attributions.
#' @param object An `esm_fit` or linear `esm_ensemble`.
#' @param present_env,future_env Aligned `data.frame`s (paired by row position) or
#'   `SpatRaster`s with identical grid geometry, CRS and model predictor names.
#' @param background Shared reference, defaulting to `present_env`. Complete rows
#'   define both attribution and novelty calibration. Raster references are read
#'   in full without implicit subsampling.
#' @param scale Response or supported link scale, as in [esm_shapley()].
#' @param cond_method Adaptive Gaussian KDE or exact one-dimensional kNN, with
#'   the default bandwidth and neighbour settings of [esm_shapley()].
#' @param novelty_metrics Any subset of `"shape"`, `"exdet"`, `"aoa"`.
#'   `character()` computes attribution diagnostics alone. Zone classification
#'   and zone summaries require `"exdet"`; otherwise zones are missing and
#'   summary counts are zero.
#' @param return_interactions Also return conditional temporal attributions and
#'   interventional/conditional pairwise interaction shifts.
#' @param chunk_rows Positive number of raster rows per block. Raster output
#'   streams to double-precision temporary GeoTIFFs in terra's temporary directory.
#' @param n_threads Positive number of OpenMP threads.
#' @param clamp Extrapolation clamping mode (`"none"`, `"univariate"`, or
#'   `"unconstrained"`), applied strictly to model attribution evaluation while
#'   leaving novelty diagnostics (`Shape`, `ExDet`, `AOA`) on raw unclipped
#'   transfer predictors.
#' @details A single shared background makes the interventional baseline identical
#'   between time slices. `delta_shapley` sums to `delta_pred`, subject to rounding.
#'   Future divergence is half the L1 distance between the two attribution vectors.
#'   `driver_flip` compares their largest absolute attribution, resolving ties by
#'   model predictor order. `ess_min` is the minimum weight-concentration
#'   effective sample size (`1 / sum(w^2)`) over contributing predictors; because
#'   adaptive KDE bandwidths widen in extrapolation tails, `ess_min` measures
#'   weight concentration. It cannot establish empirical environmental support and can
#'   approach `n_bg` far outside calibration support. Always pair `ess_min` with
#'   `cond_bandwidth_ratio_max` (maximum `d_k / h_fixed` across contributing
#'   predictors), `cond_log_density_min` (minimum fixed-bandwidth log kernel
#'   mass across contributing predictors), and the novelty diagnostics (`Shape`,
#'   `ExDet`, `AOA`). Missing predictors in either date mask both dates.
#'
#'   All novelty diagnostics use this same supplied background and its continuous
#'   numeric predictors. Categorical predictors remain in attributions and are
#'   listed as omitted from novelty in metadata. Shape uses `metric = "euclidean"`.
#'   ExDet uses its default ridge (`1e-8`). AOA uses
#'   uniform predictor weights and leave-one-out reference distances, independently
#'   of fitted-model variable contributions and CV folds. This is background-based
#'   applicability; [esm_aoa()] separately supports model-based CV calibration.
#'
#'   Zones are `Type1_Univariate` when ExDet NT1 is negative,
#'   `Type2_Combinatorial` when NT1 is non-negative and NT2 exceeds one, and
#'   `Analogue` otherwise, following ExDet's finite-value handling. Raw ExDet
#'   class labels remain available in `novelty$ExDet$class`. Zone summaries contain
#'   counts and means over valid paired rows/cells; empty zones have missing means.
#'   Attribution divergence describes sensitivity to the reference dependence
#'   structure and does not establish a causal ecological mechanism.
#' @return An `esm_explain_shift` list with `delta_pred`, `delta_shapley`, `d_ic`,
#'   `driver_flip`, `ess_min`, `cond_bandwidth_ratio_max`,
#'   `cond_log_density_min`, `baseline`, `novelty`, `zone`, `zone_summary` and
#'   `metadata`. Local fields are vectors/matrices or aligned rasters. Optional
#'   fields are `delta_conditional`, `delta_interactions` and
#'   `delta_conditional_interactions`. Raster `driver_flip` uses 0/1 values.
#' @references
#' Lundberg, S. M. & Lee, S.-I. (2017). A unified approach to interpreting model
#' predictions. *Advances in Neural Information Processing Systems*, 30,
#' 4765-4774.
#' <https://proceedings.neurips.cc/paper/2017/hash/8a20a8621978632d76c43dfd28b67767-Abstract.html>.
#'
#' Aas, K., Jullum, M. & Løland, A. (2021). Explaining individual predictions
#' when features are dependent: More accurate approximations to Shapley values.
#' *Artificial Intelligence*, 298, 103502.
#' <https://doi.org/10.1016/j.artint.2021.103502>.
#' @export
esm_explain_shift <- function(object, present_env, future_env, background = present_env,
                              scale = c("response", "link"), cond_method = c("kde", "knn"),
                              novelty_metrics = c("shape", "exdet", "aoa"),
                              return_interactions = FALSE, chunk_rows = 256L, n_threads = 1L,
                              clamp = c("none", "univariate", "unconstrained")) {
  scale <- match.arg(scale)
  cond_method <- match.arg(cond_method)
  clamp <- match.arg(clamp)
  schema <- .fesm_explain_object(object, scale, clamp = clamp)
  if (!is.character(novelty_metrics) || anyNA(novelty_metrics) ||
      any(!novelty_metrics %in% c("shape", "exdet", "aoa"))) stop("Unknown novelty_metrics.", call. = FALSE)
  novelty_metrics <- unique(novelty_metrics)
  if (!.fesm_explain_integer(chunk_rows, 1L) || !.fesm_explain_integer(n_threads, 1L)) {
    stop("`chunk_rows` and `n_threads` must be positive integers.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(n_threads)
  if (!is.logical(return_interactions) || length(return_interactions) != 1L || is.na(return_interactions)) {
    stop("`return_interactions` must be TRUE or FALSE.", call. = FALSE)
  }
  raster <- inherits(present_env, "SpatRaster")
  if (raster != inherits(future_env, "SpatRaster")) stop("Both time slices must have the same input type.", call. = FALSE)
  if (raster) {
    if (!all(schema$vars %in% names(present_env)) || !all(schema$vars %in% names(future_env))) stop("Missing model predictors.", call. = FALSE)
    if (!isTRUE(terra::compareGeom(present_env[[1L]], future_env[[1L]], stopOnError = FALSE)) ||
        !identical(as.vector(terra::ext(present_env)), as.vector(terra::ext(future_env))) ||
        terra::nrow(present_env) != terra::nrow(future_env) || terra::ncol(present_env) != terra::ncol(future_env)) {
      stop("Present and future rasters must have identical grid geometry and CRS.", call. = FALSE)
    }
    present <- present_env
    future <- future_env
    n_query <- terra::ncell(present)
  } else {
    present <- .fesm_explain_table(present_env, schema)
    future <- .fesm_explain_table(future_env, schema)
    if (nrow(present) != nrow(future)) stop("Present and future tables must have the same number of aligned rows.", call. = FALSE)
    n_query <- nrow(present)
  }
  reference <- .fesm_explain_background(background, NULL, schema)
  counts <- matrix(numeric(), nrow(reference$data), 0L)
  interventional <- .fesm_explain_prepare(schema, reference$data, reference$weights, counts, scale)
  config <- .fesm_explain_conditional_config("conditional", cond_method, 1.0, NULL, NULL, nrow(reference$data))
  conditional <- .fesm_explain_prepare(schema, reference$data, reference$weights, counts, scale, config)
  novelty <- .fesm_shift_novelty(reference$data, future, novelty_metrics, chunk_rows, n_threads)
  if (!is.null(novelty$aoa_raster)) {
    terra::readStart(novelty$aoa_raster)
    on.exit({
      try(terra::readStop(novelty$aoa_raster), silent = TRUE)
      if (!is.null(novelty$aoa_file) && file.exists(novelty$aoa_file)) {
        try(unlink(novelty$aoa_file, force = TRUE), silent = TRUE)
      }
    }, add = TRUE)
  }
  if (raster) {
    result <- .fesm_shift_stream(present, future, schema, interventional, conditional,
      novelty$evaluate, return_interactions, chunk_rows, n_threads)
  } else {
    before_pred <- .fesm_explain_clamp_df(present, schema)
    after_pred <- .fesm_explain_clamp_df(future, schema)
    block <- .fesm_shift_attributions(interventional, conditional, before_pred, after_pred, return_interactions, n_threads)
    future[!block$valid, ] <- NA
    extra <- novelty$evaluate(future)
    result <- list(local = c(block$local, extra), baseline = block$baseline,
      summary = .fesm_shift_summary_finish(.fesm_shift_summary_add(.fesm_shift_summary_new(), block$local, extra$zone)),
      n_valid = sum(block$valid), max_efficiency_err = block$max_efficiency_err)
  }
  metadata <- list(n_queries = n_query, n_valid = result$n_valid, scale = scale, clamp = clamp,
    algorithm = schema$algorithms, vars = schema$vars, n_bg = nrow(reference$data),
    background_rows = reference$rows, conditional = config,
    max_temporal_efficiency_err = result$max_efficiency_err, novelty = novelty$metadata)
  out_shift <- .fesm_shift_result(result$local, result$baseline, result$summary, metadata, raster)
  .fesm_attach_meta(
    out_shift,
    function_name = "esm_explain_shift",
    algorithm     = schema$algorithms,
    engine_used   = paste0("shift_", cond_method),
    n_threads     = as.integer(n_threads),
    seed          = NA_integer_,
    parity_ref    = "Velazco et al. (2024); Mesgaran et al. (2014); Meyer & Pebesma (2021)",
    extra         = list(scale = scale, novelty_metrics = novelty_metrics)
  )
}
