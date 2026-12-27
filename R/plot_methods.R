#' Plot ESM Evaluation, Fits, Projections and Diagnostics
#'
#' Diagnostic plotting uses S3 dispatch on fitted pipeline objects. The
#' calculations and plot options of the former flat helpers are retained.
#' `ggplot2` is required only when a plot is requested.
#'
#' @param x An ESM evaluation, folds, fit, ensemble, projection, null-test,
#'   variance-partition or niche-overlap object.
#' @param type Diagnostic to display, selected from the choices for the class.
#' @param ... Additional options passed to the selected plotting helper.
#' @param data Optional replacement summary data for metrics or projection
#'   plots, or a named list of overlap objects for niche-shift comparisons.
#'   For extrapolation maps, supply the `SpatRaster` from
#'   [esm_calc_shape()]. The pipeline object itself is used by default.
#' @param view Extrapolation display: `"auto"`, `"map"`, `"univar_comb"`,
#'   or `"density"`. Used only with `type = "extrapolation"`.
#' @details
#' Evaluation plots accept `metrics`, `palette` and `base_size` for metrics,
#' or `base_size` for calibration. Folds require `dataset`, with optional
#' `pred_coords`, `replicate`, `is_lonlat` and `base_size`.
#'
#' Fit and ensemble plots accept `top_n`, `fill` and `base_size` for `"vi"`.
#' Both partial-dependence displays accept `vars`, `data`, `n_grid`,
#' `n_threads`, `base_size` and `base_family`; `"pdp"` also accepts `max_bg`
#' and `rug`, while `"bpdp"` accepts `show_points`.
#'
#' Projection plots accept `metric`, `exclude_baseline` and `base_size`.
#' The `"src_density"` display also accepts `group_col`, `quantiles` and
#' `base_family`. Extrapolation accepts `shape_cutoffs`, `cap_quantile`,
#' `base_size` and `base_family`.
#'
#' Null-test plots accept `metric` and `base_size`. Variance-partition plots
#' accept `type = "sequential"` or `"type2"` and `base_size`. Niche contours
#' accept `labels` and `base_size`; niche-shift plots accept `base_size` and
#' `base_family`. No model is refitted by these methods.
#' @return A `ggplot` object, or a combined folds plot when `patchwork` is
#'   installed. The underlying data and geometry match the original helpers.
#' @name esm_plots
NULL

#' @rdname esm_plots
#' @method plot esm_eval
#' @export
plot.esm_eval <- function(x, type = c("metrics", "calibration"), ..., data = NULL) {
  type <- match.arg(type)
  if (type == "calibration") return(esm_plot_calibration(x, ...))
  esm_plot_eval(if (is.null(data)) x else data, ...)
}

#' @rdname esm_plots
#' @method plot esm_folds
#' @export
plot.esm_folds <- function(x, ...) {
  esm_plot_folds(x, ...)
}

#' @rdname esm_plots
#' @method plot esm_fit
#' @export
plot.esm_fit <- function(x, type = c("vi", "pdp", "bpdp"), ...) {
  type <- match.arg(type)
  switch(type,
    vi = esm_plot_vi(x$var_contrib, ...),
    pdp = esm_plot_pdp(x, ...),
    bpdp = esm_plot_bpdp(x, ...)
  )
}

#' @rdname esm_plots
#' @method plot esm_ensemble
#' @export
plot.esm_ensemble <- plot.esm_fit

#' @rdname esm_plots
#' @method plot esm_projection
#' @export
plot.esm_projection <- function(x,
                                type = c("src", "src_density", "extrapolation"),
                                ..., data = NULL,
                                view = c("auto", "map", "univar_comb", "density")) {
  type <- match.arg(type)
  target <- if (is.null(data)) x else data
  switch(type,
    src = esm_plot_src(target, ...),
    src_density = esm_plot_src_density(target, ...),
    extrapolation = esm_plot_extrapolation(target, type = match.arg(view), ...)
  )
}

#' @rdname esm_plots
#' @method plot esm_null_test
#' @export
plot.esm_null_test <- function(x, ...) {
  esm_plot_null(x, ...)
}

#' @rdname esm_plots
#' @method plot esm_variance_partition
#' @export
plot.esm_variance_partition <- function(x, ...) {
  esm_plot_variance(x, ...)
}

#' @rdname esm_plots
#' @method plot esm_niche_overlap
#' @export
plot.esm_niche_overlap <- function(x, type = c("shift", "contour"), ..., data = NULL) {
  type <- match.arg(type)
  if (type == "shift") {
    summaries <- if (is.null(data)) list(Overlap = x) else data
    return(esm_plot_niche_shift(summaries, ...))
  }
  if (!is.null(data)) stop("`data` is only used for niche-shift comparisons.", call. = FALSE)
  esm_plot_niche(x, ...)
}

#' @rdname esm_plots
#' @method plot esm_geo_null
#' @export
plot.esm_geo_null <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.0.0) to plot `esm_geo_null` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}

#' @rdname esm_plots
#' @method plot esm_rangebreak
#' @export
plot.esm_rangebreak <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.0.0) to plot `esm_rangebreak` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}

#' @rdname esm_plots
#' @method plot esm_ellipsoid_overlap
#' @export
plot.esm_ellipsoid_overlap <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.0.0) to plot `esm_ellipsoid_overlap` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}
