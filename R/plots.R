# Internal check for suggested ggplot2
.need_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required for diagnostic plotting. Install it with `install.packages('ggplot2')`.",
      call. = FALSE
    )
  }
}

#' Plot Pooled Cross-Validated ESM Performance Metrics
#'
#' Generates a clean, region-agnostic `ggplot2` summary of pooled out-of-fold
#' performance metrics (`AUC`, `Somers_D`, `MaxTSS`, `CBI`, `SBI`, etc.) from
#' an `"esm_eval"`, a list of `"esm_eval"` objects, an `"esm_study"`, or a
#' metrics `data.frame`.
#'
#' @param x An `"esm_eval"`, `"esm_study"`, list of `"esm_eval"`, or metrics
#'   `data.frame`.
#' @param metrics Character vector of metric columns to display.
#' @param palette Optional named or unnamed character vector of fill colors.
#' @param base_size Base font size for `ggplot2::theme_minimal()` (default `11`).
#'
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Allouche, O., Tsoar, A. & Kadmon, R. (2006). Assessing the accuracy of
#' species distribution models: prevalence, kappa and the true skill statistic
#' (TSS). *Journal of Applied Ecology*, 43(6), 1223-1232.
#' <https://doi.org/10.1111/j.1365-2664.2006.01214.x>.
#' @keywords internal
esm_plot_eval <- function(
  x,
  metrics = c("AUC", "Somers_D", "MaxTSS", "CBI", "SBI"),
  palette = NULL,
  base_size = 11
) {
  .need_ggplot2()
  df <- if (inherits(x, "esm_eval")) {
    x$metrics
  } else if (inherits(x, "esm_study")) {
    x$eval_summary
  } else if (is.list(x) && !is.data.frame(x)) {
    do.call(rbind, lapply(x, `[[`, "metrics"))
  } else if (is.data.frame(x)) {
    x
  } else {
    stop("Unsupported input for `esm_plot_eval()`.", call. = FALSE)
  }

  keep_m <- intersect(metrics, names(df))
  if (length(keep_m) == 0L) {
    stop("None of the requested `metrics` columns were found.", call. = FALSE)
  }

  long_list <- lapply(keep_m, function(m) {
    data.frame(metric = m, value = as.numeric(df[[m]]), stringsAsFactors = FALSE)
  })
  long_df <- do.call(rbind, long_list)
  long_df <- long_df[is.finite(long_df$value), , drop = FALSE]
  long_df$metric <- factor(long_df$metric, levels = keep_m)

  .data <- ggplot2::.data
  if (nrow(df) == 1L) {
    p <- ggplot2::ggplot(
      long_df,
      ggplot2::aes(x = .data[["metric"]], y = .data[["value"]], fill = .data[["metric"]])
    ) +
      ggplot2::geom_col(width = 0.65, show.legend = FALSE) +
      ggplot2::coord_cartesian(ylim = c(min(0, min(long_df$value) - 0.05), 1.02))
  } else {
    p <- ggplot2::ggplot(
      long_df,
      ggplot2::aes(x = .data[["metric"]], y = .data[["value"]], fill = .data[["metric"]])
    ) +
      ggplot2::geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA, show.legend = FALSE) +
      ggplot2::geom_jitter(width = 0.14, size = 1.6, alpha = 0.6, show.legend = FALSE)
  }

  if (!is.null(palette)) {
    p <- p + ggplot2::scale_fill_manual(values = palette)
  }
  p +
    ggplot2::labs(x = NULL, y = "Pooled OOF Score", title = "RF-ESM Cross-Validated Performance") +
    ggplot2::theme_minimal(base_size = base_size)
}

#' Plot Predictor Variable Importance Shares
#'
#' Generates a horizontal bar/lollipop chart of ensemble-weighted predictor
#' importance shares (`importance_pct`) from an `"esm_fit"`, `"esm_study"`, or
#' `var_contrib` `data.frame`.
#'
#' @param x An `"esm_fit"`, `"esm_study"`, or `var_contrib` `data.frame`.
#' @param top_n Maximum number of top predictors to display (default `15L`).
#' @param fill Bar fill color (default `"#2B6CB0"`).
#' @param base_size Base font size (default `11`).
#'
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming
#' limitations of modelling rare species by using ensembles of small models.
#' *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#' @keywords internal
esm_plot_vi <- function(x, top_n = 15L, fill = "#2B6CB0", base_size = 11) {
  .need_ggplot2()
  df <- if (inherits(x, "esm_fit")) {
    x$var_contrib
  } else if (inherits(x, "esm_study")) {
    x$var_contrib
  } else if (is.data.frame(x)) {
    x
  } else {
    stop("Unsupported input for `esm_plot_vi()`.", call. = FALSE)
  }
  if (!all(c("variable", "importance_pct") %in% names(df))) {
    stop("Input must contain `variable` and `importance_pct` columns.", call. = FALSE)
  }

  agg <- stats::aggregate(importance_pct ~ variable, data = df, FUN = function(z) {
    mean(z, na.rm = TRUE)
  })
  agg <- agg[order(agg$importance_pct, decreasing = TRUE), , drop = FALSE]
  agg <- utils::head(agg, max(1L, as.integer(top_n)))
  agg$variable <- factor(agg$variable, levels = rev(agg$variable))

  .data <- ggplot2::.data
  ggplot2::ggplot(agg, ggplot2::aes(x = .data[["variable"]], y = .data[["importance_pct"]])) +
    ggplot2::geom_col(fill = fill, width = 0.7) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = NULL,
      y = "Mean Importance Share (%)",
      title = "RF-ESM Predictor Importance"
    ) +
    ggplot2::theme_minimal(base_size = base_size)
}

#' Plot Multi-Scenario / Multi-Scale Species Range Change (SRC)
#'
#' @param x An `"esm_projection"`, `"esm_study"`, or `src_summary` `data.frame`.
#' @param metric Column to plot: `"SRC_FullDisp"` (default), `"SRC_NoDisp"`,
#'   `"PercLoss"`, or `"PercGain"`.
#' @param exclude_baseline Optional baseline scenario name to drop from plot.
#' @param base_size Base font size (default `11`).
#'
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Thuiller, W., Lavorel, S., Araújo, M. B., Sykes, M. T. & Prentice, I. C.
#' (2005). Climate change threats to plant diversity in Europe. *Proceedings of
#' the National Academy of Sciences*, 102(23), 8245-8250.
#' <https://doi.org/10.1073/pnas.0409902102>.
#' @keywords internal
esm_plot_src <- function(x, metric = "SRC_FullDisp", exclude_baseline = NULL, base_size = 11) {
  .need_ggplot2()
  df <- if (inherits(x, "esm_projection")) {
    if (is.null(exclude_baseline)) {
      exclude_baseline <- x$baseline
    }
    x$src_summary
  } else if (inherits(x, "esm_study")) {
    x$src_summary
  } else if (is.data.frame(x)) {
    x
  } else {
    stop("Unsupported input for `esm_plot_src()`.", call. = FALSE)
  }

  if (!(metric %in% names(df))) {
    stop(sprintf("Metric column '%s' not found.", metric), call. = FALSE)
  }
  if (!is.null(exclude_baseline) && "scenario" %in% names(df)) {
    df_sub <- df[df$scenario != exclude_baseline, , drop = FALSE]
    if (nrow(df_sub) > 0L) df <- df_sub
  }
  df <- df[is.finite(df[[metric]]), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No finite SRC values to plot.", call. = FALSE)
  }

  .data <- ggplot2::.data
  n_sp <- length(unique(df$species))
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data[["scenario"]], y = .data[[metric]], fill = .data[["scale"]])
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey45")

  if (n_sp <= 2L) {
    p <- p + ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.65)
  } else {
    p <- p +
      ggplot2::geom_boxplot(
        position = ggplot2::position_dodge(width = 0.75),
        alpha = 0.8,
        outlier.size = 1.2
      )
  }

  if ("regime" %in% names(df) && length(unique(df$regime)) > 1L) {
    p <- p + ggplot2::facet_wrap(~regime, scales = "free_y")
  }

  p +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = NULL,
      y = paste0(metric, " (%)"),
      fill = "Scale",
      title = "Projected Species Range Change"
    ) +
    ggplot2::theme_minimal(base_size = base_size)
}

#' Plot 9-Level Sign-Fixed Factorial Driver Interaction Composition
#'
#' @param x An `"esm_factorial"` object returned by [esm_calc_factorial()], or
#'   its `$summary` `data.frame`.
#' @param palette Optional named character vector of colors for the 9 classes.
#' @param base_size Base font size (default `11`).
#'
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Piggott, J. J., Townsend, C. R. & Matthaei, C. D. (2015). Reconceptualizing
#' synergism and antagonism among multiple stressors. *Ecology and Evolution*,
#' 5(7), 1538-1547. <https://doi.org/10.1002/ece3.1465>.
#' @keywords internal
esm_plot_factorial <- function(x, palette = NULL, base_size = 11) {
  .need_ggplot2()
  df <- if (inherits(x, "esm_factorial")) x$summary else as.data.frame(x)
  if (!all(c("class", "pct") %in% names(df))) {
    stop(
      "Input must be an `esm_factorial` object or contain `class` and `pct` columns.",
      call. = FALSE
    )
  }
  df$class <- factor(df$class, levels = rev(as.character(df$class)))

  if (is.null(palette)) {
    cls_names <- levels(df$class)
    base_cols <- c(
      "#999999",
      "#0072B2",
      "#E69F00",
      "#009E73",
      "#F0E442",
      "#D55E00",
      "#CC79A7",
      "#56B4E9",
      "#4D4D4D"
    )
    palette <- stats::setNames(rev(base_cols[seq_along(cls_names)]), cls_names)
  }

  .data <- ggplot2::.data
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data[["class"]], y = .data[["pct"]], fill = .data[["class"]])
  ) +
    ggplot2::geom_col(width = 0.72, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = NULL,
      y = "Domain Area (%)",
      title = "Factorial Driver Interaction Decomposition"
    ) +
    ggplot2::theme_minimal(base_size = base_size)
}

#' Plot Suitability Calibration Reliability Diagram
#'
#' Plots observed sampled presence proportion versus mean predicted suitability
#' across equal-width `[0, 1]` suitability bins from an `"esm_eval"` object,
#' with the 1:1 diagonal and point size scaled by bin sample size.
#'
#' @details
#' For presence–pseudo-absence models (especially with Valavi down-sampling or
#' arbitrary PA ratios), predicted values represent relative suitability on
#' `[0, 1]`. They do not estimate prevalence-calibrated occurrence probabilities.
#' The diagram evaluates calibration relative to the sampled presence/PA pool.
#'
#' @param eval_obj An `"esm_eval"` object from [esm_evaluate()].
#' @param base_size Base font size (default `11`).
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Guo, C., Pleiss, G., Sun, Y. & Weinberger, K. Q. (2017). On calibration of
#' modern neural networks. *Proceedings of Machine Learning Research*, 70,
#' 1321-1330. <https://proceedings.mlr.press/v70/guo17a.html>.
#' @keywords internal
esm_plot_calibration <- function(eval_obj, base_size = 11) {
  .need_ggplot2()
  if (!inherits(eval_obj, "esm_eval") || is.null(eval_obj$calibration_bins)) {
    stop("`eval_obj` must be an `esm_eval` object with `$calibration_bins`.", call. = FALSE)
  }
  cb <- eval_obj$calibration_bins
  cb <- cb[cb$n > 0L & is.finite(cb$mean_pred) & is.finite(cb$obs_freq), , drop = FALSE]
  if (nrow(cb) == 0L) {
    stop("No populated calibration bins to plot.", call. = FALSE)
  }
  m <- eval_obj$metrics
  sub_txt <- sprintf(
    "ECE = %.3f | MCE = %.3f | Brier = %.3f | Tjur R2 = %.3f",
    m$ECE,
    m$MCE,
    m$Brier,
    m$Tjur_R2
  )
  ref_band <- data.frame(x = c(0, 1), ymin = c(0, 0.9), ymax = c(0.1, 1))
  .data <- ggplot2::.data
  ggplot2::ggplot(cb, ggplot2::aes(x = .data[["mean_pred"]], y = .data[["obs_freq"]])) +
    ggplot2::geom_ribbon(
      data = ref_band,
      ggplot2::aes(x = .data[["x"]], ymin = .data[["ymin"]], ymax = .data[["ymax"]]),
      inherit.aes = FALSE,
      fill = "#E2E8F0",
      alpha = 0.45
    ) +
    ggplot2::geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      colour = "#475569",
      linewidth = 0.55
    ) +
    ggplot2::geom_line(colour = "#1B4F72", linewidth = 0.95) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data[["n"]]),
      shape = 21,
      fill = "#1B4F72",
      colour = "#FFFFFF",
      stroke = 0.7,
      alpha = 0.92
    ) +
    ggplot2::scale_size_continuous(range = c(2.5, 6.2), name = "Bin n") +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Mean predicted suitability",
      y = "Observed presence proportion",
      title = "OOF calibration reliability diagram",
      subtitle = sub_txt
    ) +
    .fesm_theme_light(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
      legend.position = "right"
    )
}

#' Plot Raes & ter Steege Null-Model ESM Significance Test
#'
#' Visualizes the empirical null distribution of a chosen metric alongside the
#' observed ESM score and finite Monte Carlo tail proportion (k + 1) / (n + 1).
#' Of n finite null scores, k fall at or beyond the observed value in the
#' lower tail for OR10 or the upper tail for discrimination metrics, allowing
#' a numerical tolerance of 1e-12.
#'
#' @param null_obj An `"esm_null_test"` object returned by [esm_null_test()].
#' @param metric Metric column to display (`"AUC"`, `"MaxTSS"`, `"CBI"`, or
#'   `"AUC_PR"`, `"Somers_D"`, or `"OR10"`).
#' @param base_size Base font size (default `11`).
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Raes, N. & ter Steege, H. (2007). A null-model for significance testing of
#' presence-only species distribution models. *Ecography*, 30(5), 727-736.
#' <https://doi.org/10.1111/j.2007.0906-7590.05041.x>.
#' @param algorithm Algorithm to plot from a multi-algorithm null result.
#' @keywords internal
esm_plot_null <- function(
  null_obj,
  metric = c("AUC", "MaxTSS", "CBI", "AUC_PR", "Somers_D", "OR10"),
  base_size = 11,
  algorithm = NULL
) {
  if (!is.null(null_obj$by_algorithm)) {
    if (
      is.null(algorithm) || length(algorithm) != 1L || !algorithm %in% names(null_obj$by_algorithm)
    ) {
      stop("For a multi-algorithm null result, select one member with `algorithm`.", call. = FALSE)
    }
    null_obj <- null_obj$by_algorithm[[algorithm]]
  }
  .need_ggplot2()
  if (!inherits(null_obj, "esm_null_test")) {
    stop("`null_obj` must be an `esm_null_test` object.", call. = FALSE)
  }
  metric <- match.arg(metric)
  vals <- null_obj$null_dist[[metric]]
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) {
    stop("No finite null-replicate values available for plotting.", call. = FALSE)
  }
  row_s <- null_obj$summary[null_obj$summary$metric == metric, , drop = FALSE]
  obs_v <- row_s$observed[1L]
  sub_txt <- sprintf(
    "Observed = %.3f | Null mean = %.3f | z = %.2f | p = %.4f (n_rep = %d)",
    obs_v,
    row_s$null_mean[1L],
    row_s$z_score[1L],
    row_s$p_value[1L],
    nrow(null_obj$null_dist)
  )
  sub_txt <- paste0(sub_txt, if (metric == "OR10") " | lower-tail test" else " | upper-tail test")
  df <- data.frame(val = vals)
  .data <- ggplot2::.data
  ggplot2::ggplot(df, ggplot2::aes(x = .data[["val"]])) +
    ggplot2::geom_histogram(
      bins = min(25L, max(8L, floor(length(vals) / 3L))),
      fill = "#A0AEC0",
      colour = "white",
      alpha = 0.85
    ) +
    ggplot2::geom_vline(
      xintercept = obs_v,
      colour = "#C53030",
      linewidth = 1.0,
      linetype = "solid"
    ) +
    ggplot2::labs(
      x = metric,
      y = "Null Replicates",
      title = sprintf("Null-Model ESM Test (%s)", metric),
      subtitle = sub_txt
    ) +
    ggplot2::theme_minimal(base_size = base_size)
}

#' Plot Cross-Validation Spatial Folds and Nearest-Neighbour Distance Matching (`Gij` vs `Gcv`)
#'
#' Visualizes the spatial fold layout of an `"esm_folds"` object alongside the
#' empirical cumulative distribution functions (ECDFs) of prediction-to-training
#' nearest-neighbour distances (\eqn{G_{ij}}) versus CV-validation-to-training
#' nearest-neighbour distances (\eqn{G_{\text{cv}}}) and their Wasserstein-1
#' distance \eqn{W}, following Linnenbrink et al. (2024) / `CAST::plot_geodist()`.
#'
#' @param folds An `"esm_folds"` object from [esm_make_folds()].
#' @param dataset An `"esm_dataset"` providing observation coordinates (`$coords`)
#'   and presence/PA labels (`$y`).
#' @param pred_coords Optional 2-column numeric matrix/data.frame of transfer /
#'   prediction-domain coordinates for \eqn{G_{ij}}. When `NULL`, uses all
#'   unique coordinates in `dataset$coords`.
#' @param replicate Integer PA replicate index to plot (default `1L`).
#' @param is_lonlat Optional logical indicating lon/lat geographic coordinates
#'   (auto-inferred from coordinate bounds when `NULL`).
#' @param base_size Base font size for `ggplot2::theme_minimal()` (default `11`).
#'
#' @return A `ggplot` (or `patchwork` 2-panel composite when `patchwork` is
#'   installed).
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Roberts, D. R., Bahn, V., Ciuti, S., Boyce, M. S., Elith, J.,
#' Guillera-Arroita, G., Hauenstein, S., Lahoz-Monfort, J. J., Schröder, B.,
#' Thuiller, W., Warton, D. I., Wintle, B. A., Hartig, F. & Dormann, C. F.
#' (2017). Cross-validation strategies for data with temporal, spatial,
#' hierarchical, or phylogenetic structure. *Ecography*, 40(8), 913-929.
#' <https://doi.org/10.1111/ecog.02881>.
#' @keywords internal
esm_plot_folds <- function(
  folds,
  dataset,
  pred_coords = NULL,
  replicate = 1L,
  is_lonlat = NULL,
  base_size = 11
) {
  .need_ggplot2()
  if (!inherits(folds, "esm_folds")) {
    stop("`folds` must be an `esm_folds` object.", call. = FALSE)
  }
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  }
  r <- max(1L, min(folds$n_replicates, as.integer(replicate)))
  cm <- folds$calib_list[[r]]
  rows <- attr(cm, "row_idx")
  if (is.null(rows)) {
    rows <- seq_len(nrow(cm))
  }
  xy <- as.matrix(dataset$coords[rows, c("x", "y"), drop = FALSE])
  yr <- dataset$y[rows]

  if (is.null(is_lonlat)) {
    is_lonlat <- all(abs(xy[, 1L]) <= 180, na.rm = TRUE) && all(abs(xy[, 2L]) <= 90, na.rm = TRUE)
  }

  fold_id <- apply(!cm, 1L, function(z) {
    w <- which(z)
    if (length(w) == 0L) NA_integer_ else w[1L]
  })
  df_pts <- data.frame(
    x = xy[, 1L],
    y = xy[, 2L],
    fold = factor(ifelse(is.na(fold_id), "TrainOnly", paste0("F", fold_id))),
    type = factor(
      ifelse(yr == 1L, "Presence", "Pseudo-absence"),
      levels = c("Presence", "Pseudo-absence")
    ),
    stringsAsFactors = FALSE
  )

  gcv_list <- lapply(seq_len(ncol(cm)), function(s) {
    tr <- which(cm[, s])
    te <- which(!cm[, s])
    if (length(tr) == 0L || length(te) == 0L) {
      return(numeric(0))
    }
    min_dist_to_set_cpp(
      xy[te, 1L],
      xy[te, 2L],
      xy[tr, 1L],
      xy[tr, 2L],
      is_lonlat = is_lonlat,
      n_threads = 1L
    )
  })
  d_cv <- unlist(gcv_list, use.names = FALSE)
  d_cv <- d_cv[is.finite(d_cv)]

  p_xy <- if (is.null(pred_coords)) {
    as.matrix(dataset$coords[, c("x", "y"), drop = FALSE])
  } else {
    as.matrix(pred_coords[, 1:2, drop = FALSE])
  }
  if (nrow(p_xy) > 2000L) {
    idx_s <- seq.int(1L, nrow(p_xy), length.out = 2000L)
    p_xy <- p_xy[unique(round(idx_s)), , drop = FALSE]
  }
  d_ij <- min_dist_to_set_cpp(
    p_xy[, 1L],
    p_xy[, 2L],
    xy[, 1L],
    xy[, 2L],
    is_lonlat = is_lonlat,
    n_threads = 1L
  )
  d_ij <- d_ij[is.finite(d_ij)]

  w_dist <- NA_real_
  if (length(d_cv) > 1L && length(d_ij) > 1L) {
    qs <- seq(0, 1, length.out = 201L)
    w_dist <- mean(abs(
      stats::quantile(d_cv, probs = qs, names = FALSE) -
        stats::quantile(d_ij, probs = qs, names = FALSE)
    ))
  }

  scale_div <- if (max(c(d_cv, d_ij), 0) > 2000) 1000.0 else 1.0
  unit_lbl <- if (scale_div == 1000.0) "km" else "m"

  fold_pal <- rep(
    c("#1B4F72", "#C85A32", "#117A65", "#7D3C98", "#D9822B", "#2E86AB", "#B03A2E", "#5D6D7E"),
    length.out = length(levels(df_pts$fold))
  )
  method_lbl <- switch(
    folds$method_used,
    spatial_block = "Spatial block",
    spatial_block_opt = "Block-grid heuristic",
    knndm = "kNNDM",
    env_block = "Environmental block",
    stratified_kfold = "Stratified k-fold",
    spatial_buffer = "Spatial buffer",
    folds$method_used
  )
  .data <- ggplot2::.data
  p_map <- ggplot2::ggplot(
    df_pts,
    ggplot2::aes(
      x = .data[["x"]],
      y = .data[["y"]],
      colour = .data[["fold"]],
      shape = .data[["type"]]
    )
  ) +
    ggplot2::geom_point(size = 2.3, alpha = 0.88) +
    ggplot2::scale_colour_manual(values = fold_pal, name = "Fold") +
    ggplot2::scale_shape_manual(values = c("Presence" = 16L, "Pseudo-absence" = 17L), name = NULL) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      x = "Easting",
      y = "Northing",
      title = sprintf("%s (k = %d)", method_lbl, ncol(cm))
    ) +
    .fesm_theme_light(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45)
    )

  ecdf_df <- rbind(
    data.frame(
      dist = d_ij / scale_div,
      curve = "Prediction-to-Train (Gij)",
      stringsAsFactors = FALSE
    ),
    data.frame(dist = d_cv / scale_div, curve = "CV-to-Train (Gcv)", stringsAsFactors = FALSE)
  )
  p_ecdf <- ggplot2::ggplot(ecdf_df, ggplot2::aes(x = .data[["dist"]], colour = .data[["curve"]])) +
    ggplot2::stat_ecdf(linewidth = 0.95) +
    ggplot2::scale_colour_manual(
      values = c("Prediction-to-Train (Gij)" = "#117A65", "CV-to-Train (Gcv)" = "#1B4F72")
    ) +
    ggplot2::labs(
      x = sprintf("Nearest-neighbour distance (%s)", unit_lbl),
      y = "Cumulative proportion (ECDF)",
      colour = NULL,
      title = "Spatial transfer vs. CV distance",
      subtitle = if (is.finite(w_dist)) {
        sprintf("Wasserstein W = %.2f %s", w_dist / scale_div, unit_lbl)
      } else {
        NULL
      }
    ) +
    .fesm_theme_light(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
      legend.position = "bottom"
    )

  if (requireNamespace("patchwork", quietly = TRUE)) {
    return(patchwork::wrap_plots(p_map, p_ecdf, ncol = 2L))
  }
  p_ecdf
}

#' Plot PCA-env Niche Overlap & COUE Dynamics Contours
#'
#' Visualizes a fitted `"esm_niche_overlap"` object in 2D PCA-env space with
#' colorblind-safe COUE niche dynamic fills (`Unfilling`, `Stability`,
#' `Expansion`) and density contour lines for both entities.
#'
#' @param niche_obj An `"esm_niche_overlap"` object returned by
#'   [esm_niche_overlap()].
#' @param labels Length-2 character vector of labels for entity 1 and entity 2
#'   (default `c("Entity 1", "Entity 2")`).
#' @param base_size Base font size for `ggplot2::theme_minimal()` (default `11`).
#'
#' @return A `ggplot` object.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Broennimann, O., Fitzpatrick, M. C., Pearman, P. B., Petitpierre, B.,
#' Pellissier, L., Yoccoz, N. G., Thuiller, W., Fortin, M.-J., Randin, C.,
#' Zimmermann, N. E., Graham, C. H. & Guisan, A. (2012). Measuring ecological
#' niche overlap from occurrence and spatial environmental data. *Global Ecology
#' and Biogeography*, 21(4), 481-497.
#' <https://doi.org/10.1111/j.1466-8238.2011.00698.x>.
#' @keywords internal
esm_plot_niche <- function(niche_obj, labels = c("Entity 1", "Entity 2"), base_size = 11) {
  .need_ggplot2()
  if (!inherits(niche_obj, "esm_niche_overlap")) {
    stop("`niche_obj` must be an `esm_niche_overlap` object.", call. = FALSE)
  }
  z1 <- as.matrix(niche_obj$z1)
  z2 <- as.matrix(niche_obj$z2)
  R <- nrow(z1)
  g <- expand.grid(pc1 = seq_len(R), pc2 = seq_len(R))
  v1 <- as.numeric(z1)
  v2 <- as.numeric(z2)
  thr1 <- max(v1, na.rm = TRUE) * 0.05
  thr2 <- max(v2, na.rm = TRUE) * 0.05
  o1 <- v1 > thr1
  o2 <- v2 > thr2
  zone <- rep("Background", length(v1))
  zone[o1 & !o2] <- paste0("Unfilling (", labels[1L], " only)")
  zone[o1 & o2] <- "Stability (Overlap)"
  zone[!o1 & o2] <- paste0("Expansion (", labels[2L], " only)")
  levs <- c(
    paste0("Unfilling (", labels[1L], " only)"),
    "Stability (Overlap)",
    paste0("Expansion (", labels[2L], " only)"),
    "Background"
  )
  g$zone <- factor(zone, levels = levs)
  g$z1 <- v1
  g$z2 <- v2

  pal <- stats::setNames(c("#56B4E9", "#009E73", "#D55E00", "#F7F7F7"), levs)
  ve <- 100 * niche_obj$pca_var_explained
  sub_txt <- sprintf(
    "Schoener D = %.3f | Hellinger I = %.3f | Unfilling = %.2f | Stability = %.2f | Expansion = %.2f",
    niche_obj$D,
    niche_obj$I,
    niche_obj$coue["unfilling"],
    niche_obj$coue["stability"],
    niche_obj$coue["expansion"]
  )

  .data <- ggplot2::.data
  ggplot2::ggplot(g, ggplot2::aes(x = .data[["pc1"]], y = .data[["pc2"]])) +
    ggplot2::geom_raster(ggplot2::aes(fill = .data[["zone"]]), interpolate = FALSE) +
    ggplot2::geom_contour(
      ggplot2::aes(z = .data[["z1"]]),
      bins = 4L,
      colour = "#0E468A",
      linewidth = 0.45,
      alpha = 0.8
    ) +
    ggplot2::geom_contour(
      ggplot2::aes(z = .data[["z2"]]),
      bins = 4L,
      colour = "#A63603",
      linewidth = 0.45,
      linetype = "dashed",
      alpha = 0.85
    ) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(
      x = sprintf("PCA-env Axis 1 (%.1f%%)", ve[1L]),
      y = sprintf("PCA-env Axis 2 (%.1f%%)", ve[2L]),
      fill = "COUE Zone",
      title = sprintf("PCA-env Niche Overlap: %s vs %s", labels[1L], labels[2L]),
      subtitle = sub_txt
    ) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom")
}
