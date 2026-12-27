# Evaluation strips and denominator-aware niche summaries.

#' @noRd
.fesm_strip_models_v070 <- function(fit, models, include_consensus, consensus_method) {
  if (!is.null(fit) && !is.null(models)) stop("Supply either `fit` or `models`.", call. = FALSE)
  input <- if (is.null(models)) fit else models
  if (inherits(input, "esm_multi_fit")) input <- input$fits
  if (inherits(input, "esm_fit") || inherits(input, "esm_ensemble")) {
    label <- if (inherits(input, "esm_fit")) input[["algorithm"]] %||% "rf" else paste0("consensus_", input$method)
    input <- stats::setNames(list(input), label)
  }
  input <- .fesm_compare_models_v070(input)
  if (include_consensus && length(input) > 1L && all(vapply(input, inherits, logical(1), "esm_fit"))) {
    label <- paste0("consensus_", consensus_method)
    if (label %in% names(input)) stop("Consensus name collides with a model label.", call. = FALSE)
    input[[label]] <- esm_ensemble(input, method = consensus_method)
  }
  input
}

#' @noRd
.fesm_strip_sources_v070 <- function(models) {
  sources <- list()
  index <- lapply(models, function(model) {
    constituents <- if (inherits(model, "esm_ensemble")) model$fits else list(model)
    vapply(constituents, function(candidate) {
      matches <- which(vapply(sources, identical, logical(1), candidate))
      if (length(matches)) return(matches[1L])
      sources[[length(sources) + 1L]] <<- candidate
      length(sources)
    }, integer(1))
  })
  list(models = sources, index = index)
}

#' Compiled One-Dimensional Evaluation Strips
#'
#' Varies one numeric predictor while fixing the others at a calibration
#' summary. All focal grids and conditioning cases are concatenated for one
#' prediction call per unique constituent model. Consensus curves reuse those
#' predictions. Non-focal factors remain at their modal calibration level.
#'
#' @details Quartile curves hold all other numeric predictors jointly at their
#' lower or upper calibration quartile. The ribbon spans those two curves even
#' when they cross; it is a conditioning range, not a confidence interval or a
#' distribution of predictions. Evaluation strips describe conditional model
#' responses and may include combinations poorly represented in calibration.
#'
#' @param fit An `esm_fit`, `esm_ensemble`, `esm_multi_fit`, or named model list.
#' @param models Optional alias for `fit`.
#' @param data Optional calibration data.frame or `esm_dataset`.
#' @param vars Numeric focal predictors; defaults to all numeric predictors.
#' @param var_labels Named character vector of display labels for focal
#'   predictors. Unspecified predictors retain their identifiers.
#' @param legend_rows Positive number of rows for the model key (default two).
#' @param n_grid Number of equally spaced values across each calibration range.
#' @param fixed_var Summary used to fix non-focal numeric predictors.
#' @param quantiles `NULL` or `c(0.25, 0.75)` for the two quartile curves.
#' @param rug Display calibration presence ticks when aligned responses exist.
#' @param n_threads Positive integer prediction thread count.
#' @param base_size,base_family Plot text size and font family. Palatino Linotype
#'   is the Windows default.
#' @param consensus_method Rule for the optional consensus overlay.
#' @param include_consensus Add a consensus when the input contains multiple fits.
#' @param transfer_env Optional transfer/future environmental data (`data.frame`,
#'   matrix, or `terra::SpatRaster`) used to extend focal response sweeps into
#'   non-analog transfer ranges and overlay training-vs-transfer environmental
#'   densities (Pinilla-Buitrago et al., 2026).
#' @param compare_clamp Logical; if `TRUE`, evaluates and compares both
#'   `"unconstrained"` (solid) and `"univariate"` clamped (dashed) response
#'   curves across the focal sweep range (default `FALSE`).
#' @param show_density Logical; if `TRUE` and `transfer_env` is supplied,
#'   overlays scaled kernel density curves comparing calibration vs. transfer
#'   distributions along each focal predictor (default `!is.null(transfer_env)`).
#' @param curve_type Response curve conditioning rule: `"marginal"` (default,
#'   Type 1 evaluation strip fixing other predictors at `fixed_var`) or
#'   `"conditional"` (Type 2 partial-dependence average over observed
#'   calibration profiles).
#' @param clamp Single clamping mode (`"none"`, `"univariate"`, or
#'   `"unconstrained"`) used when `compare_clamp = FALSE` (default `"none"`).
#' @return An `esm_eval_strip` with `$data` (`variable`, `value`, `model`,
#'   `suitability`, optional `q25`/`q75`, optional `clamp_mode`), `$plot`,
#'   `$grid`, `$grid_index`, `$rug_data`, `$cal_bounds`, optional
#'   `$density_data`, and `$provenance`.
#' @references
#' Elith, J., Ferrier, S., Huettmann, F. & Leathwick, J. (2005). The evaluation
#' strip: A new and robust method for plotting predicted responses from species
#' distribution models. *Ecological Modelling*, 186(3), 280-289.
#' <https://doi.org/10.1016/j.ecolmodel.2004.12.007>.
#'
#' Pinilla-Buitrago, G. E., Kass, J. M. & Anderson, R. P. (2026). Extrapolation
#' strategy matters when transferring ecological niche models: new visualization
#' tools for informed decisions. *Ecography*, 2026(9), e08590.
#' <https://doi.org/10.1002/ecog.08590>.
#'
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(7)
#'   env <- data.frame(x1 = rnorm(60), x2 = rnorm(60))
#'   ds <- structure(list(env_data = env, y = rep(0:1, 30),
#'     coords = data.frame(x = 1:60, y = rep(1:6, 10)),
#'     pa_table = matrix(TRUE, 60, 1), provenance = list(is_lonlat = FALSE)),
#'     class = "esm_dataset")
#'   folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3)
#'   fit <- esm_fit(ds, folds = folds, algorithm = "glm", weighting = "equal")
#'   strips <- esm_eval_strip(
#'     fit, n_grid = 15, quantiles = c(0.25, 0.75)
#'   )
#'   head(strips$data[, c("variable", "value", "model", "suitability")])
#' }
#' @export
esm_eval_strip <- function(fit = NULL, models = NULL, data = NULL, vars = NULL,
    n_grid = 50L, fixed_var = c("median", "mean", "min", "max"), quantiles = NULL,
    rug = TRUE, n_threads = 1L, base_size = 11, base_family = NULL,
    consensus_method = "weighted_mean", include_consensus = TRUE,
    transfer_env = NULL, compare_clamp = FALSE,
    show_density = !is.null(transfer_env),
    curve_type = c("marginal", "conditional"),
    clamp = c("none", "univariate", "unconstrained"),
    var_labels = NULL, legend_rows = 2L) {
  .need_ggplot2()
  fixed_var <- match.arg(fixed_var)
  curve_type <- match.arg(curve_type)
  clamp <- match.arg(clamp)
  for (name in c("n_grid", "n_threads")) {
    value <- get(name)
    minimum <- if (name == "n_grid") 2L else 1L
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
        value != as.integer(value) || value < minimum) stop("Invalid `", name, "`.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(n_threads)
  for (name in c("rug", "include_consensus", "compare_clamp", "show_density")) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(quantiles) && !identical(as.numeric(quantiles), c(0.25, 0.75))) stop("`quantiles` must be NULL or c(0.25, 0.75).", call. = FALSE)
  rules <- c("weighted_mean", "mean", "median", "committee", "mean_thr", "mean_sup")
  consensus_method <- match.arg(consensus_method, rules)
  entries <- .fesm_strip_models_v070(fit, models, include_consensus, consensus_method)
  sources <- .fesm_strip_sources_v070(entries)
  reference <- sources$models[[1L]]
  calibration <- .fesm_resolve_cal_data(reference, data)
  predictors <- reference$vars
  numeric_vars <- predictors[vapply(calibration[predictors], is.numeric, logical(1))]
  if (is.null(vars)) vars <- numeric_vars
  if (!length(vars) || anyNA(vars) || anyDuplicated(vars) || any(!vars %in% numeric_vars)) stop("`vars` must identify unique numeric focal predictors.", call. = FALSE)

  # Optional transfer environment extraction & sentinel range guard
  transfer_df <- NULL
  if (!is.null(transfer_env)) {
    if (inherits(transfer_env, "SpatRaster")) {
      miss_t <- setdiff(vars, names(transfer_env))
      if (length(miss_t) > 0L) stop("`transfer_env` SpatRaster missing focal predictor(s): ", paste(miss_t, collapse = ", "), call. = FALSE)
      transfer_df <- terra::values(transfer_env[[vars]], dataframe = TRUE)
    } else if (is.data.frame(transfer_env) || is.matrix(transfer_env)) {
      transfer_df <- as.data.frame(transfer_env)
      miss_t <- setdiff(vars, names(transfer_df))
      if (length(miss_t) > 0L) stop("`transfer_env` missing focal predictor(s): ", paste(miss_t, collapse = ", "), call. = FALSE)
    } else {
      stop("`transfer_env` must be NULL, a `data.frame`, matrix, or `terra::SpatRaster`.", call. = FALSE)
    }
  }

  fixed <- lower <- upper <- vector("list", length(predictors))
  names(fixed) <- names(lower) <- names(upper) <- predictors
  modes <- character()
  for (variable in predictors) {
    values <- calibration[[variable]]
    if (variable %in% numeric_vars) {
      values <- values[is.finite(values)]
      if (!length(values)) stop("No finite calibration values for `", variable, "`.", call. = FALSE)
      fixed[[variable]] <- switch(fixed_var, median = stats::median(values), mean = mean(values), min = min(values), max = max(values))
      lower[[variable]] <- as.numeric(stats::quantile(values, 0.25))
      upper[[variable]] <- as.numeric(stats::quantile(values, 0.75))
    } else {
      counts <- table(as.character(values), useNA = "no")
      if (!length(counts)) stop("No observed factor levels for `", variable, "`.", call. = FALSE)
      mode <- names(counts)[which.max(counts)]
      fixed[[variable]] <- lower[[variable]] <- upper[[variable]] <- mode
      modes[variable] <- mode
    }
  }

  cal_bounds <- data.frame(
    variable = factor(vars, levels = vars),
    cal_min  = vapply(vars, function(v) min(calibration[[v]][is.finite(calibration[[v]])]), numeric(1)),
    cal_max  = vapply(vars, function(v) max(calibration[[v]][is.finite(calibration[[v]])]), numeric(1)),
    stringsAsFactors = FALSE
  )

  sweep_ranges <- lapply(seq_along(vars), function(idx) {
    v <- vars[idx]
    c_lo <- cal_bounds$cal_min[idx]
    c_hi <- cal_bounds$cal_max[idx]
    c_span <- max(c_hi - c_lo, 1e-12)
    if (!is.null(transfer_df)) {
      tv <- as.numeric(transfer_df[[v]])
      tv <- tv[is.finite(tv)]
      if (length(tv) > 0L) {
        t_lo <- min(tv); t_hi <- max(tv)
        t_span <- t_hi - t_lo
        if ((t_span / c_span) > 100 || (max(abs(c(t_lo, t_hi))) > 1e4 && max(abs(c(c_lo, c_hi))) < 1e3)) {
          warning(sprintf("Extreme range ratio detected in `transfer_env` for '%s' ([%.3g, %.3g] vs calibration [%.3g, %.3g]); check for un-NA'd nodata sentinels (e.g., -9999).",
                          v, t_lo, t_hi, c_lo, c_hi), call. = FALSE)
        }
        return(c(min(c_lo, t_lo), max(c_hi, t_hi)))
      }
    }
    c(c_lo, c_hi)
  })
  names(sweep_ranges) <- vars

  conditions <- c("fixed", if (!is.null(quantiles) && identical(curve_type, "marginal")) c("q25", "q75"))
  conditioning <- list(fixed = fixed, q25 = lower, q75 = upper)
  clamp_modes <- if (isTRUE(compare_clamp)) c("unconstrained", "univariate") else clamp

  # Build prediction grids for marginal (Type 1) or conditional PDP (Type 2)
  if (identical(curve_type, "marginal")) {
    grids <- indices <- list()
    for (variable in vars) {
      limits <- sweep_ranges[[variable]]
      focal <- seq(limits[1], limits[2], length.out = n_grid)
      for (condition in conditions) {
        part <- calibration[rep(1L, n_grid), predictors, drop = FALSE]
        for (other in predictors) part[[other]][] <- conditioning[[condition]][[other]]
        part[[variable]] <- focal
        grids[[length(grids) + 1L]] <- part
        indices[[length(indices) + 1L]] <- data.frame(variable = variable, value = focal, condition = condition)
      }
    }
    grid <- do.call(rbind, grids)
    grid_index <- do.call(rbind, indices)
    rownames(grid) <- rownames(grid_index) <- NULL
    eval_grid_preds <- function(cl_mode) {
      preds <- lapply(sources$models, function(model) as.numeric(.fesm_predict_any_chunk(model, grid, n_threads = n_threads, clamp = cl_mode)))
      if (any(lengths(preds) != nrow(grid))) stop("Unexpected prediction length.", call. = FALSE)
      central <- grid_index$condition == "fixed"
      do.call(rbind, lapply(seq_along(entries), function(i) {
        model <- entries[[i]]
        values <- if (inherits(model, "esm_ensemble")) .fesm_combine_consensus(
          preds[sources$index[[i]]], method = model$method, weights = model$weights,
          thresholds = model$alg_thresholds, return_sd = FALSE) else preds[[sources$index[[i]][1L]]]
        result <- data.frame(variable = grid_index$variable[central], value = grid_index$value[central],
                             model = names(entries)[i], suitability = as.numeric(values[central]),
                             stringsAsFactors = FALSE)
        if (!is.null(quantiles)) {
          result$q25 <- as.numeric(values[grid_index$condition == "q25"])
          result$q75 <- as.numeric(values[grid_index$condition == "q75"])
          result$conditioning_min <- pmin(result$q25, result$q75)
          result$conditioning_max <- pmax(result$q25, result$q75)
        }
        if (isTRUE(compare_clamp)) result$clamp_mode <- cl_mode
        result
      }))
    }
  } else {
    # Type 2 conditional / partial-dependence marginalization over deterministic calibration rows
    cal_ok <- calibration[stats::complete.cases(calibration[, predictors, drop = FALSE]), predictors, drop = FALSE]
    if (nrow(cal_ok) == 0L) stop("No complete calibration rows available for `curve_type = 'conditional'`.", call. = FALSE)
    n_ref <- min(nrow(cal_ok), 150L)
    ref_idx <- unique(as.integer(round(seq(1, nrow(cal_ok), length.out = n_ref))))
    cal_sub <- cal_ok[ref_idx, predictors, drop = FALSE]
    n_sub <- nrow(cal_sub)
    grids <- indices <- list()
    for (variable in vars) {
      limits <- sweep_ranges[[variable]]
      focal <- seq(limits[1], limits[2], length.out = n_grid)
      part <- cal_sub[rep(seq_len(n_sub), times = n_grid), predictors, drop = FALSE]
      part[[variable]] <- rep(focal, each = n_sub)
      grids[[length(grids) + 1L]] <- part
      indices[[length(indices) + 1L]] <- data.frame(variable = variable, value = rep(focal, each = n_sub),
                                                    grid_pos = rep(seq_len(n_grid), each = n_sub),
                                                    stringsAsFactors = FALSE)
    }
    grid <- do.call(rbind, grids)
    grid_index <- do.call(rbind, indices)
    rownames(grid) <- rownames(grid_index) <- NULL
    eval_grid_preds <- function(cl_mode) {
      preds <- lapply(sources$models, function(model) as.numeric(.fesm_predict_any_chunk(model, grid, n_threads = n_threads, clamp = cl_mode)))
      do.call(rbind, lapply(seq_along(entries), function(i) {
        model <- entries[[i]]
        values <- if (inherits(model, "esm_ensemble")) .fesm_combine_consensus(
          preds[sources$index[[i]]], method = model$method, weights = model$weights,
          thresholds = model$alg_thresholds, return_sd = FALSE) else preds[[sources$index[[i]][1L]]]
        do.call(rbind, lapply(vars, function(v) {
          sel <- grid_index$variable == v
          mat_v <- matrix(values[sel], nrow = n_sub, ncol = n_grid)
          f_v <- seq(sweep_ranges[[v]][1], sweep_ranges[[v]][2], length.out = n_grid)
          res_v <- data.frame(variable = v, value = f_v, model = names(entries)[i],
                              suitability = colMeans(mat_v, na.rm = TRUE),
                              stringsAsFactors = FALSE)
          if (isTRUE(compare_clamp)) res_v$clamp_mode <- cl_mode
          res_v
        }))
      }))
    }
  }

  plot_data <- do.call(rbind, lapply(clamp_modes, eval_grid_preds))
  plot_data$variable <- factor(plot_data$variable, levels = vars)
  plot_data$model <- factor(plot_data$model, levels = names(entries))
  if (isTRUE(compare_clamp)) {
    plot_data$clamp_mode <- factor(plot_data$clamp_mode, levels = c("unconstrained", "univariate"))
  }

  # Optional calibration vs transfer density overlay (Audit B5 constant-column bw > 0 guard)
  density_data <- NULL
  if (isTRUE(show_density) && !is.null(transfer_df)) {
    safe_kde <- function(vec, from_x, to_x, vname, src_lbl) {
      vec <- as.numeric(vec)
      vec <- vec[is.finite(vec)]
      if (length(vec) == 0L) return(NULL)
      span <- max(to_x - from_x, 1e-6)
      if (length(vec) < 2L || stats::sd(vec) <= 1e-12) {
        mu <- mean(vec)
        bw_use <- max(1e-6, 0.015 * span)
        xg <- seq(from_x, to_x, length.out = 128L)
        yg <- stats::dnorm(xg, mean = mu, sd = bw_use)
      } else {
        d <- stats::density(vec, from = from_x, to = to_x, n = 128L)
        xg <- d$x; yg <- d$y
      }
      ym <- max(yg, na.rm = TRUE)
      y_scaled <- if (is.finite(ym) && ym > 0) 0.24 * (yg / ym) else rep(0.0, length(yg))
      data.frame(variable = vname, value = xg, density_raw = yg,
                 density_scaled = y_scaled, source = src_lbl, stringsAsFactors = FALSE)
    }
    dens_list <- list()
    for (v in vars) {
      lim <- sweep_ranges[[v]]
      d_cal <- safe_kde(calibration[[v]], lim[1], lim[2], v, "Calibration")
      d_tr  <- safe_kde(transfer_df[[v]], lim[1], lim[2], v, "Transfer")
      if (!is.null(d_cal)) dens_list[[length(dens_list) + 1L]] <- d_cal
      if (!is.null(d_tr))  dens_list[[length(dens_list) + 1L]] <- d_tr
    }
    if (length(dens_list) > 0L) {
      density_data <- do.call(rbind, dens_list)
      density_data$variable <- factor(density_data$variable, levels = vars)
      density_data$source <- factor(density_data$source, levels = c("Calibration", "Transfer"))
    }
  }
  response <- if (is.null(data)) reference$y else if (inherits(data, "esm_dataset")) data$y else NULL
  rug_data <- data.frame(variable = character(), value = numeric())
  if (rug && length(response) == nrow(calibration)) {
    rug_data <- do.call(rbind, lapply(vars, function(variable) {
      values <- calibration[[variable]]
      keep <- !is.na(response) & response == 1L & is.finite(values)
      data.frame(variable = variable, value = values[keep])
    }))
    rug_data$variable <- factor(rug_data$variable, levels = vars)
  }
  .data <- ggplot2::.data
  mod_names <- names(entries)
  is_cons <- vapply(entries, inherits, logical(1), "esm_ensemble")
  pretty_labels <- stats::setNames(.fesm_pretty_model_label(mod_names), mod_names)
  base_pal <- c("#1B4F72", "#C85A32", "#117A65", "#7D3C98", "#D9822B",
                "#2E86AB", "#B03A2E", "#5B7B3A", "#5D6D7E", "#8B4513")
  col_vals <- stats::setNames(character(length(mod_names)), mod_names)
  non_cons_idx <- which(!is_cons)
  cons_idx <- which(is_cons)
  if (length(non_cons_idx)) {
    col_vals[non_cons_idx] <- rep(base_pal, length.out = length(non_cons_idx))
  }
  if (length(cons_idx)) {
    cons_pal <- if (length(mod_names) == 1L) "#1B4F72" else c("#0F172A", "#8E1B24", "#4A235A")
    col_vals[cons_idx] <- rep(cons_pal, length.out = length(cons_idx))
  }
  lw_vals <- stats::setNames(ifelse(is_cons & length(mod_names) > 1L, 1.25, 0.85), mod_names)

  chart <- if (isTRUE(compare_clamp)) {
    ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = .data[["value"]], y = .data[["suitability"]],
                   colour = .data[["model"]], linetype = .data[["clamp_mode"]],
                   group = interaction(.data[["model"]], .data[["clamp_mode"]]))
    )
  } else {
    ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = .data[["value"]], y = .data[["suitability"]],
                   colour = .data[["model"]], group = .data[["model"]])
    )
  }
  if (!is.null(density_data) && nrow(density_data) > 0L) {
    d_cal_df <- density_data[density_data$source == "Calibration", , drop = FALSE]
    d_tr_df  <- density_data[density_data$source == "Transfer", , drop = FALSE]
    if (nrow(d_cal_df) > 0L) {
      chart <- chart + ggplot2::geom_ribbon(
        data = d_cal_df,
        ggplot2::aes(x = .data[["value"]], ymin = 0, ymax = .data[["density_scaled"]]),
        inherit.aes = FALSE, fill = "#64748B", alpha = 0.22, colour = "#64748B", linewidth = 0.25
      )
    }
    if (nrow(d_tr_df) > 0L) {
      chart <- chart + ggplot2::geom_ribbon(
        data = d_tr_df,
        ggplot2::aes(x = .data[["value"]], ymin = 0, ymax = .data[["density_scaled"]]),
        inherit.aes = FALSE, fill = "#D97706", alpha = 0.22, colour = "#D97706", linewidth = 0.25
      )
    }
  }
  if (!is.null(transfer_df) || isTRUE(compare_clamp)) {
    chart <- chart +
      ggplot2::geom_vline(data = cal_bounds, ggplot2::aes(xintercept = .data[["cal_min"]]),
                          inherit.aes = FALSE, linetype = "dotted", colour = "#475569", linewidth = 0.4) +
      ggplot2::geom_vline(data = cal_bounds, ggplot2::aes(xintercept = .data[["cal_max"]]),
                          inherit.aes = FALSE, linetype = "dotted", colour = "#475569", linewidth = 0.4)
  }
  if (!is.null(quantiles) && identical(curve_type, "marginal") && !isTRUE(compare_clamp)) {
    chart <- chart + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[["conditioning_min"]], ymax = .data[["conditioning_max"]],
                   fill = .data[["model"]]),
      alpha = if (length(mod_names) == 1L) 0.18 else 0.11,
      colour = NA, show.legend = FALSE
    ) +
      ggplot2::scale_fill_manual(values = col_vals, labels = pretty_labels, name = NULL)
    if (length(mod_names) == 1L) {
      chart <- chart +
        ggplot2::geom_line(ggplot2::aes(y = .data[["q25"]]),
                           linetype = "dashed", linewidth = 0.45, alpha = 0.65,
                           na.rm = TRUE, show.legend = FALSE) +
        ggplot2::geom_line(ggplot2::aes(y = .data[["q75"]]),
                           linetype = "dashed", linewidth = 0.45, alpha = 0.65,
                           na.rm = TRUE, show.legend = FALSE)
    }
  }
  chart <- chart +
    ggplot2::geom_line(ggplot2::aes(linewidth = .data[["model"]]), na.rm = TRUE) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::scale_colour_manual(values = col_vals, labels = pretty_labels, name = NULL) +
    ggplot2::scale_linewidth_manual(values = lw_vals, labels = pretty_labels, name = NULL, guide = "none") +
    ggplot2::labs(
      x = "Focal predictor value", y = "Predicted suitability",
      caption = if (is.null(quantiles)) {
        paste0("Other numeric predictors fixed at calibration ", fixed_var, ".")
      } else if (length(mod_names) == 1L) {
        "Solid curve: fixed conditioning summary; ribbon & dashed lines: 25th-75th percentile conditioning envelope (not a confidence interval)."
      } else {
        "Solid curves: fixed conditioning summary; ribbons: 25th-75th percentile conditioning envelope (not a confidence interval)."
      }
    ) +
    .fesm_theme_light(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
      strip.background = ggplot2::element_rect(fill = "#F1F5F9", colour = "#CBD5E1", linewidth = 0.45),
      panel.spacing = ggplot2::unit(0.9, "lines"),
      legend.position = if (length(mod_names) > 1L) "bottom" else "none",
      plot.caption = ggplot2::element_text(size = 8.2, colour = "#475569", hjust = 0)
    )
  if (isTRUE(compare_clamp)) {
    chart <- chart + ggplot2::scale_linetype_manual(
      values = c(unconstrained = "solid", univariate = "dashed"),
      labels = c(unconstrained = "Unconstrained", univariate = "Univariate clamped"),
      name = NULL
    )
  }
  if (nrow(rug_data)) chart <- chart + ggplot2::geom_rug(data = rug_data,
    ggplot2::aes(x = .data[["value"]]), inherit.aes = FALSE, sides = "b",
    colour = "#B03A2E", alpha = 0.45, linewidth = 0.35)
  chart <- .strip_display(chart, vars, var_labels, legend_rows)
  structure(list(data = plot_data, plot = chart, grid = grid, grid_index = grid_index,
    rug_data = rug_data, cal_bounds = cal_bounds, density_data = density_data,
    provenance = list(stage = "eval_strip", fixed_var = fixed_var,
      var_labels = var_labels, legend_rows = as.integer(legend_rows),
      curve_type = curve_type, clamp_modes = clamp_modes, compare_clamp = isTRUE(compare_clamp),
      has_transfer_env = !is.null(transfer_df), show_density = !is.null(density_data),
      quantiles = quantiles, focal_variables = vars, conditioning_values = conditioning,
      factor_modal_levels = modes, factor_tie_rule = "first alphabetically sorted observed level",
      prediction_passes = length(sources$models) * length(clamp_modes), model_labels = names(entries),
      grid_ranges = data.frame(variable = vars,
        min = vapply(vars, function(v) sweep_ranges[[v]][1L], numeric(1)),
        max = vapply(vars, function(v) sweep_ranges[[v]][2L], numeric(1)), n_grid = n_grid),
      interpretation = "conditional model response; quartile range is not uncertainty")), class = "esm_eval_strip")
}

# Only the facet labeller and guide see presentation labels.
.strip_display <- function(chart, vars, var_labels, legend_rows) {
  labels <- stats::setNames(vars, vars)
  if (!is.null(var_labels)) {
    ids <- names(var_labels)
    if (!is.character(var_labels) || is.null(ids) || anyNA(var_labels) ||
        anyDuplicated(ids) || !all(ids %in% vars) || any(!nzchar(trimws(var_labels)))) {
      stop("var_labels must name focal predictors with non-empty labels.", call. = FALSE)
    }
    labels[ids] <- var_labels
    if (anyDuplicated(labels)) stop("Display labels must be unique.", call. = FALSE)
  }
  rows <- .fesm_validate_int_scalar(legend_rows, "legend_rows", 1L)
  chart +
    ggplot2::facet_wrap(~variable, scales = "free_x", labeller = ggplot2::labeller(variable = labels)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = rows, byrow = TRUE))
}

#' Plot an evaluation strip with display labels
#'
#' @param x An [esm_eval_strip()] result or fitted model.
#' @param var_labels,legend_rows Display controls as in [esm_eval_strip()].
#'   A saved strip retains its display settings unless overridden.
#' @param ... Additional [esm_eval_strip()] arguments for fitted models.
#' @return A ggplot object. A saved strip requires no new predictions.
#' @details Lifecycle: experimental (added in v2.4.0).
#' @examples
#' names(formals(esm_plot_eval_strip))
#' @export
esm_plot_eval_strip <- function(x, var_labels = NULL, legend_rows = 2L, ...) {
  if (!inherits(x, "esm_eval_strip")) {
    return(esm_eval_strip(x, ..., var_labels = var_labels, legend_rows = legend_rows)$plot)
  }
  if (length(list(...))) stop("A saved strip accepts display controls only.", call. = FALSE)
  if (missing(var_labels)) var_labels <- x$provenance$var_labels
  if (missing(legend_rows)) legend_rows <- x$provenance$legend_rows %||% 2L
  .strip_display(x$plot, x$provenance$focal_variables, var_labels, legend_rows)
}

#' @export
print.esm_eval_strip <- function(x, ...) {
  cat(sprintf("<esm_eval_strip> %d models | %d predictors | %d source prediction passes\n",
    length(x$provenance$model_labels), length(x$provenance$focal_variables), x$provenance$prediction_passes))
  invisible(x)
}

#' @noRd
.fesm_niche_summary_v070 <- function(x) {
  rows <- if (is.data.frame(x)) {
    if (!"label" %in% names(x)) stop("Niche data requires a `label` column.", call. = FALSE)
    stats::setNames(lapply(seq_len(nrow(x)), function(i) as.list(x[i, , drop = FALSE])), as.character(x$label))
  } else x
  if (!is.list(rows) || !length(rows) || is.null(names(rows)) || anyNA(names(rows)) ||
      any(!nzchar(names(rows))) || anyDuplicated(names(rows))) stop("Supply uniquely named niche summaries or labelled data.", call. = FALSE)
  p_rows <- list()
  summary <- do.call(rbind, lapply(seq_along(rows), function(i) {
    row <- rows[[i]]
    if (!is.list(row)) stop("Each niche summary must be a list.", call. = FALSE)
    get_value <- function(name) {
      value <- if (name %in% c("unfilling", "stability", "expansion") && name %in% names(row$coue)) row$coue[[name]] else row[[name]]
      if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 1) stop("Niche `", name, "` must be a finite scalar in [0, 1].", call. = FALSE)
      as.numeric(value)
    }
    values <- vapply(c("D", "I", "unfilling", "stability", "expansion"), get_value, numeric(1))
    if (abs(values["stability"] + values["expansion"] - 1) > 1e-10) stop("Stability and expansion must sum to one under their shared future denominator.", call. = FALSE)
    supplied <- row$p_values %||% list()
    for (name in intersect(c("p_equiv", "p_eq", "p_sim"), names(row))) supplied[[name]] <- row[[name]]
    if (length(supplied)) {
      if (is.null(names(supplied)) || any(!nzchar(names(supplied)))) stop("P-values require explicit test labels.", call. = FALSE)
      for (name in names(supplied)) {
        value <- supplied[[name]]
        if (!is.numeric(value) || length(value) != 1L || is.infinite(value) || (!is.na(value) && (value < 0 || value > 1))) stop("Supplied p-values must be scalar in [0, 1] or NA.", call. = FALSE)
        if (is.finite(value)) p_rows[[length(p_rows) + 1L]] <<- data.frame(label = names(rows)[i], test = name, p_value = value)
      }
    }
    data.frame(label = names(rows)[i], as.list(values), row.names = NULL)
  }))
  p_values <- if (length(p_rows)) do.call(rbind, p_rows) else data.frame(label = character(), test = character(), p_value = numeric())
  list(summary = summary, p_values = p_values)
}

#' Plot Niche Overlap and Denominator-Specific Niche Changes
#'
#' Displays Schoener's D and Warren's I as points, stability plus expansion as
#' a future-niche partition, and unfilling as a separate baseline-niche fraction.
#'
#' @details Supplied p-values retain their test names and are printed in the
#' caption without assigning an equivalency or similarity test to an unrelated
#' overlap metric. No new tests are performed. Values are never renormalised.
#'
#' @param x Named list of `esm_niche_overlap` objects, or a data.frame with
#'   `label`, `D`, `I`, `unfilling`, `stability`, `expansion`, and optional
#'   `p_equiv`/`p_eq`/`p_sim` columns.
#' @param base_size,base_family Plot text size and font family.
#' @return A light-mode `ggplot` with `summary_data`, `coue_data`, `p_values`
#'   and `provenance` attributes preserving the supplied numerical values.
#' @references
#' Broennimann, O., Fitzpatrick, M. C., Pearman, P. B., Petitpierre, B.,
#' Pellissier, L., Yoccoz, N. G., Thuiller, W., Fortin, M.-J., Randin, C.,
#' Zimmermann, N. E., Graham, C. H. & Guisan, A. (2012). Measuring ecological
#' niche overlap from occurrence and spatial environmental data. *Global Ecology
#' and Biogeography*, 21(4), 481-497.
#' <https://doi.org/10.1111/j.1466-8238.2011.00698.x>.
#'
#' Guisan, A., Petitpierre, B., Broennimann, O., Daehler, C. & Kueffer, C.
#' (2014). Unifying niche shift studies: insights from biological invasions.
#' *Trends in Ecology & Evolution*, 29(5), 260-269.
#' <https://doi.org/10.1016/j.tree.2014.02.009>.
#'
#' Di Cola, V., Broennimann, O., Petitpierre, B., Breiner, F. T., D'Amen, M.,
#' Randin, C., Engler, R., Pottier, J., Pio, D., Dubuis, A., Pellissier, L.,
#' Mateo, R. G., Hordijk, W., Salamin, N. & Guisan, A. (2017). ecospat: an R
#' package to support spatial analyses and modeling of species niches and
#' distributions. *Ecography*, 40(6), 774-787.
#' <https://doi.org/10.1111/ecog.02671>.
#' @keywords internal
esm_plot_niche_shift <- function(x, base_size = 11, base_family = NULL) {
  .need_ggplot2()
  fam <- .fesm_default_font(base_family)
  resolved <- .fesm_niche_summary_v070(x)
  summary <- resolved$summary
  labels <- summary$label
  panel_levels <- c("A. Niche overlap\n(Schoener's D & Warren's I)",
                    "B. COUE dynamics\n(denominator-specific)")

  overlap <- rbind(
    data.frame(label = labels, component = "Schoener's D", value = summary$D, stringsAsFactors = FALSE),
    data.frame(label = labels, component = "Warren's I",   value = summary$I, stringsAsFactors = FALSE)
  )
  overlap$panel <- factor(panel_levels[1L], levels = panel_levels)
  overlap$row <- overlap$label
  overlap$val_lbl <- sprintf("%.2f", overlap$value)

  track_df <- data.frame(
    row = labels,
    panel = factor(panel_levels[1L], levels = panel_levels),
    x0 = 0, x1 = 1,
    stringsAsFactors = FALSE
  )

  coue <- rbind(
    data.frame(label = labels, component = "Stability", value = summary$stability,
               denominator = "future", stringsAsFactors = FALSE),
    data.frame(label = labels, component = "Expansion", value = summary$expansion,
               denominator = "future", stringsAsFactors = FALSE),
    data.frame(label = labels, component = "Unfilling", value = summary$unfilling,
               denominator = "baseline", stringsAsFactors = FALSE)
  )
  coue$row <- ifelse(coue$denominator == "future",
                     paste0(coue$label, "  (Future niche)"),
                     paste0(coue$label, "  (Baseline niche)"))
  coue$panel <- factor(panel_levels[2L], levels = panel_levels)
  coue$component <- factor(coue$component, levels = c("Stability", "Expansion", "Unfilling"))

  coue_rows <- as.vector(t(cbind(
    paste0(labels, "  (Future niche)"),
    paste0(labels, "  (Baseline niche)")
  )))
  all_rows <- c(labels, coue_rows)
  overlap$row  <- factor(overlap$row,  levels = rev(all_rows))
  track_df$row <- factor(track_df$row, levels = rev(all_rows))
  coue$row     <- factor(coue$row,     levels = rev(all_rows))

  # Compute exact non-overlapping bar annotation coordinates (zero stack warnings)
  stab_lbl <- data.frame(
    row = factor(paste0(labels, "  (Future niche)"), levels = rev(all_rows)),
    panel = factor(panel_levels[2L], levels = panel_levels),
    x = summary$stability / 2,
    lbl = ifelse(summary$stability >= 0.11, sprintf("%.0f%%", 100 * summary$stability), ""),
    stringsAsFactors = FALSE
  )
  exp_lbl <- data.frame(
    row = factor(paste0(labels, "  (Future niche)"), levels = rev(all_rows)),
    panel = factor(panel_levels[2L], levels = panel_levels),
    x = summary$stability + summary$expansion / 2,
    lbl = ifelse(summary$expansion >= 0.11, sprintf("%.0f%%", 100 * summary$expansion), ""),
    stringsAsFactors = FALSE
  )
  inside_lbl <- rbind(stab_lbl, exp_lbl)
  inside_lbl <- inside_lbl[nzchar(inside_lbl$lbl), , drop = FALSE]

  unf_lbl <- data.frame(
    row = factor(paste0(labels, "  (Baseline niche)"), levels = rev(all_rows)),
    panel = factor(panel_levels[2L], levels = panel_levels),
    x = summary$unfilling,
    lbl = sprintf("%.0f%%", 100 * summary$unfilling),
    stringsAsFactors = FALSE
  )

  caption <- if (nrow(resolved$p_values)) paste(apply(resolved$p_values, 1L, function(row) {
    paste0(row[["label"]], ": ", row[["test"]], " p = ", format(as.numeric(row[["p_value"]]), digits = 3))
  }), collapse = "; ") else NULL
  if (!is.null(caption)) caption <- paste(strwrap(caption, width = 95), collapse = "\n")

  .data <- ggplot2::.data
  dodge_pt <- ggplot2::position_dodge(width = 0.46)
  chart <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = track_df,
      ggplot2::aes(x = .data[["x0"]], xend = .data[["x1"]], y = .data[["row"]], yend = .data[["row"]]),
      colour = "#E2E8F0", linewidth = 0.75
    ) +
    ggplot2::geom_point(
      data = overlap,
      ggplot2::aes(x = .data[["value"]], y = .data[["row"]],
                   colour = .data[["component"]], shape = .data[["component"]]),
      position = dodge_pt, size = 3.2
    ) +
    ggplot2::geom_text(
      data = overlap,
      ggplot2::aes(x = .data[["value"]], y = .data[["row"]],
                   label = .data[["val_lbl"]], colour = .data[["component"]],
                   group = .data[["component"]]),
      position = dodge_pt, hjust = -0.35, vjust = 0.5, size = 2.85,
      fontface = "bold", family = fam, show.legend = FALSE
    ) +
    ggplot2::geom_col(
      data = coue,
      ggplot2::aes(x = .data[["value"]], y = .data[["row"]], fill = .data[["component"]]),
      position = ggplot2::position_stack(reverse = TRUE),
      width = 0.62, colour = "#FFFFFF", linewidth = 0.45
    ) +
    ggplot2::geom_text(
      data = unf_lbl,
      ggplot2::aes(x = .data[["x"]], y = .data[["row"]], label = .data[["lbl"]]),
      hjust = -0.22, vjust = 0.5, size = 2.85, fontface = "bold",
      colour = "#4A235A", family = fam
    )
  if (nrow(inside_lbl)) {
    chart <- chart + ggplot2::geom_text(
      data = inside_lbl,
      ggplot2::aes(x = .data[["x"]], y = .data[["row"]], label = .data[["lbl"]]),
      hjust = 0.5, vjust = 0.5, size = 2.85, fontface = "bold",
      colour = "#FFFFFF", family = fam
    )
  }
  chart <- chart +
    ggplot2::facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(
      values = c("Schoener's D" = "#1B4F72", "Warren's I" = "#C85A32"), name = NULL
    ) +
    ggplot2::scale_shape_manual(
      values = c("Schoener's D" = 16L, "Warren's I" = 18L), name = NULL
    ) +
    ggplot2::scale_fill_manual(
      values = c(Stability = "#117A65", Expansion = "#D9822B", Unfilling = "#7D3C98"), name = NULL
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 1, 0.2),
      labels = sprintf("%.1f", seq(0, 1, 0.2)),
      expand = ggplot2::expansion(mult = c(0.01, 0.02))
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1.12)) +
    ggplot2::labs(
      x = "Overlap index (D, I) or niche proportion", y = NULL,
      subtitle = "Future niche partitions into Stability + Expansion (= 100%).\nUnfilling is the unshared fraction of the Baseline niche.",
      caption = caption
    ) +
    .fesm_theme_light(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title.position = "plot",
      panel.grid.major.y = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
      strip.background = ggplot2::element_rect(fill = "#F1F5F9", colour = "#CBD5E1", linewidth = 0.45),
      strip.text.y = ggplot2::element_text(angle = 0, hjust = 0, size = 9.0, face = "bold"),
      panel.spacing.y = ggplot2::unit(0.85, "lines"),
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.subtitle = ggplot2::element_text(size = 8.8, colour = "#334155")
    )
  attr(chart, "summary_data") <- summary
  attr(chart, "coue_data") <- coue
  attr(chart, "p_values") <- resolved$p_values
  attr(chart, "provenance") <- list(stage = "niche_shift", denominators = c(stability = "future", expansion = "future", unfilling = "baseline"),
    p_value_semantics = "Original labelled tests; no inferred metric, direction or new significance test")
  chart
}
