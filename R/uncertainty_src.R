# Resample within the complete design so duplicate observations retain their CV role.
.fesm_bootstrap_indices <- function(fit, seed) {
  n <- length(fit$y)
  strata <- cbind(response = fit$y, fit$pa_table)
  for (replicate in seq_len(fit$folds$n_replicates)) {
    states <- .fesm_fold_state_mat(fit$folds, replicate)
    rows <- attr(states, "row_idx")
    if (is.null(rows)) {
      rows <- which(fit$pa_table[, replicate])
    }
    complete_states <- matrix(-2L, nrow = n, ncol = ncol(states))
    complete_states[rows, ] <- states
    strata <- cbind(strata, complete_states)
  }
  groups <- split(seq_len(n), apply(strata, 1L, paste, collapse = ":"))
  .fesm_with_seed(seed, {
    indices <- seq_len(n)
    for (rows in groups) {
      indices[rows] <- rows[sample.int(length(rows), length(rows), replace = TRUE)]
    }
    indices
  })
}

.fesm_bootstrap_refit <- function(fit, seed, n_threads = 1L) {
  is_consensus <- inherits(fit, "esm_ensemble")
  originals <- if (is_consensus) fit$input_fits else list(fit)
  if (
    is.null(originals) ||
      any(vapply(
        originals,
        function(model) {
          is.null(model$refit_args) || is.null(model$cal_coords) || is.null(model$cal_data)
        },
        logical(1)
      ))
  ) {
    stop(
      "Bootstrap requires a stored complete refitting recipe; refit the original models first.",
      call. = FALSE
    )
  }
  reference <- originals[[1L]]
  indices <- .fesm_bootstrap_indices(reference, seed)
  dataset <- structure(
    list(
      y = reference$y[indices],
      coords = reference$cal_coords[indices, , drop = FALSE],
      env_data = reference$cal_data[indices, , drop = FALSE],
      pa_table = reference$pa_table[indices, , drop = FALSE],
      provenance = list(
        stage = "bootstrap_resample",
        upstream = reference$provenance$upstream$dataset,
        resampling_unit = "observation_within_response_PA_CV_stratum"
      )
    ),
    class = "esm_dataset"
  )
  rownames(dataset$coords) <- rownames(reference$cal_coords)
  rownames(dataset$env_data) <- rownames(reference$cal_data)
  rownames(dataset$pa_table) <- rownames(reference$pa_table)
  fits <- lapply(originals, function(original) {
    args <- original$refit_args
    args$dataset <- dataset
    args$folds <- original$folds
    args$seed <- seed
    args$n_threads <- n_threads
    args$n_workers <- 1L
    do.call(esm_fit, args)
  })
  if (!is_consensus) {
    return(fits[[1L]])
  }
  settings <- fit$provenance
  esm_ensemble(
    fits,
    method = fit$method,
    weighting = settings$weighting,
    threshold_method = settings$threshold_method,
    min_weight = settings$min_weight,
    zero_weight_policy = settings$zero_weight_policy
  )
}

# Spatial Uncertainty & SRC Probability Density Plots (`flexsdm`/`biomod2` Cluster 3 — Wave 2 / v0.6.0)
# - esm_uncertainty_map()  (flexsdm::sdm_uncertainty)
# - esm_plot_src_density() (biomod2::ProbDensFunc)

#' Spatial Prediction Uncertainty Mapping
#'
#' Quantifies per-cell spatial prediction uncertainty across scenarios for any
#' fitted `"esm_fit"` (all seven algorithms) or `"esm_ensemble"` via three
#' complementary estimators:
#' - `"pair_sd"`: exact weighted between-pair SD from compiled bivariate models
#'   (default for `"esm_fit"`),
#' - `"algorithm_sd"`: cross-algorithm dispersion (`sd`, `iqr`, or `range`)
#'   across retained algorithms in an `"esm_ensemble"` (default for
#'   `"esm_ensemble"`),
#' - `"bootstrap"`: row resampling within response, pseudo-absence membership
#'   and cross-validation role strata, retaining the complete fitting recipe.
#'
#' Bootstrap dispersion describes prediction variability conditional on the
#' supplied sampling and cross-validation design. Rows in the same stratum are
#' exchangeable for resampling; spatial dependence within strata is not modelled.
#' Between-pair and between-algorithm dispersion describe model disagreement.
#' None of these quantities is a parameter confidence interval. Existing fits
#' without a stored refitting recipe must be refitted before bootstrap use.
#'
#' @param fit An `"esm_fit"` or `"esm_ensemble"` object.
#' @param scenarios Environmental scenario inputs accepted by [esm_project()]
#'   (named list of `terra::SpatRaster`s, `data.frame`s, or predictor matrices).
#' @param method Uncertainty estimator: `"auto"` (default; `"algorithm_sd"` for
#'   `"esm_ensemble"`, `"pair_sd"` for `"esm_fit"`), `"pair_sd"`,
#'   `"algorithm_sd"`, or `"bootstrap"`.
#' @param stat Dispersion statistic for `"algorithm_sd"` and `"bootstrap"`:
#'   `"sd"` (default), `"iqr"`, or `"range"`.
#' @param n_boot Integer number of stratified bootstrap replicates when
#'   `method = "bootstrap"` (default `20L`).
#' @param chunk_cells Row-chunk size for streaming projection (default `100000L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param seed Deterministic integer seed for `"bootstrap"` (default `1L`).
#'
#' @return An object of class `"esm_uncertainty"` containing `$uncertainty`
#'   (matrix or `terra::SpatRaster` stack matching `scenarios`),
#'   `$mean_suitability`, `$summary` (per-scenario mean/median/p95 uncertainty),
#'   `$method`, `$stat`, and `$provenance`.
#' @references
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::sdm_uncertainty()`.)
#' @examples
#' set.seed(11)
#' n <- 110
#' env <- data.frame(bio1 = rnorm(n), bio12 = rnorm(n), bio15 = rnorm(n))
#' y <- rbinom(n, 1L, stats::plogis(1.1 * env$bio1 - 0.8 * env$bio12))
#' ds <- structure(
#'   list(
#'     y = y, coords = data.frame(x = runif(n), y = runif(n)),
#'     env_data = env,
#'     pa_table = matrix(TRUE, n, 1L, dimnames = list(NULL, "PA1")),
#'     provenance = list(stage = "sample_pseudoabs")
#'   ),
#'   class = "esm_dataset"
#' )
#' folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
#' mf <- esm_fit_multi(
#'   ds, algorithms = c("glm", "sre"), folds = folds,
#'   sfbi_method = "kde", seed = 1L
#' )
#' ens <- esm_ensemble(mf, method = "weighted_mean")
#' scens <- list(cur = data.frame(
#'   bio1 = rnorm(30), bio12 = rnorm(30), bio15 = rnorm(30)
#' ))
#' unc <- esm_uncertainty_map(ens, scens)
#' unc
#' @export
esm_uncertainty_map <- function(
  fit,
  scenarios,
  method = c("auto", "pair_sd", "algorithm_sd", "bootstrap"),
  stat = c("sd", "iqr", "range"),
  n_boot = 20L,
  chunk_cells = 100000L,
  n_threads = 1L,
  seed = 1L
) {
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  method <- match.arg(method)
  stat <- match.arg(stat)
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  if (method == "auto") {
    method <- if (inherits(fit, "esm_ensemble")) "algorithm_sd" else "pair_sd"
  }
  if (method == "algorithm_sd" && !inherits(fit, "esm_ensemble")) {
    stop("`method = 'algorithm_sd'` requires an `esm_ensemble` object.", call. = FALSE)
  }

  is_raster <- is.list(scenarios) &&
    length(scenarios) > 0L &&
    inherits(scenarios[[1L]], "SpatRaster")
  calc_disp <- function(arr_3d) {
    # arr_3d: [n_cells, n_scen, n_rep]
    nr <- dim(arr_3d)[1L]
    nc <- dim(arr_3d)[2L]
    out_u <- matrix(NA_real_, nrow = nr, ncol = nc)
    out_m <- matrix(NA_real_, nrow = nr, ncol = nc)
    for (s in seq_len(nc)) {
      M <- arr_3d[, s, , drop = TRUE]
      if (!is.matrix(M)) {
        M <- matrix(M, nrow = nr)
      }
      out_m[, s] <- rowMeans(M, na.rm = TRUE)
      out_u[, s] <- if (stat == "sd") {
        apply(M, 1L, stats::sd, na.rm = TRUE)
      } else if (stat == "iqr") {
        apply(M, 1L, stats::IQR, na.rm = TRUE)
      } else {
        apply(M, 1L, function(z) {
          zf <- z[is.finite(z)]
          if (length(zf) < 2L) NA_real_ else (max(zf) - min(zf))
        })
      }
    }
    list(unc = out_u, mean = out_m)
  }

  grid_meta <- NULL
  if (method == "pair_sd") {
    pr <- esm_project(
      fit,
      scenarios = scenarios,
      return_sd = TRUE,
      return_matrices = TRUE,
      check_ranges = FALSE,
      chunk_cells = chunk_cells,
      n_threads = n_threads
    )
    unc_mat <- pr$suitability_sd
    mean_mat <- pr$suitability
    scen_names <- pr$scenarios
    grid_meta <- pr$grid_meta
  } else if (method == "algorithm_sd") {
    algs <- fit$algorithms
    pr_list <- lapply(fit$fits, function(fi) {
      esm_project(
        fi,
        scenarios = scenarios,
        return_sd = FALSE,
        return_matrices = TRUE,
        check_ranges = FALSE,
        chunk_cells = chunk_cells,
        n_threads = n_threads
      )
    })
    scen_names <- pr_list[[1L]]$scenarios
    grid_meta <- pr_list[[1L]]$grid_meta
    nr <- nrow(pr_list[[1L]]$suitability)
    nc <- ncol(pr_list[[1L]]$suitability)
    arr <- array(NA_real_, dim = c(nr, nc, length(algs)))
    for (a in seq_along(algs)) {
      arr[,, a] <- pr_list[[a]]$suitability
    }
    cd <- calc_disp(arr)
    unc_mat <- cd$unc
    colnames(unc_mat) <- scen_names
    mean_mat <- cd$mean
    colnames(mean_mat) <- scen_names
  } else {
    if (length(n_boot) != 1L || !is.finite(n_boot) || n_boot < 2L || n_boot != as.integer(n_boot)) {
      stop("`n_boot` must be an integer of at least two.", call. = FALSE)
    }
    pr_base <- esm_project(
      fit,
      scenarios = scenarios,
      return_sd = FALSE,
      return_matrices = TRUE,
      check_ranges = FALSE,
      chunk_cells = chunk_cells,
      n_threads = n_threads
    )
    scen_names <- pr_base$scenarios
    grid_meta <- pr_base$grid_meta
    nr <- nrow(pr_base$suitability)
    nc <- ncol(pr_base$suitability)
    arr <- array(NA_real_, dim = c(nr, nc, n_boot))

    for (b in seq_len(n_boot)) {
      fb <- .fesm_bootstrap_refit(fit, seed = as.integer(seed) + b * 101L, n_threads = n_threads)
      pb <- esm_project(
        fb,
        scenarios = scenarios,
        return_sd = FALSE,
        return_matrices = TRUE,
        check_ranges = FALSE,
        chunk_cells = chunk_cells,
        n_threads = n_threads
      )
      arr[,, b] <- pb$suitability
    }
    cd <- calc_disp(arr)
    unc_mat <- cd$unc
    colnames(unc_mat) <- scen_names
    mean_mat <- cd$mean
    colnames(mean_mat) <- scen_names
  }

  sum_df <- do.call(
    rbind,
    lapply(seq_along(scen_names), function(s) {
      v <- unc_mat[, s]
      vf <- v[is.finite(v)]
      data.frame(
        scenario = scen_names[s],
        mean = if (length(vf) > 0L) mean(vf) else NA_real_,
        median = if (length(vf) > 0L) stats::median(vf) else NA_real_,
        p95 = if (length(vf) > 0L) as.numeric(stats::quantile(vf, 0.95)) else NA_real_,
        max = if (length(vf) > 0L) max(vf) else NA_real_,
        stringsAsFactors = FALSE
      )
    })
  )

  unc_out <- unc_mat
  mean_out <- mean_mat
  if (is_raster && !is.null(grid_meta)) {
    r_tmpl <- scenarios[[1L]][[1L]]
    r_u <- terra::rast(r_tmpl, nlyrs = length(scen_names))
    r_m <- terra::rast(r_tmpl, nlyrs = length(scen_names))
    names(r_u) <- scen_names
    names(r_m) <- scen_names
    nc_tot <- terra::ncell(r_tmpl)
    mu_full <- matrix(NA_real_, nrow = nc_tot, ncol = length(scen_names))
    mm_full <- matrix(NA_real_, nrow = nc_tot, ncol = length(scen_names))
    mu_full[grid_meta$valid_cells, ] <- unc_mat
    mm_full[grid_meta$valid_cells, ] <- mean_mat
    terra::values(r_u) <- mu_full
    terra::values(r_m) <- mm_full
    unc_out <- r_u
    mean_out <- r_m
  }

  structure(
    list(
      uncertainty = unc_out,
      mean_suitability = mean_out,
      summary = sum_df,
      method = method,
      stat = stat,
      provenance = list(
        stage = "uncertainty_map",
        method = method,
        stat = stat,
        n_boot = if (method == "bootstrap") as.integer(n_boot) else NA_integer_,
        seed = as.integer(seed),
        resampling_unit = if (method == "bootstrap") {
          "observation_within_response_PA_CV_stratum"
        } else {
          NULL
        },
        refit_recipe_preserved = identical(method, "bootstrap")
      )
    ),
    class = "esm_uncertainty"
  )
}

#' @export
print.esm_uncertainty <- function(x, ...) {
  cat(sprintf(
    "<esm_uncertainty> method='%s' | stat='%s' | %d scenario(s)\n",
    x$method,
    x$stat,
    nrow(x$summary)
  ))
  print(x$summary, row.names = FALSE, digits = 4)
  invisible(x)
}

#' Light-Mode Palatino SRC Probability Density Plot
#'
#' Plots smoothed probability density distributions of projected Species Range
#' Change (`SRC%`) across climate scenarios, GCMs, species, or regimes on a
#' crisp `#FFFFFF` light-mode canvas with median and quantile interval markers,
#' following `biomod2::ProbDensFunc()`. Groups with fewer than 20 observations
#' or 10 distinct values are shown as individual points instead of a density.
#' Smoothing respects the metric support. Variation among projections is
#' descriptive scenario variation, not parameter uncertainty.
#'
#' @param x An `"esm_projection"`, `"esm_study"`, or `src_summary` `data.frame`.
#' @param metric Numeric SRC column to display: `"SRC_FullDisp"` (default),
#'   `"SRC_NoDisp"`, `"SRC_FullDisp_km2"`, `"PercLoss"`, or `"PercGain"`.
#' @param group_col Optional grouping column name in `x` (default `"regime"`;
#'   ignored cleanly if absent or single-level).
#' @param exclude_baseline Optional baseline scenario name to omit before
#'   density estimation (automatically excludes `x$baseline` for
#'   `"esm_projection"`).
#' @param quantiles Length-3 numeric vector `c(lower, median, upper)` for
#'   summary interval annotations (default `c(0.05, 0.50, 0.95)`).
#' @param base_size Base font size (default `11`).
#' @param base_family Optional font family (auto-detects `"Palatino Linotype"`
#'   on Windows).
#'
#' @return A `ggplot` object.
#' @references
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#' (`biomod2::ProbDensFunc()`.)
#' @keywords internal
esm_plot_src_density <- function(
  x,
  metric = "SRC_FullDisp",
  group_col = "regime",
  exclude_baseline = NULL,
  quantiles = c(0.05, 0.50, 0.95),
  base_size = 11,
  base_family = NULL
) {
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
    stop("Unsupported input for `esm_plot_src_density()`.", call. = FALSE)
  }

  if (!(metric %in% names(df))) {
    stop(sprintf("Metric column '%s' not found.", metric), call. = FALSE)
  }
  if (!is.null(exclude_baseline) && "scenario" %in% names(df)) {
    df_sub <- df[df$scenario != exclude_baseline, , drop = FALSE]
    if (nrow(df_sub) > 0L) df <- df_sub
  }
  df <- df[is.finite(df[[metric]]), , drop = FALSE]
  if (nrow(df) < 1L) {
    stop("At least one finite SRC row is required.", call. = FALSE)
  }
  if (
    length(quantiles) != 3L ||
      anyNA(quantiles) ||
      any(quantiles < 0 | quantiles > 1) ||
      any(diff(quantiles) <= 0)
  ) {
    stop("`quantiles` must be three increasing probabilities.", call. = FALSE)
  }

  has_grp <- !is.null(group_col) &&
    nzchar(group_col) &&
    (group_col %in% names(df)) &&
    length(unique(df[[group_col]])) > 1L
  df$.grp <- if (has_grp) factor(df[[group_col]]) else factor("All projections")
  df$.val <- as.numeric(df[[metric]])

  support <- switch(
    metric,
    SRC_NoDisp = c(-100, 0),
    SRC_NoDisp_km2 = c(-100, 0),
    SRC_FullDisp = c(-100, Inf),
    SRC_FullDisp_km2 = c(-100, Inf),
    PercLoss = c(0, 100),
    PercGain = c(0, Inf),
    c(-Inf, Inf)
  )
  if (any(df$.val < support[1L] | df$.val > support[2L])) {
    stop("SRC values lie outside the metric support.", call. = FALSE)
  }
  qs <- stats::quantile(df$.val, probs = quantiles, na.rm = TRUE, names = FALSE)
  sub_txt <- sprintf(
    "Median %.1f%%; descriptive %.0f%%-%.0f%% interval [%.1f%%, %.1f%%]",
    qs[2L],
    100 * quantiles[1L],
    100 * quantiles[3L],
    qs[1L],
    qs[3L]
  )
  density_ok <- all(vapply(
    split(df$.val, df$.grp),
    function(z) {
      length(z) >= 20L && length(unique(z)) >= 10L
    },
    logical(1)
  ))
  pal <- rep(
    c("#1B4F72", "#C85A32", "#117A65", "#7D3C98", "#D9822B", "#2E86AB"),
    length.out = length(levels(df$.grp))
  )
  metric_x <- switch(
    metric,
    SRC_FullDisp = "Projected species range change (full dispersal, %)",
    SRC_NoDisp = "Projected species range change (no dispersal, %)",
    SRC_FullDisp_km2 = "Projected species range change (full dispersal, km\u00b2)",
    SRC_NoDisp_km2 = "Projected species range change (no dispersal, km\u00b2)",
    PercLoss = "Projected range loss (%)",
    PercGain = "Projected range gain (%)",
    paste0(metric, " (%)")
  )
  grp_title <- if (has_grp) tools::toTitleCase(gsub("_", " ", group_col)) else NULL
  grp_stats <- do.call(
    rbind,
    lapply(levels(df$.grp), function(g) {
      v <- df$.val[df$.grp == g]
      data.frame(
        .grp = factor(g, levels = levels(df$.grp)),
        n = length(v),
        xmin = min(v),
        q25 = as.numeric(stats::quantile(v, 0.25, names = FALSE)),
        med = stats::median(v),
        q75 = as.numeric(stats::quantile(v, 0.75, names = FALSE)),
        xmax = max(v),
        stringsAsFactors = FALSE
      )
    })
  )

  .data <- ggplot2::.data
  if (density_ok) {
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = .data[[".val"]], fill = .data[[".grp"]], colour = .data[[".grp"]])
    ) +
      ggplot2::geom_density(alpha = 0.28, linewidth = 0.95, bounds = support) +
      ggplot2::geom_vline(
        data = grp_stats,
        ggplot2::aes(xintercept = .data[["med"]], colour = .data[[".grp"]]),
        linetype = "dotted",
        linewidth = 0.8,
        show.legend = FALSE
      ) +
      ggplot2::geom_rug(sides = "b", alpha = 0.45, linewidth = 0.35, show.legend = FALSE) +
      ggplot2::labs(y = "Probability density")
  } else {
    multi_stats <- grp_stats[grp_stats$n >= 2L, , drop = FALSE]
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = .data[[".val"]], y = .data[[".grp"]], colour = .data[[".grp"]])
    ) +
      ggplot2::geom_point(size = 2.8, alpha = 0.85) +
      ggplot2::labs(y = NULL)
    if (nrow(multi_stats)) {
      p <- p +
        ggplot2::geom_segment(
          data = multi_stats,
          ggplot2::aes(
            x = .data[["xmin"]],
            xend = .data[["xmax"]],
            y = .data[[".grp"]],
            yend = .data[[".grp"]]
          ),
          colour = "#475569",
          linewidth = 0.55,
          inherit.aes = FALSE
        ) +
        ggplot2::geom_segment(
          data = multi_stats,
          ggplot2::aes(
            x = .data[["q25"]],
            xend = .data[["q75"]],
            y = .data[[".grp"]],
            yend = .data[[".grp"]],
            colour = .data[[".grp"]]
          ),
          linewidth = 2.4,
          lineend = "round",
          inherit.aes = FALSE,
          show.legend = FALSE
        ) +
        ggplot2::geom_point(
          data = multi_stats,
          ggplot2::aes(x = .data[["med"]], y = .data[[".grp"]]),
          shape = 21,
          fill = "#FFFFFF",
          colour = "#0F172A",
          size = 3.0,
          stroke = 1.15,
          inherit.aes = FALSE
        )
    }
  }
  p <- p +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#475569", linewidth = 0.55) +
    ggplot2::scale_fill_manual(values = pal, name = grp_title) +
    ggplot2::scale_colour_manual(values = pal, name = grp_title) +
    ggplot2::labs(
      x = metric_x,
      title = "Projected species range change",
      subtitle = sub_txt,
      caption = "Variation among supplied projections; not a confidence interval."
    ) +
    .fesm_theme_light(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
      plot.caption = ggplot2::element_text(size = 8.2, colour = "#475569", hjust = 0)
    )
  attr(p, "display") <- if (density_ok) "density" else "points"
  attr(p, "support") <- support

  if (!has_grp) {
    p <- p + ggplot2::theme(legend.position = "none")
  }
  p
}
