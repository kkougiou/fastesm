# Reviewer Diagnostics & Light-Mode Palatino Plots (`flexsdm`/`biomod2`)
# - esm_varimp_perm()        (biomod2::bm_VariablesImportance / flexsdm::sdm_varimp)
# - esm_plot_pdp()           (flexsdm::p_pdp / biomod2::bm_PlotResponseCurves)
# - esm_plot_bpdp()          (flexsdm::p_bpdp)
# - esm_plot_extrapolation() (flexsdm::p_extra / map_env_dist)

#' @noRd
.fesm_default_font <- function(base_family = NULL) {
  if (!is.null(base_family) && nzchar(base_family)) {
    return(base_family)
  }
  dev_nm <- names(grDevices::dev.cur())
  is_ps <- identical(dev_nm, "pdf") ||
    identical(dev_nm, "postscript") ||
    (identical(dev_nm, "null device") && !interactive() && identical(getOption("device"), "pdf"))
  if (!is_ps && .Platform$OS.type == "windows" && file.exists("C:/Windows/Fonts/pala.ttf")) {
    return("Palatino Linotype")
  }
  ""
}

#' @noRd
.fesm_theme_light <- function(base_size = 11, base_family = NULL) {
  fam <- .fesm_default_font(base_family)
  ggplot2::theme_minimal(base_size = base_size, base_family = fam) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#E2E8F0", linewidth = 0.35),
      plot.title = ggplot2::element_text(colour = "#0F172A", face = "bold", size = base_size + 1.5),
      plot.subtitle = ggplot2::element_text(colour = "#334155", size = base_size - 0.5),
      axis.title = ggplot2::element_text(colour = "#0F172A", face = "bold"),
      axis.text = ggplot2::element_text(colour = "#1E293B"),
      strip.background = ggplot2::element_rect(
        fill = "#F8FAFC",
        colour = "#CBD5E1",
        linewidth = 0.4
      ),
      strip.text = ggplot2::element_text(colour = "#0F172A", face = "bold"),
      legend.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      legend.title = ggplot2::element_text(colour = "#0F172A", face = "bold"),
      legend.position = "bottom"
    )
}

#' @noRd
.fesm_resolve_cal_data <- function(fit, data = NULL) {
  if (!is.null(data)) {
    if (inherits(data, "esm_dataset")) {
      return(data$env_data[, fit$vars, drop = FALSE])
    }
    df <- as.data.frame(data)
    miss <- setdiff(fit$vars, names(df))
    if (length(miss) > 0L) {
      stop(
        sprintf("`data` is missing predictor(s): %s", paste(miss, collapse = ", ")),
        call. = FALSE
      )
    }
    return(df[, fit$vars, drop = FALSE])
  }
  if (
    !is.null(fit$cal_data) && is.data.frame(fit$cal_data) && all(fit$vars %in% names(fit$cal_data))
  ) {
    return(fit$cal_data[, fit$vars, drop = FALSE])
  }
  if (!is.null(fit$cal_env) && all(fit$vars %in% colnames(fit$cal_env))) {
    return(as.data.frame(fit$cal_env[, fit$vars, drop = FALSE]))
  }
  stop(
    "Supply `data` (calibration `data.frame` or `esm_dataset`) containing all `fit$vars`.",
    call. = FALSE
  )
}

#' Compiled Permutation Variable Importance
#'
#' Quantifies predictor importance for any fitted `"esm_fit"` (across all seven
#' algorithms) or `"esm_ensemble"` by permuting each predictor independently
#' across `n_perm` deterministic replicates and evaluating all permutations per
#' predictor in a single fused C++17 OpenMP batch pass.
#'
#' @param fit An `"esm_fit"` or `"esm_ensemble"` object.
#' @param data Optional calibration `data.frame` or `"esm_dataset"` (defaults to
#'   `fit$cal_data` recorded during fitting).
#' @param y Optional binary `0`/`1` response vector (required when
#'   `metric %in% c("auc", "tss")`; defaults to `fit$y` when `data` is `NULL`).
#' @param n_perm Integer number of permutations per predictor (default `10L`).
#' @param metric Importance criterion:
#'   - `"cor"` (default; `1 - cor(pred_orig, pred_perm)`, matching
#'     `biomod2::bm_VariablesImportance()`),
#'   - `"auc"` (`AUC(orig) - AUC(perm)`),
#'   - `"tss"` (`MaxTSS(orig) - MaxTSS(perm)`).
#' @param n_threads Integer OpenMP threads for batched compiled predictions
#'   (default `1L`).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_varimp_perm"` with `$summary` (`data.frame`
#'   with `variable`, `mean_imp`, `sd_imp`, `rel_imp_pct`, `metric`, `n_perm`),
#'   `$replicates` (`n_perm x p` matrix), and `$provenance`.
#' @references
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#' (`biomod2::bm_VariablesImportance()`.)
#'
#' Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
#' <https://doi.org/10.1023/A:1010933404324>.
#' @examples
#' set.seed(7)
#' n <- 120
#' env <- data.frame(signal = rnorm(n), noise = rnorm(n), mod = rnorm(n))
#' y <- rbinom(n, 1L, stats::plogis(1.8 * env$signal - 0.5 * env$mod))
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
#' fit <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 1L)
#' vi <- esm_varimp_perm(fit, n_perm = 5L, seed = 1L)
#' vi
#' @export
esm_varimp_perm <- function(
  fit,
  data = NULL,
  y = NULL,
  n_perm = 10L,
  metric = c("cor", "auc", "tss"),
  n_threads = 1L,
  seed = 1L
) {
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  metric <- match.arg(metric)
  n_perm <- max(1L, as.integer(n_perm))

  df <- .fesm_resolve_cal_data(fit, data = data)
  if (is.null(y)) {
    if (is.null(data)) {
      y <- fit$y
    } else if (inherits(data, "esm_dataset")) {
      y <- data$y
    }
  }
  if (metric %in% c("auc", "tss") && (is.null(y) || length(y) != nrow(df))) {
    stop("`y` matching `nrow(data)` is required when `metric` is 'auc' or 'tss'.", call. = FALSE)
  }

  vars <- fit$vars
  N <- nrow(df)
  p <- length(vars)

  # Predict baseline once
  base_vm <- stats::setNames(
    lapply(vars, function(v) {
      col <- df[[v]]
      if (is.factor(col) || is.character(col)) {
        matrix(as.character(col), nrow = N, ncol = 1L)
      } else {
        matrix(as.numeric(col), nrow = N, ncol = 1L)
      }
    }),
    vars
  )
  p_base <- as.numeric(.fesm_predict_any_chunk(fit, base_vm, n_threads = n_threads))

  base_score <- if (metric == "auc") {
    .fastesm_auc(y, p_base)
  } else if (metric == "tss") {
    .fastesm_max_tss(y, p_base)$max_tss
  } else {
    1.0
  }

  rep_mat <- matrix(
    NA_real_,
    nrow = n_perm,
    ncol = p,
    dimnames = list(paste0("perm_", seq_len(n_perm)), vars)
  )

  for (j in seq_len(p)) {
    vj <- vars[j]
    # Stack all n_perm permutations as scenarios in ONE fused C++17 pass
    vm_j <- stats::setNames(
      lapply(vars, function(v) {
        col <- df[[v]]
        if (is.factor(col) || is.character(col)) {
          matrix(rep(as.character(col), times = n_perm), nrow = N, ncol = n_perm)
        } else {
          matrix(rep(as.numeric(col), times = n_perm), nrow = N, ncol = n_perm)
        }
      }),
      vars
    )
    col_j <- df[[vj]]
    is_cat_j <- is.factor(col_j) || is.character(col_j)
    for (b in seq_len(n_perm)) {
      idx_p <- .fesm_with_seed(as.integer(seed) + j * 1000L + b, sample.int(N))
      vm_j[[vj]][, b] <- if (is_cat_j) as.character(col_j[idx_p]) else as.numeric(col_j[idx_p])
    }

    pr_mat <- .fesm_predict_any_chunk(fit, vm_j, n_threads = n_threads)
    if (!is.matrix(pr_mat)) {
      pr_mat <- matrix(pr_mat, nrow = N, ncol = n_perm)
    }

    for (b in seq_len(n_perm)) {
      pb <- pr_mat[, b]
      if (metric == "cor") {
        ok <- is.finite(p_base) & is.finite(pb)
        unchanged <- any(ok) && identical(as.numeric(p_base), as.numeric(pb))
        if (unchanged) {
          rep_mat[b, j] <- 0.0
        } else if (sum(ok) >= 3L && stats::sd(p_base[ok]) > 0 && stats::sd(pb[ok]) > 0) {
          r <- stats::cor(p_base[ok], pb[ok])
          rep_mat[b, j] <- max(0.0, 1.0 - r)
        } else {
          rep_mat[b, j] <- NA_real_
        }
      } else if (metric == "auc") {
        rep_mat[b, j] <- base_score - .fastesm_auc(y, pb)
      } else {
        rep_mat[b, j] <- base_score - .fastesm_max_tss(y, pb)$max_tss
      }
    }
  }

  mean_imp <- colMeans(rep_mat, na.rm = TRUE)
  sd_imp <- if (n_perm > 1L) apply(rep_mat, 2L, stats::sd, na.rm = TRUE) else rep(0.0, p)
  mean_imp[!is.finite(mean_imp)] <- NA_real_
  pos_imp <- pmax(0.0, mean_imp)
  total_imp <- sum(pos_imp, na.rm = TRUE)
  rel_pct <- if (total_imp > 0) {
    100.0 * pos_imp / total_imp
  } else {
    ifelse(is.na(pos_imp), NA_real_, 0.0)
  }

  sum_df <- data.frame(
    variable = vars,
    mean_imp = as.numeric(mean_imp),
    sd_imp = as.numeric(sd_imp),
    rel_imp_pct = as.numeric(rel_pct),
    metric = metric,
    n_perm = n_perm,
    n_defined = colSums(is.finite(rep_mat)),
    stringsAsFactors = FALSE
  )
  sum_df <- sum_df[order(sum_df$mean_imp, decreasing = TRUE), , drop = FALSE]
  rownames(sum_df) <- NULL

  structure(
    list(
      summary = sum_df,
      replicates = rep_mat,
      provenance = list(
        stage = "varimp_perm",
        metric = metric,
        n_perm = n_perm,
        seed = as.integer(seed)
      )
    ),
    class = "esm_varimp_perm"
  )
}

#' @export
print.esm_varimp_perm <- function(x, ...) {
  cat(sprintf(
    "<esm_varimp_perm> metric='%s' | n_perm=%d | %d predictor(s)\n",
    x$provenance$metric,
    x$provenance$n_perm,
    nrow(x$summary)
  ))
  print(
    x$summary[, c("variable", "mean_imp", "sd_imp", "rel_imp_pct")],
    row.names = FALSE,
    digits = 3
  )
  invisible(x)
}

#' Light-Mode Palatino Univariate Partial Dependence Plot
#'
#' Computes and plots exact marginal univariate partial dependence curves for
#' any `"esm_fit"` (all nine algorithms) or `"esm_ensemble"`, showing marginal
#' mean response, interquartile ICE spread across calibration backgrounds, and
#' optional presence rug ticks on a crisp light-mode `#FFFFFF` background.
#'
#' @param fit An `"esm_fit"` or `"esm_ensemble"` object.
#' @param vars Optional character vector of continuous predictor names to plot
#'   (defaults to all continuous predictors in `fit$vars`).
#' @param data Optional calibration `data.frame` or `"esm_dataset"` (defaults to
#'   `fit$cal_data`).
#' @param n_grid Integer number of grid points per predictor (default `50L`).
#' @param max_bg Maximum number of background calibration rows averaged for
#'   Friedman partial dependence & IQR ribbon (default `60L`).
#' @param rug Logical; overlay presence observation rug ticks (default `TRUE`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param base_size Base font size (default `11`).
#' @param base_family Optional font family (auto-detects `"Palatino Linotype"`
#'   on Windows).
#'
#' @return A `ggplot` object (carrying `$data` of the evaluated response table).
#' @references
#' Friedman, J. H. (2001). Greedy function approximation: A gradient boosting
#' machine. *The Annals of Statistics*, 29(5), 1189-1232.
#' <https://doi.org/10.1214/aos/1013203451>.
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::p_pdp()`.)
#' @keywords internal
esm_plot_pdp <- function(
  fit,
  vars = NULL,
  data = NULL,
  n_grid = 50L,
  max_bg = 60L,
  rug = TRUE,
  n_threads = 1L,
  base_size = 11,
  base_family = NULL
) {
  .need_ggplot2()
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  df <- .fesm_resolve_cal_data(fit, data = data)
  num_vars <- fit$vars[vapply(df[fit$vars], is.numeric, logical(1))]
  if (is.null(vars)) {
    vars <- num_vars
  } else {
    vars <- intersect(as.character(vars), num_vars)
  }
  if (length(vars) == 0L) {
    stop("No continuous predictors found to plot.", call. = FALSE)
  }

  n_grid <- max(10L, as.integer(n_grid))
  n_bg <- min(nrow(df), max(5L, as.integer(max_bg)))
  bg_idx <- unique(as.integer(round(seq(1, nrow(df), length.out = n_bg))))
  bg_df <- df[bg_idx, , drop = FALSE]
  nb <- nrow(bg_df)

  curve_list <- vector("list", length(vars))
  rug_list <- vector("list", length(vars))
  y_pres_idx <- if (!is.null(fit$y) && length(fit$y) == nrow(df)) {
    which(fit$y == 1L)
  } else {
    seq_len(nrow(df))
  }

  for (i in seq_along(vars)) {
    vn <- vars[i]
    rng <- range(df[[vn]], na.rm = TRUE)
    gx <- seq(rng[1L], rng[2L], length.out = n_grid)
    # Build (nb x n_grid) var_mats so ALL grid points x background rows run in ONE fused C++ pass
    vm <- stats::setNames(
      lapply(fit$vars, function(v) {
        if (v == vn) {
          matrix(rep(gx, each = nb), nrow = nb, ncol = n_grid)
        } else {
          col <- bg_df[[v]]
          if (is.factor(col) || is.character(col)) {
            matrix(rep(as.character(col), times = n_grid), nrow = nb, ncol = n_grid)
          } else {
            matrix(rep(as.numeric(col), times = n_grid), nrow = nb, ncol = n_grid)
          }
        }
      }),
      fit$vars
    )
    pm <- .fesm_predict_any_chunk(fit, vm, n_threads = n_threads)
    if (!is.matrix(pm)) {
      pm <- matrix(pm, nrow = nb, ncol = n_grid)
    }

    curve_list[[i]] <- data.frame(
      variable = vn,
      x = gx,
      mean = colMeans(pm, na.rm = TRUE),
      q25 = apply(pm, 2L, stats::quantile, probs = 0.25, na.rm = TRUE, names = FALSE),
      q75 = apply(pm, 2L, stats::quantile, probs = 0.75, na.rm = TRUE, names = FALSE),
      stringsAsFactors = FALSE
    )
    rug_list[[i]] <- data.frame(
      variable = vn,
      x = as.numeric(df[[vn]][y_pres_idx]),
      stringsAsFactors = FALSE
    )
  }

  plot_df <- do.call(rbind, curve_list)
  plot_df$variable <- factor(plot_df$variable, levels = vars)
  rug_df <- do.call(rbind, rug_list)
  rug_df$variable <- factor(rug_df$variable, levels = vars)

  title_lbl <- if (inherits(fit, "esm_ensemble")) {
    sprintf("Partial Dependence Responses (Consensus: %s)", fit$method)
  } else {
    sprintf("Partial Dependence Responses (%s-ESM)", toupper(fit$algorithm %||% "rf"))
  }

  .data <- ggplot2::.data
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[["x"]], y = .data[["mean"]])) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[["q25"]], ymax = .data[["q75"]]),
      fill = "#1B4F72",
      alpha = 0.20
    ) +
    ggplot2::geom_line(colour = "#1B4F72", linewidth = 0.95) +
    ggplot2::facet_wrap(~variable, scales = "free_x") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Predictor value",
      y = "Predicted suitability",
      title = title_lbl,
      subtitle = "Line = marginal mean; band = interquartile ICE spread"
    ) +
    .fesm_theme_light(base_size = base_size, base_family = base_family)

  if (isTRUE(rug) && nrow(rug_df) > 0L) {
    p <- p +
      ggplot2::geom_rug(
        data = rug_df,
        ggplot2::aes(x = .data[["x"]]),
        inherit.aes = FALSE,
        sides = "b",
        colour = "#C0392B",
        alpha = 0.45,
        linewidth = 0.4
      )
  }
  p
}

#' Light-Mode Palatino Bivariate Partial Dependence Surface
#'
#' Evaluates and plots a joint two-predictor conditional suitability
#' surface for an `"esm_fit"` or `"esm_ensemble"` using a vibrant Reversed
#' Spectral palette on a crisp `#FFFFFF` background with framed horizontal
#' colourbar and optional presence points. Other numeric predictors are held
#' at calibration medians and factors at modes. Despite the historical function
#' name, this is a conditional surface, not a background-averaged bivariate PDP.
#'
#' @param fit An `"esm_fit"` or `"esm_ensemble"` object.
#' @param vars Length-2 character vector of continuous predictor names in
#'   `fit$vars`.
#' @param data Optional calibration `data.frame` or `"esm_dataset"` (defaults to
#'   `fit$cal_data`).
#' @param n_grid Integer grid resolution per axis (default `30L`, evaluating
#'   `n_grid^2` points).
#' @param show_points Logical; overlay presence observations (default `TRUE`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param base_size Base font size (default `11`).
#' @param base_family Optional font family (auto-detects `"Palatino Linotype"`
#'   on Windows).
#'
#' @return A `ggplot` object.
#' @references
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::p_bpdp()`.)
#' @keywords internal
esm_plot_bpdp <- function(
  fit,
  vars,
  data = NULL,
  n_grid = 30L,
  show_points = TRUE,
  n_threads = 1L,
  base_size = 11,
  base_family = NULL
) {
  .need_ggplot2()
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  vars <- as.character(vars)
  if (length(vars) != 2L || !all(vars %in% fit$vars)) {
    stop("`vars` must be a length-2 character vector of predictors in `fit$vars`.", call. = FALSE)
  }
  df <- .fesm_resolve_cal_data(fit, data = data)
  if (!is.numeric(df[[vars[1L]]]) || !is.numeric(df[[vars[2L]]])) {
    stop("Both predictors in `vars` must be numeric for `esm_plot_bpdp()`.", call. = FALSE)
  }

  n_grid <- max(10L, as.integer(n_grid))
  g1 <- seq(
    min(df[[vars[1L]]], na.rm = TRUE),
    max(df[[vars[1L]]], na.rm = TRUE),
    length.out = n_grid
  )
  g2 <- seq(
    min(df[[vars[2L]]], na.rm = TRUE),
    max(df[[vars[2L]]], na.rm = TRUE),
    length.out = n_grid
  )
  grid_df <- expand.grid(v1 = g1, v2 = g2)
  N <- nrow(grid_df)

  vm <- stats::setNames(
    lapply(fit$vars, function(v) {
      if (v == vars[1L]) {
        matrix(grid_df$v1, nrow = N, ncol = 1L)
      } else if (v == vars[2L]) {
        matrix(grid_df$v2, nrow = N, ncol = 1L)
      } else {
        col <- df[[v]]
        if (is.factor(col) || is.character(col)) {
          tab <- sort(table(as.character(col)), decreasing = TRUE)
          matrix(rep(names(tab)[1L], N), nrow = N, ncol = 1L)
        } else {
          matrix(rep(stats::median(col, na.rm = TRUE), N), nrow = N, ncol = 1L)
        }
      }
    }),
    fit$vars
  )

  grid_df$suitability <- as.numeric(.fesm_predict_any_chunk(fit, vm, n_threads = n_threads))

  spec_pal <- c("#2B5B84", "#2E8B8B", "#78C679", "#F7E363", "#F39237", "#C0392B")
  .data <- ggplot2::.data
  p <- ggplot2::ggplot(
    grid_df,
    ggplot2::aes(x = .data[["v1"]], y = .data[["v2"]], fill = .data[["suitability"]])
  ) +
    ggplot2::geom_raster(interpolate = FALSE) +
    ggplot2::geom_contour(
      ggplot2::aes(z = .data[["suitability"]], fill = NULL),
      colour = "#0F172A",
      alpha = 0.35,
      linewidth = 0.35,
      bins = 6L
    ) +
    ggplot2::scale_fill_gradientn(
      colours = spec_pal,
      limits = c(0, 1),
      name = "Suitability",
      guide = ggplot2::guide_colorbar(
        title.position = "top",
        title.hjust = 0.5,
        barwidth = ggplot2::unit(7, "cm"),
        barheight = ggplot2::unit(0.4, "cm"),
        frame.colour = "#0F172A",
        frame.linewidth = 0.5,
        ticks.colour = "#0F172A"
      )
    ) +
    ggplot2::labs(
      x = vars[1L],
      y = vars[2L],
      title = sprintf("Bivariate Partial Dependence: %s x %s", vars[1L], vars[2L])
    ) +
    .fesm_theme_light(base_size = base_size, base_family = base_family)

  if (isTRUE(show_points) && !is.null(fit$y) && length(fit$y) == nrow(df)) {
    pres_df <- data.frame(v1 = df[[vars[1L]]][fit$y == 1L], v2 = df[[vars[2L]]][fit$y == 1L])
    p <- p +
      ggplot2::geom_point(
        data = pres_df,
        ggplot2::aes(x = .data[["v1"]], y = .data[["v2"]]),
        inherit.aes = FALSE,
        shape = 21,
        size = 1.9,
        fill = "#FFFFFF",
        colour = "#0F172A",
        stroke = 0.5,
        alpha = 0.85
      )
  }
  p
}

#' Light-Mode Palatino Extrapolation & Novelty Plot
#'
#' Visualizes baseline-referenced `Shape` extrapolation surfaces, univariate vs.
#' combinatorial extrapolation regimes, or multi-scenario novelty density
#' distributions from [esm_calc_shape()] or [esm_project()] on a crisp `#FFFFFF`
#' light-mode canvas.
#'
#' @param x A `terra::SpatRaster` from [esm_calc_shape()], an
#'   `"esm_projection"` from [esm_project()], a `list(shape, univar_comb)` from
#'   `esm_calc_shape(..., univar_comb = TRUE)`, or a numeric vector/matrix of
#'   `Shape` values.
#' @param type Display mode: `"auto"` (default; `"map"` for `SpatRaster`,
#'   `"density"` for matrix/vector/`esm_projection`), `"map"`, `"univar_comb"`,
#'   or `"density"`.
#' @param shape_cutoffs Numeric vector of vertical reference thresholds shown on
#'   density plots (default `c(50, 100)`).
#' @param cap_quantile Upper quantile cap for continuous `Shape` map colour
#'   scaling so extreme outliers do not wash out gradients (default `0.99`).
#' @param base_size Base font size (default `11`).
#' @param base_family Optional font family (auto-detects `"Palatino Linotype"`
#'   on Windows).
#'
#' @return A `ggplot` object.
#' @references
#' Velazco, S. J. E., Rose, M. B., De Marco, P., Regan, H. M. & Franklin, J.
#' (2024). How far can I extrapolate my species distribution model? Exploring
#' shape, a novel method. *Ecography*, 2024(3), e06992.
#' <https://doi.org/10.1111/ecog.06992>. (`flexsdm::p_extra()`.)
#' @keywords internal
esm_plot_extrapolation <- function(
  x,
  type = c("auto", "map", "univar_comb", "density"),
  shape_cutoffs = c(50, 100),
  cap_quantile = 0.99,
  base_size = 11,
  base_family = NULL
) {
  .need_ggplot2()
  type <- match.arg(type)
  if (type == "auto") {
    type <- if (inherits(x, "SpatRaster")) "map" else "density"
  }
  .data <- ggplot2::.data

  if (type %in% c("map", "univar_comb")) {
    if (!inherits(x, "SpatRaster")) {
      stop(
        "`type = 'map'` or `'univar_comb'` requires a `terra::SpatRaster` from `esm_calc_shape()`.",
        call. = FALSE
      )
    }
    if (type == "univar_comb") {
      lyr <- if ("uni_comb" %in% names(x)) {
        x[["uni_comb"]]
      } else if (terra::nlyr(x) >= 2L) {
        x[[2L]]
      } else {
        stop("No `uni_comb` layer found in `x`.", call. = FALSE)
      }
      df_r <- terra::as.data.frame(lyr, xy = TRUE, na.rm = TRUE)
      names(df_r)[3L] <- "cls"
      df_r$label <- factor(
        ifelse(df_r$cls == 2, "Univariate extrapolation", "Combinatorial / interior"),
        levels = c("Combinatorial / interior", "Univariate extrapolation")
      )
      return(
        ggplot2::ggplot(
          df_r,
          ggplot2::aes(x = .data[["x"]], y = .data[["y"]], fill = .data[["label"]])
        ) +
          ggplot2::geom_raster() +
          ggplot2::coord_equal() +
          ggplot2::scale_fill_manual(
            values = c(
              "Combinatorial / interior" = "#1B4F72",
              "Univariate extrapolation" = "#C0392B"
            ),
            name = "Extrapolation regime"
          ) +
          ggplot2::labs(x = NULL, y = NULL, title = "Univariate vs. Combinatorial Extrapolation") +
          .fesm_theme_light(base_size = base_size, base_family = base_family)
      )
    }
    lyr <- if ("extrapolation" %in% names(x)) x[["extrapolation"]] else x[[1L]]
    df_r <- terra::as.data.frame(lyr, xy = TRUE, na.rm = TRUE)
    names(df_r)[3L] <- "shape"
    cap_hi <- as.numeric(stats::quantile(
      df_r$shape,
      probs = min(1, max(0.5, cap_quantile)),
      na.rm = TRUE
    ))
    if (!is.finite(cap_hi) || cap_hi <= 0) {
      cap_hi <- max(df_r$shape, na.rm = TRUE)
    }
    df_r$shape_plot <- pmin(df_r$shape, cap_hi)
    # Original light ochre to dark umber scale for increasing novelty.
    nov_pal <- c("#FFF2CE", "#EFC975", "#D99A36", "#B66B22", "#88441F", "#502817")
    return(
      ggplot2::ggplot(
        df_r,
        ggplot2::aes(x = .data[["x"]], y = .data[["y"]], fill = .data[["shape_plot"]])
      ) +
        ggplot2::geom_raster() +
        ggplot2::coord_equal() +
        ggplot2::scale_fill_gradientn(
          colours = nov_pal,
          limits = c(0, cap_hi),
          name = "Shape novelty",
          guide = ggplot2::guide_colorbar(
            title.position = "top",
            title.hjust = 0.5,
            barwidth = ggplot2::unit(7, "cm"),
            barheight = ggplot2::unit(0.4, "cm"),
            frame.colour = "#0F172A",
            frame.linewidth = 0.5,
            ticks.colour = "#0F172A"
          )
        ) +
        ggplot2::labs(x = NULL, y = NULL, title = "Shape Extrapolation Novelty Surface") +
        .fesm_theme_light(base_size = base_size, base_family = base_family)
    )
  }

  # Density view across scenarios or single vector
  if (inherits(x, "esm_projection")) {
    sh <- x$shape
  } else if (is.list(x) && !is.null(x$shape)) {
    sh <- x$shape
  } else if (inherits(x, "SpatRaster")) {
    sh <- terra::values(
      if ("extrapolation" %in% names(x)) x[["extrapolation"]] else x[[1L]],
      mat = TRUE
    )
  } else {
    sh <- x
  }

  if (is.matrix(sh)) {
    cn <- colnames(sh)
    if (is.null(cn)) {
      cn <- paste0("Scenario_", seq_len(ncol(sh)))
    }
    long_df <- do.call(
      rbind,
      lapply(seq_len(ncol(sh)), function(j) {
        v <- as.numeric(sh[, j])
        v <- v[is.finite(v)]
        if (length(v) == 0L) {
          return(NULL)
        }
        data.frame(scenario = cn[j], shape = v, stringsAsFactors = FALSE)
      })
    )
  } else {
    v <- as.numeric(sh)
    v <- v[is.finite(v)]
    long_df <- data.frame(scenario = "Projection", shape = v, stringsAsFactors = FALSE)
  }
  if (is.null(long_df) || nrow(long_df) == 0L) {
    stop("No finite Shape values to plot.", call. = FALSE)
  }
  long_df$scenario <- factor(long_df$scenario, levels = unique(long_df$scenario))

  pal <- rep(
    c("#1B4F72", "#117A65", "#C0392B", "#C6841A", "#6C3483", "#2E86AB"),
    length.out = length(levels(long_df$scenario))
  )
  p <- ggplot2::ggplot(
    long_df,
    ggplot2::aes(x = .data[["shape"]], fill = .data[["scenario"]], colour = .data[["scenario"]])
  ) +
    ggplot2::geom_density(alpha = 0.25, linewidth = 0.85) +
    ggplot2::scale_fill_manual(values = pal, name = "Scenario") +
    ggplot2::scale_colour_manual(values = pal, name = "Scenario") +
    ggplot2::labs(
      x = "Shape extrapolation distance",
      y = "Density",
      title = "Multivariate Extrapolation Novelty Distribution"
    ) +
    .fesm_theme_light(base_size = base_size, base_family = base_family)

  if (length(shape_cutoffs) > 0L) {
    for (ct in shape_cutoffs[is.finite(shape_cutoffs)]) {
      p <- p +
        ggplot2::geom_vline(
          xintercept = ct,
          linetype = "dashed",
          colour = "#475569",
          linewidth = 0.55
        )
    }
  }
  p
}
