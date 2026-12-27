# Automated Pre-Modelling Utilities (`flexsdm`)
# - esm_select_thinning()   (flexsdm::occfilt_select)
# - esm_homogenize_na()     (flexsdm::homogenize_na)
# - esm_interp_scenarios()  (flexsdm::interp)

# Internal fast inverse-distance Moran's I on a numeric vector & 2D coordinates (zero extra deps)
#' @noRd
.fesm_moran_i <- function(x, xy) {
  ok <- is.finite(x) & is.finite(xy[, 1L]) & is.finite(xy[, 2L])
  x <- x[ok]
  xy <- xy[ok, , drop = FALSE]
  n <- length(x)
  if (n < 4L) {
    return(NA_real_)
  }
  xc <- x - mean(x)
  denom <- sum(xc * xc)
  if (!is.finite(denom) || denom <= 0) {
    return(0.0)
  }
  dmat <- as.matrix(stats::dist(xy))
  W <- matrix(0.0, nrow = n, ncol = n)
  pos <- dmat > 0
  W[pos] <- 1.0 / dmat[pos]
  S0 <- sum(W)
  if (!is.finite(S0) || S0 <= 0) {
    return(0.0)
  }
  num <- as.numeric(crossprod(xc, W %*% xc))
  (n / S0) * (num / denom)
}

#' Automated Spatial Thinning Distance Selection
#'
#' Evaluates a list of candidate thinned occurrence datasets (or automatically
#' generates thinned subsets across `distances_m` using `fastesm`'s C++17
#' greedy thinner) and selects the optimal thinning distance balancing spatial
#' autocorrelation reduction (mean absolute Moran's \eqn{I} across continuous
#' environmental predictors) against retained occurrence count, following
#' Velazco et al. (2022) / `flexsdm::occfilt_select()`.
#'
#' @param occ Either a named list of candidate thinned coordinate `data.frame`s
#'   (following `flexsdm::occfilt_select()`), OR a single raw occurrence
#'   `data.frame` / `"esm_occurrences"` object paired with `distances_m`.
#' @param env_raster A `terra::SpatRaster` of continuous environmental
#'   predictors (or a numeric `data.frame`/`matrix` of pre-extracted predictor
#'   values aligned row-for-row with planar-metre `occ` coordinates) used to
#'   quantify spatial autocorrelation (Moran's \eqn{I}).
#' @param distances_m Optional numeric vector of candidate thinning distances in
#'   metres when `occ` is a single occurrence `data.frame` (ignored when `occ`
#'   is already a named list of candidate thinned datasets).
#' @param lon,lat Coordinate column names when passing `data.frame`s (defaults
#'   to `"x"`, `"y"`, with automatic `"lon"`/`"lat"` fallback).
#' @param min_occ Minimum number of retained occurrences required for a
#'   candidate to be eligible (default `5L`).
#' @param method Selection rule: `"moran_n"` (default; selects the candidate
#'   with the highest retained occurrence count among candidates whose mean
#'   absolute Moran's \eqn{I} is at or below the mean across eligible
#'   candidates, following `flexsdm::occfilt_select()`) or `"lowest_moran"`
#'   (picks the eligible candidate with minimum mean absolute Moran's \eqn{I}).
#' @param seed Deterministic integer seed for C++17 thinning when `distances_m`
#'   is supplied (default `1L`).
#'
#' @return An object of class `"esm_thinning_selection"` containing
#'   `$selected_name`, `$selected_data`, `$selected_dist_m`, `$diagnostics`
#'   (`data.frame` with `candidate`, `dist_m`, `n_occ`, `mean_moran`,
#'   `max_moran`, `eligible`, `selected`), and `$provenance`.
#' @references
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>. (`flexsdm::occfilt_select()`.)
#' @examples
#' set.seed(1)
#' occ <- data.frame(x = runif(18, 0, 12000), y = runif(18, 0, 12000))
#' env <- data.frame(
#'   bio1  = occ$x / 10000 + rnorm(18, sd = 0.2),
#'   bio12 = occ$y / 10000 + rnorm(18, sd = 0.2)
#' )
#' sel <- esm_select_thinning(occ, env, distances_m = c(0, 2500))
#' sel
#' @export
esm_select_thinning <- function(
  occ,
  env_raster,
  distances_m = NULL,
  lon = "x",
  lat = "y",
  min_occ = 5L,
  method = c("moran_n", "lowest_moran"),
  seed = 1L
) {
  is_rast <- inherits(env_raster, "SpatRaster")
  is_tab <- is.data.frame(env_raster) || is.matrix(env_raster)
  if (!is_rast && !is_tab) {
    stop(
      "`env_raster` must be a `terra::SpatRaster` or a numeric `data.frame`/`matrix` of predictors.",
      call. = FALSE
    )
  }
  method <- match.arg(method)
  min_occ <- max(4L, as.integer(min_occ))

  extract_planar_xy <- function(df) {
    if (all(c(lon, lat) %in% names(df))) {
      return(cbind(as.numeric(df[[lon]]), as.numeric(df[[lat]])))
    }
    if (all(c("lon", "lat") %in% names(df))) {
      return(cbind(as.numeric(df[["lon"]]), as.numeric(df[["lat"]])))
    }
    stop(
      sprintf("Coordinate columns (`%s`/`%s` or `lon`/`lat`) not found in `occ`.", lon, lat),
      call. = FALSE
    )
  }

  # Build candidate list either from user-supplied list or via C++17 thinning across distances_m
  cand_dists <- NULL
  cand_envs <- NULL
  if (is.list(occ) && !is.data.frame(occ) && !inherits(occ, "esm_occurrences")) {
    cand_list <- occ
    if (length(cand_list) == 0L) {
      stop("`occ` candidate list must be non-empty.", call. = FALSE)
    }
    if (is.null(names(cand_list))) {
      names(cand_list) <- paste0("cand_", seq_along(cand_list))
    }
    cand_dists <- rep(NA_real_, length(cand_list))
    if (is_tab) {
      env_cols <- colnames(as.data.frame(env_raster))
      cand_envs <- lapply(cand_list, function(cd) {
        cdf <- as.data.frame(cd)
        use_c <- intersect(env_cols, names(cdf))
        if (length(use_c) == 0L) {
          stop(
            "When `env_raster` is tabular and `occ` is a candidate list, each candidate must include predictor columns.",
            call. = FALSE
          )
        }
        cdf[, use_c, drop = FALSE]
      })
    }
  } else {
    if (is.null(distances_m) || length(distances_m) == 0L) {
      stop("Provide `distances_m` when `occ` is a single occurrence table.", call. = FALSE)
    }
    base_df <- if (inherits(occ, "esm_occurrences")) occ$data else as.data.frame(occ)
    if (is_rast) {
      xy_all <- .fesm_extract_xy(
        base_df,
        target_crs = terra::crs(env_raster),
        allow_multi_species = TRUE,
        filter_finite = FALSE
      )
      ok_xy <- is.finite(xy_all[, 1L]) & is.finite(xy_all[, 2L])
      base_df <- base_df[ok_xy, , drop = FALSE]
      xy_all <- xy_all[ok_xy, , drop = FALSE]

      gm <- .fesm_grid_metrics(
        env_raster,
        context = "env_raster",
        strict_crs = any(distances_m > 0)
      )
      is_ll <- gm$is_lonlat
      lu_m <- if (is_ll) 1.0 else gm$linear_unit_m
    } else {
      env_df <- as.data.frame(env_raster)
      if (nrow(env_df) != nrow(base_df)) {
        stop("Tabular `env_raster` must have the same number of rows as `occ`.", call. = FALSE)
      }
      xy_all <- extract_planar_xy(base_df)
      ok_xy <- is.finite(xy_all[, 1L]) & is.finite(xy_all[, 2L])
      base_df <- base_df[ok_xy, , drop = FALSE]
      env_df <- env_df[ok_xy, , drop = FALSE]
      xy_all <- xy_all[ok_xy, , drop = FALSE]
      is_ll <- FALSE
      lu_m <- 1.0
    }

    cand_dists <- as.numeric(distances_m)
    cand_list <- vector("list", length(cand_dists))
    if (is_tab) {
      cand_envs <- vector("list", length(cand_dists))
    }
    names(cand_list) <- paste0("d_", format(cand_dists, trim = TRUE, scientific = FALSE), "m")
    ord_idx <- .fesm_with_seed(seed, sample.int(nrow(xy_all)))
    for (i in seq_along(cand_dists)) {
      dm <- cand_dists[i]
      if (!is.finite(dm) || dm <= 0) {
        cand_list[[i]] <- base_df
        if (is_tab) cand_envs[[i]] <- env_df
      } else {
        d_native <- if (is_ll) dm else (dm / lu_m)
        keep <- thin_points_cpp(xy_all[, 1L], xy_all[, 2L], d_native, is_ll, as.integer(ord_idx))
        cand_list[[i]] <- base_df[keep, , drop = FALSE]
        if (is_tab) cand_envs[[i]] <- env_df[keep, , drop = FALSE]
      }
    }
  }

  n_cand <- length(cand_list)
  diag_rows <- vector("list", n_cand)
  for (i in seq_len(n_cand)) {
    cd <- as.data.frame(cand_list[[i]])
    xy <- if (all(c(lon, lat) %in% names(cd))) {
      cbind(as.numeric(cd[[lon]]), as.numeric(cd[[lat]]))
    } else if (is_rast) {
      .fesm_extract_xy(
        cd,
        target_crs = terra::crs(env_raster),
        allow_multi_species = TRUE,
        filter_finite = FALSE
      )
    } else {
      extract_planar_xy(cd)
    }
    ok_xy <- is.finite(xy[, 1L]) & is.finite(xy[, 2L])
    xy <- xy[ok_xy, , drop = FALSE]
    n_i <- nrow(xy)
    # Moran weights use planar coordinate differences, even after spherical thinning.
    if (is_rast && n_i >= 4L && terra::is.lonlat(env_raster) && diff(range(xy[, 1L])) > 180) {
      stop("For thinning across the antimeridian, use a projected CRS for `occ` and `env_raster`.", call. = FALSE)
    }
    mean_m <- NA_real_
    max_m <- NA_real_
    if (n_i >= 4L) {
      ev <- if (is_rast) {
        .fesm_extract_env(env_raster, xy)
      } else {
        cand_envs[[i]][ok_xy, , drop = FALSE]
      }
      num_c <- which(vapply(ev, is.numeric, logical(1)))
      if (length(num_c) > 0L) {
        mi <- vapply(num_c, function(j) abs(.fesm_moran_i(as.numeric(ev[[j]]), xy)), numeric(1))
        mi <- mi[is.finite(mi)]
        if (length(mi) > 0L) {
          mean_m <- mean(mi)
          max_m <- max(mi)
        }
      }
    }
    diag_rows[[i]] <- data.frame(
      candidate = names(cand_list)[i],
      dist_m = cand_dists[i],
      n_occ = as.integer(n_i),
      mean_moran = mean_m,
      max_moran = max_m,
      eligible = (n_i >= min_occ) && is.finite(mean_m),
      selected = FALSE,
      stringsAsFactors = FALSE
    )
  }
  diag_df <- do.call(rbind, diag_rows)
  elig <- which(diag_df$eligible)
  if (length(elig) == 0L) {
    # Fallback: pick candidate with maximum n_occ
    best_idx <- which.max(diag_df$n_occ)
  } else if (method == "lowest_moran") {
    sub <- diag_df[elig, , drop = FALSE]
    ord <- order(sub$mean_moran, -sub$n_occ)
    best_idx <- elig[ord[1L]]
  } else {
    # flexsdm::occfilt_select rule: filter to mean_moran <= mean(mean_moran), then maximize n_occ
    sub <- diag_df[elig, , drop = FALSE]
    m_thr <- mean(sub$mean_moran, na.rm = TRUE)
    low_m <- which(sub$mean_moran <= m_thr + 1e-12)
    if (length(low_m) == 0L) {
      low_m <- seq_len(nrow(sub))
    }
    ord <- order(-sub$n_occ[low_m], sub$mean_moran[low_m])
    best_idx <- elig[low_m[ord[1L]]]
  }
  diag_df$selected[best_idx] <- TRUE

  structure(
    list(
      selected_name = diag_df$candidate[best_idx],
      selected_data = cand_list[[best_idx]],
      selected_dist_m = diag_df$dist_m[best_idx],
      diagnostics = diag_df,
      provenance = list(
        stage = "select_thinning",
        method = method,
        min_occ = min_occ,
        seed = as.integer(seed)
      )
    ),
    class = "esm_thinning_selection"
  )
}

#' @export
print.esm_thinning_selection <- function(x, ...) {
  cat(sprintf(
    "<esm_thinning_selection> selected='%s' (n=%d, method='%s')\n",
    x$selected_name,
    nrow(x$selected_data),
    x$provenance$method
  ))
  print(x$diagnostics, row.names = FALSE, digits = 3)
  invisible(x)
}

#' Homogenize Missing-Value (`NA`) Footprints Across Predictor Rasters
#'
#' Computes the exact intersection of non-`NA` cells across all layers of a
#' `terra::SpatRaster` (or across every aligned `SpatRaster` in a named list of
#' climate scenarios) and masks every layer to that common valid footprint so
#' downstream sampling, VIF screening, and multi-scenario projection operate on
#' identical spatial masks.
#'
#' @param x Either a multi-layer `terra::SpatRaster` or a named list of aligned
#'   `terra::SpatRaster` stacks.
#'
#' @return A `terra::SpatRaster` or list of `terra::SpatRaster`s matching the
#'   input structure with identical non-`NA` cell footprints across all layers.
#' @references
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>. (`flexsdm::homogenize_na()`.)
#' @keywords internal
esm_homogenize_na <- function(x) {
  if (inherits(x, "SpatRaster")) {
    valid_mask <- sum(is.na(x)) == 0
    return(terra::mask(x, valid_mask, maskvalues = 0))
  }
  if (is.list(x) && length(x) > 0L && all(vapply(x, inherits, logical(1), "SpatRaster"))) {
    r0 <- x[[1L]]
    for (i in seq_along(x)) {
      if (!terra::compareGeom(r0, x[[i]], lyrs = FALSE, stopOnError = FALSE)) {
        stop(
          sprintf("Element %d of `x` does not match the template SpatRaster geometry.", i),
          call. = FALSE
        )
      }
    }
    na_sum <- sum(is.na(x[[1L]]))
    if (length(x) > 1L) {
      for (i in 2:length(x)) {
        na_sum <- na_sum + sum(is.na(x[[i]]))
      }
    }
    valid_mask <- na_sum == 0
    out <- lapply(x, function(r) terra::mask(r, valid_mask, maskvalues = 0))
    names(out) <- names(x)
    return(out)
  }
  stop(
    "`x` must be a `terra::SpatRaster` or a non-empty list of aligned `terra::SpatRaster`s.",
    call. = FALSE
  )
}

#' Linear Temporal Interpolation Between Two Reference Scenarios
#'
#' Performs exact linear cell-by-cell interpolation between two aligned
#' `terra::SpatRaster` layers/stacks (or numeric matrices/vectors) spanning
#' reference years `y1` and `y2`, following `flexsdm::interp()` and
#' supporting multi-layer stacks, custom time steps, and optional GeoTIFF export.
#'
#' @param r1,r2 Two aligned `terra::SpatRaster` objects (single-layer or
#'   identical multi-layer stacks) or two conformable numeric matrices/vectors
#'   representing periods `y1` and `y2`.
#' @param y1,y2 Numeric start and end years (`y2 > y1`).
#' @param step Positive numeric interpolation step in years (default `1`,
#'   annual).
#' @param name_prefix Optional character prefix prepended to year labels
#'   (e.g., `"ssp245"` -> `"ssp245_2020"`, `"ssp245_2021"`, ...).
#' @param out_dir Optional directory path to write one GeoTIFF per interpolated
#'   year when `r1` and `r2` are `SpatRaster`s.
#' @param overwrite Logical; overwrite existing GeoTIFF files when `out_dir` is
#'   set (default `FALSE`).
#'
#' @return For single-layer `SpatRaster` inputs: a multi-layer `SpatRaster`
#'   (one layer per year). For multi-layer `SpatRaster` inputs: a named list of
#'   `SpatRaster` stacks (one per year). For matrix/vector inputs: a named list
#'   of interpolated arrays.
#' @references
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>. (`flexsdm::interp()`.)
#' @keywords internal
esm_interp_scenarios <- function(
  r1,
  r2,
  y1,
  y2,
  step = 1,
  name_prefix = NULL,
  out_dir = NULL,
  overwrite = FALSE
) {
  y1 <- as.numeric(y1)
  y2 <- as.numeric(y2)
  step <- as.numeric(step)
  if (!is.finite(y1) || !is.finite(y2) || y2 <= y1) {
    stop("`y2` must be strictly greater than `y1`.", call. = FALSE)
  }
  if (!is.finite(step) || step <= 0) {
    stop("`step` must be a finite positive number.", call. = FALSE)
  }
  yrs <- seq(y1, y2, by = step)
  if (abs(utils::tail(yrs, 1L) - y2) > 1e-9) {
    yrs <- c(yrs, y2)
  }
  alphas <- (yrs - y1) / (y2 - y1)
  yr_labels <- if (is.null(name_prefix) || !nzchar(name_prefix)) {
    as.character(yrs)
  } else {
    paste0(name_prefix, "_", yrs)
  }

  if (inherits(r1, "SpatRaster") && inherits(r2, "SpatRaster")) {
    if (!terra::compareGeom(r1, r2, lyrs = TRUE, stopOnError = FALSE)) {
      stop("`r1` and `r2` must have identical geometry and layer count.", call. = FALSE)
    }
    diff_r <- r2 - r1
    n_ly <- terra::nlyr(r1)
    if (!is.null(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
    res_list <- vector("list", length(yrs))
    for (i in seq_along(yrs)) {
      ri <- if (alphas[i] == 0) {
        r1
      } else if (alphas[i] == 1) {
        r2
      } else {
        (r1 + alphas[i] * diff_r)
      }
      if (n_ly == 1L) {
        names(ri) <- yr_labels[i]
      } else {
        names(ri) <- names(r1)
      }
      if (!is.null(out_dir)) {
        fp <- file.path(out_dir, paste0(yr_labels[i], ".tif"))
        terra::writeRaster(ri, filename = fp, overwrite = overwrite)
      }
      res_list[[i]] <- ri
    }
    if (n_ly == 1L) {
      out_r <- terra::rast(res_list)
      names(out_r) <- yr_labels
      return(out_r)
    }
    names(res_list) <- yr_labels
    return(res_list)
  }

  if (!identical(dim(r1), dim(r2)) || length(r1) != length(r2)) {
    stop("`r1` and `r2` must have identical dimensions.", call. = FALSE)
  }
  diff_v <- r2 - r1
  out <- lapply(alphas, function(a) {
    if (a == 0) {
      r1
    } else if (a == 1) {
      r2
    } else {
      (r1 + a * diff_v)
    }
  })
  names(out) <- yr_labels
  out
}
