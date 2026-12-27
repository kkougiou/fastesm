#' Screen Environmental Outliers in Species Occurrence Records
#'
#' Flags environmental outliers among occurrence records using three
#' complementary criteria following `flexsdm::env_outliers()`: (1) univariate
#' Tukey IQR fences (`1.5 * IQR`), (2) Chapman (2005) reverse-jackknife distance
#' jumps on sorted environmental values, and (3) multivariate Mahalanobis
#' chi-square distance.
#'
#' @param data Either an `"esm_dataset"`, an `"esm_occurrences"` object, or a
#'   `data.frame` containing environmental columns (or coordinates paired with
#'   `env_raster`).
#' @param env_raster Optional `terra::SpatRaster` from which to extract
#'   environmental values when `data` contains only coordinates (`x`/`y` or
#'   `lon`/`lat`).
#' @param vars Optional character vector of continuous predictor names (defaults
#'   to all numeric predictor columns).
#' @param iqr_mult Tukey IQR fence multiplier (default `1.5`).
#' @param mahal_prob Chi-square quantile cutoff for multivariate Mahalanobis
#'   flagging (default `0.99`).
#' @param min_methods Minimum number of methods (out of 3: IQR, reverse-jackknife,
#'   Mahalanobis) required to mark a record as a consensus outlier (default `2L`).
#'
#' @return A list of class `"esm_env_outliers"` with `$flags` (`data.frame` with
#'   `flag_iqr`, `flag_rev_jack`, `flag_mahal`, `n_flags`, `is_outlier`),
#'   `$clean_indices`, `$outlier_indices`, and `$summary`.
#' @references
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::env_outliers()`.)
#'
#' Chapman, A. D. (2005). *Principles and Methods of Data Cleaning: Primary
#' Species and Species-Occurrence Data*, version 1.0. Global Biodiversity
#' Information Facility, Copenhagen.
#' <https://www.gbif.org/document/80528/principles-and-methods-of-data-cleaning>.
#' (Reverse jackknife.)
#' @keywords internal
esm_clean_env_outliers <- function(
  data,
  env_raster = NULL,
  vars = NULL,
  iqr_mult = 1.5,
  mahal_prob = 0.99,
  min_methods = 2L
) {
  extracted_from_raster <- FALSE
  if (inherits(data, "esm_dataset")) {
    env_df <- data$env_data[data$y == 1L, , drop = FALSE]
  } else if (inherits(data, "esm_occurrences")) {
    if (is.null(env_raster)) {
      stop("Supply `env_raster` when passing `esm_occurrences`.", call. = FALSE)
    }
    env_df <- .fesm_extract_env(env_raster, as.matrix(data$data[, c("x", "y"), drop = FALSE]))
    extracted_from_raster <- TRUE
  } else if (inherits(data, "sf") || inherits(data, "sfc")) {
    if (is.null(env_raster)) {
      stop("Supply `env_raster` when passing an `sf`/`sfc` object.", call. = FALSE)
    }
    xy <- .fesm_extract_xy(
      data,
      target_crs = terra::crs(env_raster),
      allow_multi_species = TRUE,
      filter_finite = FALSE
    )
    env_df <- .fesm_extract_env(env_raster, xy)
    extracted_from_raster <- TRUE
  } else if (is.data.frame(data)) {
    cn_low <- tolower(names(data))
    has_xy <- (all(c("x", "y") %in% cn_low) ||
      all(c("lon", "lat") %in% cn_low) ||
      all(c("long", "lat") %in% cn_low) ||
      all(c("longitude", "latitude") %in% cn_low) ||
      all(c("decimallongitude", "decimallatitude") %in% cn_low))
    need_extract <- !is.null(env_raster) &&
      has_xy &&
      (is.null(vars) || !all(as.character(vars) %in% names(data)))
    if (need_extract) {
      xy <- .fesm_extract_xy(
        data,
        target_crs = terra::crs(env_raster),
        allow_multi_species = TRUE,
        filter_finite = FALSE
      )
      env_df <- .fesm_extract_env(env_raster, xy)
      extracted_from_raster <- TRUE
    } else {
      env_df <- data
    }
  } else {
    stop(
      "`data` must be an `esm_dataset`, `esm_occurrences`, `sf`, or `data.frame`.",
      call. = FALSE
    )
  }

  num_cols <- names(env_df)[vapply(env_df, is.numeric, logical(1))]
  if (is.null(vars)) {
    vars <- if (extracted_from_raster) {
      num_cols
    } else {
      setdiff(num_cols, c("x", "y", "lon", "lat", "cell", "ID", "y_resp"))
    }
  }
  vars <- intersect(as.character(vars), num_cols)
  if (length(vars) < 1L) {
    stop("No numeric environmental columns found for outlier detection.", call. = FALSE)
  }

  M <- as.matrix(env_df[, vars, drop = FALSE])
  n <- nrow(M)
  p <- ncol(M)

  # Chapman (2005) reverse-jackknife helper
  rev_jack_idx <- function(v) {
    ok <- which(is.finite(v))
    if (length(ok) < 5L) {
      return(integer(0))
    }
    vo <- v[ok]
    ord <- order(vo)
    vs <- vo[ord]
    d <- diff(vs)
    t_val <- (0.95 * sqrt(length(vs))) + 0.2
    mn <- mean(d)
    sd_d <- stats::sd(d)
    if (!is.finite(sd_d) || sd_d <= 0) {
      return(integer(0))
    }
    thr <- mn + t_val * sd_d
    mid <- floor(length(vs) / 2)
    hits <- integer(0)
    lo_j <- which(d[seq_len(mid)] > thr)
    if (length(lo_j) > 0L) {
      hits <- c(hits, seq_len(max(lo_j)))
    }
    hi_j <- which(d[(mid + 1L):length(d)] > thr)
    if (length(hi_j) > 0L) {
      hits <- c(hits, (mid + min(hi_j) + 1L):length(vs))
    }
    ok[ord[unique(hits)]]
  }

  flag_iqr <- rep(FALSE, n)
  flag_rjack <- rep(FALSE, n)
  for (j in seq_len(p)) {
    v <- M[, j]
    ok <- is.finite(v)
    if (sum(ok) < 4L) {
      next
    }
    qs <- stats::quantile(v[ok], probs = c(0.25, 0.75), names = FALSE)
    iqr <- qs[2L] - qs[1L]
    if (is.finite(iqr) && iqr > 0) {
      flag_iqr[ok] <- flag_iqr[ok] |
        (v[ok] < qs[1L] - iqr_mult * iqr) |
        (v[ok] > qs[2L] + iqr_mult * iqr)
    }
    rj <- rev_jack_idx(v)
    if (length(rj) > 0L) flag_rjack[rj] <- TRUE
  }

  flag_mahal <- rep(FALSE, n)
  ok_all <- stats::complete.cases(M)
  if (sum(ok_all) > p + 2L && p >= 2L) {
    Mok <- M[ok_all, , drop = FALSE]
    sds <- apply(Mok, 2L, stats::sd)
    keep_c <- is.finite(sds) & sds > 0
    if (sum(keep_c) >= 2L) {
      Z <- scale(Mok[, keep_c, drop = FALSE])
      S <- stats::cov(Z)
      diag(S) <- diag(S) + 1e-6
      inv_S <- tryCatch(solve(S), error = function(e) NULL)
      if (!is.null(inv_S)) {
        md2 <- rowSums((Z %*% inv_S) * Z)
        flag_mahal[ok_all] <- md2 > stats::qchisq(mahal_prob, df = ncol(Z))
      }
    }
  }

  n_flags <- as.integer(flag_iqr) + as.integer(flag_rjack) + as.integer(flag_mahal)
  is_out <- n_flags >= max(1L, as.integer(min_methods))
  is_unassessed <- (!ok_all) & (!is_out)

  flags_df <- data.frame(
    row_id = seq_len(n),
    flag_iqr = flag_iqr,
    flag_rev_jack = flag_rjack,
    flag_mahal = flag_mahal,
    n_flags = n_flags,
    is_outlier = is_out,
    is_unassessed = is_unassessed,
    stringsAsFactors = FALSE
  )
  structure(
    list(
      flags = flags_df,
      clean_indices = which(!is_out & !is_unassessed),
      outlier_indices = which(is_out),
      unassessed_indices = which(is_unassessed),
      summary = data.frame(
        n_records = n,
        n_assessed = sum(!is_unassessed),
        n_unassessed = sum(is_unassessed),
        n_iqr = sum(flag_iqr),
        n_rev_jack = sum(flag_rjack),
        n_mahal = sum(flag_mahal),
        n_outliers = sum(is_out),
        pct_outlier = if (sum(!is_unassessed) > 0L) {
          100 * sum(is_out) / sum(!is_unassessed)
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    ),
    class = "esm_env_outliers"
  )
}

#' Environmental-Space Occurrence Thinning
#'
#' Reduces environmental sampling bias by partitioning multivariate
#' environmental space into `nbins` equal-width bins per continuous variable
#' (or top PCA axes when `use_pca = TRUE`) and retaining one deterministic
#' occurrence per occupied environmental hyper-cell.
#'
#' @param coords Data frame of coordinates (`x`/`y` or `lon`/`lat`).
#' @param env_raster `terra::SpatRaster` of environmental predictors.
#' @param nbins Integer number of equal-width bins per axis (default `10L`).
#' @param use_pca Logical; if `TRUE` (recommended when `nlyr(env_raster) > 4`),
#'   bins on the first `n_pcs` scaled PCA axes instead of raw layers (default
#'   `FALSE`).
#' @param n_pcs Number of PCA axes when `use_pca = TRUE` (default `3L`).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return A list with `$kept_coords`, `$kept_indices`, `$n_before`, `$n_after`,
#'   and `$nbins`.
#' @references
#' Varela, S., Anderson, R. P., García-Valdés, R. & Fernández-González, F.
#' (2014). Environmental filters reduce the effects of sampling bias and improve
#' predictions of ecological niche models. *Ecography*, 37(11), 1084-1091.
#' <https://doi.org/10.1111/j.1600-0587.2013.00441.x>.
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::occfilt_env()`.)
#' @keywords internal
esm_thin_env <- function(coords, env_raster, nbins = 10L, use_pca = FALSE, n_pcs = 3L, seed = 1L) {
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  xy <- .extract_xy_pres(coords, target_crs = terra::crs(env_raster))
  env_v <- .fesm_extract_env(env_raster, xy)
  num_c <- vapply(env_v, is.numeric, logical(1))
  M <- as.matrix(env_v[, num_c, drop = FALSE])
  eng_thin <- if (isTRUE(use_pca)) "env_thin_pca" else "env_thin_bins"
  ok <- which(stats::complete.cases(M))
  if (length(ok) <= 1L) {
    return(.fesm_attach_meta(
      list(
        kept_coords = coords[ok, , drop = FALSE],
        kept_indices = ok,
        n_before = nrow(coords),
        n_after = length(ok),
        nbins = as.integer(nbins)
      ),
      function_name = "esm_thin_env",
      engine_used   = eng_thin,
      n_threads     = 1L,
      seed          = as.integer(seed),
      parity_ref    = "Varela et al. (2014); flexsdm::occfilt_env()"
    ))
  }

  Mok <- M[ok, , drop = FALSE]
  sds <- apply(Mok, 2L, stats::sd)
  Mok <- Mok[, is.finite(sds) & sds > 0, drop = FALSE]
  if (ncol(Mok) == 0L) {
    return(.fesm_attach_meta(
      list(
        kept_coords = coords[ok[1L], , drop = FALSE],
        kept_indices = ok[1L],
        n_before = nrow(coords),
        n_after = 1L,
        nbins = as.integer(nbins)
      ),
      function_name = "esm_thin_env",
      engine_used   = eng_thin,
      n_threads     = 1L,
      seed          = as.integer(seed),
      parity_ref    = "Varela et al. (2014); flexsdm::occfilt_env()"
    ))
  }

  if (isTRUE(use_pca) && ncol(Mok) > 1L) {
    pc <- stats::prcomp(Mok, center = TRUE, scale. = TRUE)
    Mok <- pc$x[, seq_len(min(as.integer(n_pcs), ncol(pc$x))), drop = FALSE]
  }

  nb <- max(2L, as.integer(nbins))
  key <- rep("", nrow(Mok))
  for (j in seq_len(ncol(Mok))) {
    v <- Mok[, j]
    rng <- range(v)
    b <- if (rng[2L] > rng[1L]) {
      pmin(nb, pmax(1L, as.integer(floor((v - rng[1L]) / (rng[2L] - rng[1L]) * nb)) + 1L))
    } else {
      rep(1L, length(v))
    }
    key <- paste0(key, "|", b)
  }

  kept <- .fesm_with_seed(seed, {
    grp <- split(ok, key)
    sort(vapply(grp, function(ids) if (length(ids) == 1L) ids else sample(ids, 1L), integer(1)))
  })
  .fesm_attach_meta(
    list(
      kept_coords = if (is.data.frame(coords)) {
        coords[kept, , drop = FALSE]
      } else {
        xy[kept, , drop = FALSE]
      },
      kept_indices = kept,
      n_before = nrow(coords),
      n_after = length(kept),
      nbins = nb
    ),
    function_name = "esm_thin_env",
    engine_used   = eng_thin,
    n_threads     = 1L,
    seed          = as.integer(seed),
    parity_ref    = "Varela et al. (2014); flexsdm::occfilt_env()"
  )
}

#' C++17 OpenMP A Priori Spatial Trend Predictors
#'
#' Generates normalized `[0, 1]` spatial predictor rasters following Mendes et
#' al. (2020) and `flexsdm::msdm_priori()` for spatial-constraint modeling:
#' - `"xy"`: standardized longitude (`msdm_lon`) and latitude (`msdm_lat`),
#' - `"min"`: distance to nearest presence (`msdm_min`),
#' - `"cml"`: cumulative distance to all presences (`msdm_cml`),
#' - `"ker"`: Gaussian kernel density surface around presences (`msdm_ker`).
#'
#' @param pres_coords Presence coordinates (`sf`, `data.frame`, or 2-column matrix).
#' @param env_raster Template `terra::SpatRaster` defining grid geometry and `NA` mask.
#' @param method One of `"xy"`, `"min"`, `"cml"`, or `"ker"`.
#' @param sigma_m Optional Gaussian kernel bandwidth (m) for `"ker"` (defaults
#'   to SD of pairwise inter-presence distances following `flexsdm`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return A `terra::SpatRaster` of normalized `[0, 1]` a priori MSDM layer(s).
#' @references
#' Mendes, P., Velazco, S. J. E., de Andrade, A. F. A. & De Marco, P. (2020).
#' Dealing with overprediction in species distribution models: How adding
#' distance constraints can improve model accuracy. *Ecological Modelling*,
#' 431, 109180. <https://doi.org/10.1016/j.ecolmodel.2020.109180>.
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::msdm_priori()`.)
#' @keywords internal
esm_msdm_priori <- function(
  pres_coords,
  env_raster,
  method = c("xy", "min", "cml", "ker"),
  sigma_m = -1.0,
  n_threads = 1L
) {
  method <- match.arg(method)
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  r1 <- env_raster[[1L]]
  gm <- .fesm_grid_metrics(r1, context = "env_raster", strict_crs = (method != "xy"))
  r_crs <- gm$crs
  is_ll <- gm$is_lonlat
  v0 <- terra::values(r1, mat = FALSE)
  valid_idx <- which(is.finite(v0))
  if (length(valid_idx) == 0L) {
    stop("No valid cells in `env_raster`.", call. = FALSE)
  }

  norm01 <- function(x) {
    rng <- range(x, na.rm = TRUE)
    if (!all(is.finite(rng)) || rng[2L] <= rng[1L]) {
      return(rep(0.0, length(x)))
    }
    (x - rng[1L]) / (rng[2L] - rng[1L])
  }

  xy_q <- terra::xyFromCell(r1, valid_idx)
  if (method == "xy") {
    r_lon <- terra::rast(r1)
    v_lon <- rep(NA_real_, terra::ncell(r1))
    v_lon[valid_idx] <- norm01(xy_q[, 1L])
    terra::values(r_lon) <- v_lon
    names(r_lon) <- "msdm_lon"
    r_lat <- terra::rast(r1)
    v_lat <- rep(NA_real_, terra::ncell(r1))
    v_lat[valid_idx] <- norm01(xy_q[, 2L])
    terra::values(r_lat) <- v_lat
    names(r_lat) <- "msdm_lat"
    return(c(r_lon, r_lat))
  }

  xy_p <- .extract_xy_pres(pres_coords, target_crs = r_crs)
  if (nrow(xy_p) == 0L) {
    stop("No valid presence coordinates supplied.", call. = FALSE)
  }
  m_code <- switch(method, min = 0L, cml = 1L, ker = 2L)
  lu_m <- if (is_ll) 1.0 else gm$linear_unit_m
  raw_v <- msdm_priori_cpp(
    qx = as.numeric(xy_q[, 1L]),
    qy = as.numeric(xy_q[, 2L]),
    px = as.numeric(xy_p[, 1L]),
    py = as.numeric(xy_p[, 2L]),
    method_code = m_code,
    is_lonlat = is_ll,
    sigma_m = as.numeric(sigma_m),
    n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
    coord_scale_m = lu_m
  )
  out_v <- rep(NA_real_, terra::ncell(r1))
  out_v[valid_idx] <- norm01(raw_v)
  r_out <- terra::rast(r1)
  terra::values(r_out) <- out_v
  names(r_out) <- paste0("msdm_", method)
  r_out
}

#' Truncate Habitat Suitability in High-Extrapolation Areas
#'
#' Masks or sets habitat suitability to `trunc_value` (`0` or `NA`) wherever an
#' extrapolation novelty surface (`Shape`, `ExDet`, or `MESS`) exceeds (or falls
#' below, for negative-novelty indices like `MESS`/`ExDet` `< 0`) a scalar
#' `threshold` (`mode = "fixed"`) or an EOO-adaptive bounded `Shape` cutoff
#' (`mode = "eoo_tiered"`, `"clamped_percentile"`, or `"evvia_percentile"`).
#' Optionally performs symmetric baseline-and-future masking and partitions
#' baseline suitable cells into exact Three-State fractions (`Retained`,
#' `Lost_analogue`, `Non_analogue`) summing to `100%`.
#'
#' @param suit `terra::SpatRaster` or numeric vector of habitat suitability
#'   (future or target projection).
#' @param novelty Aligned `terra::SpatRaster` or numeric vector of extrapolation
#'   novelty (e.g., `Shape` distance, `MESS`, or `ExDet`).
#' @param threshold Numeric novelty cutoff used when `mode = "fixed"` (default
#'   `50` for `Shape`; e.g., `0` for `MESS`/`ExDet`).
#' @param direction `"above"` (default; truncate where `novelty > threshold`,
#'   e.g. `Shape` distance) or `"below"` (truncate where `novelty < threshold`,
#'   e.g. `MESS < 0` or `ExDet < 0`).
#' @param trunc_value Replacement value in truncated cells (default `0`).
#' @param mode Threshold selection rule: `"fixed"` (default; backward-compatible
#'   scalar `threshold`), `"eoo_tiered"` (maps `eoo_km2` through `eoo_breaks` to
#'   absolute `tier_thresholds`, floored at `shape_bounds[1]`),
#'   `"clamped_percentile"` (Evvia EOO-quartile novelty percentile clamped
#'   strictly inside `shape_bounds`), or `"evvia_percentile"` (unclamped Evvia
#'   EOO-quartile novelty percentile for exact legacy replication).
#' @param eoo_km2 Taxon equal-area Extent of Occurrence (\eqn{\mathrm{km}^2}),
#'   required when `mode != "fixed"`.
#' @param eoo_breaks Strictly increasing numeric vector of EOO breakpoints
#'   (\eqn{\mathrm{km}^2}) for `mode = "eoo_tiered"` (default `c(500, 5000)`).
#' @param tier_thresholds Numeric vector of length `length(eoo_breaks) + 1`
#'   supplying absolute `Shape` thresholds for narrow (`<= eoo_breaks[1]`),
#'   intermediate, and broad (`> max(eoo_breaks)`) EOO tiers (default
#'   `c(50, 75, 100)`).
#' @param evvia_eoo_quartiles Numeric vector of EOO quartile breaks of length
#'   `length(evvia_probs) - 1` (e.g., `c(Q25, Q50, Q75)`), a named `quantile()`
#'   output of length `length(evvia_probs) + 1`, or a numeric taxon set EOO vector
#'   of length `>= length(evvia_probs)` from which quartile breaks are computed;
#'   required when `mode` is `"clamped_percentile"` or `"evvia_percentile"`.
#' @param evvia_probs Novelty quantile probabilities per EOO quartile bin
#'   (default `c(0.125, 0.25, 0.50, 0.75)`).
#' @param shape_bounds Length-2 numeric vector `c(lower, upper)` defining the
#'   mandatory lower floor for `"eoo_tiered"` and `"clamped_percentile"` and the
#'   upper clamp for `"clamped_percentile"` (default `c(50, 100)`). Guarantees
#'   neither `"eoo_tiered"` nor `"clamped_percentile"` ever returns
#'   `threshold_used < shape_bounds[1]`.
#' @param baseline_suit Optional aligned baseline suitability (`SpatRaster` or
#'   numeric vector) for symmetric Three-State accounting when
#'   `return_three_state = TRUE`.
#' @param baseline_novelty Optional aligned baseline novelty (`SpatRaster` or
#'   numeric vector) for symmetric Three-State accounting when
#'   `return_three_state = TRUE`.
#' @param bin_threshold Optional binary suitability cutoff used to classify
#'   suitable cells (`>= bin_threshold`) when `return_three_state = TRUE`. If
#'   `NULL` and both `baseline_suit` and `suit` contain only `{0, 1}`, defaults
#'   to `0.5`.
#' @param return_three_state Logical; if `FALSE` (default), returns the
#'   truncated `SpatRaster` or numeric vector directly. If `TRUE`, applies
#'   symmetric novelty masking to both `baseline_suit` and `suit` and returns a
#'   structured list with `$truncated_suit`, `$truncated_baseline_suit`,
#'   `$threshold_used`, `$mode`, `$direction`, `$bin_threshold`, and
#'   `$three_state` (masks, counts, percentages summing to `100%` of baseline
#'   suitable cells, plus untruncated totals).
#'
#' @return Truncated `SpatRaster` or numeric vector matching `suit` (when
#'   `return_three_state = FALSE`; for non-`"fixed"` modes, `threshold_used` and
#'   `mode` are attached as attributes), or a structured list when
#'   `return_three_state = TRUE`.
#' @references
#' Velazco, S. J. E., Rose, M. B., De Marco, P., Regan, H. M. & Franklin, J.
#' (2024). How far can I extrapolate my species distribution model? Exploring
#' shape, a novel method. *Ecography*, 2024(3), e06992.
#' <https://doi.org/10.1111/ecog.06992>. (`flexsdm::extra_truncate()`.)
#' @export
esm_truncate_extrapolation <- function(
  suit,
  novelty,
  threshold = 50,
  direction = c("above", "below"),
  trunc_value = 0,
  mode = c("fixed", "eoo_tiered", "clamped_percentile", "evvia_percentile"),
  eoo_km2 = NULL,
  eoo_breaks = c(500, 5000),
  tier_thresholds = c(50, 75, 100),
  evvia_eoo_quartiles = NULL,
  evvia_probs = c(0.125, 0.25, 0.50, 0.75),
  shape_bounds = c(50, 100),
  baseline_suit = NULL,
  baseline_novelty = NULL,
  bin_threshold = NULL,
  return_three_state = FALSE
) {
  direction <- match.arg(direction)
  mode <- match.arg(mode)
  tv <- as.numeric(trunc_value)
  if (length(tv) != 1L) {
    stop("`trunc_value` must be a scalar numeric or NA.", call. = FALSE)
  }

  if (
    !is.numeric(shape_bounds) ||
      length(shape_bounds) != 2L ||
      any(!is.finite(shape_bounds)) ||
      shape_bounds[1L] < 0 ||
      shape_bounds[1L] > shape_bounds[2L]
  ) {
    stop(
      "`shape_bounds` must be a finite length-2 numeric vector `c(lower, upper)` with `0 <= lower <= upper`.",
      call. = FALSE
    )
  }
  sb_lo <- as.numeric(shape_bounds[1L])
  sb_hi <- as.numeric(shape_bounds[2L])

  is_rast <- inherits(suit, "SpatRaster")
  if (is_rast) {
    if (!inherits(novelty, "SpatRaster")) {
      stop("`novelty` must be a `SpatRaster` when `suit` is a `SpatRaster`.", call. = FALSE)
    }
    if (!terra::compareGeom(suit[[1L]], novelty[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
      stop("`suit` and `novelty` rasters must have identical geometry.", call. = FALSE)
    }
    sv_mat <- terra::values(suit, mat = TRUE)
    nv <- as.numeric(terra::values(novelty[[1L]], mat = FALSE))
  } else {
    sv_vec <- as.numeric(suit)
    nv <- as.numeric(novelty)
    if (length(sv_vec) != length(nv)) {
      stop("`suit` and `novelty` must have identical lengths.", call. = FALSE)
    }
  }

  # Resolve threshold according to mode
  if (mode == "fixed") {
    if (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold)) {
      stop(
        "`threshold` must be a single non-NA numeric value when `mode = 'fixed'`.",
        call. = FALSE
      )
    }
    thr <- as.numeric(threshold)
  } else {
    if (
      is.null(eoo_km2) ||
        !is.numeric(eoo_km2) ||
        length(eoo_km2) != 1L ||
        !is.finite(eoo_km2) ||
        eoo_km2 < 0
    ) {
      stop(
        sprintf("`eoo_km2` must be a single finite non-negative number when `mode = '%s'`.", mode),
        call. = FALSE
      )
    }
    eoo_v <- as.numeric(eoo_km2)

    if (mode == "eoo_tiered") {
      if (
        !is.numeric(eoo_breaks) ||
          length(eoo_breaks) < 1L ||
          any(!is.finite(eoo_breaks)) ||
          is.unsorted(eoo_breaks, strictly = TRUE)
      ) {
        stop("`eoo_breaks` must be a strictly increasing finite numeric vector.", call. = FALSE)
      }
      if (
        !is.numeric(tier_thresholds) ||
          length(tier_thresholds) != length(eoo_breaks) + 1L ||
          any(!is.finite(tier_thresholds))
      ) {
        stop(
          "`tier_thresholds` must be a finite numeric vector of length `length(eoo_breaks) + 1`.",
          call. = FALSE
        )
      }
      tier_idx <- findInterval(eoo_v, as.numeric(eoo_breaks), left.open = TRUE) + 1L
      thr <- max(as.numeric(tier_thresholds[tier_idx]), sb_lo)
    } else {
      if (
        !is.numeric(evvia_probs) ||
          length(evvia_probs) < 2L ||
          any(!is.finite(evvia_probs) | evvia_probs < 0 | evvia_probs > 1)
      ) {
        stop(
          "`evvia_probs` must be a finite numeric vector of probabilities in [0, 1] with length >= 2.",
          call. = FALSE
        )
      }
      if (is.null(evvia_eoo_quartiles) || !is.numeric(evvia_eoo_quartiles)) {
        stop(
          sprintf(
            "`evvia_eoo_quartiles` must be supplied (breaks of length %d or cohort EOO vector) when `mode = '%s'`.",
            length(evvia_probs) - 1L,
            mode
          ),
          call. = FALSE
        )
      }
      eq_raw <- as.numeric(evvia_eoo_quartiles)
      eq_fin <- eq_raw[is.finite(eq_raw)]
      m_p <- length(evvia_probs)
      if (length(eq_fin) == m_p - 1L) {
        q_breaks <- sort(eq_fin)
      } else if (
        length(eq_fin) == m_p + 1L &&
          !is.null(names(evvia_eoo_quartiles)) &&
          any(grepl("%$", names(evvia_eoo_quartiles)))
      ) {
        q_breaks <- sort(eq_fin[2L:m_p])
      } else if (length(eq_fin) >= m_p) {
        p_int <- seq(0.0, 1.0, length.out = m_p + 1L)[-c(1L, m_p + 1L)]
        q_breaks <- as.numeric(stats::quantile(eq_fin, probs = p_int, na.rm = TRUE, names = FALSE))
      } else {
        stop(
          sprintf(
            "`evvia_eoo_quartiles` must have length %d (quartile breaks) or >= %d (cohort EOO values).",
            m_p - 1L,
            m_p
          ),
          call. = FALSE
        )
      }
      q_idx <- findInterval(eoo_v, q_breaks, left.open = TRUE) + 1L
      prob_use <- as.numeric(evvia_probs[q_idx])
      nv_fin <- nv[is.finite(nv)]
      if (length(nv_fin) == 0L) {
        stop("`novelty` contains no finite values for percentile thresholding.", call. = FALSE)
      }
      thr_raw <- as.numeric(stats::quantile(nv_fin, probs = prob_use, na.rm = TRUE, names = FALSE))
      thr <- if (mode == "clamped_percentile") {
        min(sb_hi, max(sb_lo, thr_raw))
      } else {
        thr_raw
      }
    }
  }

  bad <- if (direction == "above") (is.finite(nv) & nv > thr) else (is.finite(nv) & nv < thr)
  if (is_rast) {
    sv_tr <- sv_mat
    for (j in seq_len(ncol(sv_tr))) {
      sv_tr[bad & is.finite(sv_tr[, j]), j] <- tv
    }
    out_fut <- terra::rast(suit)
    terra::values(out_fut) <- sv_tr
    names(out_fut) <- names(suit)
  } else {
    sv_tr <- sv_vec
    sv_tr[bad & is.finite(sv_tr)] <- tv
    out_fut <- sv_tr
  }

  if (!isTRUE(return_three_state)) {
    if (mode != "fixed") {
      attr(out_fut, "threshold_used") <- thr
      attr(out_fut, "mode") <- mode
    }
    return(out_fut)
  }

  # Symmetric baseline + future Three-State accounting
  if (is.null(baseline_suit) || is.null(baseline_novelty)) {
    stop(
      "`baseline_suit` and `baseline_novelty` must both be supplied when `return_three_state = TRUE`.",
      call. = FALSE
    )
  }

  if (is_rast) {
    if (terra::nlyr(suit) != 1L) {
      stop(
        "`suit` must be a single-layer `SpatRaster` when `return_three_state = TRUE`.",
        call. = FALSE
      )
    }
    if (!inherits(baseline_suit, "SpatRaster") || !inherits(baseline_novelty, "SpatRaster")) {
      stop(
        "`baseline_suit` and `baseline_novelty` must be `SpatRaster` objects when `suit` is a `SpatRaster`.",
        call. = FALSE
      )
    }
    if (terra::nlyr(baseline_suit) != 1L) {
      stop(
        "`baseline_suit` must be a single-layer `SpatRaster` when `return_three_state = TRUE`.",
        call. = FALSE
      )
    }
    if (
      !terra::compareGeom(suit[[1L]], baseline_suit[[1L]], lyrs = FALSE, stopOnError = FALSE) ||
        !terra::compareGeom(suit[[1L]], baseline_novelty[[1L]], lyrs = FALSE, stopOnError = FALSE)
    ) {
      stop(
        "`baseline_suit`, `baseline_novelty`, `suit`, and `novelty` rasters must have identical geometry.",
        call. = FALSE
      )
    }
    fsv <- as.numeric(sv_mat[, 1L])
    fnv <- nv
    bsv <- as.numeric(terra::values(baseline_suit[[1L]], mat = FALSE))
    bnv <- as.numeric(terra::values(baseline_novelty[[1L]], mat = FALSE))
  } else {
    fsv <- sv_vec
    fnv <- nv
    bsv <- as.numeric(baseline_suit)
    bnv <- as.numeric(baseline_novelty)
    if (length(bsv) != length(fsv) || length(bnv) != length(fsv)) {
      stop(
        "`baseline_suit`, `baseline_novelty`, `suit`, and `novelty` must have identical lengths.",
        call. = FALSE
      )
    }
  }

  if (is.null(bin_threshold)) {
    bsv_f <- bsv[is.finite(bsv)]
    fsv_f <- fsv[is.finite(fsv)]
    if (all(bsv_f %in% c(0, 1)) && all(fsv_f %in% c(0, 1))) {
      bin_thr <- 0.5
    } else {
      stop(
        "`bin_threshold` must be supplied for continuous suitability when `return_three_state = TRUE`.",
        call. = FALSE
      )
    }
  } else {
    if (!is.numeric(bin_threshold) || length(bin_threshold) != 1L || !is.finite(bin_threshold)) {
      stop("`bin_threshold` must be a single finite numeric value.", call. = FALSE)
    }
    bin_thr <- as.numeric(bin_threshold)
  }

  # Symmetric baseline masking using the exact same threshold & direction
  base_bad <- if (direction == "above") {
    (is.finite(bnv) & bnv > thr)
  } else {
    (is.finite(bnv) & bnv < thr)
  }
  bsv_tr <- bsv
  bsv_tr[base_bad & is.finite(bsv_tr)] <- tv
  if (is_rast) {
    out_base <- terra::rast(baseline_suit[[1L]])
    terra::values(out_base) <- bsv_tr
    names(out_base) <- names(baseline_suit)[1L]
  } else {
    out_base <- bsv_tr
  }

  ok_pair <- is.finite(bsv) & is.finite(fsv) & is.finite(bnv) & is.finite(fnv)
  base_analogue <- if (direction == "above") (bnv <= thr) else (bnv >= thr)
  fut_analogue <- if (direction == "above") (fnv <= thr) else (fnv >= thr)

  base_suit_mask <- ok_pair & base_analogue & (bsv >= bin_thr)
  state_retained <- base_suit_mask & fut_analogue & (fsv >= bin_thr)
  state_lost_analogue <- base_suit_mask & fut_analogue & (fsv < bin_thr)
  state_non_analogue <- base_suit_mask & (!fut_analogue)
  state_gained <- ok_pair & base_analogue & (bsv < bin_thr) & fut_analogue & (fsv >= bin_thr)

  base_untrunc <- ok_pair & (bsv >= bin_thr)
  fut_untrunc <- ok_pair & (fsv >= bin_thr)
  ret_untrunc <- base_untrunc & fut_untrunc

  n_base <- as.integer(sum(base_suit_mask))
  n_ret <- as.integer(sum(state_retained))
  n_lost <- as.integer(sum(state_lost_analogue))
  n_non <- as.integer(sum(state_non_analogue))

  pct_ret <- if (n_base > 0L) 100.0 * n_ret / n_base else NA_real_
  pct_lost <- if (n_base > 0L) 100.0 * n_lost / n_base else NA_real_
  pct_non <- if (n_base > 0L) 100.0 * n_non / n_base else NA_real_

  if (is_rast) {
    mk_mask_lyr <- function(flag, nm) {
      v <- rep(NA_integer_, length(flag))
      v[ok_pair] <- as.integer(flag[ok_pair])
      r <- terra::rast(suit[[1L]])
      terra::values(r) <- v
      names(r) <- nm
      r
    }
    masks_out <- c(
      mk_mask_lyr(state_retained, "Retained"),
      mk_mask_lyr(state_lost_analogue, "Lost_analogue"),
      mk_mask_lyr(state_non_analogue, "Non_analogue")
    )
  } else {
    masks_out <- list(
      Retained = state_retained,
      Lost_analogue = state_lost_analogue,
      Non_analogue = state_non_analogue
    )
  }

  n_bu <- as.integer(sum(base_untrunc))
  n_fu <- as.integer(sum(fut_untrunc))
  n_ru <- as.integer(sum(ret_untrunc))

  list(
    truncated_suit = out_fut,
    truncated_baseline_suit = out_base,
    threshold_used = thr,
    mode = mode,
    direction = direction,
    bin_threshold = bin_thr,
    three_state = list(
      masks = masks_out,
      counts = c(
        Retained = n_ret,
        Lost_analogue = n_lost,
        Non_analogue = n_non
      ),
      percentages = c(
        Retained = pct_ret,
        Lost_analogue = pct_lost,
        Non_analogue = pct_non
      ),
      n_baseline_suitable = n_base,
      n_gained_analogue = as.integer(sum(state_gained)),
      untruncated = list(
        n_baseline_suitable = n_bu,
        n_future_suitable = n_fu,
        n_retained = n_ru,
        pct_change = if (n_bu > 0L) 100.0 * (n_fu - n_bu) / n_bu else NA_real_
      ),
      summary = data.frame(
        state = c("Retained", "Lost_analogue", "Non_analogue"),
        n_cells = c(n_ret, n_lost, n_non),
        pct = c(pct_ret, pct_lost, pct_non),
        stringsAsFactors = FALSE
      )
    )
  )
}
