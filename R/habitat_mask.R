#' Post-Hoc Habitat & Elevation Masking (Indicative Projected AOH)
#'
#' Applies post-hoc land-cover exclusion and/or elevation-range filtering to a
#' projected suitability or binary distribution `terra::SpatRaster`, computing
#' exact pre-mask, post-mask, and removed area in \eqn{\mathrm{km}^2} under an
#' explicit missing-mask policy (`na_mask_action`) and strict grid alignment
#' (`terra::compareGeom()` and extent differences of at most
#' `1e-9` cells along each axis).
#'
#' @details
#' **Indicative projected AOH vs. IUCN Criterion B AOO:** A habitat-masked SDM
#' projection represents an indicative projected Area of Habitat (AOH; Brooks et
#' al. 2019), **not** an official IUCN Red List Criterion B Area of Occupancy
#' (AOO on a 2 x 2 km grid of confirmed occupied cells). Masked rasters may feed
#' exploratory scenario contrasts (e.g., `fastcons::biodiv_iucn_projected()`),
#' but must **never** be passed directly to `fastcons::biodiv_iucn_critb()` as
#' AOO.
#'
#' @param x Single-layer `terra::SpatRaster` (binary `0/1` or continuous
#'   suitability).
#' @param exclude_mask Optional single-layer `terra::SpatRaster` aligned with
#'   `x`. Declaring `mask_type` supplies units for unlabelled layers.
#'   Conflicting raster units cause an error.
#' @param max_cover Exclude fractions strictly above this threshold in `[0, 1]`.
#'   Leave at zero for binary and distance masks.
#' @param dem Optional single-layer elevation `terra::SpatRaster` aligned
#'   strictly with `x`.
#' @param elevation_range Optional length-2 numeric vector `c(min_elev, max_elev)`
#'   retaining cells with `min_elev <= dem <= max_elev` (required when `dem` is
#'   supplied).
#' @param threshold Optional numeric suitability threshold defining suitable
#'   cells when `x` is continuous (`x >= threshold`). If `NULL`, cells with
#'   `x > 0` are counted as suitable.
#' @param na_mask_action Policy for cells that are finite in `x` but `NA` in
#'   `exclude_mask` or `dem`:
#'   - `"exclude"` (default): excluded from the `pre_km2` denominator and set to
#'     `NA` in the masked output raster.
#'   - `"keep"`: retained as unmasked by the missing mask layer.
#'   - `"remove"`: counted in `pre_km2` and removed as unsuitable (`mask_value`).
#' @param mask_value Numeric replacement value assigned to masked-out cells
#'   (default `0`; may also be `NA_real_`).
#' @param mask_type `"binary_exclude"` excludes ones, `"fraction_threshold"`
#'   excludes fractions above `max_cover`, and `"distance_le_m"` excludes
#'   distances at or below `distance_m`. With a supplied mask, omission warns
#'   and retains the legacy comparison above `max_cover` on the original scale.
#' @param distance_m Non-negative threshold in metres for distance masks only.
#'   Zero excludes cells inside the mapped class.
#' @param removed_pct_bounds Optional inclusive percentage bounds in `[0, 100]`
#'   on suitable area removed by all filters combined. The check fails for
#'   an undefined percentage or a value outside the bounds.
#'
#' @return An object of class `"esm_habitat_mask"` with:
#'   - `$raster`: masked single-layer `SpatRaster`;
#'   - `$summary`: 1-row `data.frame` with `pre_km2`, `post_km2`, `removed_km2`,
#'     `pct_retained`, `pct_removed` by area, `pct_removed_cells` by cell count,
#'     cell counts and
#'     `habitat_type = "indicative_projected_AOH_not_IUCN_AOO"`;
#'   - `$breakdown`: list of removed areas attributable to land-cover mask,
#'     elevation filter, their overlap, and `NA` masks;
#'   - `$provenance`: full masking parameters and IUCN AOH != AOO caveat.
#' @examples
#' x <- terra::rast(nrows = 1, ncols = 3, vals = c(1, 1, 1))
#' distance <- terra::setValues(terra::rast(x), c(0, 10, 11))
#' res <- esm_mask_habitat(
#'   x, distance, mask_type = "distance_le_m", distance_m = 10
#' )
#' round(unlist(res$summary[c("pct_retained", "pct_removed")]), 1)
#' @references
#' Brooks, T. M., Pimm, S. L., Akçakaya, H. R., Buchanan, G. M., Butchart,
#' S. H. M., Foden, W., Hilton-Taylor, C., Hoffmann, M., Jenkins, C. N., Joppa,
#' L., Li, B. V., Menon, V., Ocampo-Peñuela, N. & Rondinini, C. (2019).
#' Measuring terrestrial Area of Habitat (AOH) and its utility for the IUCN Red
#' List. *Trends in Ecology & Evolution*, 34(11), 977-986.
#' <https://doi.org/10.1016/j.tree.2019.06.009>.
#' @export
esm_mask_habitat <- function(x,
                             exclude_mask = NULL,
                             max_cover = 0,
                             dem = NULL,
                             elevation_range = NULL,
                             threshold = NULL,
                             na_mask_action = c("exclude", "keep", "remove"),
                             mask_value = 0,
                             mask_type = NULL,
                             distance_m = NULL,
                             removed_pct_bounds = NULL) {
  if (!inherits(x, "SpatRaster") || terra::nlyr(x) != 1L) {
    stop("`x` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
  }
  na_mask_action <- match.arg(na_mask_action)
  if (!is.null(removed_pct_bounds) &&
      (!is.numeric(removed_pct_bounds) || length(removed_pct_bounds) != 2L ||
       any(!is.finite(removed_pct_bounds)) || removed_pct_bounds[1L] < 0 ||
       removed_pct_bounds[2L] > 100 || removed_pct_bounds[1L] > removed_pct_bounds[2L])) {
    stop("Supply `removed_pct_bounds` as ordered percentages in [0, 100].", call. = FALSE)
  }
  types <- c("binary_exclude", "fraction_threshold", "distance_le_m")
  if (!is.null(mask_type) &&
      (!is.character(mask_type) || length(mask_type) != 1L || !mask_type %in% types)) {
    stop("Unknown `mask_type`. Use binary_exclude, fraction_threshold or distance_le_m.",
         call. = FALSE)
  }
  if (is.null(exclude_mask) && !is.null(mask_type)) {
    stop("A declared mask type requires an `exclude_mask`.", call. = FALSE)
  }
  # A lookup such as types["road"] carries a name that must not affect validation.
  if (!is.null(mask_type)) mask_type <- mask_type[[1L]]
  distance_mask <- identical(mask_type, "distance_le_m")
  if (distance_mask) {
    if (!is.numeric(distance_m) || length(distance_m) != 1L ||
        !is.finite(distance_m) || distance_m < 0) {
      stop("Supply a finite non-negative `distance_m` in metres.", call. = FALSE)
    }
  } else if (!is.null(distance_m)) {
    stop("Use `distance_m` only with a distance_le_m mask.", call. = FALSE)
  }
  if (!is.numeric(max_cover) || length(max_cover) != 1L || !is.finite(max_cover) || max_cover < 0) {
    stop("`max_cover` must be a single finite non-negative number.", call. = FALSE)
  }
  if (identical(mask_type, "fraction_threshold") && max_cover > 1) {
    stop("`max_cover` must be in [0, 1] for fractions.", call. = FALSE)
  }
  if ((distance_mask || identical(mask_type, "binary_exclude")) && max_cover != 0) {
    stop("Non-zero `max_cover` requires fraction_threshold and a value in [0, 1].",
         call. = FALSE)
  }
  if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold))) {
    stop("`threshold` must be NULL or a single finite numeric value.", call. = FALSE)
  }
  if (length(mask_value) != 1L || (!is.na(mask_value) && (!is.numeric(mask_value) || !is.finite(mask_value)))) {
    stop("`mask_value` must be a single finite numeric value or NA.", call. = FALSE)
  }
  mask_value <- as.numeric(mask_value)

  if (!is.null(dem) && is.null(elevation_range)) {
    stop("`elevation_range` must be supplied when `dem` is provided.", call. = FALSE)
  }
  if (is.null(dem) && !is.null(elevation_range)) {
    stop("`dem` must be supplied when `elevation_range` is provided.", call. = FALSE)
  }
  if (!is.null(elevation_range)) {
    if (!is.numeric(elevation_range) || length(elevation_range) != 2L ||
        any(is.na(elevation_range)) || elevation_range[1L] > elevation_range[2L]) {
      stop("`elevation_range` must be a numeric vector `c(min_elev, max_elev)` with `min_elev <= max_elev`.",
           call. = FALSE)
    }
  }

  # Strict geometry/CRS/resolution/extent alignment (zero silent resampling)
  check_grid <- function(layer) {
    terra::compareGeom(x, layer, stopOnError = TRUE)
    # A tolerance based on the larger cell dimension can hide a whole-column shift.
    delta <- abs(as.vector(terra::ext(x)) - as.vector(terra::ext(layer)))
    if (any(delta > rep(terra::res(x), each = 2L) * 1e-9)) {
      stop("Extent mismatch on the original grid.", call. = FALSE)
    }
  }
  if (!is.null(exclude_mask)) {
    if (!inherits(exclude_mask, "SpatRaster") || terra::nlyr(exclude_mask) != 1L) {
      stop("`exclude_mask` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
    }
    tryCatch(
      check_grid(exclude_mask),
      error = function(e) {
        stop("`exclude_mask` geometry does not match `x` (no silent resampling allowed): ",
             conditionMessage(e), call. = FALSE)
      }
    )
  }
  if (!is.null(dem)) {
    if (!inherits(dem, "SpatRaster") || terra::nlyr(dem) != 1L) {
      stop("`dem` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
    }
    tryCatch(
      check_grid(dem),
      error = function(e) {
        stop("`dem` geometry does not match `x` (no silent resampling allowed): ",
             conditionMessage(e), call. = FALSE)
      }
    )
  }

  gm <- .fesm_grid_metrics(x, context = "x", strict_crs = FALSE)
  n_cells <- terra::ncell(x)
  if (nzchar(trimws(gm$crs))) {
    area_km2 <- as.numeric(terra::values(terra::cellSize(x, unit = "km"), mat = FALSE))
  } else {
    res_xy <- terra::res(x)
    area_km2 <- rep(abs(res_xy[1L] * res_xy[2L]) / 1e6, n_cells)
  }

  xv <- as.numeric(terra::values(x, mat = FALSE))
  x_fin <- is.finite(xv)
  is_suit <- if (is.null(threshold)) (x_fin & xv > 0) else (x_fin & xv >= threshold)

  mask_na <- rep(FALSE, n_cells)
  rem_lulc <- rep(FALSE, n_cells)
  rem_elev <- rep(FALSE, n_cells)

  if (!is.null(exclude_mask)) {
    mv <- as.numeric(terra::values(exclude_mask, mat = FALSE))
    m_na <- !is.finite(mv)
    mask_na <- mask_na | m_na
    if (is.null(mask_type)) {
      warning("Declare `mask_type`. Using legacy exclusion above max_cover.", call. = FALSE)
      rem_lulc <- !m_na & mv > max_cover
    } else {
      # An unlabelled layer uses the caller's declared scale. Never convert conflicting units.
      unit <- tolower(trimws(terra::units(exclude_mask)))
      valid_units <- if (distance_mask) {
        c("", "m", "metre", "metres", "meter", "meters")
      } else {
        kind <- if (mask_type == "binary_exclude") "binary" else "fraction"
        c("", "1", "unitless", "dimensionless", kind)
      }
      if (length(unit) != 1L || !unit %in% valid_units) {
        stop("Raster units conflict with `mask_type`.", call. = FALSE)
      }
      if (any(is.infinite(mv))) stop("Mask values must be finite or missing.", call. = FALSE)
      values <- mv[!m_na]
      if (mask_type == "binary_exclude" && any(!values %in% c(0, 1))) {
        stop("A binary mask must contain only 0, 1 or NA.", call. = FALSE)
      }
      if (mask_type == "fraction_threshold" && any(values < 0 | values > 1)) {
        stop("A fraction mask must use [0, 1].", call. = FALSE)
      }
      if (distance_mask && any(values < 0)) {
        stop("Distances in metres cannot be negative.", call. = FALSE)
      }
      rem_lulc <- !m_na & switch(
        mask_type,
        binary_exclude = mv == 1,
        fraction_threshold = mv > max_cover,
        distance_le_m = mv <= distance_m
      )
    }
  }
  if (!is.null(dem)) {
    dv <- as.numeric(terra::values(dem, mat = FALSE))
    d_na <- !is.finite(dv)
    mask_na <- mask_na | d_na
    rem_elev <- (!d_na) & (dv < elevation_range[1L] | dv > elevation_range[2L])
  }

  out_vals <- xv
  n_excluded_na_cells <- 0L
  rem_na_flag <- rep(FALSE, n_cells)

  if (na_mask_action == "exclude") {
    excl_na <- x_fin & mask_na
    n_excluded_na_cells <- as.integer(sum(excl_na))
    evaluable <- x_fin & !mask_na
    rem_cond  <- evaluable & (rem_lulc | rem_elev)
    out_vals[excl_na] <- NA_real_
    out_vals[rem_cond] <- mask_value
    pre_suit  <- evaluable & is_suit
    rem_suit  <- pre_suit & (rem_lulc | rem_elev)
  } else if (na_mask_action == "keep") {
    evaluable <- x_fin
    rem_cond  <- evaluable & (rem_lulc | rem_elev)
    out_vals[rem_cond] <- mask_value
    pre_suit  <- evaluable & is_suit
    rem_suit  <- pre_suit & (rem_lulc | rem_elev)
  } else {
    # na_mask_action == "remove"
    evaluable <- x_fin
    rem_na_flag <- evaluable & mask_na & !(rem_lulc | rem_elev)
    rem_cond  <- evaluable & (rem_lulc | rem_elev | mask_na)
    out_vals[rem_cond] <- mask_value
    pre_suit  <- evaluable & is_suit
    rem_suit  <- pre_suit & (rem_lulc | rem_elev | mask_na)
  }

  post_suit <- pre_suit & !rem_suit

  pre_km2     <- sum(area_km2[pre_suit])
  post_km2    <- sum(area_km2[post_suit])
  removed_km2 <- sum(area_km2[rem_suit])

  rem_lulc_km2    <- sum(area_km2[pre_suit & rem_lulc])
  rem_elev_km2    <- sum(area_km2[pre_suit & rem_elev])
  rem_overlap_km2 <- sum(area_km2[pre_suit & rem_lulc & rem_elev])
  rem_na_km2      <- sum(area_km2[pre_suit & rem_na_flag])

  hab_type <- "indicative_projected_AOH_not_IUCN_AOO"
  sum_df <- data.frame(
    pre_km2             = pre_km2,
    post_km2            = post_km2,
    removed_km2         = removed_km2,
    pct_retained        = if (pre_km2 > 0) 100 * post_km2 / pre_km2 else NA_real_,
    pct_removed         = if (pre_km2 > 0) 100 * removed_km2 / pre_km2 else NA_real_,
    n_pre_cells         = as.integer(sum(pre_suit)),
    n_post_cells        = as.integer(sum(post_suit)),
    n_removed_cells     = as.integer(sum(rem_suit)),
    n_excluded_na_cells = n_excluded_na_cells,
    habitat_type        = hab_type,
    stringsAsFactors    = FALSE
  )

  # Cell counts and physical areas differ on unequal-area grids.
  sum_df$pct_removed_cells <- if (sum_df$n_pre_cells > 0L) {
    100 * sum_df$n_removed_cells / sum_df$n_pre_cells
  } else {
    NA_real_
  }
  if (!is.null(removed_pct_bounds)) {
    if (!is.finite(sum_df$pct_removed)) {
      stop("Removed area percentage is undefined for zero suitable area.", call. = FALSE)
    }
    if (sum_df$pct_removed < removed_pct_bounds[1L] ||
        sum_df$pct_removed > removed_pct_bounds[2L]) {
      stop(sprintf("Removed area %.6g%% is outside the declared bounds [%.6g, %.6g].",
                   sum_df$pct_removed, removed_pct_bounds[1L], removed_pct_bounds[2L]),
           call. = FALSE)
    }
  }

  r_out <- terra::rast(x)
  terra::values(r_out) <- out_vals
  names(r_out) <- names(x)

  prov <- list(
    stage           = "mask_habitat",
    habitat_type    = hab_type,
    iucn_caveat     = paste0(
      "Habitat-masked SDM area represents indicative projected Area of Habitat ",
      "(AOH; Brooks et al. 2019), NOT official IUCN Criterion B Area of Occupancy ",
      "(AOO on a 2x2 km occupied grid). Suitable for exploratory scenario contrasts ",
      "(e.g. fastcons::biodiv_iucn_projected()), never as direct input to ",
      "fastcons::biodiv_iucn_critb()."
    ),
    exclude_mask    = !is.null(exclude_mask),
    max_cover       = as.numeric(max_cover),
    dem             = !is.null(dem),
    elevation_range = if (is.null(elevation_range)) NULL else as.numeric(elevation_range),
    threshold       = threshold,
    na_mask_action  = na_mask_action,
    mask_value      = mask_value,
    crs             = gm$crs,
    is_lonlat       = gm$is_lonlat,
    mask_type       = mask_type,
    distance_m      = distance_m,
    removed_pct_bounds = removed_pct_bounds
  )

  out_obj <- structure(
    list(
      raster     = r_out,
      summary    = sum_df,
      breakdown  = list(
        removed_lulc_km2    = rem_lulc_km2,
        removed_elev_km2    = rem_elev_km2,
        removed_overlap_km2 = rem_overlap_km2,
        removed_na_km2      = rem_na_km2
      ),
      provenance = prov
    ),
    class = "esm_habitat_mask"
  )
  .fesm_attach_meta(
    out_obj,
    function_name = "esm_mask_habitat",
    algorithm     = "aoh_mask",
    engine_used   = "terra_exact",
    n_threads     = 1L,
    seed          = NA_integer_,
    parity_ref    = .fesm_parity_ver("fastesm")
  )
}

#' @export
print.esm_habitat_mask <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<esm_habitat_mask> indicative projected AOH (NOT IUCN AOO)\n"))
  cat(sprintf("  pre=%.2f km\u00b2 -> post=%.2f km\u00b2 (removed=%.2f km\u00b2, %.1f%% retained | na_mask_action='%s')\n",
              s$pre_km2, s$post_km2, s$removed_km2,
              s$pct_retained,
              x$provenance$na_mask_action))
  invisible(x)
}
