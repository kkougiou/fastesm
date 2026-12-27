#' Clean, Deduplicate, and Conditionally Thin Occurrence Records
#'
#' Validates occurrence coordinates against a template environmental raster (and
#' optional boundary polygon), removes `NA`/duplicate records, optionally wraps
#' \pkg{CoordinateCleaner}, applies conditional spatial thinning (fast built-in
#' C++17 Haversine/Euclidean greedy thinner or optional \pkg{spThin}), and logs
#' full ODMAP v1.0 recorded metadata.
#'
#' @param occ A `data.frame` (with `lon`/`lat` columns) or `sf` point object.
#' @param env_raster A `terra::SpatRaster` of baseline environmental predictors.
#' @param lon Name of longitude / X column when `occ` is a `data.frame`.
#' @param lat Name of latitude / Y column when `occ` is a `data.frame`.
#' @param species Optional name of species column. If `NULL`, all records are
#'   treated as a single species (`"species_1"`).
#' @param boundary Optional `sf` / `SpatVector` polygon restricting valid points.
#' @param use_coordinate_cleaner Logical; if `TRUE`, runs
#'   `CoordinateCleaner::clean_coordinates()` (requires \pkg{CoordinateCleaner}).
#' @param dedup Deduplication granularity: `"cell"` (default; at most 1 record
#'   per raster cell per species), `"coord"` (exact coordinate duplicates), or `"none"`.
#' @param thin_dist_m Optional minimum separation distance in metres (if `NULL`
#'   or `<= 0`, spatial thinning is skipped).
#' @param min_thin_n Optional minimum occurrence count required to trigger spatial
#'   thinning for a species (e.g., `20L` preserves rare endemics unthinned).
#' @param thin_method `"fast_cpp"` (default; deterministic C++17 greedy thinner)
#'   or `"spThin"` (wrapper around `spThin::thin()`).
#' @param min_occ Minimum number of cleaned records required to retain a species
#'   (default `5L`). Excluded taxa are preserved in `$excluded_taxa`.
#' @param seed Integer seed for deterministic thinning order.
#' @param crs_in Optional input CRS (EPSG integer, PROJ string, WKT, or `sf::crs`)
#'   for plain `data.frame` coordinates; when supplied, coordinates are
#'   reprojected to `env_raster`'s CRS via `sf::st_transform()`. If `occ` is
#'   already an `sf` object with an existing CRS that conflicts with `crs_in`,
#'   an informative error is raised.
#'
#' @return An object of class `"esm_occurrences"` containing `$data`, `$summary`,
#'   `$excluded_taxa`, and `$provenance`.
#' @references
#' Zizka, A., Silvestro, D., Andermann, T., Azevedo, J., Duarte Ritter, C.,
#' Edler, D., Farooq, H., Herdean, A., Ariza, M., Scharn, R., Svantesson, S.,
#' Wengström, N., Zizka, V. & Antonelli, A. (2019). CoordinateCleaner:
#' Standardized cleaning of occurrence records from biological collection
#' databases. *Methods in Ecology and Evolution*, 10(5), 744-751.
#' <https://doi.org/10.1111/2041-210X.13152>. (R package `CoordinateCleaner`.)
#'
#' Aiello-Lammens, M. E., Boria, R. A., Radosavljevic, A., Vilela, B. &
#' Anderson, R. P. (2015). spThin: an R package for spatial thinning of species
#' occurrence records for use in ecological niche models. *Ecography*, 38(5),
#' 541-545. <https://doi.org/10.1111/ecog.01132>. (R package `spThin`.)
#' @export
esm_clean_occurrences <- function(occ,
                                  env_raster,
                                  lon = "lon",
                                  lat = "lat",
                                  species = NULL,
                                  boundary = NULL,
                                  use_coordinate_cleaner = FALSE,
                                  dedup = c("cell", "coord", "none"),
                                  thin_dist_m = NULL,
                                  min_thin_n = NULL,
                                  thin_method = c("fast_cpp", "spThin"),
                                  min_occ = 5L,
                                  seed = 1L,
                                  crs_in = NULL) {
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  dedup <- match.arg(dedup)
  thin_method <- match.arg(thin_method)
  need_metric <- (!is.null(thin_dist_m) && is.finite(thin_dist_m) && thin_dist_m > 0) ||
                 isTRUE(use_coordinate_cleaner)
  gm <- .fesm_grid_metrics(env_raster, context = "env_raster", strict_crs = need_metric)
  r_crs <- gm$crs
  is_ll <- gm$is_lonlat
  lu_m  <- gm$linear_unit_m

  if (inherits(occ, "sf")) {
    if (!is.null(crs_in)) {
      in_crs <- sf::st_crs(crs_in)
      if (is.na(in_crs)) stop("`crs_in` could not be parsed as a valid CRS.", call. = FALSE)
      occ_crs <- sf::st_crs(occ)
      if (is.na(occ_crs)) {
        occ <- sf::st_set_crs(occ, in_crs)
      } else if (occ_crs != in_crs) {
        stop("Conflicting CRS: `occ` is an `sf` object whose existing CRS disagrees with `crs_in`.",
             call. = FALSE)
      }
    }
    if (nzchar(r_crs) && !is.na(sf::st_crs(occ))) {
      occ <- sf::st_transform(occ, r_crs)
    }
    xy <- sf::st_coordinates(occ)
    df <- sf::st_drop_geometry(occ)
    df$.x <- as.numeric(xy[, 1L])
    df$.y <- as.numeric(xy[, 2L])
  } else if (is.data.frame(occ)) {
    if (!(lon %in% names(occ)) || !(lat %in% names(occ))) {
      if (identical(lon, "lon") && identical(lat, "lat") && all(c("x", "y") %in% names(occ))) {
        lon <- "x"; lat <- "y"
      } else {
        stop(sprintf("Columns '%s' and '%s' must exist in `occ`.", lon, lat), call. = FALSE)
      }
    }
    df <- occ
    df$.x <- as.numeric(occ[[lon]])
    df$.y <- as.numeric(occ[[lat]])
    if (!is.null(crs_in)) {
      in_crs <- sf::st_crs(crs_in)
      if (is.na(in_crs)) stop("`crs_in` could not be parsed as a valid CRS.", call. = FALSE)
      if (!nzchar(trimws(r_crs))) {
        stop("`env_raster` must have a defined CRS to reproject coordinates from `crs_in`.",
             call. = FALSE)
      }
      fin_xy <- is.finite(df$.x) & is.finite(df$.y)
      if (any(fin_xy)) {
        pts_in <- sf::st_as_sf(
          data.frame(.x = df$.x[fin_xy], .y = df$.y[fin_xy]),
          coords = c(".x", ".y"), crs = in_crs
        )
        xy_tr <- sf::st_coordinates(sf::st_transform(pts_in, r_crs))
        df$.x[fin_xy] <- as.numeric(xy_tr[, 1L])
        df$.y[fin_xy] <- as.numeric(xy_tr[, 2L])
      }
    }
  } else {
    stop("`occ` must be a `data.frame` or `sf` object.", call. = FALSE)
  }

  sp_col <- if (is.null(species)) {
    if ("species" %in% names(df)) {
      df$.species <- as.character(df[["species"]])
    } else {
      df$.species <- "species_1"
    }
    ".species"
  } else {
    if (!(species %in% names(df))) stop(sprintf("Species column '%s' not found in `occ`.", species), call. = FALSE)
    df$.species <- as.character(df[[species]])
    ".species"
  }

  n_raw_total <- nrow(df)
  # Basic coordinate sanity: finite, non-zero-origin (in lonlat), non-equal
  ok_coord <- is.finite(df$.x) & is.finite(df$.y) & !is.na(df[[sp_col]]) & nzchar(df[[sp_col]])
  if (is_ll) {
    ok_coord <- ok_coord & !(df$.x == 0 & df$.y == 0) & (df$.x >= -180 & df$.x <= 180) & (df$.y >= -90 & df$.y <= 90)
  }
  df <- df[ok_coord, , drop = FALSE]

  # Optional CoordinateCleaner wrapper (always reprojects projected coordinates to WGS84 first)
  if (isTRUE(use_coordinate_cleaner) && nrow(df) > 0L) {
    if (!requireNamespace("CoordinateCleaner", quietly = TRUE)) {
      stop("Package `CoordinateCleaner` is required when `use_coordinate_cleaner = TRUE`.", call. = FALSE)
    }
    if (is_ll) {
      cc_lon <- df$.x
      cc_lat <- df$.y
    } else {
      if (!nzchar(trimws(r_crs))) {
        stop("`env_raster` must have a defined CRS to reproject coordinates to WGS84 for `CoordinateCleaner`.",
             call. = FALSE)
      }
      pts_cc <- sf::st_as_sf(data.frame(.x = df$.x, .y = df$.y), coords = c(".x", ".y"), crs = r_crs)
      xy_wgs <- sf::st_coordinates(sf::st_transform(pts_cc, 4326L))
      cc_lon <- as.numeric(xy_wgs[, 1L])
      cc_lat <- as.numeric(xy_wgs[, 2L])
    }
    cc_df <- data.frame(decimalLongitude = cc_lon, decimalLatitude = cc_lat, species = df[[sp_col]])
    flags <- suppressWarnings(CoordinateCleaner::clean_coordinates(
      cc_df, lon = "decimalLongitude", lat = "decimalLatitude", species = "species",
      tests = c("capitals", "centroids", "equal", "gbif", "institutions", "zeros"),
      value = "flagged", verbose = FALSE
    ))
    df <- df[flags, , drop = FALSE]
  }

  # Optional boundary polygon filter
  if (!is.null(boundary) && nrow(df) > 0L) {
    if (inherits(boundary, "SpatVector")) boundary <- sf::st_as_sf(boundary)
    if (nzchar(r_crs) && !is.na(sf::st_crs(boundary))) {
      boundary <- sf::st_transform(boundary, r_crs)
    }
    pts_sf <- sf::st_as_sf(df, coords = c(".x", ".y"), crs = if (nzchar(r_crs)) r_crs else NA)
    inside <- lengths(sf::st_intersects(pts_sf, sf::st_union(sf::st_make_valid(boundary)))) > 0L
    df <- df[inside, , drop = FALSE]
  }

  # Filter to valid non-NA cells in env_raster
  if (nrow(df) > 0L) {
    cells <- terra::cellFromXY(env_raster, cbind(df$.x, df$.y))
    in_r  <- !is.na(cells)
    df <- df[in_r, , drop = FALSE]
    cells <- cells[in_r]
    if (nrow(df) > 0L) {
      vals <- .fesm_extract_env(env_raster, cells)
      ok_env <- stats::complete.cases(vals)
      df <- df[ok_env, , drop = FALSE]
      df$.cell <- cells[ok_env]
    } else {
      df$.cell <- integer(0)
    }
  } else {
    df$.cell <- integer(0)
  }

  # Per-species deduplication + conditional spatial thinning
  sp_list <- unique(df$.species)
  kept_rows <- list()
  sum_rows  <- list()
  excl_rows <- list()

  for (si in seq_along(sp_list)) {
    sp <- sp_list[si]
    sub <- df[df$.species == sp, , drop = FALSE]
    n_after_env <- nrow(sub)

    if (dedup == "cell") {
      sub <- sub[!duplicated(sub$.cell), , drop = FALSE]
    } else if (dedup == "coord") {
      sub <- sub[!duplicated(paste(sub$.x, sub$.y, sep = "|")), , drop = FALSE]
    }
    n_after_dedup <- nrow(sub)

    thinned <- FALSE
    do_thin <- !is.null(thin_dist_m) && is.finite(thin_dist_m) && thin_dist_m > 0 &&
               n_after_dedup > 1L && (is.null(min_thin_n) || n_after_dedup >= min_thin_n)

    if (do_thin) {
      thinned <- TRUE
      if (thin_method == "fast_cpp") {
        ord <- .fesm_with_seed(as.integer(seed) + si, sample.int(nrow(sub)))
        tx <- if (is_ll) sub$.x else sub$.x * lu_m
        ty <- if (is_ll) sub$.y else sub$.y * lu_m
        kp <- thin_points_cpp(tx, ty, as.numeric(thin_dist_m), is_ll, ord)
        sub <- sub[kp, , drop = FALSE]
      } else {
        if (!requireNamespace("spThin", quietly = TRUE)) {
          stop("Package `spThin` is required when `thin_method = 'spThin'`.", call. = FALSE)
        }
        if (!is_ll) stop("`thin_method = 'spThin'` requires lon/lat coordinates.", call. = FALSE)
        th_df <- data.frame(SPEC = sp, LONG = sub$.x, LAT = sub$.y)
        th_res <- .fesm_with_seed(as.integer(seed) + si, suppressWarnings(spThin::thin(
          loc.data = th_df, lat.col = "LAT", long.col = "LONG", spec.col = "SPEC",
          thin.par = thin_dist_m / 1000, reps = 10L, locs.thinned.list.return = TRUE,
          write.files = FALSE, write.log.file = FALSE, verbose = FALSE
        )))
        best_xy <- th_res[[which.max(vapply(th_res, nrow, integer(1)))]]
        kp <- match(paste(best_xy$Longitude, best_xy$Latitude), paste(sub$.x, sub$.y))
        kp <- kp[!is.na(kp)]
        sub <- sub[kp, , drop = FALSE]
      }
    }

    n_final <- nrow(sub)
    retained <- n_final >= as.integer(min_occ)

    sum_rows[[si]] <- data.frame(
      species        = sp,
      n_after_env    = n_after_env,
      n_after_dedup  = n_after_dedup,
      thinned        = thinned,
      n_final        = n_final,
      retained       = retained,
      stringsAsFactors = FALSE
    )

    if (retained) {
      kept_rows[[length(kept_rows) + 1L]] <- data.frame(
        species = sp, x = sub$.x, y = sub$.y, cell = sub$.cell, stringsAsFactors = FALSE
      )
    } else {
      excl_rows[[length(excl_rows) + 1L]] <- data.frame(
        species = sp, n_final = n_final, reason = sprintf("< min_occ (%d)", as.integer(min_occ)),
        stringsAsFactors = FALSE
      )
    }
  }

  out_data <- if (length(kept_rows) > 0L) do.call(rbind, kept_rows) else
    data.frame(species = character(0), x = numeric(0), y = numeric(0), cell = integer(0), stringsAsFactors = FALSE)
  out_sum  <- if (length(sum_rows) > 0L) do.call(rbind, sum_rows) else
    data.frame(species = character(0), n_after_env = integer(0), n_after_dedup = integer(0),
               thinned = logical(0), n_final = integer(0), retained = logical(0), stringsAsFactors = FALSE)
  out_excl <- if (length(excl_rows) > 0L) do.call(rbind, excl_rows) else
    data.frame(species = character(0), n_final = integer(0), reason = character(0), stringsAsFactors = FALSE)

  prov <- list(
    stage                  = "clean_occurrences",
    n_raw_records          = n_raw_total,
    n_clean_records        = nrow(out_data),
    n_retained_taxa        = length(unique(out_data$species)),
    n_excluded_taxa        = nrow(out_excl),
    use_coordinate_cleaner = isTRUE(use_coordinate_cleaner),
    dedup                  = dedup,
    thin_dist_m            = thin_dist_m,
    min_thin_n             = min_thin_n,
    thin_method            = if (is.null(thin_dist_m)) "none" else thin_method,
    min_occ                = as.integer(min_occ),
    crs                    = r_crs,
    crs_in                 = if (is.null(crs_in)) NULL else as.character(sf::st_crs(crs_in)$input),
    is_lonlat              = is_ll,
    linear_unit_m          = lu_m,
    raster_res             = terra::res(env_raster),
    raster_ext             = as.vector(terra::ext(env_raster))
  )

  structure(
    list(data = out_data, summary = out_sum, excluded_taxa = out_excl, provenance = prov),
    class = "esm_occurrences"
  )
}

#' @export
print.esm_occurrences <- function(x, ...) {
  cat(sprintf("<esm_occurrences> %d clean records across %d retained taxa (%d excluded < %d)\n",
              nrow(x$data), x$provenance$n_retained_taxa, x$provenance$n_excluded_taxa, x$provenance$min_occ))
  cat(sprintf("  Dedup: %s | Thinning: %s%s\n",
              x$provenance$dedup,
              if (is.null(x$provenance$thin_dist_m)) "none" else sprintf("%.0f m (%s)", x$provenance$thin_dist_m, x$provenance$thin_method),
              if (!is.null(x$provenance$min_thin_n)) sprintf(" [if n >= %d]", x$provenance$min_thin_n) else ""))
  invisible(x)
}
