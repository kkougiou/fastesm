# Internal helpers for esm_accessible_area() (placed BEFORE roxygen block so
# roxygen2 attaches @export strictly to esm_accessible_area())

#' @noRd
.fesm_local_laea_crs <- function(xy_ll) {
  lon_rad <- as.numeric(xy_ll[, 1L]) * pi / 180
  lon0 <- atan2(mean(sin(lon_rad), na.rm = TRUE), mean(cos(lon_rad), na.rm = TRUE)) * 180 / pi
  if (!is.finite(lon0)) lon0 <- 0.0
  lat0 <- 0.5 * sum(range(as.numeric(xy_ll[, 2L]), na.rm = TRUE))
  if (!is.finite(lat0)) lat0 <- 0.0
  list(
    crs  = sprintf("+proj=laea +lat_0=%.8f +lon_0=%.8f +datum=WGS84 +units=m +no_defs", lat0, lon0),
    lon0 = lon0,
    lat0 = lat0
  )
}

#' @noRd
.fesm_safe_intersect <- function(a, b) {
  res_i <- tryCatch(
    suppressWarnings(sf::st_intersection(a, b)),
    error = function(e) {
      old_s2 <- sf::sf_use_s2(FALSE)
      on.exit(sf::sf_use_s2(old_s2), add = TRUE)
      suppressWarnings(sf::st_intersection(sf::st_make_valid(a), sf::st_make_valid(b)))
    }
  )
  if (nrow(res_i) > 0L && !all(sf::st_is_empty(res_i))) {
    gtypes <- as.character(sf::st_geometry_type(res_i))
    if (any(gtypes == "GEOMETRYCOLLECTION")) {
      res_i <- suppressWarnings(sf::st_collection_extract(res_i, "POLYGON"))
    }
  }
  res_i
}

#' @noRd
.fesm_delaunay_alpha_hull <- function(u_pts_m, n_occ_u, lu_m, alpha = 2, alpha_m = NULL) {
  fallback_used <- NA_character_
  mean_edge_m <- NA_real_
  alpha_m_requested <- if (!is.null(alpha_m)) as.numeric(alpha_m) else NA_real_
  alpha_m_used <- alpha_m_requested
  n_tri_total <- 0L
  n_tri_kept <- 0L

  if (n_occ_u < 4L) {
    hull_m <- if (n_occ_u == 3L) sf::st_convex_hull(u_pts_m) else u_pts_m
    fallback_used <- if (n_occ_u == 3L) "few_points_convex_hull" else "few_points_point_buffer"
    alpha_m_used <- NA_real_
  } else {
    tri_gc <- tryCatch(suppressWarnings(sf::st_triangulate(u_pts_m)), error = function(e) NULL)
    tri_polys <- if (!is.null(tri_gc) && length(tri_gc) > 0L) {
      tryCatch(
        suppressWarnings(sf::st_cast(sf::st_collection_extract(tri_gc, "POLYGON"), "POLYGON")),
        error = function(e) sf::st_sfc(crs = sf::st_crs(u_pts_m))
      )
    } else {
      sf::st_sfc(crs = sf::st_crs(u_pts_m))
    }
    n_tri_total <- length(tri_polys)

    if (n_tri_total == 0L) {
      warning("Delaunay triangulation produced 0 triangles (collinear occurrences); falling back to convex hull.", call. = FALSE)
      hull_m <- sf::st_convex_hull(u_pts_m)
      fallback_used <- "collinear_convex_hull"
      alpha_m_used <- NA_real_
    } else {
      # Map unique input vertex coordinates to integer IDs for exact edge deduplication (A16)
      ref_xy <- sf::st_coordinates(u_pts_m)[, 1:2, drop = FALSE]
      tri_max_e <- numeric(n_tri_total)
      edge_keys <- character(n_tri_total * 3L)
      edge_lens <- numeric(n_tri_total * 3L)
      e_ptr <- 0L
      for (ti in seq_len(n_tri_total)) {
        cc <- sf::st_coordinates(tri_polys[ti])
        v <- cc[seq_len(min(3L, nrow(cc))), 1:2, drop = FALSE]
        if (nrow(v) < 3L) {
          tri_max_e[ti] <- Inf
          next
        }
        v_id <- integer(3L)
        for (vi in 1:3) {
          d2 <- (ref_xy[, 1L] - v[vi, 1L])^2 + (ref_xy[, 2L] - v[vi, 2L])^2
          v_id[vi] <- which.min(d2)
        }
        pairs <- matrix(c(1L, 2L, 2L, 3L, 3L, 1L), ncol = 2L, byrow = TRUE)
        lens_t <- numeric(3L)
        for (ei in 1:3) {
          a <- pairs[ei, 1L]; b <- pairs[ei, 2L]
          d_m <- sqrt((v[a, 1L] - v[b, 1L])^2 + (v[a, 2L] - v[b, 2L])^2) * lu_m
          lens_t[ei] <- d_m
          ia <- v_id[a]; ib <- v_id[b]
          ek <- if (ia <= ib) paste0(ia, "|", ib) else paste0(ib, "|", ia)
          e_ptr <- e_ptr + 1L
          edge_keys[e_ptr] <- ek
          edge_lens[e_ptr] <- d_m
        }
        tri_max_e[ti] <- max(lens_t)
      }
      if (e_ptr > 0L) {
        ek_use <- edge_keys[seq_len(e_ptr)]
        el_use <- edge_lens[seq_len(e_ptr)]
        u_e <- !duplicated(ek_use)
        mean_edge_m <- mean(el_use[u_e], na.rm = TRUE)
      }
      alpha_m_used <- if (!is.null(alpha_m)) as.numeric(alpha_m) else (alpha * mean_edge_m)
      keep_tri <- is.finite(tri_max_e) & (tri_max_e <= alpha_m_used)
      n_tri_kept <- sum(keep_tri)

      if (n_tri_kept == 0L) {
        warning(
          sprintf(
            "Alpha threshold (%.1f m) pruned all %d Delaunay triangles; relaxing to minimum triangle max-edge (%.1f m).",
            alpha_m_used, n_tri_total, min(tri_max_e)
          ),
          call. = FALSE
        )
        alpha_m_used <- min(tri_max_e)
        keep_tri <- is.finite(tri_max_e) & (tri_max_e <= alpha_m_used * (1 + 1e-9))
        n_tri_kept <- sum(keep_tri)
        fallback_used <- "relaxed_min_triangle"
      }
      hull_m <- sf::st_union(sf::st_make_valid(tri_polys[keep_tri]))
    }
  }

  list(
    geom              = hull_m,
    mean_edge_m       = mean_edge_m,
    alpha_m_requested = alpha_m_requested,
    alpha_m_used      = alpha_m_used,
    n_tri_total       = n_tri_total,
    n_tri_kept        = n_tri_kept,
    fallback_used     = fallback_used
  )
}

#' Construct Taxon-Specific Accessible Area (`M`)
#'
#' Builds an accessible-area calibration polygon (`sf`) from presence coordinates
#' via convex hull + buffer, point buffer, user-supplied polygon, metric
#' Delaunay alpha-hull (`"alpha_hull"`, Burgman & Fox 2003), or the range-size-adaptive `"hybrid_eoo"` rule (equal-area EOO convex
#' hull plus modest edge buffer for broad taxa, switching to a wider
#' land-clipped buffered hull with automatic minimum-cell expansion for narrow,
#' linear, or small-sample taxa), clipped to an optional land/study mask (or the
#' non-NA footprint of `env_raster` under `"hybrid_eoo"`).
#'
#' @details
#' Under `method = "alpha_hull"` (and `method = "hybrid_eoo"` with
#' `eoo_hull = "alpha"`), Delaunay triangles are pruned using the Burgman & Fox
#' (2003) / IUCN Red List maximum-edge rule (`max_edge <= alpha * mean_edge_m`,
#' or `max_edge <= alpha_m`), instead of Edelsbrunner et al. (1983)
#' circumradius filtration. For geographic longitude/latitude inputs, points
#' are projected into a local circular-mean equal-area LAEA CRS (handling
#' antimeridian crossings cleanly) before triangulation. Under
#' `method = "hybrid_eoo"`, `min_occ_broad` counts input occurrence records
#' while `eoo_km2` is always computed in an equal-area LAEA projection when a
#' valid CRS is present.
#'
#' @param coords Data frame or matrix with two columns (`x`, `y` or `lon`, `lat`)
#'   in the CRS of `env_raster`.
#' @param env_raster Template `terra::SpatRaster` supplying CRS and extent.
#' @param method One of `"convex_hull_buffer"` (default), `"point_buffer"`,
#'   `"polygon"`, `"hybrid_eoo"`, or `"alpha_hull"`.
#' @param buffer_m Buffer radius in metres (used for `"convex_hull_buffer"` and
#'   `"point_buffer"`, default `50000`). Under `method = "alpha_hull"`, defaults
#'   to `0` when omitted so the unbuffered concave hull is returned, or adds an
#'   optional metric buffer when explicitly supplied.
#' @param study_mask Optional `sf` / `SpatVector` land/domain polygon to clip `M`.
#' @param polygon User-supplied `sf` / `SpatVector` polygon when `method = "polygon"`.
#' @param alpha Dimensionless alpha multiplier for `method = "alpha_hull"`
#'   (default `2`). Delaunay triangulation edges longer than `alpha` times the
#'   mean Delaunay edge length are pruned following Burgman & Fox (2003) and
#'   IUCN Red List Guidelines. Smaller values produce tighter concave shapes;
#'   larger values approach the convex hull. Ignored when `alpha_m` is supplied.
#' @param alpha_m Optional explicit maximum Delaunay edge length in metres for
#'   `method = "alpha_hull"`. When non-`NULL`, overrides `alpha` directly.
#' @param eoo_hull Geometry used to build the EOO envelope under
#'   `method = "hybrid_eoo"`: `"convex"` (default, equal-area minimum convex
#'   polygon) or `"alpha"` (equal-area metric Delaunay alpha-hull controlled by
#'   `alpha` / `alpha_m`; Burgman & Fox 2003).
#' @param eoo_threshold_km2 Equal-area EOO threshold (\eqn{\mathrm{km}^2}) separating
#'   broad taxa from narrow taxa under `method = "hybrid_eoo"` (default `1000`).
#' @param broad_buffer_m Buffer radius in metres added to the EOO hull for
#'   broad taxa (`EOO >= eoo_threshold_km2` and `n_occ >= min_occ_broad`) under
#'   `method = "hybrid_eoo"` (default `12500`).
#' @param narrow_buffer_m Buffer radius in metres added to the hull/points for
#'   narrow, linear, or small-sample taxa under `method = "hybrid_eoo"` (default
#'   `30000`).
#' @param fallback_buffer_m Expanded buffer radius in metres used for narrow
#'   taxa under `method = "hybrid_eoo"` when fewer than `min_cells` finite
#'   `env_raster` cells fall inside `narrow_buffer_m` (default `60000`).
#' @param min_occ_broad Minimum number of occurrences required alongside
#'   `eoo_threshold_km2` to classify a taxon as `"broad_eoo"` under
#'   `method = "hybrid_eoo"` (default `10L`).
#' @param min_cells Minimum number of finite non-NA `env_raster` cells required
#'   inside a narrow `"hybrid_eoo"` polygon before expanding to
#'   `fallback_buffer_m` (default `250L`).
#'
#' @return An `sf` polygon object in the CRS of `env_raster` with `$provenance`
#'   attached as an attribute. Under `method = "hybrid_eoo"`, recorded metadata
#'   also includes `regime` (`"broad_eoo"`, `"narrow_buffered"`, or
#'   `"narrow_fallback"`), `eoo_hull` (`"convex"` or `"alpha"`), `eoo_km2`,
#'   `n_occ`, `n_cells`, `has_valid_support`, and `buffer_m_used` (plus
#'   alpha-hull diagnostics including `alpha_m_requested`, `alpha_m_used`, and
#'   `n_occ_omitted` when `eoo_hull = "alpha"`).
#'   Under `method = "alpha_hull"`, recorded metadata includes `alpha`,
#'   `alpha_m_requested`, `alpha_m_used`, `mean_edge_m`, `n_triangles_total`,
#'   `n_triangles_kept`, `n_occ_omitted`, `omitted_occ_idx`, and `buffer_m`.
#' @references
#' Barve, N., Barve, V., Jiménez-Valverde, A., Lira-Noriega, A., Maher, S. P.,
#' Peterson, A. T., Soberón, J. & Villalobos, F. (2011). The crucial role of
#' the accessible area in ecological niche modeling and species distribution
#' modeling. *Ecological Modelling*, 222(11), 1810-1819.
#' <https://doi.org/10.1016/j.ecolmodel.2011.02.011>.
#'
#' Burgman, M. A. & Fox, J. C. (2003). Bias in species range estimates from
#' minimum convex polygons: implications for conservation and options for
#' improved planning. *Animal Conservation*, 6(1), 19-28.
#' <https://doi.org/10.1017/S1367943003003044>.
#'
#' Edelsbrunner, H., Kirkpatrick, D. & Seidel, R. (1983). On the shape of a set
#' of points in the plane. *IEEE Transactions on Information Theory*, 29(4),
#' 551-559. <https://doi.org/10.1109/TIT.1983.1056714>. (Alpha-shape
#' circumradius filtration; contrasted with Burgman & Fox 2003 max-edge pruning
#' above.)
#'
#' Soberón, J. & Peterson, A. T. (2005). Interpretation of models of fundamental
#' ecological niches and species' distributional areas. *Biodiversity
#' Informatics*, 2, 1-10. <https://doi.org/10.17161/bi.v2i0.4>.
#' @export
esm_accessible_area <- function(coords,
                                env_raster,
                                method = c("convex_hull_buffer", "point_buffer", "polygon", "hybrid_eoo", "alpha_hull"),
                                buffer_m = 50000,
                                study_mask = NULL,
                                polygon = NULL,
                                alpha = 2,
                                alpha_m = NULL,
                                eoo_hull = c("convex", "alpha"),
                                eoo_threshold_km2 = 1000,
                                broad_buffer_m = 12500,
                                narrow_buffer_m = 30000,
                                fallback_buffer_m = 60000,
                                min_occ_broad = 10L,
                                min_cells = 250L) {
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  buffer_missing <- missing(buffer_m)
  method <- match.arg(method)
  eoo_hull <- match.arg(eoo_hull)
  gm <- .fesm_grid_metrics(env_raster, context = "env_raster", strict_crs = (method != "polygon"))
  r_crs <- gm$crs
  use_crs <- if (nzchar(trimws(r_crs))) r_crs else NA

  if (method == "alpha_hull") {
    eff_buf <- if (buffer_missing) 0.0 else as.numeric(buffer_m)
    if (!is.numeric(eff_buf) || length(eff_buf) != 1L || !is.finite(eff_buf) || eff_buf < 0) {
      stop("`buffer_m` must be a single finite non-negative number.", call. = FALSE)
    }
    if (!is.null(alpha_m)) {
      if (!is.numeric(alpha_m) || length(alpha_m) != 1L || !is.finite(alpha_m) || alpha_m <= 0) {
        stop("`alpha_m` must be NULL or a single positive finite number (metres).", call. = FALSE)
      }
      alpha_m <- as.numeric(alpha_m)
    } else {
      if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0) {
        stop("`alpha` must be a single positive finite number.", call. = FALSE)
      }
      alpha <- as.numeric(alpha)
    }

    xy <- .fesm_extract_xy(coords, target_crs = r_crs, allow_multi_species = TRUE)
    if (nrow(xy) == 0L) stop("No valid finite coordinates supplied to `esm_accessible_area()`.", call. = FALSE)
    dup_key <- paste0(round(xy[, 1L], 8L), "_", round(xy[, 2L], 8L))
    xy_u <- xy[!duplicated(dup_key), , drop = FALSE]
    n_occ_u <- nrow(xy_u)
    if (n_occ_u < 3L && eff_buf <= 0) {
      stop(
        "At least 3 unique non-collinear occurrences (or positive `buffer_m`) are required for `method = 'alpha_hull'`.",
        call. = FALSE
      )
    }

    pts_orig <- sf::st_as_sf(data.frame(x = xy_u[, 1L], y = xy_u[, 2L]), coords = c("x", "y"), crs = use_crs)
    laea_meta <- NULL
    if (gm$is_lonlat) {
      laea_meta <- .fesm_local_laea_crs(xy_u)
      pts_m <- sf::st_transform(pts_orig, laea_meta$crs)
      lu_m <- 1.0
    } else {
      pts_m <- pts_orig
      lu_m <- gm$linear_unit_m
    }

    u_pts_m <- sf::st_union(pts_m)
    ah <- .fesm_delaunay_alpha_hull(u_pts_m, n_occ_u = n_occ_u, lu_m = lu_m, alpha = alpha, alpha_m = alpha_m)
    hull_m <- ah$geom

    if (eff_buf > 0) {
      hull_m <- sf::st_make_valid(sf::st_buffer(hull_m, dist = eff_buf / lu_m))
    }

    # Reject 0-area / <2D degenerate hulls (e.g. collinear n >= 3 with eff_buf == 0)
    gdim <- suppressWarnings(max(as.integer(sf::st_dimension(hull_m)), na.rm = TRUE))
    garea <- suppressWarnings(as.numeric(sum(sf::st_area(sf::st_set_crs(hull_m, NA)))))
    if (!is.finite(gdim) || gdim < 2L || !is.finite(garea) || garea <= 0) {
      stop(
        "At least 3 unique non-collinear occurrences (or positive `buffer_m`) are required for `method = 'alpha_hull'` to form a valid 2D polygon.",
        call. = FALSE
      )
    }

    # Audit presence coverage after alpha-hull pruning (A11)
    tol_m <- max(1e-6, 1e-4 / lu_m)
    in_m <- lengths(suppressWarnings(sf::st_intersects(pts_m, sf::st_buffer(hull_m, dist = tol_m)))) > 0L
    omitted_idx <- which(!in_m)
    if (length(omitted_idx) > 0L) {
      warning(
        sprintf(
          "Alpha-hull pruning excluded %d of %d unique occurrence(s) from accessible area `M` (indices in `attr(M, 'provenance')$omitted_occ_idx`).",
          length(omitted_idx), n_occ_u
        ),
        call. = FALSE
      )
    }

    hull_out <- if (gm$is_lonlat) {
      ho <- sf::st_transform(hull_m, use_crs)
      if (!is.null(laea_meta) && abs(laea_meta$lon0) > 150) {
        ho <- tryCatch(suppressWarnings(sf::st_wrap_dateline(ho)), error = function(e) ho)
      }
      ho
    } else {
      hull_m
    }
    poly <- sf::st_sf(geometry = sf::st_make_valid(hull_out))

    if (!is.null(study_mask)) {
      if (inherits(study_mask, "SpatVector")) study_mask <- sf::st_as_sf(study_mask)
      if (!is.na(use_crs) && !is.na(sf::st_crs(study_mask))) {
        study_mask <- sf::st_transform(study_mask, use_crs)
      }
      poly_c <- .fesm_safe_intersect(poly, sf::st_union(sf::st_make_valid(study_mask)))
      if (nrow(poly_c) == 0L || all(sf::st_is_empty(poly_c))) {
        stop("`study_mask` intersection with `alpha_hull` produced an empty polygon.", call. = FALSE)
      }
      poly <- sf::st_sf(geometry = sf::st_union(sf::st_make_valid(poly_c)))
    }

    attr(poly, "provenance") <- list(
      stage             = "accessible_area",
      method            = "alpha_hull",
      alpha             = if (is.null(alpha_m)) alpha else NA_real_,
      alpha_m_requested = as.numeric(ah$alpha_m_requested),
      alpha_m_used      = as.numeric(ah$alpha_m_used),
      mean_edge_m       = as.numeric(ah$mean_edge_m),
      n_occ             = as.integer(n_occ_u),
      n_occ_omitted     = as.integer(length(omitted_idx)),
      omitted_occ_idx   = as.integer(omitted_idx),
      n_triangles_total = as.integer(ah$n_tri_total),
      n_triangles_kept  = as.integer(ah$n_tri_kept),
      buffer_m          = as.numeric(eff_buf),
      fallback          = ah$fallback_used,
      clipped           = !is.null(study_mask)
    )
    return(poly)
  }

  if (method == "hybrid_eoo") {
    chk_num_nonneg <- function(val, nm) {
      if (!is.numeric(val) || length(val) != 1L || !is.finite(val) || val < 0) {
        stop(sprintf("`%s` must be a single finite non-negative number.", nm), call. = FALSE)
      }
      as.numeric(val)
    }
    eoo_thr  <- chk_num_nonneg(eoo_threshold_km2, "eoo_threshold_km2")
    broad_m  <- chk_num_nonneg(broad_buffer_m, "broad_buffer_m")
    narrow_m <- chk_num_nonneg(narrow_buffer_m, "narrow_buffer_m")
    fallb_m  <- chk_num_nonneg(fallback_buffer_m, "fallback_buffer_m")
    min_occ_b <- as.integer(min_occ_broad)
    if (length(min_occ_b) != 1L || is.na(min_occ_b) || min_occ_b < 1L) {
      stop("`min_occ_broad` must be a single integer >= 1.", call. = FALSE)
    }
    min_c <- as.integer(min_cells)
    if (length(min_c) != 1L || is.na(min_c) || min_c < 0L) {
      stop("`min_cells` must be a single integer >= 0.", call. = FALSE)
    }

    if (eoo_hull == "alpha") {
      if (!is.null(alpha_m)) {
        if (!is.numeric(alpha_m) || length(alpha_m) != 1L || !is.finite(alpha_m) || alpha_m <= 0) {
          stop("`alpha_m` must be NULL or a single positive finite number (metres).", call. = FALSE)
        }
        alpha_m <- as.numeric(alpha_m)
      } else {
        if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0) {
          stop("`alpha` must be a single positive finite number.", call. = FALSE)
        }
        alpha <- as.numeric(alpha)
      }
    }

    xy <- .fesm_extract_xy(coords, target_crs = r_crs, allow_multi_species = TRUE)
    if (nrow(xy) == 0L) stop("No valid finite coordinates supplied to `esm_accessible_area()`.", call. = FALSE)
    n_occ <- nrow(xy)
    dup_key <- paste0(round(xy[, 1L], 8L), "_", round(xy[, 2L], 8L))
    xy_u <- xy[!duplicated(dup_key), , drop = FALSE]
    n_occ_u <- nrow(xy_u)
    pts <- sf::st_as_sf(data.frame(x = xy_u[, 1L], y = xy_u[, 2L]), coords = c("x", "y"), crs = use_crs)
    u_pts <- sf::st_union(pts)
    ah_info <- NULL

    # Equal-area EOO (km^2): always use circular-mean local LAEA when CRS is valid (A11, A16)
    omitted_idx_h <- integer(0)
    if (gm$is_lonlat) {
      laea_meta <- .fesm_local_laea_crs(xy_u)
      pts_ea_sf <- sf::st_transform(pts, laea_meta$crs)
      pts_ea <- sf::st_union(pts_ea_sf)
      if (eoo_hull == "alpha") {
        ah_info <- .fesm_delaunay_alpha_hull(pts_ea, n_occ_u = n_occ_u, lu_m = 1.0, alpha = alpha, alpha_m = alpha_m)
        hull_ea <- ah_info$geom
        in_h <- lengths(suppressWarnings(sf::st_intersects(pts_ea_sf, sf::st_buffer(hull_ea, dist = 1e-4)))) > 0L
        omitted_idx_h <- which(!in_h)
      } else {
        hull_ea <- sf::st_convex_hull(pts_ea)
      }
      eoo_m2 <- if (n_occ_u >= 3L) as.numeric(sf::st_area(sf::st_set_crs(hull_ea, NA))) else 0.0
      eoo_km2 <- if (is.finite(eoo_m2) && eoo_m2 > 0) eoo_m2 / 1e6 else 0.0
      hull_geom <- sf::st_transform(hull_ea, use_crs)
      if (abs(laea_meta$lon0) > 150) {
        hull_geom <- tryCatch(suppressWarnings(sf::st_wrap_dateline(hull_geom)), error = function(e) hull_geom)
      }
    } else {
      if (eoo_hull == "alpha") {
        ah_info <- .fesm_delaunay_alpha_hull(u_pts, n_occ_u = n_occ_u, lu_m = gm$linear_unit_m, alpha = alpha, alpha_m = alpha_m)
        hull_geom <- ah_info$geom
        tol_m <- max(1e-6, 1e-4 / gm$linear_unit_m)
        in_h <- lengths(suppressWarnings(sf::st_intersects(pts, sf::st_buffer(hull_geom, dist = tol_m)))) > 0L
        omitted_idx_h <- which(!in_h)
      } else {
        hull_geom <- sf::st_convex_hull(u_pts)
      }
      # Compute equal-area EOO via WGS84 -> local LAEA when CRS can be transformed (prevents Mercator sec^2 inflation: A16)
      eoo_km2 <- NA_real_
      if (n_occ_u >= 3L && !is.na(use_crs)) {
        eoo_km2 <- tryCatch({
          pts_ll <- sf::st_transform(pts, 4326L)
          lm <- .fesm_local_laea_crs(sf::st_coordinates(pts_ll)[, 1:2, drop = FALSE])
          hg_ea <- sf::st_transform(hull_geom, lm$crs)
          a_m2 <- as.numeric(sf::st_area(sf::st_set_crs(hg_ea, NA)))
          if (is.finite(a_m2) && a_m2 > 0) a_m2 / 1e6 else 0.0
        }, error = function(e) NA_real_)
      }
      if (!is.finite(eoo_km2)) {
        eoo_native <- if (n_occ_u >= 3L) as.numeric(sf::st_area(sf::st_set_crs(hull_geom, NA))) else 0.0
        eoo_km2 <- if (is.finite(eoo_native) && eoo_native > 0) eoo_native * (gm$linear_unit_m^2) / 1e6 else 0.0
      }
    }
    if (length(omitted_idx_h) > 0L) {
      warning(
        sprintf(
          "Alpha-hull EOO pruning excluded %d of %d unique occurrence(s) before buffering (indices in `attr(M, 'provenance')$omitted_occ_idx`).",
          length(omitted_idx_h), n_occ_u
        ),
        call. = FALSE
      )
    }
    is_degenerate <- !is.finite(eoo_km2) || eoo_km2 <= 0

    study_mask_sf <- NULL
    if (!is.null(study_mask)) {
      sm <- if (inherits(study_mask, "SpatVector")) sf::st_as_sf(study_mask) else study_mask
      if (!is.na(use_crs) && !is.na(sf::st_crs(sm))) {
        sm <- sf::st_transform(sm, use_crs)
      }
      study_mask_sf <- sf::st_union(sf::st_make_valid(sm))
    }

    safe_intersect <- .fesm_safe_intersect

    build_hybrid_poly <- function(buf_m) {
      poly_g <- .fesm_buffer_metric(
        hull_geom,
        dist_m = buf_m,
        crs = use_crs,
        linear_unit_m = gm$linear_unit_m,
        is_lonlat = gm$is_lonlat
      )
      poly_sf <- sf::st_sf(geometry = sf::st_make_valid(poly_g))
      clipped_flag <- FALSE
      if (!is.null(study_mask_sf)) {
        poly_c <- safe_intersect(poly_sf, study_mask_sf)
        if (nrow(poly_c) > 0L && !all(sf::st_is_empty(poly_c))) {
          poly_sf <- sf::st_sf(geometry = sf::st_union(sf::st_make_valid(poly_c)))
        } else {
          poly_sf <- poly_c
        }
        clipped_flag <- TRUE
      }

      n_valid_cells <- 0L
      if (nrow(poly_sf) > 0L && !all(sf::st_is_empty(poly_sf))) {
        v_p <- tryCatch(terra::vect(poly_sf), error = function(e) NULL)
        if (!is.null(v_p) && nrow(v_p) > 0L) {
          r_sub <- tryCatch(terra::crop(env_raster, v_p), error = function(e) NULL)
          if (!is.null(r_sub)) {
            r_m <- terra::mask(r_sub, v_p)
            ok_m_vec <- stats::complete.cases(terra::values(r_m, mat = TRUE))
            n_valid_cells <- as.integer(sum(ok_m_vec))
            if (is.null(study_mask_sf) && n_valid_cells > 0L) {
              ok_sub_vec <- stats::complete.cases(terra::values(r_sub, mat = TRUE))
              r_land <- terra::setValues(terra::rast(r_sub[[1L]]), ifelse(ok_sub_vec, 1L, NA_integer_))
              land_v <- terra::as.polygons(r_land, dissolve = TRUE, na.rm = TRUE)
              if (nrow(land_v) > 0L) {
                land_sf <- sf::st_make_valid(sf::st_as_sf(land_v))
                if (!is.na(sf::st_crs(poly_sf)) && !is.na(sf::st_crs(land_sf))) {
                  if (sf::st_crs(land_sf) != sf::st_crs(poly_sf)) {
                    sf::st_crs(land_sf) <- sf::st_crs(poly_sf)
                  }
                }
                poly_clip <- safe_intersect(poly_sf, sf::st_union(land_sf))
                if (nrow(poly_clip) > 0L && !all(sf::st_is_empty(poly_clip))) {
                  poly_sf <- sf::st_sf(geometry = sf::st_union(sf::st_make_valid(poly_clip)))
                  clipped_flag <- TRUE
                }
              }
            }
          }
        }
      }
      list(poly = poly_sf, n_cells = n_valid_cells, clipped = clipped_flag)
    }

    is_broad <- (!is_degenerate) && (eoo_km2 >= eoo_thr) && (n_occ >= min_occ_b)
    if (is_broad) {
      regime <- "broad_eoo"
      buffer_m_used <- broad_m
      built <- build_hybrid_poly(buffer_m_used)
    } else {
      built <- build_hybrid_poly(narrow_m)
      if (built$n_cells < min_c && fallb_m > narrow_m) {
        regime <- "narrow_fallback"
        buffer_m_used <- fallb_m
        built <- build_hybrid_poly(buffer_m_used)
      } else {
        regime <- "narrow_buffered"
        buffer_m_used <- narrow_m
      }
    }

    poly <- built$poly
    has_support <- isTRUE(built$n_cells > 0L)
    if (!has_support) {
      warning(
        "Hybrid EOO accessible area contains 0 valid non-NA cells of `env_raster` (empty environmental support; `attr(M, 'provenance')$has_valid_support` is FALSE).",
        call. = FALSE
      )
    }
    prov_h <- list(
      stage             = "accessible_area",
      method            = method,
      eoo_hull          = eoo_hull,
      regime            = regime,
      eoo_km2           = eoo_km2,
      n_occ             = as.integer(n_occ),
      n_occ_unique      = as.integer(n_occ_u),
      n_cells           = as.integer(built$n_cells),
      has_valid_support = has_support,
      buffer_m          = as.numeric(buffer_m_used),
      buffer_m_used     = as.numeric(buffer_m_used),
      eoo_threshold_km2 = eoo_thr,
      min_occ_broad     = min_occ_b,
      min_cells         = min_c,
      clipped           = isTRUE(built$clipped)
    )
    if (!is.null(ah_info)) {
      prov_h$alpha             <- if (is.null(alpha_m)) alpha else NA_real_
      prov_h$alpha_m_requested <- as.numeric(ah_info$alpha_m_requested)
      prov_h$alpha_m_used      <- as.numeric(ah_info$alpha_m_used)
      prov_h$mean_edge_m       <- as.numeric(ah_info$mean_edge_m)
      prov_h$n_occ_omitted     <- as.integer(length(omitted_idx_h))
      prov_h$omitted_occ_idx   <- as.integer(omitted_idx_h)
      prov_h$n_triangles_total <- as.integer(ah_info$n_tri_total)
      prov_h$n_triangles_kept  <- as.integer(ah_info$n_tri_kept)
      prov_h$fallback          <- ah_info$fallback_used
    }
    attr(poly, "provenance") <- prov_h
    return(poly)
  }

  if (method == "polygon") {
    if (is.null(polygon)) stop("`polygon` must be supplied when `method = 'polygon'`.", call. = FALSE)
    if (inherits(polygon, "SpatVector")) polygon <- sf::st_as_sf(polygon)
    poly <- if (!is.na(use_crs) && !is.na(sf::st_crs(polygon))) sf::st_transform(polygon, use_crs) else polygon
    poly <- sf::st_sf(geometry = sf::st_union(sf::st_make_valid(poly)))
  } else {
    xy <- .fesm_extract_xy(coords, target_crs = r_crs, allow_multi_species = TRUE)
    if (nrow(xy) == 0L) stop("No valid finite coordinates supplied to `esm_accessible_area()`.", call. = FALSE)
    pts <- sf::st_as_sf(data.frame(x = xy[, 1L], y = xy[, 2L]), coords = c("x", "y"), crs = use_crs)
    geom <- if (method == "convex_hull_buffer" && nrow(xy) >= 3L) {
      sf::st_convex_hull(sf::st_union(pts))
    } else {
      sf::st_union(pts)
    }
    poly_geom <- .fesm_buffer_metric(
      geom,
      dist_m = buffer_m,
      crs = use_crs,
      linear_unit_m = gm$linear_unit_m,
      is_lonlat = gm$is_lonlat
    )
    poly <- sf::st_sf(geometry = sf::st_make_valid(poly_geom))
  }

  if (!is.null(study_mask)) {
    if (inherits(study_mask, "SpatVector")) study_mask <- sf::st_as_sf(study_mask)
    if (!is.na(use_crs) && !is.na(sf::st_crs(study_mask))) {
      study_mask <- sf::st_transform(study_mask, use_crs)
    }
    poly_c <- .fesm_safe_intersect(poly, sf::st_union(sf::st_make_valid(study_mask)))
    if (nrow(poly_c) > 0L && !all(sf::st_is_empty(poly_c))) {
      poly <- sf::st_sf(geometry = sf::st_union(sf::st_make_valid(poly_c)))
    } else {
      poly <- poly_c
    }
  }

  attr(poly, "provenance") <- list(
    stage    = "accessible_area",
    method   = method,
    buffer_m = if (method == "polygon") NA_real_ else as.numeric(buffer_m),
    clipped  = !is.null(study_mask)
  )
  poly
}

#' Sample Single- or Multi-Replicate Pseudo-Absences / Background Points (`PA.table`)
#'
#' Extracts candidate environmental cells inside an accessible area (`M`) once
#' and generates 1 or more pseudo-absence/background replicates using random,
#' geographic-buffer, environmental SRE exclusion, combined env+geo buffer, or
#' target-group bias weighting. Returns a unified deduplicated `"esm_dataset"`
#' with a `biomod2`-style logical `pa_table`.
#'
#' @param coords Data frame/matrix with `x`, `y` presence coordinates (or an
#'   `"esm_occurrences"` object for a single species).
#' @param env_raster `terra::SpatRaster` of baseline environmental predictors.
#'   Layer names must be unique and non-empty. Names such as `x`, `y` and
#'   `cell` refer to predictor values, independently of the coordinate table.
#' @param accessible_area Optional `sf` / `SpatVector` polygon (`M`); if `NULL`,
#'   samples across all valid non-NA cells of `env_raster`.
#' @param method Sampling strategy: `"random"` (default), `"geo_buffer"`,
#'   `"disk_annulus"` (`biomod2`-style inner/outer distance ring),
#'   `"env_sre"` (surface range envelope exclusion, following Senay et al. 2013
#'   and Velazco et al. 2022 `flexsdm`), `"env_geo_buffer"` (geographic buffer +
#'   SRE exclusion, following Velazco et al. 2022 `flexsdm`), `"env_kmeans"`
#'   (environmental k-means stratification, following Senay et al. 2013 and
#'   Velazco et al. 2022 `flexsdm`), `"sre_env_kmeans"` (SRE environmental
#'   exclusion + environmental k-means stratification, following Velazco et al.
#'   2022 `flexsdm`), `"geo_excl_kmeans"` (geographic buffer exclusion +
#'   environmental k-means stratification, following Velazco et al. 2022
#'   `flexsdm`), `"geo_sre_joint_kmeans"` (geographic buffer + SRE exclusion +
#'   joint geographic-and-environmental k-means, adapted from Velazco et al. 2022
#'   `flexsdm`), `"sre_env_grid"` (SRE exclusion + 2D PCA-env grid allocation,
#'   conceptually adapted from Da Re et al. 2023), `"geo_mahal_kmeans"`
#'   (geographic buffer + empirical 90th-percentile presence Mahalanobis
#'   \eqn{d^2} exclusion without SRE + environmental k-means, conceptually
#'   adapted from Iturbide et al. 2015), `"env_grid_balanced"` (3D PCA
#'   environmental-bin balanced sampling, conceptually adapted from Varela
#'   et al. 2014), or `"target_group"`.
#' @param n_pa Optional fixed number of pseudo-absences per replicate. If `NULL`,
#'   computed as `round(n_pres * pa_ratio)`.
#' @param pa_ratio Ratio of pseudo-absences to presences when `n_pa = NULL`
#'   (default `10`).
#' @param n_replicates Number of pseudo-absence replicates (default `1L`).
#' @param min_dist_m Minimum geographic distance (m) from presences for
#'   `"geo_buffer"`, `"disk_annulus"`, `"geo_excl_kmeans"`,
#'   `"env_geo_buffer"`, `"geo_sre_joint_kmeans"`, and `"geo_mahal_kmeans"`
#'   (default `0`).
#' @param max_dist_m Maximum geographic distance (m) from presences (default `Inf`).
#' @param sre_quantiles Length-2 quantile bounds for environmental exclusion
#'   (default `c(0.025, 0.975)`).
#' @param env_bins Number of bins per PCA/environmental axis for
#'   `"sre_env_grid"` and `"env_grid_balanced"` (default `25L`).
#' @param target_weights Optional single-layer `terra::SpatRaster` of positive
#'   sampling weights for `"target_group"`.
#' @param allow_relax Logical; if `FALSE` (default), errors cleanly when
#'   distance or environmental constraints leave zero candidate cells instead of
#'   silently relaxing constraints. Set `TRUE` to allow fallback to all
#'   non-presence cells in `accessible_area` (with a warning and
#'   `provenance$fallback_pool = TRUE`).
#' @param seed Integer seed for deterministic sampling.
#' @param n_threads Integer OpenMP threads for C++17 geographic distance and
#'   k-means clustering (default `1L`).
#'
#' @return An object of class `"esm_dataset"` containing `$coords`, `$env_data`,
#'   `$y`, `$pa_table`, `$n_pres`, `$n_replicates`, `$accessible_area`, and `$provenance`.
#' @references
#' Barbet-Massin, M., Jiguet, F., Albert, C. H. & Thuiller, W. (2012).
#' Selecting pseudo-absences for species distribution models: how, where and
#' how many? *Methods in Ecology and Evolution*, 3(2), 327-338.
#' <https://doi.org/10.1111/j.2041-210X.2011.00172.x>.
#'
#' Senay, S. D., Worner, S. P. & Ikeda, T. (2013). Novel three-step
#' pseudo-absence selection technique for improved species distribution
#' modelling. *PLoS ONE*, 8(8), e71218.
#' <https://doi.org/10.1371/journal.pone.0071218>.
#'
#' Phillips, S. J., Dudík, M., Elith, J., Graham, C. H., Lehmann, A.,
#' Leathwick, J. & Ferrier, S. (2009). Sample selection bias and presence-only
#' distribution models: implications for background and pseudo-absence data.
#' *Ecological Applications*, 19(1), 181-197.
#' <https://doi.org/10.1890/07-2153.1>.
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#'
#' Iturbide, M., Bedia, J., Herrera, S., del Hierro, O., Pinto, M. & Gutiérrez,
#' J. M. (2015). A framework for species distribution modelling with improved
#' pseudo-absence generation. *Ecological Modelling*, 312, 166-174.
#' <https://doi.org/10.1016/j.ecolmodel.2015.05.018>. (R package `mopa`.)
#'
#' Da Re, D., Tordoni, E., Lenoir, J., Lembrechts, J. J., Vanwambeke, S. O.,
#' Rocchini, D. & Bazzichetto, M. (2023). USE it: Uniformly sampling
#' pseudo-absences within the environmental space for applications in habitat
#' suitability models. *Methods in Ecology and Evolution*, 14(11), 2873-2887.
#' <https://doi.org/10.1111/2041-210X.14209>. (R package `USE`.)
#'
#' Varela, S., Anderson, R. P., García-Valdés, R. & Fernández-González, F.
#' (2014). Environmental filters reduce the effects of sampling bias and improve
#' predictions of ecological niche models. *Ecography*, 37(11), 1084-1091.
#' <https://doi.org/10.1111/j.1600-0587.2013.00441.x>.
#' @export
esm_sample_pseudoabs <- function(coords,
                                 env_raster,
                                 accessible_area = NULL,
                                 method = c("random", "geo_buffer", "disk_annulus",
                                            "env_sre", "env_geo_buffer",
                                            "env_kmeans", "sre_env_kmeans",
                                            "geo_excl_kmeans", "geo_sre_joint_kmeans",
                                            "sre_env_grid", "geo_mahal_kmeans",
                                            "env_grid_balanced", "target_group"),
                                 n_pa = NULL,
                                 pa_ratio = 10,
                                 n_replicates = 1L,
                                 min_dist_m = 0,
                                 max_dist_m = Inf,
                                 sre_quantiles = c(0.025, 0.975),
                                 env_bins = 25L,
                                 target_weights = NULL,
                                 allow_relax = FALSE,
                                 seed = 1L,
                                 n_threads = 1L) {
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  vnames <- names(env_raster)
  if (anyNA(vnames) || any(!nzchar(trimws(vnames))) || anyDuplicated(vnames)) {
    stop("`env_raster` must have unique, non-empty layer names.", call. = FALSE)
  }
  method <- match.arg(method)
  n_replicates <- max(1L, as.integer(n_replicates))
  min_dist_m <- as.numeric(min_dist_m)
  max_dist_m <- as.numeric(max_dist_m)
  if (!is.finite(min_dist_m) || min_dist_m < 0) stop("`min_dist_m` must be finite and >= 0.", call. = FALSE)
  if (is.na(max_dist_m) || max_dist_m < min_dist_m) stop("`max_dist_m` must be >= `min_dist_m`.", call. = FALSE)
  geo_methods <- c("geo_buffer", "disk_annulus", "env_geo_buffer",
                   "geo_excl_kmeans", "geo_sre_joint_kmeans", "geo_mahal_kmeans")
  sre_methods <- c("env_sre", "env_geo_buffer", "sre_env_kmeans",
                   "geo_sre_joint_kmeans", "sre_env_grid")
  if (method %in% sre_methods) {
    if (!is.numeric(sre_quantiles) || length(sre_quantiles) != 2L ||
        any(!is.finite(sre_quantiles)) ||
        sre_quantiles[1L] < 0 || sre_quantiles[2L] > 1 ||
        sre_quantiles[1L] >= sre_quantiles[2L]) {
      stop("`sre_quantiles` must be a length-2 finite numeric vector with 0 <= q1 < q2 <= 1.", call. = FALSE)
    }
  }
  gm <- .fesm_grid_metrics(env_raster, context = "env_raster", strict_crs = (method %in% geo_methods))
  is_ll <- gm$is_lonlat
  lu_m  <- if (is_ll) 1.0 else gm$linear_unit_m

  prev_prov <- NULL
  if (inherits(coords, "esm_occurrences")) {
    prev_prov <- coords$provenance
    sp_u <- unique(coords$data$species)
    if (length(sp_u) != 1L) stop("Pass single-species coordinates to `esm_sample_pseudoabs()`.", call. = FALSE)
  }
  xy_pres <- .fesm_extract_xy(coords, target_crs = gm$crs, allow_multi_species = FALSE)
  if (nrow(xy_pres) == 0L) stop("No valid finite presence coordinates supplied.", call. = FALSE)

  pres_cells <- terra::cellFromXY(env_raster, xy_pres)
  pres_env <- .fesm_extract_env(env_raster, pres_cells)
  names(pres_env) <- vnames
  has_infinite <- function(layer) is.numeric(layer) && any(is.infinite(layer))
  if (any(vapply(pres_env, has_infinite, logical(1)))) {
    stop("`env_raster` predictors must be finite or missing, not infinite.", call. = FALSE)
  }
  ok_p <- !is.na(pres_cells) & stats::complete.cases(pres_env)
  if (!any(ok_p)) stop("No valid presence records fall on complete cells of `env_raster`.", call. = FALSE)
  xy_pres    <- xy_pres[ok_p, , drop = FALSE]
  pres_cells <- pres_cells[ok_p]
  pres_env   <- pres_env[ok_p, , drop = FALSE]
  n_pres     <- nrow(xy_pres)

  # Mask candidate cells to accessible_area M (reprojecting M to env_raster CRS if needed)
  n_pres_outside_M <- 0L
  r_work <- if (!is.null(accessible_area)) {
    v_m <- if (inherits(accessible_area, "sf") || inherits(accessible_area, "sfc")) {
      terra::vect(accessible_area)
    } else if (inherits(accessible_area, "SpatVector")) {
      accessible_area
    } else {
      stop("`accessible_area` must be an `sf`/`sfc` or `terra::SpatVector` polygon.", call. = FALSE)
    }
    v_crs_s <- terra::crs(v_m)
    if (gm$has_crs && !is.na(v_crs_s) && nzchar(trimws(v_crs_s)) && !isTRUE(terra::same.crs(v_m, env_raster))) {
      v_m <- terra::project(v_m, gm$crs)
    }
    r_m <- terra::mask(terra::crop(env_raster, v_m), v_m)
    ex_m <- terra::extract(r_m[[1L]], xy_pres)
    p_in_m <- if (is.data.frame(ex_m) || is.matrix(ex_m)) ex_m[, ncol(ex_m)] else ex_m
    n_pres_outside_M <- as.integer(sum(is.na(p_in_m)))
    if (n_pres_outside_M > 0L) {
      warning(
        sprintf(
          "%d of %d presence record(s) fall outside `accessible_area` (`M`); presences are retained while pseudo-absences are drawn inside `M`.",
          n_pres_outside_M, n_pres
        ),
        call. = FALSE
      )
    }
    r_m
  } else {
    env_raster
  }

  # Keep the original band order and factor levels, even for layers named x, y or cell.
  bands <- terra::as.data.frame(r_work, na.rm = FALSE)
  names(bands) <- vnames
  if (any(vapply(bands, has_infinite, logical(1)))) {
    stop("`env_raster` predictors must be finite or missing, not infinite.", call. = FALSE)
  }
  valid <- which(stats::complete.cases(bands))
  centres <- terra::xyFromCell(r_work, valid)
  orig_cells <- terra::cellFromXY(env_raster, centres)
  available <- !(orig_cells %in% pres_cells)
  cand_xy <- centres[available, , drop = FALSE]
  cand_cells <- orig_cells[available]
  cand_df <- bands[valid[available], , drop = FALSE]
  rm(bands, centres)
  if (nrow(cand_df) == 0L) stop("No valid candidate pseudo-absence cells remain inside accessible area.", call. = FALSE)

  keep_cand <- rep(TRUE, nrow(cand_df))

  # Geographic buffer / annulus filtering via C++17 exact distance kernel (scaled to metres via linearUnits)
  if (method %in% geo_methods) {
    d_m <- min_dist_to_set_cpp(
      cand_xy[, 1L], cand_xy[, 2L], xy_pres[, 1L], xy_pres[, 2L],
      is_lonlat = is_ll, n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads)))
    )
    if (!is_ll) d_m <- d_m * lu_m
    keep_cand <- keep_cand & is.finite(d_m) & (d_m >= min_dist_m) & (d_m <= max_dist_m)
  }

  num_vars <- which(vapply(pres_env, is.numeric, logical(1)))

  # Environmental SRE exclusion (exclude cells inside presence quantile hyper-rectangle)
  if (method %in% sre_methods) {
    if (length(num_vars) == 0L) {
      stop(sprintf("`method = '%s'` requires at least one numeric predictor in `env_raster`.", method), call. = FALSE)
    }
    in_sre <- rep(TRUE, nrow(cand_df))
    for (v in num_vars) {
      qs <- stats::quantile(pres_env[[v]], probs = sre_quantiles, na.rm = TRUE, names = FALSE)
      in_sre <- in_sre & (cand_df[[v]] >= qs[1L] & cand_df[[v]] <= qs[2L])
    }
    keep_cand <- keep_cand & !in_sre
  }

  # geo_mahal_kmeans (conceptually adapted from Iturbide et al. 2015):
  # exclude cells within the empirical 90th percentile of presence Mahalanobis d^2 (no SRE)
  if (method == "geo_mahal_kmeans" && length(num_vars) >= 1L) {
    P_m <- as.matrix(pres_env[, num_vars, drop = FALSE])
    C_m <- as.matrix(cand_df[, num_vars, drop = FALSE])
    mu_p <- colMeans(P_m, na.rm = TRUE)
    S_p  <- if (nrow(P_m) > ncol(P_m) + 1L) stats::cov(P_m) else diag(pmax(1e-6, apply(C_m, 2L, stats::var, na.rm = TRUE)), ncol(P_m))
    diag(S_p) <- diag(S_p) + 1e-6 * mean(diag(S_p) + 1e-6)
    inv_S <- tryCatch(solve(S_p), error = function(e) diag(1.0 / pmax(1e-6, diag(S_p)), ncol(P_m)))
    diff_c <- sweep(C_m, 2L, mu_p, "-")
    md2 <- rowSums((diff_c %*% inv_S) * diff_c)
    p_md2 <- rowSums((sweep(P_m, 2L, mu_p, "-") %*% inv_S) * sweep(P_m, 2L, mu_p, "-"))
    thr_md <- stats::quantile(p_md2, probs = 0.90, na.rm = TRUE, names = FALSE)
    keep_cand <- keep_cand & is.finite(md2) & (md2 > thr_md)
  }

  pool <- cand_df[keep_cand, , drop = FALSE]
  fallback_pool <- FALSE
  if (nrow(pool) == 0L) {
    if (isTRUE(allow_relax)) {
      warning("Pseudo-absence exclusion left 0 candidate cells; falling back to all non-presence cells in accessible area (`allow_relax = TRUE`).",
              call. = FALSE)
      keep_cand[] <- TRUE
      pool <- cand_df
      fallback_pool <- TRUE
    } else {
      stop(sprintf(
        "Pseudo-absence constraints for `method = '%s'` left 0 candidate cells. Widen `min_dist_m`/`max_dist_m`/`sre_quantiles` or set `allow_relax = TRUE`.",
        method
      ), call. = FALSE)
    }
  }

  pool_xy <- cand_xy[keep_cand, , drop = FALSE]
  pool_cells <- cand_cells[keep_cand]
  target_n_pa <- if (!is.null(n_pa)) as.integer(n_pa) else max(1L, as.integer(round(n_pres * pa_ratio)))
  eff_n_pa <- min(target_n_pa, nrow(pool))

  # Target-group weights (guard positive weight support < eff_n_pa!)
  probs <- NULL
  if (method == "target_group") {
    if (is.null(target_weights) || !inherits(target_weights, "SpatRaster")) {
      stop("`target_weights` SpatRaster is required for `method = 'target_group'`.", call. = FALSE)
    }
    tw_crs <- terra::crs(target_weights)
    if (gm$has_crs && !is.na(tw_crs) && nzchar(trimws(tw_crs)) && !isTRUE(terra::same.crs(env_raster, target_weights))) {
      stop("`target_weights` CRS does not match `env_raster` CRS; reproject `target_weights` first.", call. = FALSE)
    }
    w_raw <- .fesm_extract_env(target_weights[[1L]], pool_xy)[, 1L]
    w_raw[!is.finite(w_raw) | w_raw < 0] <- 0
    n_pos_w <- sum(w_raw > 0)
    if (n_pos_w == 0L || sum(w_raw) <= 0) stop("`target_weights` has no positive weights on candidate cells.", call. = FALSE)
    if (n_pos_w < eff_n_pa) {
      warning(sprintf("`target_weights` has only %d positive candidate cell(s) (< requested %d); capping `n_pa` per replicate to %d.",
                      n_pos_w, eff_n_pa, n_pos_w), call. = FALSE)
      eff_n_pa <- n_pos_w
    }
    probs <- w_raw / sum(w_raw)
  }

  # Sample n_replicates PA index sets without mutating caller's .Random.seed
  nt_i <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  rep_idx_list <- .fesm_with_seed(seed, {
    out_l <- vector("list", n_replicates)
    if (method %in% c("env_kmeans", "sre_env_kmeans", "geo_excl_kmeans",
                      "geo_sre_joint_kmeans", "geo_mahal_kmeans") && nrow(pool) > eff_n_pa) {
      # geo_excl_kmeans and geo_mahal_kmeans cluster in ENVIRONMENTAL space; geo_sre_joint_kmeans clusters in joint geo+env space
      km_mat <- as.matrix(pool[, num_vars, drop = FALSE])
      if (method == "geo_sre_joint_kmeans" || !length(num_vars)) {
        if (is_ll && diff(range(pool_xy[, 1L])) > 180) {
          stop("Clustering across the antimeridian requires a projected CRS for `env_raster` and `coords`.", call. = FALSE)
        }
        km_mat <- if (length(num_vars)) cbind(pool_xy, km_mat) else pool_xy
      }
      sds <- apply(km_mat, 2L, stats::sd, na.rm = TRUE)
      keep_km <- is.finite(sds) & sds > 0
      if (!any(keep_km)) {
        warning(sprintf(
          "All clustering features for `method = '%s'` have zero variance; falling back to random sampling from the candidate pool.",
          method
        ), call. = FALSE)
        for (r in seq_len(n_replicates)) {
          out_l[[r]] <- sample.int(nrow(pool), size = eff_n_pa, replace = FALSE, prob = probs)
        }
      } else {
        km_mat <- scale(km_mat[, keep_km, drop = FALSE])
        k_cl <- min(eff_n_pa, nrow(km_mat))
        cl_id <- fast_kmeans_cpp(km_mat, K = as.integer(k_cl), max_iter = 40L,
                                 seed = as.integer(seed), n_threads = nt_i)
        cl_split <- split(seq_len(nrow(pool)), cl_id)
        for (r in seq_len(n_replicates)) {
          picks <- vapply(cl_split, function(ids) if (length(ids) == 1L) ids else sample(ids, 1L), integer(1))
          if (length(picks) < eff_n_pa) {
            rem <- setdiff(seq_len(nrow(pool)), picks)
            picks <- c(picks, sample(rem, size = min(length(rem), eff_n_pa - length(picks)), replace = FALSE))
          }
          out_l[[r]] <- picks[seq_len(eff_n_pa)]
        }
      }
    } else if (method %in% c("sre_env_grid", "env_grid_balanced") &&
               length(num_vars) >= 1L && nrow(pool) > eff_n_pa) {
      E_m <- as.matrix(pool[, num_vars, drop = FALSE])
      sds <- apply(E_m, 2L, stats::sd, na.rm = TRUE)
      E_m <- E_m[, is.finite(sds) & sds > 0, drop = FALSE]
      if (ncol(E_m) == 0L) {
        warning(sprintf(
          "All environmental predictors for `method = '%s'` have zero variance; falling back to random sampling from the candidate pool.",
          method
        ), call. = FALSE)
        for (r in seq_len(n_replicates)) {
          out_l[[r]] <- sample.int(nrow(pool), size = eff_n_pa, replace = FALSE, prob = probs)
        }
      } else {
        nb <- max(4L, as.integer(env_bins))
        if (ncol(E_m) >= 2L) {
          pca_e <- stats::prcomp(E_m, center = TRUE, scale. = TRUE)
          n_ax <- min(if (method == "sre_env_grid") 2L else 3L, ncol(pca_e$x))
          Z_ax <- pca_e$x[, seq_len(n_ax), drop = FALSE]
        } else {
          Z_ax <- E_m
        }
        bin_key <- rep("", nrow(Z_ax))
        for (a in seq_len(ncol(Z_ax))) {
          v <- Z_ax[, a]
          rng <- range(v, na.rm = TRUE)
          b_a <- if (rng[2L] > rng[1L]) {
            pmin(nb, pmax(1L, as.integer(floor((v - rng[1L]) / (rng[2L] - rng[1L]) * nb)) + 1L))
          } else rep(1L, length(v))
          bin_key <- paste0(bin_key, "_", b_a)
        }
        b_split <- split(seq_len(nrow(pool)), bin_key)
        n_bins_occ <- length(b_split)
        for (r in seq_len(n_replicates)) {
          if (n_bins_occ >= eff_n_pa) {
            chosen_bins <- sample(seq_len(n_bins_occ), size = eff_n_pa, replace = FALSE)
            picks <- vapply(b_split[chosen_bins], function(ids) if (length(ids) == 1L) ids else sample(ids, 1L), integer(1))
          } else {
            picks <- integer(0)
            rem_bins <- lapply(b_split, function(ids) if (length(ids) == 1L) ids else sample(ids))
            ptr <- rep(1L, n_bins_occ)
            while (length(picks) < eff_n_pa) {
              ord_b <- sample.int(n_bins_occ)
              added <- FALSE
              for (bi in ord_b) {
                if (ptr[bi] <= length(rem_bins[[bi]])) {
                  picks <- c(picks, rem_bins[[bi]][ptr[bi]])
                  ptr[bi] <- ptr[bi] + 1L
                  added <- TRUE
                  if (length(picks) >= eff_n_pa) break
                }
              }
              if (!added) break
            }
          }
          out_l[[r]] <- picks[seq_len(min(length(picks), eff_n_pa))]
        }
      }
    } else {
      for (r in seq_len(n_replicates)) {
        out_l[[r]] <- sample.int(nrow(pool), size = eff_n_pa, replace = FALSE, prob = probs)
      }
    }
    out_l
  })
  u_pool_idx <- sort(unique(unlist(rep_idx_list, use.names = FALSE)))
  n_pa_union <- length(u_pool_idx)

  pa_env <- pool[u_pool_idx, , drop = FALSE]
  # Ensure identical factor levels between pres_env and pa_env
  for (v in vnames) {
    if (is.factor(pres_env[[v]]) || is.factor(pa_env[[v]])) {
      all_lvls <- union(levels(as.factor(pres_env[[v]])), levels(as.factor(pa_env[[v]])))
      pres_env[[v]] <- factor(as.character(pres_env[[v]]), levels = all_lvls)
      pa_env[[v]]   <- factor(as.character(pa_env[[v]]),   levels = all_lvls)
    }
  }

  env_all <- rbind(pres_env, pa_env)
  rownames(env_all) <- NULL
  coords_all <- data.frame(
    x    = c(xy_pres[, 1L], pool_xy[u_pool_idx, 1L]),
    y    = c(xy_pres[, 2L], pool_xy[u_pool_idx, 2L]),
    cell = c(pres_cells,    pool_cells[u_pool_idx]),
    stringsAsFactors = FALSE
  )
  y_all <- c(rep(1L, n_pres), rep(0L, n_pa_union))

  pa_table <- matrix(FALSE, nrow = n_pres + n_pa_union, ncol = n_replicates,
                     dimnames = list(NULL, paste0("PA", seq_len(n_replicates))))
  pa_table[seq_len(n_pres), ] <- TRUE
  for (r in seq_len(n_replicates)) {
    pos_in_union <- match(rep_idx_list[[r]], u_pool_idx)
    pa_table[n_pres + pos_in_union, r] <- TRUE
  }

  prov <- list(
    stage           = "sample_pseudoabs",
    upstream        = prev_prov,
    accessible_area = if (!is.null(accessible_area)) attr(accessible_area, "provenance") else list(method = "full_raster"),
    method          = method,
    n_pres          = n_pres,
    n_pres_outside_M = n_pres_outside_M,
    n_pa_per_rep    = eff_n_pa,
    n_pa_union      = n_pa_union,
    n_replicates    = n_replicates,
    min_dist_m      = if (method %in% geo_methods) min_dist_m else NA_real_,
    max_dist_m      = if (method %in% geo_methods) max_dist_m else NA_real_,
    sre_quantiles   = if (method %in% sre_methods) sre_quantiles else NULL,
    allow_relax     = isTRUE(allow_relax),
    fallback_pool   = fallback_pool,
    crs             = gm$crs,
    is_lonlat       = gm$is_lonlat,
    linear_unit_m   = gm$linear_unit_m,
    seed            = as.integer(seed),
    predictors      = vnames
  )

  structure(
    list(
      coords          = coords_all,
      env_data        = env_all,
      y               = y_all,
      pa_table        = pa_table,
      n_pres          = n_pres,
      n_pa_per_rep    = eff_n_pa,
      n_replicates    = n_replicates,
      accessible_area = accessible_area,
      provenance      = prov
    ),
    class = "esm_dataset"
  )
}

#' @export
print.esm_dataset <- function(x, ...) {
  cat(sprintf("<esm_dataset> %d presences | %d PAs/replicate x %d replicate(s) (%d unique PAs) | %d predictors\n",
              x$n_pres, x$n_pa_per_rep, x$n_replicates, sum(x$y == 0L), ncol(x$env_data)))
  cat(sprintf("  PA method: %s\n", x$provenance$method))
  invisible(x)
}


#' Build a C++17 2D Gaussian KDE Target-Group Sampling-Bias Raster
#'
#' Computes a smooth 2D Gaussian kernel density surface across all valid cells
#' of `env_raster` from a multi-species background occurrence database (e.g.,
#' national flora/atlas records) in C++17 + OpenMP, ready to pass directly to
#' `esm_sample_pseudoabs(..., method = "target_group", target_weights = ...)`.
#'
#' @param bg_coords Data frame/matrix of multi-species background coordinates
#'   (`lon`/`x`, `lat`/`y`) in the CRS of `env_raster`.
#' @param env_raster Template `terra::SpatRaster` defining the grid and valid
#'   cells.
#' @param bandwidth_m Gaussian kernel standard deviation in metres. If `NULL`,
#'   uses Silverman's spatial rule-of-thumb capped sensibly to domain extent.
#' @param min_floor Minimum positive floor added to normalized density in
#'   `(0, 1]` so sparsely sampled valid cells keep non-zero sampling probability
#'   (default `1e-4`).
#' @param method Density estimator engine: `"grid_fast"` (default; \eqn{O(H \times W)}
#'   bilinear occurrence splat + latitude-scaled separable 1D+1D Gaussian
#'   convolution, invariant to background point count) or `"exact"` (exact 2D
#'   spatial-bucketed Haversine/Euclidean pairwise Gaussian sum).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return A single-layer `terra::SpatRaster` of positive target-group weights
#'   in `[min_floor, 1]`.
#' @references
#' Phillips, S. J., Dudík, M., Elith, J., Graham, C. H., Lehmann, A.,
#' Leathwick, J. & Ferrier, S. (2009). Sample selection bias and presence-only
#' distribution models: implications for background and pseudo-absence data.
#' *Ecological Applications*, 19(1), 181-197.
#' <https://doi.org/10.1890/07-2153.1>.
#'
#' Silverman, B. W. (1986). *Density Estimation for Statistics and Data
#' Analysis*. Chapman and Hall, London.
#' <https://doi.org/10.1007/978-1-4899-3324-9>.
#' @export
esm_kde_bias <- function(bg_coords,
                         env_raster,
                         bandwidth_m = NULL,
                         min_floor = 1e-4,
                         method = c("grid_fast", "exact"),
                         n_threads = 1L) {
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  method <- match.arg(method)
  gm <- .fesm_grid_metrics(env_raster, context = "env_raster", strict_crs = TRUE)
  xy <- .fesm_extract_xy(bg_coords, target_crs = gm$crs, allow_multi_species = TRUE)
  if (nrow(xy) < 2L) stop("At least 2 finite coordinates are required in `bg_coords`.", call. = FALSE)

  is_ll <- gm$is_lonlat
  lu_m  <- if (is_ll) 1.0 else gm$linear_unit_m
  if (is.null(bandwidth_m)) {
    sx <- stats::sd(xy[, 1L]); sy <- stats::sd(xy[, 2L])
    scale_m <- if (is_ll) 111320.0 else lu_m
    bw_est <- 0.5 * (sx + sy) * scale_m * (nrow(xy)^(-1 / 6))
    bandwidth_m <- max(1000.0, bw_est)
  } else {
    if (!is.numeric(bandwidth_m) || length(bandwidth_m) != 1L ||
        !is.finite(bandwidth_m) || bandwidth_m <= 0) {
      stop("`bandwidth_m` must be NULL or a single positive finite number.", call. = FALSE)
    }
    bandwidth_m <- as.numeric(bandwidth_m)
  }

  r1 <- env_raster[[1L]]
  v1 <- terra::values(r1, mat = FALSE)
  vc <- which(!is.na(v1))
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  if (method == "grid_fast") {
    H <- gm$nrow
    W <- gm$ncol
    ext_v <- gm$ext
    dx_row_m <- gm$dx_row_m
    dy_m <- gm$dy_m
    dens_grid <- kde_bias_grid_fast_cpp(
      ox = xy[, 1L], oy = xy[, 2L],
      H = H, W = W,
      xmin = ext_v[1L], xmax = ext_v[2L], ymin = ext_v[3L], ymax = ext_v[4L],
      dx_row_m = dx_row_m, dy_m = dy_m,
      bw_m = as.numeric(bandwidth_m),
      valid_mask = !is.na(v1),
      n_threads = nt
    )
    dens <- dens_grid[vc]
  } else {
    qxy <- terra::xyFromCell(r1, vc)
    dens <- kde_bias_bucket_exact_cpp(
      qx = if (is_ll) qxy[, 1L] else qxy[, 1L] * lu_m,
      qy = if (is_ll) qxy[, 2L] else qxy[, 2L] * lu_m,
      ox = if (is_ll) xy[, 1L]  else xy[, 1L] * lu_m,
      oy = if (is_ll) xy[, 2L]  else xy[, 2L] * lu_m,
      bw_m = as.numeric(bandwidth_m),
      is_lonlat = is_ll,
      n_threads = nt
    )
  }

  mx <- max(dens[is.finite(dens)], 0)
  if (mx > 0) dens <- dens / mx
  dens <- pmax(as.numeric(min_floor), dens)

  out <- terra::rast(r1)
  vals <- rep(NA_real_, terra::ncell(out))
  vals[vc] <- dens
  terra::values(out) <- vals
  names(out) <- "target_group_bias"
  out
}

#' Derive Target-Group Inferred Absences from Multi-Species Occurrence Records
#'
#' Extracts target-group inferred absences (cells surveyed for at least
#' `min_other_species` **distinct** non-focal taxa where the focal taxon was not
#' recorded), enforcing optional accessible-area clipping, geodesic/metric
#' minimum separation `min_dist_m` from focal presences, strict dropping of
#' `NA`/empty species labels, and deterministic thread-independent subsampling
#' when `max_absences` is specified.
#'
#' @details
#' Target-group inferred absences reflect sampling effort of taxonomically or
#' methodologically related groups. They do not document zero detections in surveys.
#' The function therefore sets `$provenance$absence_type` to
#' `"inferred_target_group"` (distinct from `"true_absence"`).
#'
#' @param occ A multi-species `data.frame`, `sf` point object, or
#'   `"esm_occurrences"` object.
#' @param env_raster A `terra::SpatRaster` of baseline environmental predictors.
#' @param species Name of species column in `occ` (default `"species"`).
#' @param lon Name of longitude / X column when `occ` is a `data.frame`
#'   (default `"lon"`, falling back to `"x"` if present).
#' @param lat Name of latitude / Y column when `occ` is a `data.frame`
#'   (default `"lat"`, falling back to `"y"` if present).
#' @param focal_species Optional character vector of focal species to generate
#'   inferred absences for; if `NULL`, computes absences for every distinct valid
#'   species in `occ`.
#' @param accessible_area Optional `sf` / `SpatVector` polygon restricting valid
#'   candidate absence cells.
#' @param min_dist_m Minimum geodesic (on lon/lat) or Euclidean metric (on
#'   projected grids) separation distance in metres from focal-species presence
#'   cells (default `0`).
#' @param min_other_species Minimum number of **distinct** non-focal species
#'   required in a raster cell for it to qualify as an inferred absence
#'   (default `1L`).
#' @param max_absences Optional maximum number of absence cells retained per
#'   focal species via deterministic seed-controlled sampling (default `NULL` =
#'   keep all qualifying cells).
#' @param seed Integer random seed for deterministic, thread-independent
#'   subsampling when `max_absences` is set (default `1L`).
#'
#' @return An object of class `"esm_absences"` containing `$absences`
#'   (`data.frame` with `species`, `x`, `y`, `cell`, `n_other_species`,
#'   `min_dist_to_focal_m`), `$env_data` (extracted predictor values aligned
#'   row-for-row with `$absences`), `$summary` (per-species counts), and
#'   `$provenance` (including `absence_type = "inferred_target_group"`).
#' @references
#' Phillips, S. J., Dudík, M., Elith, J., Graham, C. H., Lehmann, A.,
#' Leathwick, J. & Ferrier, S. (2009). Sample selection bias and presence-only
#' distribution models: implications for background and pseudo-absence data.
#' *Ecological Applications*, 19(1), 181-197.
#' <https://doi.org/10.1890/07-2153.1>.
#' @export
esm_infer_target_absences <- function(occ,
                             env_raster,
                             species = "species",
                             lon = "lon",
                             lat = "lat",
                             focal_species = NULL,
                             accessible_area = NULL,
                             min_dist_m = 0,
                             min_other_species = 1L,
                             max_absences = NULL,
                             seed = 1L) {
  if (!inherits(env_raster, "SpatRaster")) {
    stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  if (!is.numeric(min_dist_m) || length(min_dist_m) != 1L || !is.finite(min_dist_m) || min_dist_m < 0) {
    stop("`min_dist_m` must be a single finite non-negative number.", call. = FALSE)
  }
  min_other_species <- as.integer(min_other_species)
  if (length(min_other_species) != 1L || is.na(min_other_species) || min_other_species < 1L) {
    stop("`min_other_species` must be a single integer >= 1.", call. = FALSE)
  }
  if (!is.null(max_absences)) {
    max_absences <- as.integer(max_absences)
    if (length(max_absences) != 1L || is.na(max_absences) || max_absences < 1L) {
      stop("`max_absences` must be NULL or a single integer >= 1.", call. = FALSE)
    }
  }
  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed)) stop("`seed` must be a single integer.", call. = FALSE)

  gm <- .fesm_grid_metrics(env_raster, context = "env_raster", strict_crs = (min_dist_m > 0))
  r_crs <- gm$crs
  is_ll <- gm$is_lonlat
  lu_m  <- gm$linear_unit_m

  if (inherits(occ, "esm_occurrences")) {
    df <- occ$data
    df$.x <- as.numeric(df$x)
    df$.y <- as.numeric(df$y)
    species <- "species"
  } else if (inherits(occ, "sf")) {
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
  } else {
    stop("`occ` must be a `data.frame`, `sf`, or `esm_occurrences` object.", call. = FALSE)
  }

  if (!(species %in% names(df))) {
    stop(sprintf("Species column '%s' not found in `occ`.", species), call. = FALSE)
  }

  raw_sp <- df[[species]]
  sp_chr <- trimws(as.character(raw_sp))
  bad_sp <- is.na(raw_sp) | !nzchar(sp_chr)
  n_dropped_na_species <- as.integer(sum(bad_sp))
  ok_row <- !bad_sp & is.finite(df$.x) & is.finite(df$.y)
  df <- df[ok_row, , drop = FALSE]
  df$.species <- sp_chr[ok_row]

  if (nrow(df) == 0L) {
    stop("No valid occurrence records remain after dropping NA/empty species and non-finite coordinates.",
         call. = FALSE)
  }

  cells <- terra::cellFromXY(env_raster, cbind(df$.x, df$.y))
  in_r  <- !is.na(cells)
  df    <- df[in_r, , drop = FALSE]
  df$.cell <- as.integer(cells[in_r])

  # Keep only cells with complete environmental records
  u_cells <- sort(unique(df$.cell))
  env_u   <- .fesm_extract_env(env_raster, u_cells)
  ok_u    <- stats::complete.cases(env_u)
  valid_cells <- u_cells[ok_u]
  env_valid   <- env_u[ok_u, , drop = FALSE]
  rownames(env_valid) <- NULL

  df <- df[df$.cell %in% valid_cells, , drop = FALSE]

  # Optional accessible_area filter for candidate absence cells
  allowed_cells <- valid_cells
  if (!is.null(accessible_area) && length(valid_cells) > 0L) {
    aa <- if (inherits(accessible_area, "SpatVector")) sf::st_as_sf(accessible_area) else accessible_area
    if (!inherits(aa, "sf") && !inherits(aa, "sfc")) {
      stop("`accessible_area` must be an `sf`, `sfc`, or `SpatVector` polygon.", call. = FALSE)
    }
    if (nzchar(r_crs) && !is.na(sf::st_crs(aa))) {
      aa <- sf::st_transform(aa, r_crs)
    }
    xy_v <- terra::xyFromCell(env_raster, valid_cells)
    pts_v <- sf::st_as_sf(
      data.frame(x = xy_v[, 1L], y = xy_v[, 2L]),
      coords = c("x", "y"),
      crs = if (nzchar(r_crs)) r_crs else NA
    )
    in_aa <- lengths(sf::st_intersects(pts_v, sf::st_union(sf::st_make_valid(aa)))) > 0L
    allowed_cells <- valid_cells[in_aa]
  }

  # Distinct (cell, species) pairs -> distinct species count per cell
  u_cs <- unique(df[, c(".cell", ".species"), drop = FALSE])
  all_species <- sort(unique(u_cs$.species))
  if (is.null(focal_species)) {
    focal_list <- all_species
  } else {
    focal_list <- unique(trimws(as.character(focal_species)))
    focal_list <- focal_list[!is.na(focal_list) & nzchar(focal_list)]
    if (length(focal_list) == 0L) stop("`focal_species` contains no valid species names.", call. = FALSE)
  }

  sp_per_cell <- table(u_cs$.cell)
  cell_counts <- stats::setNames(as.integer(sp_per_cell), names(sp_per_cell))

  abs_list <- vector("list", length(focal_list))
  env_list <- vector("list", length(focal_list))
  sum_list <- vector("list", length(focal_list))

  for (si in seq_along(focal_list)) {
    sp <- focal_list[si]
    focal_cells <- sort(unique(u_cs$.cell[u_cs$.species == sp]))
    cand_cells  <- setdiff(allowed_cells, focal_cells)
    if (length(cand_cells) > 0L) {
      n_other <- unname(cell_counts[as.character(cand_cells)])
      keep_cnt <- !is.na(n_other) & n_other >= min_other_species
      cand_cells <- cand_cells[keep_cnt]
      n_other    <- n_other[keep_cnt]
    } else {
      n_other <- integer(0)
    }

    cand_cells <- sort(cand_cells)
    if (length(cand_cells) > 0L) {
      n_other <- unname(cell_counts[as.character(cand_cells)])
      cand_xy <- terra::xyFromCell(env_raster, cand_cells)
      if (length(focal_cells) > 0L) {
        foc_xy <- terra::xyFromCell(env_raster, focal_cells)
        d_m <- min_dist_to_set_cpp(
          qx = as.numeric(cand_xy[, 1L]), qy = as.numeric(cand_xy[, 2L]),
          rx = as.numeric(foc_xy[, 1L]),  ry = as.numeric(foc_xy[, 2L]),
          is_lonlat = is_ll, n_threads = 1L
        )
        if (!is_ll) d_m <- d_m * lu_m
        if (min_dist_m > 0) {
          keep_d <- is.finite(d_m) & (d_m >= min_dist_m)
          cand_cells <- cand_cells[keep_d]
          n_other    <- n_other[keep_d]
          cand_xy    <- cand_xy[keep_d, , drop = FALSE]
          d_m        <- d_m[keep_d]
        }
      } else {
        d_m <- rep(NA_real_, length(cand_cells))
      }
    } else {
      cand_xy <- matrix(numeric(0), ncol = 2L)
      d_m     <- numeric(0)
    }

    n_cand <- length(cand_cells)
    if (!is.null(max_absences) && n_cand > max_absences) {
      pick <- .fesm_with_seed(seed + si, sort(sample.int(n_cand, size = max_absences, replace = FALSE)))
      cand_cells <- cand_cells[pick]
      n_other    <- n_other[pick]
      cand_xy    <- cand_xy[pick, , drop = FALSE]
      d_m        <- d_m[pick]
    }

    if (length(cand_cells) > 0L) {
      abs_list[[si]] <- data.frame(
        species             = rep(sp, length(cand_cells)),
        x                   = as.numeric(cand_xy[, 1L]),
        y                   = as.numeric(cand_xy[, 2L]),
        cell                = as.integer(cand_cells),
        n_other_species     = as.integer(n_other),
        min_dist_to_focal_m = as.numeric(d_m),
        stringsAsFactors    = FALSE
      )
      env_list[[si]] <- env_valid[match(cand_cells, valid_cells), , drop = FALSE]
    } else {
      abs_list[[si]] <- data.frame(
        species = character(0), x = numeric(0), y = numeric(0),
        cell = integer(0), n_other_species = integer(0),
        min_dist_to_focal_m = numeric(0), stringsAsFactors = FALSE
      )
      env_list[[si]] <- env_valid[0, , drop = FALSE]
    }

    sum_list[[si]] <- data.frame(
      species             = sp,
      n_focal_cells       = as.integer(length(focal_cells)),
      n_candidate_cells   = as.integer(n_cand),
      n_absences_returned = as.integer(length(cand_cells)),
      min_other_species   = min_other_species,
      min_dist_m          = as.numeric(min_dist_m),
      stringsAsFactors    = FALSE
    )
  }

  out_abs <- do.call(rbind, abs_list)
  out_env <- do.call(rbind, env_list)
  out_sum <- do.call(rbind, sum_list)
  rownames(out_abs) <- NULL
  rownames(out_env) <- NULL
  rownames(out_sum) <- NULL

  prov <- list(
    stage                = "infer_target_absences",
    absence_type         = "inferred_target_group",
    focal_species        = focal_list,
    min_dist_m           = as.numeric(min_dist_m),
    min_other_species    = min_other_species,
    max_absences         = if (is.null(max_absences)) NA_integer_ else max_absences,
    n_dropped_na_species = n_dropped_na_species,
    accessible_area_used = !is.null(accessible_area),
    crs                  = r_crs,
    is_lonlat            = is_ll,
    linear_unit_m        = lu_m,
    seed                 = seed
  )

  out_obj <- structure(
    list(
      absences   = out_abs,
      env_data   = out_env,
      summary    = out_sum,
      provenance = prov
    ),
    class = "esm_absences"
  )
  .fesm_attach_meta(
    out_obj,
    function_name = "esm_infer_target_absences",
    algorithm     = "target_group_inferred",
    engine_used   = "cpp_dist",
    n_threads     = 1L,
    seed          = seed,
    parity_ref    = .fesm_parity_ver("flexsdm")
  )
}

#' @export
print.esm_absences <- function(x, ...) {
  cat(sprintf("<esm_absences> %d inferred target-group absence(s) across %d focal taxon/taxa\n",
              nrow(x$absences), nrow(x$summary)))
  cat(sprintf("  absence_type='%s' | min_other_species=%d | min_dist_m=%.0f\n",
              x$provenance$absence_type, x$provenance$min_other_species, x$provenance$min_dist_m))
  invisible(x)
}
