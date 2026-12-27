# Internal helper: extract 2-column coordinate matrix from data.frame, matrix, or sf
.extract_xy_pres <- function(pres_coords, target_crs = NULL) {
  .fesm_extract_xy(pres_coords, target_crs = target_crs, allow_multi_species = TRUE, filter_finite = TRUE)
}

#' A Posteriori Spatial Restriction (MSDM) via C++17 Union-Find & Distance Kernels
#'
#' Applies a posteriori spatial restriction adapted from Mendes et al. (2020)
#' and `flexsdm::msdm_posteriori()` (Velazco et al., 2022) to a projected
#' suitability or binary distribution raster to remove environmentally suitable
#' but biogeographically unreachable over-predictions:
#' - `"OBR"`: C++17 single-pass 8-neighbour Union-Find occupied-patch-only
#'   restriction retaining ONLY contiguous suitable patches containing at least
#'   one confirmed presence (equivalent to `flexsdm::msdm_posteriori(method = "pres")`;
#'   distinct from Mendes et al., 2020's distance-thresholded `OBR` rule based on
#'   the maximum nearest-neighbour distance among occupied patches).
#' - `"LQ"`: Lower-Quantile distance-to-occupied-patch restriction (adapted from
#'   Mendes et al., 2020): retains every occupied patch plus every unoccupied
#'   contiguous suitable patch whose minimum edge-to-edge distance to an occupied
#'   patch is `<=` the `lq_prob` quantile of nearest-neighbour inter-occupied-patch
#'   distances (computed over occupied-to-occupied distances, whereas Mendes
#'   et al., 2020 take the lower quantile over unoccupied-to-occupied distances).
#' - `"PRES"`: local `fastesm` C++17 OpenMP distance-to-nearest-presence kernel
#'   (`"binary"` cutoff at `buffer_m`, `"linear"` decay, or `"gaussian"` decay;
#'   distinct from `flexsdm`'s `"pres"` patch mask).
#' - `"MCP"` / `"BMCP"`: Minimum Convex Polygon masking (unbuffered or buffered
#'   by user-supplied `buffer_m` metres; whereas Mendes et al., 2020 derive the
#'   `BMCP` buffer automatically from the maximum nearest-neighbour occurrence
#'   distance).
#'
#' @param proj_raster Single-layer `terra::SpatRaster` (continuous suitability on
#'   `[0, 1]` or `[0, 1000]`, or binary `0/1` distribution).
#' @param pres_coords Species occurrence coordinates (`sf`, `data.frame` with
#'   `x`/`y` or `lon`/`lat`, or 2-column matrix).
#' @param method Restriction method: `"OBR"` (default), `"LQ"`, `"PRES"`,
#'   `"MCP"`, or `"BMCP"`.
#' @param threshold Optional numeric binarization threshold on the same numeric
#'   scale as `proj_raster` (`[0, 1]` or `[0, 1000]`). Used by `"OBR"`, `"LQ"`,
#'   and `"binary"` / `"semi_binary"` outputs; if `NULL`, cells `> 0` are treated
#'   as suitable.
#' @param buffer_m Buffer / distance scale in metres for `"PRES"` and `"BMCP"`
#'   (default `50000`).
#' @param decay Distance decay kernel for `"PRES"`: `"binary"` (default;
#'   `d <= buffer_m`), `"linear"` (`max(0, 1 - d / buffer_m)`), or `"gaussian"`
#'   (`exp(-0.5 * (d / buffer_m)^2)`).
#' @param n_threads Integer OpenMP threads for distance calculations
#'   (default `1L`).
#' @param presences_as_patches Optional logical controlling presence-cell rescue
#'   for patch-based methods (`"OBR"` and `"LQ"`). When `TRUE`, confirmed finite
#'   presence cells falling below `threshold` are promoted to valid seed cells so
#'   narrow-endemic localities are never discarded. Defaults to `NULL`, which
#'   resolves to `FALSE` for `"OBR"` (preserving `v1.0.x` bit-identity) and
#'   `TRUE` for `"LQ"`.
#' @param output Output raster encoding: `"continuous"` (default; `v1.0.x`
#'   behaviour preserving restricted continuous suitability), `"binary"` (`0/1`
#'   retained suitable mask), or `"semi_binary"` (thresholded continuous
#'   suitability on the input raster's exact `[0, 1]` or `[0, 1000]` scale,
#'   zeroing cells below `threshold` or outside the spatial mask).
#' @param lq_prob Numeric quantile probability in `[0, 1]` used by
#'   `method = "LQ"` on nearest-neighbour distances among occupied patches
#'   (default `0.25`, lower-quartile cutoff following Mendes et al., 2020).
#'
#' @return An object of class `"esm_restricted_projection"` containing `$raster` (restricted
#'   `SpatRaster`), `$mask` (`SpatRaster` weight/retention mask), `$method`,
#'   `$output`, `$presences_as_patches`, `$n_rescued_presences`, `$lq_prob`,
#'   `$lq_dist_m`, `$n_before`, `$n_after`, `$pct_retained`, and `$provenance`.
#' @references
#' Mendes, P., Velazco, S. J. E., de Andrade, A. F. A. & De Marco, P. (2020).
#' Dealing with overprediction in species distribution models: How adding
#' distance constraints can improve model accuracy. *Ecological Modelling*,
#' 431, 109180. <https://doi.org/10.1016/j.ecolmodel.2020.109180>. (Proposes
#' the four a posteriori rules `OBR`, `LQ`, `MCP`, and `BMCP`; see details for
#' `fastesm`'s occupied-patch `"OBR"`, occupied-to-occupied `"LQ"`, fixed-buffer
#' `"BMCP"`, and local `"PRES"` kernel.)
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#' (`flexsdm::msdm_posteriori()`, including `"pres"` occupied-patch filtering.)
#' @export
esm_restrict_projection <- function(proj_raster,
                                pres_coords,
                                method = c("OBR", "LQ", "PRES", "MCP", "BMCP"),
                                threshold = NULL,
                                buffer_m = 50000,
                                decay = c("binary", "linear", "gaussian"),
                                n_threads = 1L,
                                presences_as_patches = NULL,
                                output = c("continuous", "binary", "semi_binary"),
                                lq_prob = 0.25) {
  if (!inherits(proj_raster, "SpatRaster") || terra::nlyr(proj_raster) != 1L) {
    stop("`proj_raster` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
  }
  method <- match.arg(method)
  decay  <- match.arg(decay)
  output <- match.arg(output)
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  if (!is.numeric(lq_prob) || length(lq_prob) != 1L || !is.finite(lq_prob) ||
      lq_prob < 0 || lq_prob > 1) {
    stop("`lq_prob` must be a single finite number in [0, 1].", call. = FALSE)
  }
  if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold))) {
    stop("`threshold` must be NULL or a single finite numeric value.", call. = FALSE)
  }
  if (is.null(presences_as_patches)) {
    rescue_pres <- identical(method, "LQ")
  } else {
    if (!is.logical(presences_as_patches) || length(presences_as_patches) != 1L || is.na(presences_as_patches)) {
      stop("`presences_as_patches` must be NULL, TRUE, or FALSE.", call. = FALSE)
    }
    rescue_pres <- isTRUE(presences_as_patches)
  }

  gm    <- .fesm_grid_metrics(proj_raster, context = "proj_raster", strict_crs = (method %in% c("PRES", "BMCP", "LQ")))
  r_crs <- gm$crs
  is_ll <- gm$is_lonlat
  lu_m  <- gm$linear_unit_m
  xy_p  <- .extract_xy_pres(pres_coords, target_crs = r_crs)
  if (nrow(xy_p) == 0L) stop("No valid finite occurrence coordinates supplied.", call. = FALSE)
  # Only PRES uses spherical distances without planar hulls or grid connectivity.
  if (is_ll && method != "PRES" &&
      (diff(range(xy_p[, 1L])) > 180 ||
       (method %in% c("OBR", "LQ") && terra::xmax(proj_raster) - terra::xmin(proj_raster) >= 360))) {
    stop("For restrictions across the antimeridian, use a projected CRS for `proj_raster` and `pres_coords`.", call. = FALSE)
  }

  vals <- as.numeric(terra::values(proj_raster, mat = FALSE))
  H <- gm$nrow
  W <- gm$ncol
  fin <- is.finite(vals)
  max_fin <- if (any(fin)) max(vals[fin]) else 1.0
  raster_scale <- if (is.finite(max_fin) && max_fin > 1.0001) 1000.0 else 1.0

  n_rescued <- 0L
  lq_dist_m <- NA_real_

  if (method == "OBR") {
    bin_in <- ifelse(!fin, NA_integer_,
                     if (is.null(threshold)) as.integer(vals > 0) else as.integer(vals >= threshold))
    p_cells <- unique(terra::cellFromXY(proj_raster, xy_p))
    p_cells <- p_cells[is.finite(p_cells) & p_cells >= 1L & p_cells <= length(vals)]
    if (rescue_pres && length(p_cells) > 0L) {
      p_fin <- p_cells[fin[p_cells]]
      rescue_idx <- p_fin[bin_in[p_fin] == 0L]
      n_rescued <- length(rescue_idx)
      if (n_rescued > 0L) bin_in[rescue_idx] <- 1L
    }
    kept_bin  <- msdm_obr_patches_cpp(as.integer(bin_in), as.integer(p_cells), as.integer(H), as.integer(W))
    mask_vals <- ifelse(!fin, NA_real_, as.numeric(kept_bin))
    out_cont  <- ifelse(!fin, NA_real_, ifelse(kept_bin == 1L, vals, 0.0))
    n_before  <- sum(bin_in == 1L, na.rm = TRUE)
    n_after   <- sum(kept_bin == 1L, na.rm = TRUE)
  } else if (method == "LQ") {
    bin_in <- ifelse(!fin, NA_integer_,
                     if (is.null(threshold)) as.integer(vals > 0) else as.integer(vals >= threshold))
    p_cells <- unique(terra::cellFromXY(proj_raster, xy_p))
    p_cells <- p_cells[is.finite(p_cells) & p_cells >= 1L & p_cells <= length(vals)]
    if (rescue_pres && length(p_cells) > 0L) {
      p_fin <- p_cells[fin[p_cells]]
      rescue_idx <- p_fin[bin_in[p_fin] == 0L]
      n_rescued <- length(rescue_idx)
      if (n_rescued > 0L) bin_in[rescue_idx] <- 1L
    }
    pl <- msdm_label_patches_cpp(as.integer(bin_in), as.integer(H), as.integer(W))
    pid <- pl$patch_id
    n_patches <- as.integer(pl$n_patches)
    b_cells <- pl$boundary_cells

    occ_pids <- sort(unique(pid[p_cells]))
    occ_pids <- occ_pids[is.finite(occ_pids) & occ_pids >= 1L]

    if (length(occ_pids) == 0L) {
      kept_pids <- integer(0)
    } else if (length(occ_pids) == 1L) {
      kept_pids <- occ_pids
      lq_dist_m <- 0.0
    } else {
      occ_b_cells <- b_cells[pid[b_cells] %in% occ_pids]
      occ_b_pid   <- pid[occ_b_cells]
      occ_b_xy    <- terra::xyFromCell(proj_raster, occ_b_cells)
      nn_occ <- numeric(length(occ_pids))
      for (i in seq_along(occ_pids)) {
        op <- occ_pids[i]
        qi <- which(occ_b_pid == op)
        ri <- which(occ_b_pid != op)
        d_pq <- min_dist_to_set_cpp(
          qx = as.numeric(occ_b_xy[qi, 1L]), qy = as.numeric(occ_b_xy[qi, 2L]),
          rx = as.numeric(occ_b_xy[ri, 1L]), ry = as.numeric(occ_b_xy[ri, 2L]),
          is_lonlat = is_ll, n_threads = n_threads
        )
        if (!is_ll) d_pq <- d_pq * lu_m
        nn_occ[i] <- min(d_pq)
      }
      lq_dist_m <- as.numeric(stats::quantile(nn_occ, probs = lq_prob, names = FALSE, type = 7L))
      unocc_pids <- setdiff(seq_len(n_patches), occ_pids)
      if (length(unocc_pids) > 0L) {
        un_b_cells <- b_cells[pid[b_cells] %in% unocc_pids]
        un_b_pid   <- pid[un_b_cells]
        un_b_xy    <- terra::xyFromCell(proj_raster, un_b_cells)
        d_un <- min_dist_to_set_cpp(
          qx = as.numeric(un_b_xy[, 1L]), qy = as.numeric(un_b_xy[, 2L]),
          rx = as.numeric(occ_b_xy[, 1L]), ry = as.numeric(occ_b_xy[, 2L]),
          is_lonlat = is_ll, n_threads = n_threads
        )
        if (!is_ll) d_un <- d_un * lu_m
        min_by_p <- tapply(d_un, un_b_pid, min)
        add_pids <- as.integer(names(min_by_p)[as.numeric(min_by_p) <= lq_dist_m + 1e-9])
        kept_pids <- sort(unique(c(occ_pids, add_pids)))
      } else {
        kept_pids <- occ_pids
      }
    }

    kept_bin  <- ifelse(!fin, NA_integer_, as.integer(pid %in% kept_pids))
    mask_vals <- ifelse(!fin, NA_real_, as.numeric(kept_bin))
    out_cont  <- ifelse(!fin, NA_real_, ifelse(kept_bin == 1L, vals, 0.0))
    n_before  <- sum(bin_in == 1L, na.rm = TRUE)
    n_after   <- sum(kept_bin == 1L, na.rm = TRUE)
  } else if (method == "PRES") {
    valid_idx <- which(fin)
    xy_q <- terra::xyFromCell(proj_raster, valid_idx)
    d_m <- min_dist_to_set_cpp(
      qx = as.numeric(xy_q[, 1L]), qy = as.numeric(xy_q[, 2L]),
      rx = as.numeric(xy_p[, 1L]), ry = as.numeric(xy_p[, 2L]),
      is_lonlat = is_ll, n_threads = n_threads
    )
    if (!is_ll) d_m <- d_m * lu_m
    w_v <- switch(decay,
      binary   = as.numeric(d_m <= buffer_m),
      linear   = pmax(0.0, 1.0 - d_m / max(1e-9, buffer_m)),
      gaussian = exp(-0.5 * (d_m / max(1e-9, buffer_m))^2)
    )
    mask_vals <- rep(NA_real_, length(vals))
    mask_vals[valid_idx] <- w_v
    out_cont <- ifelse(!fin, NA_real_, vals * mask_vals)
    thr_use <- if (is.null(threshold)) 0.0 else threshold
    n_before <- sum(vals[valid_idx] > thr_use)
    n_after  <- sum(out_cont[valid_idx] > thr_use)
    kept_bin <- ifelse(!fin, NA_integer_,
                       if (is.null(threshold)) as.integer(out_cont > 0.0) else as.integer(out_cont >= threshold))
  } else {
    # MCP or BMCP via sf convex hull (+ exact metric buffer_m via C1 helper)
    crs_sf <- if (nzchar(trimws(r_crs))) sf::st_crs(r_crs) else sf::st_crs(NA)
    pts_sf <- sf::st_as_sf(data.frame(x = xy_p[, 1L], y = xy_p[, 2L]), coords = c("x", "y"), crs = crs_sf)
    hull <- sf::st_convex_hull(sf::st_union(pts_sf))
    if (method == "BMCP") {
      hull <- .fesm_buffer_metric(
        hull,
        dist_m = buffer_m,
        crs = crs_sf,
        linear_unit_m = lu_m,
        is_lonlat = is_ll
      )
    }
    hull_sfc <- if (inherits(hull, "sfc")) hull else sf::st_sfc(hull, crs = crs_sf)
    if (is.na(sf::st_crs(hull_sfc)) && !is.na(crs_sf)) hull_sfc <- sf::st_set_crs(hull_sfc, crs_sf)
    v_hull <- terra::vect(sf::st_sf(id = 1L, geometry = hull_sfc))
    m_r <- terra::rasterize(v_hull, proj_raster, field = 1, background = 0)
    mv  <- as.numeric(terra::values(m_r, mat = FALSE))
    mask_vals <- ifelse(!fin, NA_real_, mv)
    out_cont  <- ifelse(!fin, NA_real_, vals * mask_vals)
    thr_use <- if (is.null(threshold)) 0.0 else threshold
    n_before <- sum(vals[fin] > thr_use)
    n_after  <- sum(out_cont[fin] > thr_use)
    kept_bin <- ifelse(!fin, NA_integer_,
                       if (is.null(threshold)) as.integer(out_cont > 0.0) else as.integer(out_cont >= threshold))
  }

  # Encode requested output mode while preserving input raster scale ([0, 1] or [0, 1000])
  if (output == "continuous") {
    out_vals <- out_cont
  } else if (output == "binary") {
    out_vals <- ifelse(!fin, NA_real_, as.numeric(kept_bin == 1L))
    if (!(method %in% c("OBR", "LQ"))) {
      n_before <- sum(if (is.null(threshold)) vals[fin] > 0.0 else vals[fin] >= threshold)
      n_after  <- sum(kept_bin[fin] == 1L)
    }
  } else {
    # semi_binary: keep continuous values on original raster scale where suitable & retained, 0 otherwise
    out_vals <- ifelse(!fin, NA_real_, ifelse(kept_bin == 1L, out_cont, 0.0))
    if (!(method %in% c("OBR", "LQ"))) {
      n_before <- sum(if (is.null(threshold)) vals[fin] > 0.0 else vals[fin] >= threshold)
      n_after  <- sum(kept_bin[fin] == 1L)
    }
  }

  r_out <- terra::rast(proj_raster)
  terra::values(r_out) <- out_vals
  names(r_out) <- names(proj_raster)

  r_msk <- terra::rast(proj_raster)
  terra::values(r_msk) <- mask_vals
  names(r_msk) <- paste0("msdm_", tolower(method), "_mask")

  out_obj <- structure(
    list(
      raster               = r_out,
      mask                 = r_msk,
      method               = method,
      output               = output,
      presences_as_patches = rescue_pres,
      n_rescued_presences  = as.integer(n_rescued),
      lq_prob              = if (method == "LQ") as.numeric(lq_prob) else NA_real_,
      lq_dist_m            = lq_dist_m,
      n_before             = as.integer(n_before),
      n_after              = as.integer(n_after),
      pct_retained         = if (n_before > 0) 100 * n_after / n_before else NA_real_,
      provenance           = list(
        stage                = "msdm_posteriori",
        method               = method,
        output               = output,
        threshold            = threshold,
        raster_scale         = raster_scale,
        presences_as_patches = rescue_pres,
        n_rescued_presences  = as.integer(n_rescued),
        lq_prob              = if (method == "LQ") as.numeric(lq_prob) else NA_real_,
        lq_dist_m            = lq_dist_m,
        buffer_m             = if (method %in% c("PRES", "BMCP")) as.numeric(buffer_m) else NA_real_,
        decay                = if (method == "PRES") decay else NA_character_,
        crs                  = r_crs,
        is_lonlat            = is_ll
      )
    ),
    class = "esm_restricted_projection"
  )
  .fesm_attach_meta(
    out_obj,
    function_name = "esm_restrict_projection",
    algorithm     = method,
    engine_used   = "cpp_msdm",
    n_threads     = n_threads,
    seed          = NA_integer_,
    parity_ref    = .fesm_parity_ver("flexsdm")
  )
}

#' @export
print.esm_restricted_projection <- function(x, ...) {
  cat(sprintf("<esm_restricted_projection> method='%s' | retained %d / %d suitable cells (%.1f%%)\n",
              x$method, x$n_after, x$n_before, ifelse(is.finite(x$pct_retained), x$pct_retained, 0)))
  invisible(x)
}

#' C++17 \eqn{O(H \times W)} Multi-Step Constrained Dispersal Engine
#'
#' Applies exact stepwise maximum-dispersal constraints across an ordered
#' sequence of binary suitability time slices (`t0, t1, ..., tT`) using a
#' C++17 OpenMP Felzenszwalb-Huttenlocher 2D Euclidean Distance Transform
#' (linear \eqn{O(H \times W)} time per step without iterative raster buffering
#' or cellular-automaton loops). A cell is occupied at
#' step \eqn{t} if and only if it is environmentally suitable at step \eqn{t}
#' AND lies within `max_dist_m[t]` metres of an occupied cell at step \eqn{t-1}.
#'
#' @param slices Either an ordered multi-layer binary (`0/1/NA`)
#'   `terra::SpatRaster` (`layer 1` = baseline `t0`, `layers 2..T` = future
#'   steps) OR a list with `slices_mat` (`(H*W) x T` integer matrix), `nrow`,
#'   `ncol`, `dx_row_m`, `dy_m`.
#' @param max_dist_m Numeric maximum dispersal distance in metres per time step
#'   (scalar applied to every transition, or length `T - 1` vector for uneven
#'   time intervals). Use `0` for strict no-dispersal (`MigClim` zero-dispersal)
#'   and `Inf` for unlimited dispersal.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_dispersal"` with `$raster` (constrained
#'   multi-layer `SpatRaster` when `slices` is a `SpatRaster`), `$slices_mat`
#'   (constrained integer matrix), `$summary` (`data.frame` comparing
#'   unconstrained vs. dispersal-constrained range size per time slice), and
#'   `$provenance`.
#' @references
#' Shipley, B. R., Bach, R., Do, Y., Strathearn, H., McGuire, J. L. & Dilkina,
#' B. (2022). megaSDM: integrating dispersal and time-step analyses into species
#' distribution models. *Ecography*, 2022(1), e05450.
#' <https://doi.org/10.1111/ecog.05450>. (R package `megaSDM`.)
#'
#' Engler, R., Hordijk, W. & Guisan, A. (2012). The MIGCLIM R package -
#' seamless integration of dispersal constraints into projections of species
#' distribution models. *Ecography*, 35(10), 872-878.
#' <https://doi.org/10.1111/j.1600-0587.2012.07608.x>.
#' @export
esm_dispersal_constrain <- function(slices, max_dist_m, n_threads = 1L) {
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  is_rast <- inherits(slices, "SpatRaster")

  if (is_rast) {
    T_n <- terra::nlyr(slices)
    if (T_n < 2L) stop("`slices` must contain at least 2 time layers (baseline + >=1 future step).", call. = FALSE)
    gm <- .fesm_grid_metrics(slices, context = "slices", strict_crs = TRUE)
    H <- gm$nrow
    W <- gm$ncol
    dy_m <- gm$dy_m
    dx_row_m <- gm$dx_row_m
    raw_m <- terra::values(slices, mat = TRUE)
    s_mat <- matrix(ifelse(is.na(raw_m), NA_integer_, as.integer(raw_m > 0)), nrow = H * W, ncol = T_n)
    slice_names <- names(slices)
  } else if (is.list(slices) && !is.null(slices$slices_mat)) {
    s_mat <- slices$slices_mat
    if (!is.matrix(s_mat)) stop("`slices$slices_mat` must be a matrix.", call. = FALSE)
    storage.mode(s_mat) <- "integer"
    H <- as.integer(slices$nrow); W <- as.integer(slices$ncol)
    if (length(H) != 1L || length(W) != 1L || is.na(H) || is.na(W) || H < 1L || W < 1L) {
      stop("`slices$nrow` and `slices$ncol` must be positive integers.", call. = FALSE)
    }
    T_n <- ncol(s_mat)
    if (T_n < 2L) stop("`slices$slices_mat` must contain at least 2 time columns.", call. = FALSE)
    if (nrow(s_mat) != as.numeric(H) * as.numeric(W)) {
      stop("`slices$slices_mat` nrow must equal `nrow * ncol`.", call. = FALSE)
    }
    dx_raw <- as.numeric(slices$dx_row_m)
    if (length(dx_raw) == 1L) {
      dx_row_m <- rep(dx_raw, H)
    } else if (length(dx_raw) == H) {
      dx_row_m <- dx_raw
    } else {
      stop("`slices$dx_row_m` must have length 1 or `nrow`.", call. = FALSE)
    }
    if (any(!is.finite(dx_row_m)) || any(dx_row_m <= 0)) {
      stop("`slices$dx_row_m` must contain positive finite numbers.", call. = FALSE)
    }
    dy_m <- as.numeric(slices$dy_m)
    if (length(dy_m) != 1L || !is.finite(dy_m) || dy_m <= 0) {
      stop("`slices$dy_m` must be a single positive finite number.", call. = FALSE)
    }
    slice_names <- colnames(s_mat)
    if (is.null(slice_names)) slice_names <- paste0("t", seq_len(T_n) - 1L)
  } else {
    stop("`slices` must be a multi-layer `terra::SpatRaster` or list(`slices_mat`, `nrow`, `ncol`, `dx_row_m`, `dy_m`).",
         call. = FALSE)
  }

  if (!is.numeric(max_dist_m) || length(max_dist_m) == 0L) {
    stop("`max_dist_m` must be a non-empty numeric vector of non-negative distances (use explicit `Inf` for unlimited dispersal).",
         call. = FALSE)
  }
  if (length(max_dist_m) == 1L) {
    steps_m <- rep(as.numeric(max_dist_m), T_n - 1L)
  } else if (length(max_dist_m) == (T_n - 1L)) {
    steps_m <- as.numeric(max_dist_m)
  } else {
    stop("`max_dist_m` must be length 1 or length `n_slices - 1`.", call. = FALSE)
  }
  if (any(is.na(steps_m)) || any(steps_m < 0)) {
    stop("`max_dist_m` must not contain NA, NaN, or negative values; pass explicit `Inf` for unlimited dispersal.",
         call. = FALSE)
  }

  out_mat <- dispersal_step_edt_cpp(
    slices_mat       = s_mat,
    H                = as.integer(H),
    W                = as.integer(W),
    dx_row_m         = as.numeric(dx_row_m),
    dy_m             = as.numeric(dy_m),
    max_dist_m_steps = steps_m,
    n_threads        = n_threads
  )
  colnames(out_mat) <- slice_names

  n_unc <- colSums(s_mat == 1L, na.rm = TRUE)
  n_con <- colSums(out_mat == 1L, na.rm = TRUE)
  sum_df <- data.frame(
    slice           = slice_names,
    step_max_dist_m = c(NA_real_, steps_m),
    n_unconstrained = as.integer(n_unc),
    n_constrained   = as.integer(n_con),
    pct_reachable   = ifelse(n_unc > 0, 100 * n_con / n_unc, NA_real_),
    stringsAsFactors = FALSE
  )

  r_out <- NULL
  if (is_rast) {
    r_out <- terra::rast(slices)
    terra::values(r_out) <- out_mat
    names(r_out) <- slice_names
  }

  structure(
    list(
      raster     = r_out,
      slices_mat = out_mat,
      summary    = sum_df,
      provenance = list(stage = "dispersal_constrain", nrow = H, ncol = W,
                        n_slices = T_n, max_dist_m = steps_m, n_threads = n_threads)
    ),
    class = "esm_dispersal"
  )
}

#' @export
print.esm_dispersal <- function(x, ...) {
  cat(sprintf("<esm_dispersal> %d time slices (%d x %d grid)\n",
              nrow(x$summary), x$provenance$nrow, x$provenance$ncol))
  for (i in seq_len(nrow(x$summary))) {
    r <- x$summary[i, ]
    cat(sprintf("  %-12s: constrained=%d / unconstrained=%d (%.1f%% reachable)\n",
                r$slice, r$n_constrained, r$n_unconstrained,
                ifelse(is.finite(r$pct_reachable), r$pct_reachable, 0)))
  }
  invisible(x)
}
