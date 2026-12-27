#' @section Reproducibility evidence:
#' The compiled-kernel suite was verified on Windows x86-64 with C++17 /
#' OpenMP (GCC 14.3.0). Its numerical outputs are identical at requested
#' thread counts 1, 2 and 8. This evidence concerns the recorded fixture inputs.
#' Evidence for bit-identity is limited to this platform and compiler.
#' @keywords internal
"_PACKAGE"

#' @useDynLib fastesm, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom terra terraOptions
NULL

#' Check OpenMP Support in `fastesm`
#'
#' @return Logical scalar indicating whether OpenMP multithreading is compiled in.
#' @references
#' Dagum, L. & Menon, R. (1998). OpenMP: An industry standard API for shared-memory
#' programming. *IEEE Computational Science and Engineering*, 5(1), 46-55.
#' <https://doi.org/10.1109/99.660313>.
#'
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @keywords internal
fastesm_has_openmp <- function() {
  fastesm_has_openmp_cpp()
}

#' Report Runtime SIMD and OpenMP Capabilities of `fastesm`
#'
#' Queries compiled OpenMP availability and runtime CPUID instruction-set flags
#' (`avx2`, `fma`, `popcnt`, `bmi2`, `simd_dispatch`) used by C++17 kernels.
#'
#' @return Named logical vector of runtime CPU/OpenMP capabilities.
#' @references
#' Dagum, L. & Menon, R. (1998). OpenMP: An industry standard API for shared-memory
#' programming. *IEEE Computational Science and Engineering*, 5(1), 46-55.
#' <https://doi.org/10.1109/99.660313>.
#'
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @keywords internal
fastesm_simd_info <- function() {
  fastesm_simd_info_cpp()
}

# Internal helper: strict boolean parser for environment flags ("0"/"false"/"no"/"off"/"" -> FALSE)
.fesm_env_flag_true <- function(name) {
  val <- trimws(tolower(Sys.getenv(name, "")))
  nzchar(val) && !(val %in% c("0", "false", "f", "no", "n", "off"))
}

# Internal helper: detect execution inside a parallel PSOCK worker (zero parallel:::)
.fesm_is_psock_worker <- function() {
  args <- commandArgs(FALSE)
  any(grepl("RSOCK", args, fixed = TRUE)) ||
    any(startsWith(args, "MASTER=")) ||
    .fesm_env_flag_true("ESMVERSE_PSOCK_WORKER")
}

# Internal helper: central PSOCK worker initialization (libPaths + 1-thread BLAS/OMP/terra pinning)
# Internal package-level cache for one-time PSOCK worker payload storage
# (unlocked environment inside locked namespace; zero parent-frame capture).
.fesm_worker_cache <- new.env(parent = emptyenv())

.fesm_worker_cache_set <- function(key, value) {
  assign(key, value, envir = .fesm_worker_cache)
  invisible(TRUE)
}

.fesm_init_psock_cluster <- function(cl, temp_dir = NULL, init_terra = !is.null(temp_dir)) {
  init_fn <- function(paths, td, do_terra) {
    .libPaths(paths)
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1",
      ESMVERSE_PSOCK_WORKER = "1"
    )
    loadNamespace("fastesm")
    if (isTRUE(do_terra) || isNamespaceLoaded("terra")) {
      if (requireNamespace("terra", quietly = TRUE)) {
        if (!is.null(td) && is.character(td) && length(td) == 1L && nzchar(td) && dir.exists(td)) {
          try(terra::terraOptions(threads = 1L, tempdir = td), silent = TRUE)
        } else {
          try(terra::terraOptions(threads = 1L), silent = TRUE)
        }
      }
    }
    invisible(TRUE)
  }
  environment(init_fn) <- baseenv()
  parallel::clusterCall(cl, init_fn, .libPaths(), temp_dir, isTRUE(init_terra))
  invisible(cl)
}

# Internal helper: resolve OpenMP thread count with PSOCK auto-clamp, CRAN _R_CHECK_LIMIT_CORES_, and OMP_THREAD_LIMIT caps
.fesm_resolve_threads <- function(n_threads = 1L) {
  if (
    !is.numeric(n_threads) ||
      length(n_threads) != 1L ||
      !is.finite(n_threads) ||
      n_threads < 1 ||
      n_threads > .Machine$integer.max ||
      n_threads != floor(n_threads)
  ) {
    stop("`n_threads` must be a single finite positive integer (>= 1).", call. = FALSE)
  }
  nt <- as.integer(n_threads)
  if (.fesm_is_psock_worker()) {
    return(1L)
  }
  if (
    .fesm_env_flag_true("_R_CHECK_LIMIT_CORES_") &&
      !identical(Sys.getenv("NOT_CRAN"), "true")
  ) {
    nt <- min(nt, 2L)
  }
  omp_lim <- suppressWarnings(as.integer(Sys.getenv("OMP_THREAD_LIMIT", "")))
  if (length(omp_lim) == 1L && !is.na(omp_lim) && omp_lim >= 1L) {
    nt <- min(nt, omp_lim)
  }
  nt
}

# Internal helper: resolve PSOCK worker count with CRAN _R_CHECK_LIMIT_CORES_ cap
.fesm_resolve_workers <- function(n_workers = 1L, max_workers = .Machine$integer.max) {
  if (
    !is.numeric(n_workers) ||
      length(n_workers) != 1L ||
      !is.finite(n_workers) ||
      n_workers < 1 ||
      n_workers > max_workers ||
      n_workers != floor(n_workers)
  ) {
    if (is.finite(max_workers) && max_workers < .Machine$integer.max) {
      stop(
        sprintf("`n_workers` must be an integer from 1 to %d.", as.integer(max_workers)),
        call. = FALSE
      )
    }
    stop("`n_workers` must be a single finite positive integer (>= 1).", call. = FALSE)
  }
  nw <- as.integer(n_workers)
  # parallel checks the process limit independently of testthat's NOT_CRAN flag.
  if (.fesm_env_flag_true("_R_CHECK_LIMIT_CORES_")) {
    nw <- min(nw, 2L)
  }
  nw
}

# Internal helper: run an expression with a deterministic seed without mutating caller's .Random.seed
.fesm_with_seed <- function(seed, expr) {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    {
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(as.integer(seed))
  force(expr)
}

# Internal helper: strict metres per linear unit for projected SpatRasters (rejects missing/unresolved CRS units)
.fesm_projected_linear_unit_m <- function(r, context = "Projected SpatRaster") {
  if (isTRUE(terra::is.lonlat(r))) {
    return(NA_real_)
  }
  crs_s <- tryCatch(as.character(terra::crs(r))[1L], error = function(e) "")
  if (is.na(crs_s) || !nzchar(trimws(crs_s))) {
    stop(
      sprintf(
        "%s has an empty CRS; cannot resolve metric linear units.",
        context
      ),
      call. = FALSE
    )
  }
  lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r))[1L], error = function(e) {
    NA_real_
  }))
  if (!is.finite(lu) || lu <= 0.0) {
    stop(
      sprintf(
        "%s has unresolved or non-positive linear units (%s); assign a valid projected CRS with explicit linear units.",
        context,
        as.character(lu)
      ),
      call. = FALSE
    )
  }
  lu
}

# Internal helper (C1): unified spatial-grid geometry, CRS, linear units, and metric cell steps
.fesm_grid_metrics <- function(
  r,
  valid_cells = NULL,
  context = "SpatRaster",
  strict_crs = TRUE,
  compute_areas = FALSE
) {
  if (!inherits(r, "SpatRaster")) {
    stop(sprintf("%s must be a `terra::SpatRaster`.", context), call. = FALSE)
  }
  crs_s <- tryCatch(as.character(terra::crs(r))[1L], error = function(e) "")
  has_crs <- !is.na(crs_s) && nzchar(trimws(crs_s))
  is_ll <- isTRUE(terra::is.lonlat(r))
  nr <- terra::nrow(r)
  nc <- terra::ncol(r)
  res_v <- as.numeric(terra::res(r))
  ext_v <- as.vector(terra::ext(r))

  if (is_ll) {
    lu_m <- NA_real_
    y_rows <- terra::yFromRow(r, seq_len(nr))
    dy_m <- res_v[2L] * 111320.0
    dx_row_m <- pmax(1.0, res_v[1L] * 111320.0 * cos(y_rows * pi / 180.0))
  } else if (has_crs || isTRUE(strict_crs)) {
    lu_m <- .fesm_projected_linear_unit_m(r, context = context)
    dy_m <- res_v[2L] * lu_m
    dx_row_m <- rep(res_v[1L] * lu_m, nr)
  } else {
    lu_m <- NA_real_
    dy_m <- NA_real_
    dx_row_m <- rep(NA_real_, nr)
  }

  out <- list(
    crs = crs_s,
    has_crs = has_crs,
    is_lonlat = is_ll,
    linear_unit_m = lu_m,
    nrow = nr,
    ncol = nc,
    res = res_v,
    ext = ext_v,
    dy_m = dy_m,
    dx_row_m = dx_row_m
  )
  if (isTRUE(compute_areas)) {
    out$areas <- .fesm_raster_cell_areas_km2(r, valid_cells = valid_cells, context = context)
  }
  out
}

# Internal helper (C1): exact metric sf buffering handling non-metre projected CRS & EPSG:4326 with sf_use_s2(FALSE)
.fesm_buffer_metric <- function(geom, dist_m, crs = NULL, linear_unit_m = NULL, is_lonlat = NULL) {
  dist_m <- as.numeric(dist_m)
  if (length(dist_m) != 1L || !is.finite(dist_m) || dist_m < 0) {
    stop(
      "`dist_m` / `buffer_m` must be a single finite non-negative number in metres.",
      call. = FALSE
    )
  }
  if (dist_m == 0) {
    return(sf::st_make_valid(geom))
  }

  crs_sf <- if (!is.null(crs)) sf::st_crs(crs) else sf::st_crs(geom)
  g_in <- if (is.na(sf::st_crs(geom)) && !is.na(crs_sf)) sf::st_set_crs(geom, crs_sf) else geom
  ll <- if (!is.null(is_lonlat)) isTRUE(is_lonlat) else isTRUE(sf::st_is_longlat(crs_sf))

  if (ll) {
    if (is.na(crs_sf)) {
      stop("Geographic CRS must be defined for metric buffering.", call. = FALSE)
    }
    bb <- sf::st_bbox(g_in)
    lon0 <- 0.5 * (as.numeric(bb["xmin"]) + as.numeric(bb["xmax"]))
    lat0 <- 0.5 * (as.numeric(bb["ymin"]) + as.numeric(bb["ymax"]))
    aeqd <- sprintf("+proj=aeqd +lat_0=%.8f +lon_0=%.8f +datum=WGS84 +units=m +no_defs", lat0, lon0)
    g_proj <- sf::st_transform(g_in, aeqd)
    g_buf <- sf::st_buffer(g_proj, dist = dist_m)
    return(sf::st_make_valid(sf::st_transform(g_buf, crs_sf)))
  }

  lu_m <- if (!is.null(linear_unit_m) && is.finite(linear_unit_m) && linear_unit_m > 0) {
    as.numeric(linear_unit_m)
  } else if (!is.na(crs_sf) && !is.null(crs_sf$wkt) && nzchar(trimws(crs_sf$wkt))) {
    .fesm_projected_linear_unit_m(
      terra::rast(crs = crs_sf$wkt),
      context = "Projected buffer geometry"
    )
  } else {
    stop(
      "Projected geometry has empty CRS; cannot resolve metric linear units for buffering.",
      call. = FALSE
    )
  }
  dist_native <- dist_m / lu_m
  sf::st_make_valid(suppressWarnings(sf::st_buffer(g_in, dist = dist_native)))
}

# Internal helper: terra::extract without ever dropping a genuine raster layer named "ID"
.fesm_extract_env <- function(r, idx_or_xy, ...) {
  vals <- terra::extract(r, idx_or_xy, ...)
  if (
    is.data.frame(vals) && ncol(vals) == terra::nlyr(r) + 1L && identical(names(vals)[1L], "ID")
  ) {
    vals <- vals[, -1L, drop = FALSE]
    if (length(names(r)) == ncol(vals)) names(vals) <- names(r)
  }
  vals
}

# Internal helper: extract 2-column numeric coordinate matrix (x, y) from esm_occurrences, sf, data.frame, or matrix
.fesm_extract_xy <- function(
  coords,
  target_crs = NULL,
  allow_multi_species = FALSE,
  filter_finite = TRUE
) {
  if (inherits(coords, "esm_occurrences")) {
    sp_u <- unique(coords$data$species)
    if (!isTRUE(allow_multi_species) && length(sp_u) != 1L) {
      stop("Pass single-species coordinates (`esm_occurrences` with 1 species).", call. = FALSE)
    }
    xy <- cbind(as.numeric(coords$data$x), as.numeric(coords$data$y))
  } else if (inherits(coords, "sf") || inherits(coords, "sfc")) {
    if (
      !is.null(target_crs) &&
        !is.na(target_crs) &&
        nzchar(trimws(target_crs)) &&
        !is.na(sf::st_crs(coords))
    ) {
      coords <- sf::st_transform(coords, sf::st_crs(target_crs))
    }
    xy <- sf::st_coordinates(coords)[, 1:2, drop = FALSE]
  } else if (is.data.frame(coords)) {
    cn <- names(coords)
    cn_low <- tolower(cn)
    pairs <- list(
      c("x", "y"),
      c("lon", "lat"),
      c("long", "lat"),
      c("longitude", "latitude"),
      c("decimallongitude", "decimallatitude")
    )
    cx <- NULL
    cy <- NULL
    for (pr in pairs) {
      ix <- match(pr[1L], cn_low)
      iy <- match(pr[2L], cn_low)
      if (!is.na(ix) && !is.na(iy)) {
        cx <- cn[ix]
        cy <- cn[iy]
        break
      }
    }
    if (is.null(cx) || is.null(cy)) {
      num_cols <- cn[vapply(coords, is.numeric, logical(1))]
      if (length(num_cols) < 2L) {
        stop(
          "Could not identify coordinate columns (`x`/`y` or `lon`/`lat`) in `coords`.",
          call. = FALSE
        )
      }
      cx <- num_cols[1L]
      cy <- num_cols[2L]
    }
    xy <- cbind(as.numeric(coords[[cx]]), as.numeric(coords[[cy]]))
  } else if (is.matrix(coords) && ncol(coords) >= 2L) {
    xy <- cbind(as.numeric(coords[, 1L]), as.numeric(coords[, 2L]))
  } else {
    stop(
      "Coordinates must be an `esm_occurrences`, `sf`, `data.frame`, or 2-column numeric matrix.",
      call. = FALSE
    )
  }
  colnames(xy) <- c("x", "y")
  if (isTRUE(filter_finite)) {
    ok <- is.finite(xy[, 1L]) & is.finite(xy[, 2L])
    xy <- xy[ok, , drop = FALSE]
  }
  xy
}

# Internal helper (C3): injective filename-safe artifact ID sanitizer (errors cleanly on collisions)
.fesm_safe_artifact_ids <- function(ids, label = "identifier") {
  raw <- as.character(ids)
  if (length(raw) == 0L) {
    return(character(0))
  }
  if (anyNA(raw) || any(!nzchar(trimws(raw)))) {
    stop(sprintf("`%s` values must be non-empty, non-NA strings.", label), call. = FALSE)
  }
  u_raw <- unique(raw)
  san <- gsub("[^A-Za-z0-9._-]+", "_", u_raw)
  bad <- !nzchar(san) | grepl("^[._-]+$", san) | grepl("\\.\\.", san)
  if (any(bad)) {
    stop(
      sprintf(
        "Unsafe %s value(s) after filename sanitization: %s",
        label,
        paste(sprintf("'%s'", u_raw[bad]), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  dup <- duplicated(san) | duplicated(san, fromLast = TRUE)
  if (any(dup)) {
    coll_groups <- split(u_raw[dup], san[dup])
    msg_parts <- vapply(
      names(coll_groups),
      function(k) {
        sprintf("%s -> '%s'", paste(sprintf("'%s'", coll_groups[[k]]), collapse = " & "), k)
      },
      character(1)
    )
    stop(
      sprintf(
        "Artifact filename collision among distinct %s values after sanitization: %s. Rename identifiers so sanitized names are unique.",
        label,
        paste(msg_parts, collapse = "; ")
      ),
      call. = FALSE
    )
  }
  map <- stats::setNames(san, u_raw)
  unname(map[raw])
}

# Internal helper: compute per-cell (geographic) or linearUnits-scaled constant (projected) cell areas in km^2
.fesm_raster_cell_areas_km2 <- function(r, valid_cells = NULL, context = "SpatRaster") {
  n_out <- if (is.null(valid_cells)) terra::ncell(r) else length(valid_cells)
  if (isTRUE(terra::is.lonlat(r))) {
    cs <- terra::values(terra::cellSize(r[[1L]], unit = "km"), mat = FALSE)
    av <- if (is.null(valid_cells)) as.numeric(cs) else as.numeric(cs[valid_cells])
    return(list(
      vec = av,
      mean_km2 = if (length(av) > 0L) mean(av, na.rm = TRUE) else NA_real_,
      area_mode = "geographic_per_cell"
    ))
  }
  lu <- .fesm_projected_linear_unit_m(r, context = context)
  res_v <- terra::res(r)
  a_one <- (as.numeric(res_v[1L]) * lu) * (as.numeric(res_v[2L]) * lu) / 1e6
  list(
    vec = rep(a_one, n_out),
    mean_km2 = a_one,
    area_mode = "projected_constant"
  )
}

# Internal helper: zero-dependency deterministic MD5 digest for checkpoint fingerprinting
# Uses in-memory tools::md5sum(bytes = ...) on R >= 4.5 (zero temp-file I/O, exact 0-char drift)
# Evaluated at runtime (not build time) so binaries built on R 4.5+ remain portable to R 4.4.
.fesm_runtime_state <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  .fesm_runtime_state$md5_has_bytes <- "bytes" %in% names(formals(tools::md5sum))
  invisible()
}

.fesm_md5_has_bytes <- function() {
  val <- .fesm_runtime_state$md5_has_bytes
  if (is.null(val)) {
    val <- "bytes" %in% names(formals(tools::md5sum))
    .fesm_runtime_state$md5_has_bytes <- val
  }
  isTRUE(val)
}

.fesm_digest_hex <- function(obj) {
  raw_b <- serialize(obj, connection = NULL, version = 3L)
  if (.fesm_md5_has_bytes()) {
    return(unname(as.character(tools::md5sum(bytes = raw_b))))
  }
  tf <- tempfile(pattern = "fesm_dig_", fileext = ".bin")
  on.exit(unlink(tf), add = TRUE)
  writeBin(raw_b, tf)
  unname(as.character(tools::md5sum(tf)))
}
