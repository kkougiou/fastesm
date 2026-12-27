#' Build Adaptive Spatial, Environmental, or Stratified Cross-Validation Folds
#'
#' Constructs cross-validation calibration/validation matrices (`calib_list` and
#' 3-state `state_list`) for each pseudo-absence replicate of an
#' `"esm_dataset"`. Supports spatial blocking,
#' environmental blocking, stratified k-fold, repeated random splits, and
#' stratified leave-one-out (`"loo"`, holding out 1 presence plus a disjoint
#' `1/n_pres` partition of pseudo-absences per split), with optional automatic
#' small-sample branching (`small_n_threshold`).
#'
#' @param dataset An `"esm_dataset"` returned by [esm_sample_pseudoabs()], or a
#'   list with components `y`, `coords`, `env_data`, and optional `pa_table`.
#' @param method Primary CV method: `"spatial_block"` (default),
#'   `"spatial_block_opt"` (a fastesm grid-search heuristic following
#'   `flexsdm::part_sblock()`, ranking fold-centroid environmental distances,
#'   fold balance, and available centroid Moran statistics), `"spatial_band"`
#'   (latitudinal or longitudinal spatial bands following `flexsdm::part_sband`),
#'   `"knndm"` (C++17 Linnenbrink et al. 2024 k-fold Nearest-Neighbour Distance
#'   Matching), `"spatial_autocor"` (auto-tuned block size from empirical spatial
#'   autocorrelation range), `"env_block"`, `"gradient_strat"` (1D quantile-band
#'   stratification along `strat_var`, following `biomod2::bm_CrossValidation`
#'   `"strat"`), `"stratified_kfold"`, `"repeated_split"`, or `"loo"`.
#' @param k Integer number of folds/blocks for `"spatial_block"`,
#'   `"spatial_block_opt"`, `"spatial_band"`, `"knndm"`, `"spatial_autocor"`,
#'   `"env_block"`, and `"stratified_kfold"` (default `5L`).
#' @param num_grids Integer number of candidate grid resolutions evaluated by
#'   `method = "spatial_block_opt"` (default `15L`).
#' @param min_res_mult,max_res_mult Minimum and maximum block-count multipliers
#'   controlling the candidate spatial grid resolution range in
#'   `method = "spatial_block_opt"` (defaults `2` and `20`).
#' @param band_axis Orientation axis for `method = "spatial_band"`: `"lon"`
#'   (default, x-coordinate bands) or `"lat"` (y-coordinate bands).
#' @param n_splits Integer number of repeated random splits for
#'   `"repeated_split"` (default `10L`).
#' @param train_prop Training proportion in `(0, 1)` for `"repeated_split"`
#'   (default `0.7`).
#' @param pred_coords Optional 2-column matrix/data.frame of sampled prediction
#'   domain coordinates used by `method = "knndm"` to match CV nearest-neighbour
#'   distances to transfer-domain distances. Defaults to all replicate
#'   background + presence coordinates.
#' @param maxp Maximum allowed fraction of training points in any single fold
#'   for `method = "knndm"` (default `0.5`).
#' @param is_lonlat Optional logical indicating geographic coordinates. When
#'   `NULL` (default), inferred from `dataset$provenance$is_lonlat` / CRS
#'   metadata first, falling back to coordinate bounds only for raw datasets
#'   without CRS recorded metadata.
#' @param small_n_threshold Optional integer presence-count threshold (e.g.,
#'   `20L`). Taxa with `n_pres < small_n_threshold` automatically switch to
#'   `small_n_method`, with the exact branch logged in `$provenance`.
#' @param small_n_method Fallback CV method when `n_pres < small_n_threshold`:
#'   `"repeated_split"` (default), `"loo"`, or `"stratified_kfold"`.
#' @param small_n_splits Number of splits when `small_n_method = "repeated_split"`
#'   (default `10L`).
#' @param env_vars Optional character vector of continuous predictors used for
#'   `"env_block"` or `"spatial_autocor"` range estimation (defaults to all
#'   numeric columns of `env_data`).
#' @param buffer_m Optional non-negative spatial exclusion buffer radius in
#'   metres around held-out test points for buffered spatial cross-validation
#'   (default `0`, i.e., zero excluded points). When `buffer_m > 0`, training
#'   points strictly within `buffer_m` of any held-out test point in split `s`
#'   are coded `-1L` (`excluded`) in `$state_list` and `FALSE` in `$calib_list`
#'   (excluding them from both model fitting and held-out scoring).
#' @param n_threads Integer OpenMP threads for C++17 `knndm` scoring (default `1L`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param strat_var Optional single numeric column name in `env_data` (or `"x"` /
#'   `"y"` coordinate axis) used when `method = "gradient_strat"`. Defaults to
#'   the first numeric column of `env_data` if `NULL`. Ties are broken
#'   deterministically by observation order after sorting so integer elevations
#'   and regular grids still yield balanced quantile bands; grouped duplicate
#'   presences in the same coordinate cell stay together. Compatible with
#'   geographic `buffer_m > 0` exclusion zones.
#' @param env_block_scope Clustering scope when `method = "env_block"`:
#'   `"presences"` (default; exact `v1.0.x` behaviour clustering unique
#'   presence cells in scaled environmental space and assigning PAs to nearest
#'   presence centroid) or `"all"` (joint k-means clustering across both
#'   presences and PAs, following `flexsdm 1.4.0` `part_senv`, with empty-fold
#'   and small-`k` guards).
#'
#' @return An object of class `"esm_folds"` containing:
#'   - `$calib_list`: list of logical calibration matrices
#'     (`n_rep_obs x n_splits`, `TRUE` = train, `FALSE` = non-train, each
#'     carrying `attr(., "row_idx")`) retained for backwards compatibility,
#'   - `$state_list`: list of integer 3-state membership matrices
#'     (`n_rep_obs x n_splits`, `1L` = train, `0L` = test, `-1L` = excluded,
#'     carrying `attr(., "row_idx")` and `attr(., "state_codes")`),
#'   - `$method_requested`, `$method_used`, `$branched_small_n`, `$n_splits`,
#'     `$n_replicates`, and `$provenance`.
#' @references
#' Roberts, D. R., Bahn, V., Ciuti, S., Boyce, M. S., Elith, J.,
#' Guillera-Arroita, G., Hauenstein, S., Lahoz-Monfort, J. J., Schröder, B.,
#' Thuiller, W., Warton, D. I., Wintle, B. A., Hartig, F. & Dormann, C. F.
#' (2017). Cross-validation strategies for data with temporal, spatial,
#' hierarchical, or phylogenetic structure. *Ecography*, 40(8), 913-929.
#' <https://doi.org/10.1111/ecog.02881>.
#'
#' Valavi, R., Elith, J., Lahoz-Monfort, J. J. & Guillera-Arroita, G. (2019).
#' blockCV: An R package for generating spatially or environmentally separated
#' folds for k-fold cross-validation of species distribution models. *Methods
#' in Ecology and Evolution*, 10(2), 225-232.
#' <https://doi.org/10.1111/2041-210X.13107>. (R package `blockCV`.)
#'
#' Linnenbrink, J., Milà, C., Ludwig, M. & Meyer, H. (2024). kNNDM CV: k-fold
#' nearest-neighbour distance matching cross-validation for map accuracy
#' estimation. *Geoscientific Model Development*, 17(15), 5897-5912.
#' <https://doi.org/10.5194/gmd-17-5897-2024>. (R package `CAST`.)
#'
#' Velazco, S. J. E., Rose, M. B., de Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: An R package for supporting a comprehensive and flexible
#' species distribution modelling workflow. *Methods in Ecology and Evolution*,
#' 13(8), 1661-1669. <https://doi.org/10.1111/2041-210X.13874>.
#'
#' Linnenbrink, J., Nowosad, J. & Meyer, H. (2026). Moving beyond spatial
#' and random cross-validation in environmental modelling: a call for
#' prediction-domain adaptive evaluation. *Ecography*, e08938.
#' <https://doi.org/10.1002/ecog.08938>.
#' @export
esm_make_folds <- function(
  dataset,
  method = c(
    "spatial_block",
    "spatial_block_opt",
    "spatial_band",
    "knndm",
    "spatial_autocor",
    "env_block",
    "gradient_strat",
    "stratified_kfold",
    "repeated_split",
    "loo"
  ),
  k = 5L,
  num_grids = 15L,
  min_res_mult = 2,
  max_res_mult = 20,
  band_axis = c("lon", "lat"),
  n_splits = 10L,
  train_prop = 0.7,
  pred_coords = NULL,
  maxp = 0.5,
  is_lonlat = NULL,
  small_n_threshold = NULL,
  small_n_method = c("repeated_split", "loo", "stratified_kfold"),
  small_n_splits = 10L,
  env_vars = NULL,
  buffer_m = 0,
  n_threads = 1L,
  seed = 1L,
  strat_var = NULL,
  env_block_scope = c("presences", "all")
) {
  method <- match.arg(method)
  band_axis <- match.arg(band_axis)
  small_n_method <- match.arg(small_n_method)
  env_block_scope <- match.arg(env_block_scope)
  buffer_m <- as.numeric(buffer_m)
  if (length(buffer_m) != 1L || !is.finite(buffer_m) || buffer_m < 0) {
    stop("`buffer_m` must be a single finite non-negative number.", call. = FALSE)
  }

  y <- as.integer(dataset$y)
  coords <- dataset$coords
  env_data <- dataset$env_data
  pa_table <- dataset$pa_table
  if (is.null(pa_table)) {
    pa_table <- matrix(TRUE, nrow = length(y), ncol = 1L, dimnames = list(NULL, "PA1"))
  }

  n_pres <- sum(y == 1L)
  if (n_pres < 2L) {
    stop("At least 2 presences are required to construct cross-validation folds.", call. = FALSE)
  }

  branched <- FALSE
  method_used <- method
  splits_eff <- if (method == "repeated_split") as.integer(n_splits) else as.integer(k)

  if (!is.null(small_n_threshold) && n_pres < as.integer(small_n_threshold)) {
    branched <- TRUE
    method_used <- small_n_method
    if (method_used == "repeated_split") splits_eff <- as.integer(small_n_splits)
  }

  n_rep <- ncol(pa_table)
  rep_names <- colnames(pa_table)
  if (is.null(rep_names)) {
    rep_names <- paste0("PA", seq_len(n_rep))
  }

  # Resolve CRS lon/lat status and projected linear unit once from dataset provenance (C1)
  prov_ds <- dataset$provenance
  prov_up <- if (is.list(prov_ds)) prov_ds$upstream else NULL
  crs_ds <- NULL
  if (
    is.list(prov_ds) &&
      is.character(prov_ds$crs) &&
      length(prov_ds$crs) == 1L &&
      nzchar(trimws(prov_ds$crs))
  ) {
    crs_ds <- prov_ds$crs
  } else if (
    is.list(prov_up) &&
      is.character(prov_up$crs) &&
      length(prov_up$crs) == 1L &&
      nzchar(trimws(prov_up$crs))
  ) {
    crs_ds <- prov_up$crs
  } else if (!is.null(dataset$accessible_area)) {
    aa_crs <- if (inherits(dataset$accessible_area, "SpatVector")) {
      terra::crs(dataset$accessible_area)
    } else if (
      inherits(dataset$accessible_area, "sf") || inherits(dataset$accessible_area, "sfc")
    ) {
      sc_aa <- sf::st_crs(dataset$accessible_area)
      if (!is.na(sc_aa)) sc_aa$wkt else ""
    } else {
      ""
    }
    if (!is.na(aa_crs) && nzchar(trimws(aa_crs))) crs_ds <- aa_crs
  }

  ll_resolved <- if (!is.null(is_lonlat)) {
    isTRUE(is_lonlat)
  } else if (
    is.list(prov_ds) &&
      is.logical(prov_ds$is_lonlat) &&
      length(prov_ds$is_lonlat) == 1L &&
      !is.na(prov_ds$is_lonlat)
  ) {
    isTRUE(prov_ds$is_lonlat)
  } else if (
    is.list(prov_up) &&
      is.logical(prov_up$is_lonlat) &&
      length(prov_up$is_lonlat) == 1L &&
      !is.na(prov_up$is_lonlat)
  ) {
    isTRUE(prov_up$is_lonlat)
  } else if (!is.null(crs_ds)) {
    isTRUE(sf::st_is_longlat(sf::st_crs(crs_ds)))
  } else {
    all(abs(coords$x) <= 180, na.rm = TRUE) && all(abs(coords$y) <= 90, na.rm = TRUE)
  }

  lu_resolved <- if (ll_resolved) {
    NA_real_
  } else if (
    is.list(prov_ds) &&
      is.numeric(prov_ds$linear_unit_m) &&
      length(prov_ds$linear_unit_m) == 1L &&
      is.finite(prov_ds$linear_unit_m) &&
      prov_ds$linear_unit_m > 0
  ) {
    as.numeric(prov_ds$linear_unit_m)
  } else if (
    is.list(prov_up) &&
      is.numeric(prov_up$linear_unit_m) &&
      length(prov_up$linear_unit_m) == 1L &&
      is.finite(prov_up$linear_unit_m) &&
      prov_up$linear_unit_m > 0
  ) {
    as.numeric(prov_up$linear_unit_m)
  } else if (!is.null(crs_ds)) {
    .fesm_projected_linear_unit_m(terra::rast(crs = crs_ds), context = "Dataset CRS")
  } else {
    1.0
  }

  haversine_dist_obj <- function(xy_deg) {
    lon_r <- xy_deg[, 1L] * pi / 180.0
    lat_r <- xy_deg[, 2L] * pi / 180.0
    cos_lat <- cos(lat_r)
    dlon <- outer(lon_r, lon_r, "-")
    dlat <- outer(lat_r, lat_r, "-")
    a <- sin(0.5 * dlat)^2 + outer(cos_lat, cos_lat, "*") * (sin(0.5 * dlon)^2)
    a[a < 0.0] <- 0.0
    a[a > 1.0] <- 1.0
    dm <- 2.0 * 6371008.8 * asin(sqrt(a))
    diag(dm) <- 0.0
    stats::as.dist(dm)
  }

  fallback_notes <- character(0)
  rep_methods_used <- character(n_rep)
  pred_coords_source <- NA_character_
  block_grid_list <- vector("list", n_rep)
  names(block_grid_list) <- rep_names

  build_one_rep <- function(rep_idx, rep_seed) {
    .fesm_with_seed(rep_seed, {
      rows <- which(pa_table[, rep_idx])
      yr <- y[rows]
      p_pos <- which(yr == 1L)
      a_pos <- which(yr == 0L)
      np <- length(p_pos)
      na <- length(a_pos)
      if (np < 2L || na < 2L) {
        stop(
          sprintf(
            "Replicate %d has insufficient presences (%d) or PAs (%d) for CV.",
            rep_idx,
            np,
            na
          ),
          call. = FALSE
        )
      }

      # Group same-cell duplicate presences so identical raster cells NEVER split across train/test!
      if ("cell" %in% names(coords) && all(is.finite(coords$cell[rows[p_pos]]))) {
        p_keys <- as.character(coords$cell[rows[p_pos]])
      } else {
        p_keys <- paste0(round(coords$x[rows[p_pos]], 10), "_", round(coords$y[rows[p_pos]], 10))
      }
      u_pg <- unique(p_keys)
      n_pg <- length(u_pg)
      if (n_pg >= 2L) {
        p_grp_id <- match(p_keys, u_pg)
        p_rep_pos <- p_pos[match(u_pg, p_keys)]
      } else {
        # Degenerate all-identical coordinates: warn and treat rows individually so synthetic tests still run
        warning(
          "All presences fall in a single cell/coordinate; spatial grouping is degenerate.",
          call. = FALSE
        )
        n_pg <- np
        p_grp_id <- seq_len(np)
        p_rep_pos <- p_pos
      }

      realized_method <- method_used
      add_fb <- function(msg) {
        fallback_notes <<- unique(c(fallback_notes, msg))
      }

      make_strat_kfold <- function(k_target) {
        k_eff <- min(as.integer(k_target), n_pg, na)
        k_eff <- max(2L, k_eff)
        pg_f <- sample(rep(seq_len(k_eff), length.out = n_pg))
        af <- sample(rep(seq_len(k_eff), length.out = na))
        fold_id <- integer(length(yr))
        fold_id[p_pos] <- pg_f[p_grp_id]
        fold_id[a_pos] <- af
        mat <- matrix(
          TRUE,
          nrow = length(yr),
          ncol = k_eff,
          dimnames = list(NULL, paste0("RUN", seq_len(k_eff)))
        )
        for (f in seq_len(k_eff)) {
          mat[fold_id == f, f] <- FALSE
        }
        mat
      }

      make_block_cv <- function(feat_mat, k_target) {
        sds <- apply(feat_mat, 2L, stats::sd, na.rm = TRUE)
        keep_c <- is.finite(sds) & sds > 0
        if (!any(keep_c)) {
          return(NULL)
        }
        Z <- scale(feat_mat[, keep_c, drop = FALSE])
        Z_pg <- Z[p_rep_pos, , drop = FALSE]
        n_uniq <- nrow(unique(Z_pg))
        k_eff <- min(as.integer(k_target), n_uniq, n_pg)
        if (k_eff < 2L) {
          return(NULL)
        }

        km <- tryCatch(
          stats::kmeans(Z_pg, centers = k_eff, nstart = 25L, iter.max = 50L),
          error = function(e) NULL
        )
        if (is.null(km)) {
          return(NULL)
        }
        pg_cl <- km$cluster
        p_cl <- pg_cl[p_grp_id]
        cents <- km$centers

        Z_a <- Z[a_pos, , drop = FALSE]
        a_cl <- integer(na)
        for (i in seq_len(na)) {
          d2 <- rowSums((cents - rep(Z_a[i, ], each = k_eff))^2)
          a_cl[i] <- which.min(d2)
        }

        valid_folds <- vapply(
          seq_len(k_eff),
          function(f) {
            sum(p_cl != f) >= 1L && sum(a_cl != f) >= 1L && sum(p_cl == f) >= 1L
          },
          logical(1)
        )
        if (!all(valid_folds)) {
          return(NULL)
        }

        fold_id <- integer(length(yr))
        fold_id[p_pos] <- p_cl
        fold_id[a_pos] <- a_cl
        mat <- matrix(
          TRUE,
          nrow = length(yr),
          ncol = k_eff,
          dimnames = list(NULL, paste0("RUN", seq_len(k_eff)))
        )
        for (f in seq_len(k_eff)) {
          mat[fold_id == f, f] <- FALSE
        }
        mat
      }

      mat <- NULL
      if (method_used == "spatial_block") {
        xy_m <- as.matrix(coords[rows, c("x", "y"), drop = FALSE])
        mat <- make_block_cv(xy_m, splits_eff)
        if (is.null(mat)) {
          add_fb(
            "spatial_block fell back to stratified_kfold (insufficient distinct spatial clusters)"
          )
          realized_method <- "stratified_kfold"
          mat <- make_strat_kfold(splits_eff)
        }
      } else if (method_used == "spatial_block_opt") {
        # Multi-objective optimal spatial block grid search (flexsdm::part_sblock parity)
        xy_m <- as.matrix(coords[rows, c("x", "y"), drop = FALSE])
        k_eff <- min(as.integer(splits_eff), n_pg, na)
        ev_names <- if (!is.null(env_vars)) {
          intersect(as.character(env_vars), names(env_data))
        } else {
          names(env_data)[vapply(env_data, is.numeric, logical(1))]
        }
        env_m <- if (length(ev_names) > 0L) {
          scale(as.matrix(env_data[rows, ev_names, drop = FALSE]))
        } else {
          NULL
        }
        if (!is.null(env_m)) {
          env_m[!is.finite(env_m)] <- 0.0
        }

        rx <- range(xy_m[, 1L], na.rm = TRUE)
        ry <- range(xy_m[, 2L], na.rm = TRUE)
        span <- max(rx[2L] - rx[1L], ry[2L] - ry[1L])
        if (k_eff >= 2L && is.finite(span) && span > 0) {
          n_g <- max(3L, as.integer(num_grids))
          n_cells_axis <- unique(round(seq(
            max(2, as.numeric(min_res_mult)),
            max(4, as.numeric(max_res_mult)),
            length.out = n_g
          )))
          cand_rows <- list()
          best_fid <- NULL
          best_score <- Inf
          best_res <- NA_real_

          for (ng in n_cells_axis) {
            cell_sz <- span / ng
            bx <- as.integer(floor((xy_m[, 1L] - rx[1L]) / cell_sz))
            by <- as.integer(floor((xy_m[, 2L] - ry[1L]) / cell_sz))
            fid <- ((bx + by) %% k_eff) + 1L
            # Keep same-cell duplicate presences strictly in the same fold
            fid[p_pos] <- fid[p_rep_pos][p_grp_id]
            p_cnt <- tabulate(fid[p_pos], nbins = k_eff)
            a_cnt <- tabulate(fid[a_pos], nbins = k_eff)
            if (any(p_cnt < 1L) || any(a_cnt < 1L)) {
              next
            }

            # 1. Presence + absence balance SD (lower = better)
            bal_sd <- stats::sd(p_cnt / max(1, sum(p_cnt))) + stats::sd(a_cnt / max(1, sum(a_cnt)))
            # 2. Environmental similarity across folds (lower inter-fold centroid distance = better)
            env_dist <- 0.0
            moran_v <- NA_real_
            if (!is.null(env_m) && ncol(env_m) > 0L) {
              cents <- do.call(
                rbind,
                lapply(seq_len(k_eff), function(f) colMeans(env_m[fid == f, , drop = FALSE]))
              )
              env_dist <- mean(as.numeric(stats::dist(cents)))
              # 3. Mean |Moran's I| of block-level environmental signal across fold centroids
              xy_c <- do.call(
                rbind,
                lapply(seq_len(k_eff), function(f) colMeans(xy_m[fid == f, , drop = FALSE]))
              )
              mi_vals <- vapply(
                seq_len(ncol(cents)),
                function(j) abs(.fesm_moran_i(cents[, j], xy_c)),
                numeric(1)
              )
              moran_v <- if (any(is.finite(mi_vals))) mean(mi_vals, na.rm = TRUE) else NA_real_
            }
            cand_rows[[length(cand_rows) + 1L]] <- list(
              n_blocks_axis = ng,
              block_size = cell_sz,
              moran = moran_v,
              env_dist = env_dist,
              balance_sd = bal_sd,
              fid = fid
            )
          }

          if (length(cand_rows) > 0L) {
            cdf <- data.frame(
              n_blocks_axis = vapply(cand_rows, `[[`, numeric(1), "n_blocks_axis"),
              block_size = vapply(cand_rows, `[[`, numeric(1), "block_size"),
              moran = vapply(cand_rows, `[[`, numeric(1), "moran"),
              env_dist = vapply(cand_rows, `[[`, numeric(1), "env_dist"),
              balance_sd = vapply(cand_rows, `[[`, numeric(1), "balance_sd")
            )
            use_moran <- all(is.finite(cdf$moran))
            rk <- rank(cdf$env_dist, ties.method = "average") +
              rank(cdf$balance_sd, ties.method = "average")
            if (use_moran) {
              rk <- rk + rank(cdf$moran, ties.method = "average")
            }
            cdf$composite_rank <- rk
            win <- which.min(rk)
            best_fid <- cand_rows[[win]]$fid
            best_score <- rk[win]
            best_res <- cdf$block_size[win]
            block_grid_list[[rep_idx]] <<- list(
              moran_used = use_moran,
              moran_status = if (use_moran) "available" else "unavailable_omitted_from_ranking",
              best_block_size = best_res,
              best_n_blocks_axis = cdf$n_blocks_axis[win],
              best_rank = best_score,
              candidates = cdf
            )
            mat <- matrix(
              TRUE,
              nrow = length(yr),
              ncol = k_eff,
              dimnames = list(NULL, paste0("SBLK", seq_len(k_eff)))
            )
            for (f in seq_len(k_eff)) {
              mat[best_fid == f, f] <- FALSE
            }
          }
        }
        if (is.null(mat)) {
          add_fb("spatial_block_opt fell back to spatial_block (no balanced candidate grid found)")
          realized_method <- "spatial_block"
          mat <- make_block_cv(xy_m, splits_eff)
          if (is.null(mat)) {
            realized_method <- "stratified_kfold"
            mat <- make_strat_kfold(splits_eff)
          }
        }
      } else if (method_used == "spatial_band") {
        axis_v <- as.numeric(coords[rows, if (band_axis == "lon") "x" else "y"])
        k_eff <- min(as.integer(splits_eff), n_pg, na)
        if (k_eff >= 2L && length(unique(axis_v[p_rep_pos])) >= k_eff) {
          qs <- stats::quantile(
            axis_v[p_rep_pos],
            probs = seq(0, 1, length.out = k_eff + 1L),
            na.rm = TRUE,
            names = FALSE
          )
          qs[1L] <- -Inf
          qs[length(qs)] <- Inf
          if (length(unique(qs)) == k_eff + 1L) {
            fid <- as.integer(cut(axis_v, breaks = qs, labels = FALSE, include.lowest = TRUE))
            # Enforce exact same-cell grouping on presences
            fid[p_pos] <- fid[p_rep_pos][p_grp_id]
            ok_b <- all(vapply(
              seq_len(k_eff),
              function(f) {
                sum(yr[fid != f] == 1L) >= 1L &&
                  sum(yr[fid != f] == 0L) >= 1L &&
                  sum(yr[fid == f] == 1L) >= 1L
              },
              logical(1)
            ))
            if (ok_b) {
              mat <- matrix(
                TRUE,
                nrow = length(yr),
                ncol = k_eff,
                dimnames = list(NULL, paste0("BAND", seq_len(k_eff)))
              )
              for (f in seq_len(k_eff)) {
                mat[fid == f, f] <- FALSE
              }
            }
          }
        }
        if (is.null(mat)) {
          add_fb("spatial_band fell back to stratified_kfold (degenerate band quantiles)")
          realized_method <- "stratified_kfold"
          mat <- make_strat_kfold(splits_eff)
        }
      } else if (method_used == "knndm") {
        xy_m <- as.matrix(coords[rows, c("x", "y"), drop = FALSE])
        ll_flag <- ll_resolved
        if (!is.null(pred_coords)) {
          pr_xy <- as.matrix(pred_coords[, 1:2, drop = FALSE])
          pred_coords_source <<- "user"
        } else if (!is.null(dataset$accessible_area)) {
          aa <- if (inherits(dataset$accessible_area, "SpatVector")) {
            sf::st_as_sf(dataset$accessible_area)
          } else {
            dataset$accessible_area
          }
          pts_g <- tryCatch(
            suppressWarnings(sf::st_sample(aa, size = 400L, type = "regular")),
            error = function(e) NULL
          )
          if (!is.null(pts_g) && length(pts_g) >= 20L) {
            pr_xy <- sf::st_coordinates(pts_g)[, 1:2, drop = FALSE]
            pred_coords_source <<- "accessible_area_grid"
          } else {
            # Fallback to unique valid land cells from replicate coordinates (never ocean bbox grid)
            pr_xy <- unique(xy_m)
            pred_coords_source <<- "replicate_land_coords"
          }
        } else {
          # Default to deduplicated replicate background + presence land coordinates
          # matching @param pred_coords without introducing ocean/no-data bounding-box cells.
          pr_xy <- unique(xy_m)
          pred_coords_source <<- "replicate_land_coords"
        }

        # Cluster unique spatial units (unique presence cells + PAs) so duplicate presence cells never split!
        u_rows_loc <- c(p_rep_pos, a_pos)
        xy_u <- xy_m[u_rows_loc, , drop = FALSE]
        k_eff <- min(as.integer(splits_eff), n_pg, na)
        if (k_eff >= 2L && nrow(xy_u) >= 2L * k_eff) {
          d_mat <- if (ll_flag) haversine_dist_obj(xy_u) else stats::dist(xy_u * lu_resolved)
          hc <- stats::hclust(d_mat, method = "complete")
          hs <- unique(stats::quantile(
            hc$height,
            probs = seq(0.05, 0.98, length.out = 40L),
            names = FALSE
          ))
          cand_list <- list()
          for (h_val in hs) {
            cl_raw <- stats::cutree(hc, h = h_val)
            u_cl <- unique(cl_raw)
            if (length(u_cl) < k_eff) {
              next
            }
            cl_sz <- sort(table(cl_raw), decreasing = TRUE)
            f_sz <- integer(k_eff)
            cl_to_f <- integer(length(cl_sz))
            names(cl_to_f) <- names(cl_sz)
            for (cn in names(cl_sz)) {
              tgt <- which.min(f_sz)
              cl_to_f[cn] <- tgt
              f_sz[tgt] <- f_sz[tgt] + as.integer(cl_sz[[cn]])
            }
            f_u <- unname(cl_to_f[as.character(cl_raw)])
            f_vec <- integer(length(yr))
            f_vec[p_pos] <- f_u[seq_len(n_pg)][p_grp_id]
            f_vec[a_pos] <- f_u[(n_pg + 1L):length(u_rows_loc)]
            if (max(tabulate(f_vec, k_eff)) / length(f_vec) > maxp) {
              next
            }
            ok_bal <- all(vapply(
              seq_len(k_eff),
              function(f) {
                sum(yr[f_vec != f] == 1L) >= 1L &&
                  sum(yr[f_vec != f] == 0L) >= 1L &&
                  sum(yr[f_vec == f] == 1L) >= 1L
              },
              logical(1)
            ))
            if (ok_bal) cand_list[[length(cand_list) + 1L]] <- f_vec
          }
          if (length(cand_list) > 0L) {
            cand_mat <- do.call(cbind, cand_list)
            sc_m <- if (ll_flag) 1.0 else lu_resolved
            sc_res <- knndm_score_candidates_cpp(
              tr_x = xy_m[, 1L] * sc_m,
              tr_y = xy_m[, 2L] * sc_m,
              pred_x = pr_xy[, 1L] * sc_m,
              pred_y = pr_xy[, 2L] * sc_m,
              cand_folds = cand_mat,
              is_lonlat = ll_flag,
              n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads)))
            )
            best_c <- which.min(sc_res$w1)
            if (length(best_c) == 1L && is.finite(sc_res$w1[best_c])) {
              f_best <- cand_mat[, best_c]
              mat <- matrix(
                TRUE,
                nrow = length(yr),
                ncol = k_eff,
                dimnames = list(NULL, paste0("KNNDM", seq_len(k_eff)))
              )
              for (f in seq_len(k_eff)) {
                mat[f_best == f, f] <- FALSE
              }
            }
          }
        }
        if (is.null(mat)) {
          add_fb("knndm fell back to spatial_block (no valid balanced cluster cut)")
          realized_method <- "spatial_block"
          mat <- make_block_cv(xy_m, splits_eff)
          if (is.null(mat)) {
            add_fb("spatial_block fallback further fell back to stratified_kfold")
            realized_method <- "stratified_kfold"
            mat <- make_strat_kfold(splits_eff)
          }
        }
      } else if (method_used == "spatial_autocor") {
        xy_m <- as.matrix(coords[rows, c("x", "y"), drop = FALSE])
        ev <- if (is.null(env_vars)) {
          names(env_data)[vapply(env_data, is.numeric, logical(1))]
        } else {
          intersect(env_vars, names(env_data))
        }
        k_eff <- min(as.integer(splits_eff), n_pg, na)
        block_w <- NA_real_
        if (length(ev) > 0L && nrow(xy_m) >= 20L) {
          sub_e <- as.matrix(env_data[rows, ev, drop = FALSE])
          sds <- apply(sub_e, 2L, stats::sd, na.rm = TRUE)
          sub_e <- sub_e[, is.finite(sds) & sds > 0, drop = FALSE]
          if (ncol(sub_e) > 0L) {
            pc1 <- stats::prcomp(sub_e, scale. = TRUE)$x[, 1L]
            d_xy <- as.numeric(stats::dist(xy_m))
            d_v <- 0.5 * as.numeric(stats::dist(pc1))^2
            mx_d <- stats::quantile(d_xy, 0.5, names = FALSE)
            brks <- seq(0, mx_d, length.out = 13L)
            sill <- stats::var(pc1)
            lag_sem <- vapply(
              seq_len(12L),
              function(b) {
                hit <- d_xy > brks[b] & d_xy <= brks[b + 1L]
                if (any(hit)) mean(d_v[hit]) else NA_real_
              },
              numeric(1)
            )
            hit_r <- which(is.finite(lag_sem) & lag_sem >= 0.8 * sill)
            block_w <- if (length(hit_r) > 0L) brks[hit_r[1L] + 1L] else mx_d * 0.5
          }
        }
        if (is.finite(block_w) && block_w > 0 && k_eff >= 2L) {
          gx <- floor((xy_m[, 1L] - min(xy_m[, 1L])) / block_w)
          gy <- floor((xy_m[, 2L] - min(xy_m[, 2L])) / block_w)
          b_id <- paste(gx, gy, sep = "_")
          u_b <- unique(b_id)
          if (length(u_b) >= k_eff) {
            b_assign <- stats::setNames(sample(rep(seq_len(k_eff), length.out = length(u_b))), u_b)
            f_vec <- unname(b_assign[b_id])
            f_vec[p_pos] <- f_vec[p_rep_pos][p_grp_id]
            ok_b <- all(vapply(
              seq_len(k_eff),
              function(f) {
                sum(yr[f_vec != f] == 1L) >= 1L &&
                  sum(yr[f_vec != f] == 0L) >= 1L &&
                  sum(yr[f_vec == f] == 1L) >= 1L
              },
              logical(1)
            ))
            if (ok_b) {
              mat <- matrix(
                TRUE,
                nrow = length(yr),
                ncol = k_eff,
                dimnames = list(NULL, paste0("SAC", seq_len(k_eff)))
              )
              for (f in seq_len(k_eff)) {
                mat[f_vec == f, f] <- FALSE
              }
            }
          }
        }
        if (is.null(mat)) {
          add_fb("spatial_autocor fell back to spatial_block")
          realized_method <- "spatial_block"
          mat <- make_block_cv(xy_m, splits_eff)
          if (is.null(mat)) {
            add_fb("spatial_block fallback further fell back to stratified_kfold")
            realized_method <- "stratified_kfold"
            mat <- make_strat_kfold(splits_eff)
          }
        }
      } else if (method_used == "env_block") {
        ev <- if (is.null(env_vars)) {
          names(env_data)[vapply(env_data, is.numeric, logical(1))]
        } else {
          intersect(env_vars, names(env_data))
        }
        ev <- ev[vapply(env_data[ev], is.numeric, logical(1))]
        if (length(ev) > 0L) {
          if (identical(env_block_scope, "presences")) {
            mat <- make_block_cv(as.matrix(env_data[rows, ev, drop = FALSE]), splits_eff)
          } else {
            # Joint presence + PA environmental k-means clustering (flexsdm 1.4.0 part_senv)
            feat_m <- as.matrix(env_data[rows, ev, drop = FALSE])
            sds <- apply(feat_m, 2L, stats::sd, na.rm = TRUE)
            keep_c <- is.finite(sds) & sds > 0
            if (any(keep_c)) {
              Z_all <- scale(feat_m[, keep_c, drop = FALSE])
              n_u_all <- nrow(unique(Z_all))
              k_eff <- min(as.integer(splits_eff), n_u_all, n_pg, na)
              if (k_eff >= 2L) {
                km_all <- tryCatch(
                  stats::kmeans(Z_all, centers = k_eff, nstart = 25L, iter.max = 50L),
                  error = function(e) NULL
                )
                if (!is.null(km_all)) {
                  cl_all <- km_all$cluster
                  # Keep duplicate presences in the same coordinate cell together
                  cl_all[p_pos] <- cl_all[p_rep_pos][p_grp_id]
                  ok_f <- vapply(
                    seq_len(k_eff),
                    function(f) {
                      sum(yr[cl_all != f] == 1L) >= 1L &&
                        sum(yr[cl_all != f] == 0L) >= 1L &&
                        sum(yr[cl_all == f] == 1L) >= 1L &&
                        sum(yr[cl_all == f] == 0L) >= 1L
                    },
                    logical(1)
                  )
                  if (all(ok_f)) {
                    mat <- matrix(
                      TRUE,
                      nrow = length(yr),
                      ncol = k_eff,
                      dimnames = list(NULL, paste0("ENVALL", seq_len(k_eff)))
                    )
                    for (f in seq_len(k_eff)) {
                      mat[cl_all == f, f] <- FALSE
                    }
                  }
                }
              }
            }
          }
        }
        if (is.null(mat)) {
          add_fb(sprintf(
            "env_block (scope='%s') fell back to stratified_kfold (insufficient variance or empty fold)",
            env_block_scope
          ))
          realized_method <- "stratified_kfold"
          mat <- make_strat_kfold(splits_eff)
        }
      } else if (method_used == "gradient_strat") {
        sv <- strat_var
        if (is.null(sv)) {
          num_cols <- names(env_data)[vapply(env_data, is.numeric, logical(1))]
          sv <- if (length(num_cols) > 0L) num_cols[1L] else "y"
        }
        g_vec <- if (identical(sv, "x") || identical(sv, "y")) {
          as.numeric(coords[rows, sv])
        } else if (sv %in% names(env_data) && is.numeric(env_data[[sv]])) {
          as.numeric(env_data[rows, sv])
        } else {
          stop(
            sprintf(
              "`strat_var` '%s' not found as a numeric column in `env_data` or coordinate axis ('x'/'y').",
              sv
            ),
            call. = FALSE
          )
        }
        k_eff <- min(as.integer(splits_eff), n_pg, na)
        if (k_eff >= 2L && all(is.finite(g_vec))) {
          # Deterministic rank-based band assignment (handles integer elevation / grid ties cleanly)
          p_g <- g_vec[p_rep_pos]
          p_ord <- order(p_g, seq_along(p_g))
          p_band <- integer(n_pg)
          p_band[p_ord] <- as.integer(ceiling(seq_len(n_pg) * k_eff / n_pg))
          # Assign PAs to bands by empirical presence quantile cutpoints (rank fallback if ties collapse cuts)
          brks_p <- unique(stats::quantile(
            p_g,
            probs = seq(0, 1, length.out = k_eff + 1L),
            names = FALSE
          ))
          if (length(brks_p) == k_eff + 1L) {
            a_band <- findInterval(g_vec[a_pos], brks_p, rightmost.closed = TRUE, all.inside = TRUE)
          } else {
            a_ord <- order(g_vec[a_pos], seq_along(a_pos))
            a_band <- integer(na)
            a_band[a_ord] <- as.integer(ceiling(seq_len(na) * k_eff / na))
          }
          f_vec <- integer(length(yr))
          f_vec[p_pos] <- p_band[p_grp_id]
          f_vec[a_pos] <- a_band
          ok_g <- vapply(
            seq_len(k_eff),
            function(f) {
              sum(yr[f_vec != f] == 1L) >= 1L &&
                sum(yr[f_vec != f] == 0L) >= 1L &&
                sum(yr[f_vec == f] == 1L) >= 1L
            },
            logical(1)
          )
          if (all(ok_g)) {
            mat <- matrix(
              TRUE,
              nrow = length(yr),
              ncol = k_eff,
              dimnames = list(NULL, paste0("GSTRAT", seq_len(k_eff)))
            )
            for (f in seq_len(k_eff)) {
              mat[f_vec == f, f] <- FALSE
            }
          }
        }
        if (is.null(mat)) {
          add_fb(
            "gradient_strat fell back to stratified_kfold (insufficient observations or non-finite gradient)"
          )
          realized_method <- "stratified_kfold"
          mat <- make_strat_kfold(splits_eff)
        }
      } else if (method_used == "stratified_kfold") {
        mat <- make_strat_kfold(splits_eff)
      } else if (method_used == "repeated_split") {
        ns <- max(1L, as.integer(splits_eff))
        n_tr_pg <- min(n_pg - 1L, max(1L, as.integer(round(n_pg * train_prop))))
        n_tr_a <- min(na - 1L, max(1L, as.integer(round(na * train_prop))))
        mat <- matrix(
          FALSE,
          nrow = length(yr),
          ncol = ns,
          dimnames = list(NULL, paste0("RUN", seq_len(ns)))
        )
        for (s in seq_len(ns)) {
          chosen_pg <- sample.int(n_pg, size = n_tr_pg, replace = FALSE)
          tr_p <- p_pos[p_grp_id %in% chosen_pg]
          tr_a <- sample(a_pos, size = n_tr_a, replace = FALSE)
          mat[c(tr_p, tr_a), s] <- TRUE
        }
      } else if (method_used == "loo") {
        # Grouped Stratified LOO: holds out all duplicate presences in the same cell together!
        ns <- n_pg
        mat <- matrix(
          TRUE,
          nrow = length(yr),
          ncol = ns,
          dimnames = list(NULL, paste0("LOO", seq_len(ns)))
        )
        pa_assign <- sample(rep(seq_len(ns), length.out = na))
        for (s in seq_len(ns)) {
          mat[p_pos[p_grp_id == s], s] <- FALSE
          hold_a <- a_pos[pa_assign == s]
          if (length(hold_a) == 0L && na >= 2L) {
            hold_a <- sample(a_pos, 1L)
          }
          mat[hold_a, s] <- FALSE
        }
      }

      rep_methods_used[rep_idx] <<- realized_method
      # Build 3-state membership matrix: 1L = train, 0L = test, -1L = excluded (buffer_m > 0)
      st_mat <- matrix(
        ifelse(mat, 1L, 0L),
        nrow = nrow(mat),
        ncol = ncol(mat),
        dimnames = dimnames(mat)
      )
      if (buffer_m > 0) {
        xy_rep <- as.matrix(coords[rows, c("x", "y"), drop = FALSE])
        ll_b <- ll_resolved
        for (s in seq_len(ncol(mat))) {
          tr_i <- which(st_mat[, s] == 1L)
          te_i <- which(st_mat[, s] == 0L)
          if (length(tr_i) > 0L && length(te_i) > 0L) {
            d_tr <- min_dist_to_set_cpp(
              qx = xy_rep[tr_i, 1L],
              qy = xy_rep[tr_i, 2L],
              rx = xy_rep[te_i, 1L],
              ry = xy_rep[te_i, 2L],
              is_lonlat = ll_b,
              n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads)))
            )
            if (!ll_b) {
              d_tr <- d_tr * lu_resolved
            }
            excl <- tr_i[is.finite(d_tr) & d_tr < buffer_m]
            if (length(excl) > 0L) {
              st_mat[excl, s] <- -1L
              mat[excl, s] <- FALSE
            }
          }
        }
      }
      attr(mat, "row_idx") <- rows
      attr(mat, "method_used") <- realized_method
      attr(st_mat, "row_idx") <- rows
      attr(st_mat, "method_used") <- realized_method
      attr(st_mat, "state_codes") <- c(train = 1L, test = 0L, excluded = -1L)
      list(calib = mat, state = st_mat)
    })
  }

  calib_list <- vector("list", n_rep)
  state_list <- vector("list", n_rep)
  names(calib_list) <- rep_names
  names(state_list) <- rep_names
  for (r in seq_len(n_rep)) {
    built <- build_one_rep(r, as.integer(seed) + r - 1L)
    calib_list[[r]] <- built$calib
    state_list[[r]] <- built$state
  }

  # Report honest realized method_used when fallback occurred
  u_realized <- unique(rep_methods_used)
  method_used_final <- if (length(u_realized) == 1L) {
    u_realized[1L]
  } else {
    tab_m <- sort(table(rep_methods_used), decreasing = TRUE)
    names(tab_m)[1L]
  }
  fallback_note <- if (length(fallback_notes) > 0L) {
    paste(fallback_notes, collapse = "; ")
  } else {
    NA_character_
  }
  if (length(fallback_notes) > 0L) {
    warning(
      sprintf(
        "`esm_make_folds()` fell back on %d replicate(s): %s",
        length(fallback_notes),
        fallback_note
      ),
      call. = FALSE
    )
  }

  prov <- list(
    stage = "make_folds",
    upstream = dataset$provenance,
    method_requested = method,
    method_used = method_used_final,
    rep_methods_used = rep_methods_used,
    branched_small_n = branched,
    small_n_threshold = if (is.null(small_n_threshold)) {
      NA_integer_
    } else {
      as.integer(small_n_threshold)
    },
    small_n_method = if (branched) small_n_method else NA_character_,
    k_requested = as.integer(k),
    num_grids = as.integer(num_grids),
    min_res_mult = as.numeric(min_res_mult),
    max_res_mult = as.numeric(max_res_mult),
    n_splits = ncol(calib_list[[1L]]),
    band_axis = band_axis,
    strat_var = strat_var,
    env_block_scope = env_block_scope,
    train_prop = as.numeric(train_prop),
    env_vars = env_vars,
    buffer_m = buffer_m,
    maxp = as.numeric(maxp),
    is_lonlat = ll_resolved,
    linear_unit_m = lu_resolved,
    pred_coords = if (!is.null(pred_coords)) pred_coords else NULL,
    pred_coords_source = pred_coords_source,
    n_replicates = n_rep,
    fallback_note = fallback_note,
    fallback_notes = fallback_notes,
    seed = as.integer(seed)
  )

  folds <- structure(
    list(
      calib_list = calib_list,
      state_list = state_list,
      block_grid = if (any(!vapply(block_grid_list, is.null, logical(1)))) {
        block_grid_list
      } else {
        NULL
      },
      method_requested = method,
      method_used = method_used_final,
      branched_small_n = branched,
      n_splits = ncol(calib_list[[1L]]),
      n_replicates = n_rep,
      provenance = prov
    ),
    class = "esm_folds"
  )
  folds$validation <- .fold_validation(dataset, folds)
  folds
}

# Internal helpers: 3-state fold contract (1L = train, 0L = test, -1L = excluded)
# Backwards-compatible with legacy calib_list-only esm_folds objects.
.fesm_fold_state_mat <- function(folds, rep_idx) {
  if (
    !is.null(folds$state_list) &&
      length(folds$state_list) >= rep_idx &&
      !is.null(folds$state_list[[rep_idx]])
  ) {
    return(folds$state_list[[rep_idx]])
  }
  cm <- folds$calib_list[[rep_idx]]
  st <- matrix(ifelse(cm, 1L, 0L), nrow = nrow(cm), ncol = ncol(cm), dimnames = dimnames(cm))
  attr(st, "row_idx") <- attr(cm, "row_idx")
  attr(st, "method_used") <- attr(cm, "method_used")
  attr(st, "state_codes") <- c(train = 1L, test = 0L, excluded = -1L)
  st
}

#' @export
print.esm_folds <- function(x, ...) {
  cat(sprintf(
    "<esm_folds> method='%s'%s | %d split(s) x %d PA replicate(s)\n",
    x$method_used,
    if (x$branched_small_n) sprintf(" (branched from '%s')", x$method_requested) else "",
    x$n_splits,
    x$n_replicates
  ))
  invisible(x)
}
