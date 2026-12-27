#' Compiled C++17 KD-Tree Cross-Validation-Aware Area of Applicability (`esm_aoa`)
#'
#' Computes Meyer & Pebesma (2021) predictor-weighted Dissimilarity Index (`DI`),
#' cross-validation-derived Area of Applicability (`AOA`: `1L` = inside AOA,
#' `0L` = outside AOA), and optional Local Point Density (`LPD`; Schumacher
#' et al., 2025; `CAST`, Meyer et al., 2026) in compiled C++17 + OpenMP using
#' an exact KD-tree. Matches
#' `CAST::aoa()` (`CAST::trainDI()`) to machine precision (`<= 1e-12`) on
#' disjoint CV folds while natively consuming `"esm_fit"`, `"esm_dataset"`,
#' three-state `"esm_folds"` (`1L = train`, `0L = test`, `-1L = excluded`), and
#' chunked/disk-streamed `terra::SpatRaster` stacks (`1T == 8T` bit-exact).
#'
#' @param train Training environmental data: either an `"esm_fit"` object (uses
#'   `$cal_env` and defaults `weights` to normalized `$var_contrib`), an
#'   `"esm_dataset"` object, or a numeric `data.frame`/`matrix`.
#' @param newdata Query predictors to evaluate: a `data.frame`, numeric `matrix`,
#'   or `terra::SpatRaster` containing all continuous predictors in `vars`.
#' @param folds Optional cross-validation split specification used to derive the
#'   `AOA` dissimilarity threshold (`min(Q3 + 1.5 * IQR, max(TrainDI))`):
#'   - an `"esm_folds"` object (honours 3-state `$state_list`, excluding `-1L`
#'     buffer points from both training and test sets),
#'   - an integer/factor fold-membership vector of length `nrow(train)` (e.g.,
#'     `1..k`), or
#'   - `NULL` (default; uses leave-one-out distance among training points,
#'     following `CAST::trainDI(useCV = FALSE)`).
#' @param vars Optional character vector of continuous predictor names to use
#'   (defaults to all continuous predictors in `train`).
#' @param weights Optional named or unnamed non-negative numeric predictor
#'   weights. When `NULL` and `train` is an `"esm_fit"`, automatically uses
#'   normalized variable contributions from `train$var_contrib`; otherwise uses
#'   uniform weights `1.0`.
#' @param replicate Integer replicate index (`1..folds$n_replicates`, default
#'   `1L`) used when `train` is an `"esm_dataset"` paired with multi-replicate
#'   `folds`.
#' @param compute_lpd Logical; if `TRUE`, also computes exact Local Point
#'   Density (`LPD`: number of training points strictly within the AOA
#'   dissimilarity threshold, matching `CAST::aoa(LPD = TRUE)`, default `FALSE`).
#' @param chunk_rows Integer number of raster rows processed per streaming chunk
#'   when `newdata` is a `terra::SpatRaster` (default `256L`).
#' @param filename Optional output raster path (e.g. `.tif`) for bounded-memory
#'   disk-streaming via `terra::writeStart()` when `newdata` is a
#'   `terra::SpatRaster`.
#' @param overwrite Logical; passed to `terra::writeStart()` when `filename` is
#'   supplied (default `FALSE`).
#' @param wopt Optional list of write options passed to `terra::writeStart()`.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_aoa"` containing:
#'   - `$DI`: numeric vector (matrix/data.frame input) or `SpatRaster` layer,
#'   - `$AOA`: integer `0L`/`1L` vector or `SpatRaster` layer,
#'   - `$LPD`: integer vector or `SpatRaster` layer (when `compute_lpd = TRUE`),
#'   - `$raster`: multi-layer `terra::SpatRaster` (`DI`, `AOA`, optional `LPD`)
#'     when `newdata` is a `SpatRaster`,
#'   - `$threshold`: numeric CV-derived AOA dissimilarity threshold,
#'   - `$d_bar`: numeric mean pairwise weighted Euclidean distance of training
#'     data (`trainDist_avrgmean`),
#'   - `$train_di`: numeric vector of held-out training DI values,
#'   - `$weights`, `$scale_center`, `$scale_sd`, `$vars`, `$summary`, and
#'     `$provenance`.
#' @references
#' Meyer, H. & Pebesma, E. (2021). Predicting into unknown space? Estimating
#' the area of applicability of spatial prediction models. *Methods in Ecology
#' and Evolution*, 12(9), 1620-1633. <https://doi.org/10.1111/2041-210X.13650>.
#' (R package `CAST`: `CAST::aoa()`, `CAST::trainDI()`.)
#'
#' Meyer, H. & Pebesma, E. (2022). Machine learning-based global maps of
#' ecological variables and the challenge of assessing them. *Nature
#' Communications*, 13(1), 2208. <https://doi.org/10.1038/s41467-022-29838-9>.
#' (Global and local map accuracy assessment and masking outside AOA.)
#'
#' Schumacher, F. L., Knoth, C., Ludwig, M. & Meyer, H. (2025). Estimation of
#' local training data point densities to support the assessment of spatial
#' prediction uncertainty. *Geoscientific Model Development*, 18(24),
#' 10185-10202. <https://doi.org/10.5194/gmd-18-10185-2025>. (Local Point
#' Density, LPD.)
#'
#' Meyer, H., Milà, C., Ludwig, M., Linnenbrink, J. & Schumacher, F. (2026).
#' *CAST: 'caret' Applications for Spatial-Temporal Models*. R package version
#' 1.1.2. <https://doi.org/10.32614/CRAN.package.CAST>.
#'
#' Linnenbrink, J., Milà, C., Ludwig, M. & Meyer, H. (2024). kNNDM CV: k-fold
#' nearest-neighbour distance matching cross-validation for map accuracy
#' estimation. *Geoscientific Model Development*, 17(15), 5897-5912.
#' <https://doi.org/10.5194/gmd-17-5897-2024>.
#'
#' Linnenbrink, J., Nowosad, J. & Meyer, H. (2026). Moving beyond spatial
#' and random cross-validation in environmental modelling: a call for
#' prediction-domain adaptive evaluation. *Ecography*, e08938.
#' <https://doi.org/10.1002/ecog.08938>.
#' @export
esm_aoa <- function(
  train,
  newdata,
  folds = NULL,
  vars = NULL,
  weights = NULL,
  replicate = 1L,
  compute_lpd = FALSE,
  chunk_rows = 256L,
  filename = NULL,
  overwrite = FALSE,
  wopt = list(),
  n_threads = 1L
) {
  nt <- .fesm_resolve_threads(n_threads)
  if (
    length(chunk_rows) != 1L || !is.numeric(chunk_rows) || !is.finite(chunk_rows) || chunk_rows < 1
  ) {
    stop("`chunk_rows` must be a single finite positive integer (>= 1).", call. = FALSE)
  }
  chunk_rows <- as.integer(chunk_rows)
  write_to_disk <- !is.null(filename) && nzchar(filename)

  # 1. Resolve training matrix, predictor names, and default weights
  fit_vc <- NULL
  if (inherits(train, "esm_fit")) {
    tr_df <- as.data.frame(train$cal_env)
    fit_vc <- train$var_contrib
    if (is.null(folds) && !is.null(train$folds)) {
      folds <- train$folds
    }
    if (!is.null(folds) && inherits(folds, "esm_folds")) {
      rep_i <- max(1L, min(folds$n_replicates, as.integer(replicate)))
      st0 <- .fesm_fold_state_mat(folds, rep_i)
      r_idx <- attr(st0, "row_idx")
      if (!is.null(r_idx) && nrow(tr_df) >= max(r_idx) && nrow(st0) != nrow(tr_df)) {
        tr_df <- tr_df[r_idx, , drop = FALSE]
      }
    }
  } else if (inherits(train, "esm_dataset")) {
    tr_df <- as.data.frame(train$env_data)
    if (!is.null(folds) && inherits(folds, "esm_folds")) {
      rep_i <- max(1L, min(folds$n_replicates, as.integer(replicate)))
      st0 <- .fesm_fold_state_mat(folds, rep_i)
      r_idx <- attr(st0, "row_idx")
      if (!is.null(r_idx)) {
        tr_df <- tr_df[r_idx, , drop = FALSE]
      }
    }
  } else if (is.matrix(train) || is.data.frame(train)) {
    tr_df <- as.data.frame(train)
  } else {
    stop(
      "`train` must be an `esm_fit`, `esm_dataset`, `data.frame`, or numeric matrix.",
      call. = FALSE
    )
  }

  num_cols <- names(tr_df)[vapply(tr_df, is.numeric, logical(1))]
  if (is.null(vars)) {
    use_vars <- num_cols
  } else {
    miss_tr <- setdiff(vars, names(tr_df))
    if (length(miss_tr) > 0L) {
      stop(
        sprintf("`train` missing requested predictor(s): %s", paste(miss_tr, collapse = ", ")),
        call. = FALSE
      )
    }
    use_vars <- vars[vapply(tr_df[vars], is.numeric, logical(1))]
  }
  if (length(use_vars) == 0L) {
    stop("No continuous numeric predictors available for `esm_aoa()`.", call. = FALSE)
  }

  tr_mat_raw <- as.matrix(tr_df[, use_vars, drop = FALSE])
  storage.mode(tr_mat_raw) <- "double"
  ok_tr <- stats::complete.cases(tr_mat_raw)
  if (sum(ok_tr) < 2L) {
    stop("At least 2 complete training observations are required for `esm_aoa()`.", call. = FALSE)
  }
  tr_mat <- tr_mat_raw[ok_tr, , drop = FALSE]
  n_tr <- nrow(tr_mat)

  # Resolve predictor weights (defaulting to esm_fit$var_contrib when available)
  if (is.null(weights)) {
    is_oof_only <- isTRUE(inherits(train, "esm_fit") && isTRUE(train$provenance$oof_only)) ||
      isTRUE(attr(fit_vc, "oof_only"))
    imp_col <- if (!is.null(fit_vc) && is.data.frame(fit_vc)) {
      if ("importance_pct" %in% names(fit_vc) && any(is.finite(fit_vc$importance_pct))) {
        "importance_pct"
      } else if ("weight_share_pct" %in% names(fit_vc) && any(is.finite(fit_vc$weight_share_pct))) {
        "weight_share_pct"
      } else if ("mean_importance" %in% names(fit_vc) && any(is.finite(fit_vc$mean_importance))) {
        "mean_importance"
      } else {
        NULL
      }
    } else {
      NULL
    }
    if (is_oof_only && identical(imp_col, "weight_share_pct")) {
      warning(
        "`train` was fitted with `oof_only = TRUE` (model impurity importance is unavailable); falling back to `weight_share_pct` predictor weights for `esm_aoa()`. Fit with `oof_only = FALSE` or supply explicit `weights` for exact RF importance weighting.",
        call. = FALSE
      )
    }
    if (!is.null(imp_col) && "variable" %in% names(fit_vc)) {
      w_raw <- fit_vc[[imp_col]][match(use_vars, fit_vc$variable)]
      w_raw[!is.finite(w_raw) | w_raw < 0] <- 0.0
      if (sum(w_raw) > 0) {
        w_vec <- w_raw / sum(w_raw)
      } else {
        w_vec <- rep(1.0, length(use_vars))
      }
      weight_source <- if (is_oof_only) "esm_fit_oof_only_weight_share" else "esm_fit_var_contrib"
    } else {
      w_vec <- rep(1.0, length(use_vars))
      weight_source <- "uniform"
    }
  } else {
    if (!is.null(names(weights))) {
      idx_w <- match(use_vars, names(weights))
      if (any(is.na(idx_w))) {
        stop("Named `weights` is missing entries for some predictors in `vars`.", call. = FALSE)
      }
      w_vec <- as.numeric(weights[idx_w])
    } else {
      if (length(weights) != length(use_vars)) {
        stop(
          sprintf(
            "Unnamed `weights` must have length %d, got %d.",
            length(use_vars),
            length(weights)
          ),
          call. = FALSE
        )
      }
      w_vec <- as.numeric(weights)
    }
    if (any(!is.finite(w_vec) | w_vec < 0)) {
      stop("`weights` must contain finite non-negative numbers.", call. = FALSE)
    }
    if (all(w_vec == 0)) {
      stop("At least one predictor weight must be strictly positive.", call. = FALSE)
    }
    weight_source <- "user"
  }
  names(w_vec) <- use_vars

  # Column-wise standardization (sample SD matching base::scale() / CAST::trainDI())
  col_mu <- colMeans(tr_mat)
  col_sd <- apply(tr_mat, 2L, stats::sd)
  zero_sd <- !is.finite(col_sd) | col_sd <= 0
  if (any(zero_sd)) {
    stop(
      sprintf(
        "Training predictor(s) have zero variance: %s",
        paste(use_vars[zero_sd], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  tr_w <- sweep(sweep(tr_mat, 2L, col_mu, "-"), 2L, col_sd, "/")
  tr_w <- sweep(tr_w, 2L, w_vec, "*")
  storage.mode(tr_w) <- "double"

  # 2. Build 3-state CV matrix aligned to tr_mat rows (1L = train, 0L = test, -1L = excluded)
  use_cv <- FALSE
  st_mat <- matrix(0L, nrow = n_tr, ncol = 0L)
  cv_source <- "loo_default"
  if (!is.null(folds)) {
    if (inherits(folds, "esm_folds")) {
      rep_i <- max(1L, min(folds$n_replicates, as.integer(replicate)))
      st_raw <- .fesm_fold_state_mat(folds, rep_i)
      if (nrow(st_raw) == nrow(tr_mat_raw)) {
        st_mat <- st_raw[ok_tr, , drop = FALSE]
        storage.mode(st_mat) <- "integer"
        use_cv <- TRUE
        cv_source <- paste0("esm_folds:", folds$method_used)
      } else {
        stop(
          sprintf(
            "`folds` replicate %d has %d rows, which does not match `train` (%d rows).",
            rep_i,
            nrow(st_raw),
            nrow(tr_mat_raw)
          ),
          call. = FALSE
        )
      }
    } else if (is.matrix(folds)) {
      if (nrow(folds) != nrow(tr_mat_raw)) {
        stop("Matrix `folds` must have the same number of rows as `train`.", call. = FALSE)
      }
      if (is.logical(folds)) {
        st_raw <- matrix(ifelse(folds, 1L, 0L), nrow = nrow(folds), ncol = ncol(folds))
      } else {
        st_raw <- matrix(as.integer(folds), nrow = nrow(folds), ncol = ncol(folds))
      }
      st_mat <- st_raw[ok_tr, , drop = FALSE]
      use_cv <- TRUE
      cv_source <- "state_matrix"
    } else if (length(folds) == nrow(tr_mat_raw)) {
      f_vec <- as.integer(as.factor(folds))[ok_tr]
      u_f <- sort(unique(f_vec[!is.na(f_vec)]))
      if (length(u_f) >= 2L) {
        st_mat <- matrix(1L, nrow = n_tr, ncol = length(u_f))
        for (fi in seq_along(u_f)) {
          st_mat[is.na(f_vec), fi] <- -1L
          st_mat[!is.na(f_vec) & f_vec == u_f[fi], fi] <- 0L
        }
        use_cv <- TRUE
        cv_source <- "fold_vector"
      }
    } else {
      stop(
        "`folds` must be an `esm_folds` object, a state/calib matrix, a fold ID vector matching nrow(train), or NULL.",
        call. = FALSE
      )
    }
  }

  # 3. Compute exact d_bar and held-out TrainDI in compiled C++17 + OpenMP
  tr_stats <- aoa_train_stats_cpp(
    train_w = tr_w,
    state_mat = st_mat,
    use_cv = use_cv,
    n_threads = nt
  )
  d_bar <- as.numeric(tr_stats$d_bar)
  train_di <- as.numeric(tr_stats$train_di)
  fin_tdi <- train_di[is.finite(train_di)]
  if (length(fin_tdi) == 0L || !is.finite(d_bar) || d_bar <= 0) {
    stop(
      "Failed to compute finite training Dissimilarity Index (check predictors and CV folds).",
      call. = FALSE
    )
  }

  # Exact Meyer & Pebesma (2021) / CAST::trainDI() whisker threshold
  q75 <- stats::quantile(fin_tdi, probs = 0.75, na.rm = TRUE, names = FALSE)
  iqr <- stats::IQR(fin_tdi, na.rm = TRUE)
  thr_aoa <- q75 + 1.5 * iqr
  mx_tdi <- max(fin_tdi)
  if (thr_aoa > mx_tdi) {
    thr_aoa <- mx_tdi
  }

  # 4. Evaluate newdata (in-memory matrix/data.frame OR chunked/disk-streamed SpatRaster)
  is_rast <- inherits(newdata, "SpatRaster")
  if (write_to_disk && !is_rast) {
    stop("`filename` streaming requires `newdata` to be a `terra::SpatRaster`.", call. = FALSE)
  }

  scale_query_mat <- function(qm) {
    storage.mode(qm) <- "double"
    for (j in seq_along(use_vars)) {
      qm[, j] <- ((qm[, j] - col_mu[j]) / col_sd[j]) * w_vec[j]
    }
    qm
  }

  if (!is_rast) {
    if (!is.data.frame(newdata) && !is.matrix(newdata)) {
      stop(
        "`newdata` must be a `terra::SpatRaster`, `data.frame`, or numeric matrix.",
        call. = FALSE
      )
    }
    nd_df <- as.data.frame(newdata)
    miss_nd <- setdiff(use_vars, names(nd_df))
    if (length(miss_nd) > 0L) {
      stop(
        sprintf("`newdata` missing predictor(s): %s", paste(miss_nd, collapse = ", ")),
        call. = FALSE
      )
    }
    q_w <- scale_query_mat(as.matrix(nd_df[, use_vars, drop = FALSE]))
    q_res <- aoa_kdtree_query_cpp(
      train_w = tr_w,
      query_w = q_w,
      d_bar = d_bar,
      threshold_di = thr_aoa,
      compute_lpd = isTRUE(compute_lpd),
      n_threads = nt
    )
    di_v <- as.numeric(q_res$DI)
    aoa_v <- as.integer(q_res$AOA)
    lpd_v <- if (isTRUE(compute_lpd)) as.integer(q_res$LPD) else NULL
    n_fin <- sum(is.finite(di_v))
    sum_df <- data.frame(
      n_query = length(di_v),
      n_valid = n_fin,
      n_inside_aoa = sum(aoa_v == 1L, na.rm = TRUE),
      pct_inside_aoa = if (n_fin > 0L) 100 * sum(aoa_v == 1L, na.rm = TRUE) / n_fin else NA_real_,
      di_median = if (n_fin > 0L) stats::median(di_v, na.rm = TRUE) else NA_real_,
      di_max = if (n_fin > 0L) max(di_v, na.rm = TRUE) else NA_real_,
      threshold = thr_aoa,
      stringsAsFactors = FALSE
    )
    return(structure(
      list(
        DI = di_v,
        AOA = aoa_v,
        LPD = lpd_v,
        raster = NULL,
        threshold = thr_aoa,
        d_bar = d_bar,
        train_di = train_di,
        weights = w_vec,
        scale_center = col_mu,
        scale_sd = col_sd,
        vars = use_vars,
        summary = sum_df,
        provenance = list(
          stage = "esm_aoa",
          input_mode = "tabular",
          cv_source = cv_source,
          weight_source = weight_source,
          n_train = n_tr,
          n_vars = length(use_vars),
          compute_lpd = isTRUE(compute_lpd),
          n_threads = nt
        )
      ),
      class = "esm_aoa"
    ))
  }

  # SpatRaster chunked / disk-streamed path
  miss_nd <- setdiff(use_vars, names(newdata))
  if (length(miss_nd) > 0L) {
    stop(
      sprintf("`newdata` SpatRaster missing layer(s): %s", paste(miss_nd, collapse = ", ")),
      call. = FALSE
    )
  }
  r_in <- newdata[[use_vars]]
  r_tmpl <- r_in[[1L]]
  nr <- terra::nrow(r_tmpl)
  nc <- terra::ncol(r_tmpl)
  chunk_rows <- min(nr, max(1L, chunk_rows))
  out_names <- if (isTRUE(compute_lpd)) c("DI", "AOA", "LPD") else c("DI", "AOA")
  n_out_lyrs <- length(out_names)

  terra::readStart(r_in)
  on.exit(try(terra::readStop(r_in), silent = TRUE), add = TRUE)

  out_r <- terra::rast(r_tmpl, nlyrs = n_out_lyrs)
  names(out_r) <- out_names
  write_open <- FALSE
  if (write_to_disk) {
    dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
    terra::writeStart(out_r, filename = filename, overwrite = overwrite, wopt = wopt)
    write_open <- TRUE
    on.exit(if (write_open) try(terra::writeStop(out_r), silent = TRUE), add = TRUE)
  } else {
    full_mat <- matrix(
      NA_real_,
      nrow = nr * nc,
      ncol = n_out_lyrs,
      dimnames = list(NULL, out_names)
    )
  }

  n_valid_tot <- 0L
  n_in_tot <- 0L
  di_max_tot <- -Inf
  di_sum_tot <- 0.0

  # Build ExactKDTree XPtr once and reuse across all raster chunks (0.0 ULP exact)
  kd_xptr <- build_exact_kdtree_xptr_cpp(tr_w)

  for (r0 in seq.int(1L, nr, by = chunk_rows)) {
    n_blk <- min(chunk_rows, nr - r0 + 1L)
    vals <- terra::readValues(r_in, row = r0, nrows = n_blk, mat = TRUE)
    q_w <- scale_query_mat(vals)
    q_res <- aoa_kdtree_xptr_query_cpp(
      xptr = kd_xptr,
      query_w = q_w,
      d_bar = d_bar,
      threshold_di = thr_aoa,
      compute_lpd = isTRUE(compute_lpd),
      n_threads = nt
    )
    ok_b <- is.finite(q_res$DI)
    if (any(ok_b)) {
      n_valid_tot <- n_valid_tot + sum(ok_b)
      n_in_tot <- n_in_tot + sum(q_res$AOA == 1L, na.rm = TRUE)
      di_sum_tot <- di_sum_tot + sum(q_res$DI[ok_b])
      mx_b <- max(q_res$DI[ok_b])
      if (mx_b > di_max_tot) di_max_tot <- mx_b
    }

    blk_m <- if (isTRUE(compute_lpd)) {
      cbind(q_res$DI, as.numeric(q_res$AOA), as.numeric(q_res$LPD))
    } else {
      cbind(q_res$DI, as.numeric(q_res$AOA))
    }

    if (write_to_disk) {
      terra::writeValues(out_r, blk_m, start = r0, nrows = n_blk)
    } else {
      c0 <- (r0 - 1L) * nc + 1L
      c1 <- c0 + nrow(blk_m) - 1L
      full_mat[c0:c1, ] <- blk_m
    }
  }

  if (write_to_disk) {
    terra::writeStop(out_r)
    write_open <- FALSE
    out_r <- terra::rast(filename)
  } else {
    terra::values(out_r) <- full_mat
  }

  sum_df <- data.frame(
    n_query = nr * nc,
    n_valid = n_valid_tot,
    n_inside_aoa = n_in_tot,
    pct_inside_aoa = if (n_valid_tot > 0L) 100 * n_in_tot / n_valid_tot else NA_real_,
    di_mean = if (n_valid_tot > 0L) di_sum_tot / n_valid_tot else NA_real_,
    di_max = if (n_valid_tot > 0L) di_max_tot else NA_real_,
    threshold = thr_aoa,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      DI = out_r[["DI"]],
      AOA = out_r[["AOA"]],
      LPD = if (isTRUE(compute_lpd)) out_r[["LPD"]] else NULL,
      raster = out_r,
      threshold = thr_aoa,
      d_bar = d_bar,
      train_di = train_di,
      weights = w_vec,
      scale_center = col_mu,
      scale_sd = col_sd,
      vars = use_vars,
      summary = sum_df,
      provenance = list(
        stage = "esm_aoa",
        input_mode = "raster",
        cv_source = cv_source,
        weight_source = weight_source,
        n_train = n_tr,
        n_vars = length(use_vars),
        compute_lpd = isTRUE(compute_lpd),
        chunk_rows = chunk_rows,
        filename = if (write_to_disk) {
          normalizePath(filename, winslash = "/", mustWork = FALSE)
        } else {
          NULL
        },
        n_threads = nt
      )
    ),
    class = "esm_aoa"
  )
}

#' @export
print.esm_aoa <- function(x, ...) {
  s <- x$summary
  cat(sprintf(
    "<esm_aoa> %d valid / %d query | inside AOA: %d (%.1f%%) | threshold=%.4f (d_bar=%.4f)\n",
    s$n_valid,
    s$n_query,
    s$n_inside_aoa,
    if (is.finite(s$pct_inside_aoa)) s$pct_inside_aoa else 0,
    x$threshold,
    x$d_bar
  ))
  cat(sprintf(
    "  CV source: %s | Weights: %s (%d predictors)\n",
    x$provenance$cv_source,
    x$provenance$weight_source,
    length(x$vars)
  ))
  invisible(x)
}
