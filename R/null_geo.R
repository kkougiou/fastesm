# Internal helper: strict positive/non-negative scalar integer validator
.fesm_validate_int_scalar <- function(val, name, min_val = 1L) {
  if (
    !is.numeric(val) ||
      length(val) != 1L ||
      !is.null(dim(val)) ||
      !is.finite(val) ||
      val != floor(val) ||
      val < min_val ||
      val > .Machine$integer.max
  ) {
    stop(
      sprintf("`%s` must be a single finite integer >= %d.", name, as.integer(min_val)),
      call. = FALSE
    )
  }
  as.integer(val)
}

# Internal helper: deterministic fold partition provenance & exact parity check
.fesm_folds_provenance <- function(folds) {
  n_rep <- as.integer(folds$n_replicates %||% 0L)
  rep_sigs <- vector("list", n_rep)
  n_splits <- integer(n_rep)
  for (r in seq_len(n_rep)) {
    st <- .fesm_fold_state_mat(folds, r)
    rows <- attr(st, "row_idx")
    n_splits[r] <- ncol(st)
    rep_sigs[[r]] <- list(
      dim = dim(st),
      state = as.integer(st),
      row_idx = if (is.null(rows)) NULL else as.integer(rows)
    )
  }
  list(
    fold_fingerprint = .fesm_digest_hex(list(
      schema = "esm_folds_v1",
      n_replicates = n_rep,
      reps = rep_sigs
    )),
    fold_method = as.character(folds$method %||% NA_character_)[1L],
    n_replicates = n_rep,
    n_splits = n_splits
  )
}

.fesm_assert_folds_match <- function(
  f_obs,
  f_sup,
  label_obs = "obs_fit$folds",
  label_sup = "folds"
) {
  if (!inherits(f_obs, "esm_folds") || !inherits(f_sup, "esm_folds")) {
    stop(
      sprintf(
        "Cannot verify fold parity: `%s` and `%s` must both be `esm_folds` objects.",
        label_obs,
        label_sup
      ),
      call. = FALSE
    )
  }
  if (!identical(as.integer(f_obs$n_replicates), as.integer(f_sup$n_replicates))) {
    stop(
      sprintf(
        "Fold mismatch between `%s` (%d PA replicate(s)) and `%s` (%d PA replicate(s)); observed and geographic models must share identical CV partitions.",
        label_obs,
        as.integer(f_obs$n_replicates),
        label_sup,
        as.integer(f_sup$n_replicates)
      ),
      call. = FALSE
    )
  }
  for (r in seq_len(as.integer(f_obs$n_replicates))) {
    st1 <- .fesm_fold_state_mat(f_obs, r)
    st2 <- .fesm_fold_state_mat(f_sup, r)
    r1 <- attr(st1, "row_idx")
    r2 <- attr(st2, "row_idx")
    if (
      !identical(dim(st1), dim(st2)) ||
        !identical(as.integer(r1), as.integer(r2)) ||
        !identical(as.integer(st1), as.integer(st2))
    ) {
      stop(
        sprintf(
          "Fold split/row-membership mismatch on PA replicate %d between `%s` and `%s`; calibrated cAUC requires identical train/test/excluded partitions.",
          r,
          label_obs,
          label_sup
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

# Internal helper: parse (x, y) coordinate table or SpatVector cleanly
.fesm_parse_xy_plain <- function(obj, arg_name = "coords") {
  if (inherits(obj, "SpatVector")) {
    cr <- terra::crds(obj)
    if (is.null(cr) || nrow(cr) < 1L) {
      stop(sprintf("`%s` SpatVector contains no coordinates.", arg_name), call. = FALSE)
    }
    return(data.frame(x = as.numeric(cr[, 1L]), y = as.numeric(cr[, 2L]), stringsAsFactors = FALSE))
  }
  df <- as.data.frame(obj)
  xc <- intersect(c("x", "lon", "longitude"), names(df))[1L]
  yc <- intersect(c("y", "lat", "latitude"), names(df))[1L]
  if (is.na(xc) || is.na(yc)) {
    num_c <- names(df)[vapply(df, is.numeric, logical(1))]
    if (length(num_c) < 2L) {
      stop(
        sprintf(
          "`%s` must contain 2 numeric coordinate columns (`x`/`y` or `lon`/`lat`).",
          arg_name
        ),
        call. = FALSE
      )
    }
    xc <- num_c[1L]
    yc <- num_c[2L]
  }
  data.frame(x = as.numeric(df[[xc]]), y = as.numeric(df[[yc]]), stringsAsFactors = FALSE)
}

# Internal helper: check dateline / >180 deg span on lon/lat for planar convex hull
.fesm_check_convhull_lonlat <- function(x_vec, is_lonlat) {
  if (!isTRUE(is_lonlat)) {
    return(invisible(TRUE))
  }
  xf <- x_vec[is.finite(x_vec)]
  if (length(xf) >= 2L && (max(xf) - min(xf)) > 180.0) {
    stop(
      "`method = 'conv_hull'` does not support geographic longitude spans > 180 degrees or dateline crossings; reproject coordinates to a metric planar CRS.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Geographic Null Baselines & Hijmans Calibrated AUC (`cAUC`)
#'
#' Evaluates four zero-legacy C++17 geographic null baselines (`"geo_dist"`,
#' `"geo_idw"`, `"circles"`, `"conv_hull"`) directly on `fastesm`'s 3-state
#' buffered CV folds (`-1` excluded, `0` test, `1` train) and multi-replicate
#' `pa_table`, computing Hijmans (2012) Spatial Sorting Bias (`SSB`) and
#' calibrated AUC (`cAUC`). Implements the standard Hijmans (2012) distance,
#' Shepard IDW, circular-disc, and planar convex-hull baselines directly in
#' C++17 without legacy `raster`/`sp` dependencies (see also
#' `predicts::hullModel()` and `predicts::pwd_sample()` for related
#' `terra`-native utilities in `predicts`).
#'
#' @param dataset An `"esm_dataset"` object.
#' @param obs_fit Optional `"esm_fit"`, `"esm_ensemble"`, or `"esm_multi_fit"`
#'   object whose exact CV folds, aggregation rule (`pooled_oof` vs `mean_fold`),
#'   and observed AUC are paired against the geographic null.
#' @param obs_eval Optional `"esm_eval"` object (requires `folds` to be supplied
#'   explicitly when `obs_fit = NULL` so observed and null partitions match).
#' @param folds Optional `"esm_folds"` object (inherited from `obs_fit$folds` if
#'   `obs_fit` is supplied).
#' @param method Geographic null baseline: `"geo_dist"` (default; inverse
#'   distance \eqn{1 / \max(1, d / \text{scale})}, primary Hijmans 2012
#'   `cAUC` baseline), `"geo_idw"` (Shepard inverse-distance weighting over
#'   training presences and absences with `max_nbrs` neighbors and
#'   presence-precedence duplicate resolution), `"circles"` (discs of radius
#'   `circle_radius_m`, defaulting to half the median within-row 10%
#'   inter-presence distance quantile), or `"conv_hull"` (planar convex hull;
#'   rejects lon/lat spans > 180 degrees).
#' @param env_raster Optional `terra::SpatRaster` onto which a full-data
#'   geographic baseline surface is projected (preserving exact `NA` mask).
#' @param clamp_null Logical; if `TRUE` (default, Hijmans 2012), computes
#'   \eqn{\mathrm{cAUC} = \mathrm{AUC}_{\text{model}} + 0.5 - \max(0.5, \mathrm{AUC}_{\text{geo}})}
#'   (clamping after pooling for pooled scores). Unclamped diagnostic
#'   `cAUC_unclamped` is always returned alongside.
#' @param scale Distance scaling parameter for `method = "geo_dist"` in metres
#'   or CRS units (default `1000`, matching `dismo::geoDist()`).
#' @param idp Inverse-distance power for `method = "geo_idw"` (default `2.0`).
#' @param max_nbrs Maximum nearest training neighbors for `method = "geo_idw"`
#'   (default `7L`, matching `dismo::geoIDW()`).
#' @param circle_radius_m Optional explicit disc radius for `method = "circles"`
#'   (`NULL` computes the default disc radius as half the median of within-row
#'   10% inter-presence distance quantiles, including the zero diagonal).
#' @param is_lonlat Optional logical indicating geographic longitude/latitude
#'   coordinates (auto-detected from `env_raster` / `folds` / `dataset` if
#'   `NULL`; geodesic distances use Haversine with Earth radius `6378137.0 m`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_geo_null"` containing `$summary`
#'   (`data.frame` with `algorithm`, `AUC_model`, `AUC_geo`, `cAUC`,
#'   `cAUC_unclamped`, `SSB`, `Dp`, `Da`, `aggregation`), `$fold_metrics`,
#'   `$oof_geo`, `$ssb`, optional `$projection`, `$provenance`, and
#'   `esmverse_meta_v1`.
#' @references
#' Hijmans, R. J. (2012). Cross-validation of species distribution models:
#' removing spatial sorting bias and calibration with a null model. *Ecology*,
#' 93(3), 679-688. <https://doi.org/10.1890/11-0826.1>.
#' @export
esm_geo_null <- function(
  dataset,
  obs_fit = NULL,
  obs_eval = NULL,
  folds = NULL,
  method = c("geo_dist", "geo_idw", "circles", "conv_hull"),
  env_raster = NULL,
  clamp_null = TRUE,
  scale = 1000,
  idp = 2.0,
  max_nbrs = 7L,
  circle_radius_m = NULL,
  is_lonlat = NULL,
  n_threads = 1L
) {
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  }
  method <- match.arg(method)
  nt <- .fesm_resolve_threads(.fesm_validate_int_scalar(n_threads, "n_threads", 1L))
  max_nbrs <- .fesm_validate_int_scalar(max_nbrs, "max_nbrs", 1L)
  if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("`scale` must be a single finite positive number.", call. = FALSE)
  }
  if (!is.numeric(idp) || length(idp) != 1L || !is.finite(idp) || idp <= 0) {
    stop("`idp` must be a single finite positive number.", call. = FALSE)
  }
  earth_r <- 6378137.0

  # Extract folds & observed model AUC(s) strictly preserving matched aggregation & fold parity
  obs_aucs <- NULL
  agg_mode <- "pooled_oof"
  if (!is.null(obs_eval) && inherits(obs_eval, "esm_eval")) {
    ev_agg <- obs_eval$provenance$auc_aggregation %||% obs_eval$provenance$aggregation
    if (!is.null(ev_agg) && nzchar(as.character(ev_agg))) {
      ev_agg <- as.character(ev_agg)[1L]
      if (!(ev_agg %in% c("pooled_oof", "mean_fold"))) {
        stop(
          sprintf(
            "Unsupported `obs_eval` AUC aggregation '%s'; expected 'pooled_oof' or 'mean_fold'.",
            ev_agg
          ),
          call. = FALSE
        )
      }
      agg_mode <- ev_agg
    }
  }
  if (!is.null(obs_fit)) {
    fit_agg <- obs_fit$provenance$auc_aggregation %||% obs_fit$provenance$aggregation
    if (!is.null(fit_agg) && nzchar(as.character(fit_agg))) {
      fit_agg <- as.character(fit_agg)[1L]
      if (!is.null(obs_eval) && !identical(fit_agg, agg_mode)) {
        stop(
          sprintf(
            "Mixed AUC aggregation detected between `obs_fit` ('%s') and `obs_eval` ('%s'); cannot compute calibrated cAUC across mismatched aggregations.",
            fit_agg,
            agg_mode
          ),
          call. = FALSE
        )
      }
      if (fit_agg %in% c("pooled_oof", "mean_fold")) agg_mode <- fit_agg
    }
    if (inherits(obs_fit, "esm_multi_fit")) {
      first_fit <- obs_fit$fits[[1L]]
      if (is.null(folds)) {
        folds <- first_fit$folds
      } else {
        if (!inherits(folds, "esm_folds")) {
          stop("`folds` must be an `esm_folds` object.", call. = FALSE)
        }
        .fesm_assert_folds_match(first_fit$folds, folds, "obs_fit$fits[[1]]$folds", "folds")
      }
      for (fnm in names(obs_fit$fits)) {
        .fesm_assert_folds_match(
          obs_fit$fits[[fnm]]$folds,
          folds,
          sprintf("obs_fit$fits[['%s']]$folds", fnm),
          "folds"
        )
      }
      obs_aucs <- vapply(
        obs_fit$fits,
        function(f) as.numeric(esm_evaluate(f)$metrics$AUC[1L]),
        numeric(1)
      )
      names(obs_aucs) <- names(obs_fit$fits)
    } else if (inherits(obs_fit, "esm_fit") || inherits(obs_fit, "esm_ensemble")) {
      if (is.null(folds)) {
        folds <- obs_fit$folds
      } else {
        if (!inherits(folds, "esm_folds")) {
          stop("`folds` must be an `esm_folds` object.", call. = FALSE)
        }
        .fesm_assert_folds_match(obs_fit$folds, folds, "obs_fit$folds", "folds")
      }
      if (!is.null(obs_eval) && inherits(obs_eval, "esm_eval")) {
        ev_fp <- obs_eval$provenance$fold_provenance$fold_fingerprint %||% NULL
        if (!is.null(ev_fp) && !identical(ev_fp, .fesm_folds_provenance(folds)$fold_fingerprint)) {
          stop(
            "Fold provenance mismatch between `obs_eval` and `obs_fit$folds`; observed and geographic models must share identical CV partitions.",
            call. = FALSE
          )
        }
      }
      ev0 <- if (!is.null(obs_eval) && inherits(obs_eval, "esm_eval")) {
        obs_eval
      } else {
        esm_evaluate(obs_fit)
      }
      nm <- if (inherits(obs_fit, "esm_ensemble")) "ensemble" else as.character(obs_fit$algorithm)
      obs_aucs <- stats::setNames(as.numeric(ev0$metrics$AUC[1L]), nm)
    } else {
      stop("`obs_fit` must be an `esm_fit`, `esm_ensemble`, or `esm_multi_fit`.", call. = FALSE)
    }
  } else if (!is.null(obs_eval)) {
    if (is.null(folds)) {
      stop(
        "Summary-only `obs_eval` without `obs_fit` requires explicit matching `folds` so geographic and observed evaluations share identical partitions.",
        call. = FALSE
      )
    }
    if (!inherits(obs_eval, "esm_eval")) {
      stop("`obs_eval` must be an `esm_eval` object.", call. = FALSE)
    }
    if (!inherits(folds, "esm_folds")) {
      stop("`folds` must be an `esm_folds` object.", call. = FALSE)
    }
    ev_fp <- obs_eval$provenance$fold_provenance$fold_fingerprint %||% NULL
    if (is.null(ev_fp)) {
      stop(
        "Summary-only `obs_eval` lacks verifiable fold provenance (`provenance$fold_provenance`); pass `obs_fit` or evaluate with `esm_evaluate(obs_fit)` so observed and geographic folds are guaranteed identical.",
        call. = FALSE
      )
    }
    sup_fp <- .fesm_folds_provenance(folds)$fold_fingerprint
    if (!identical(ev_fp, sup_fp)) {
      stop(
        "Fold provenance mismatch between summary-only `obs_eval` and supplied `folds`; calibrated cAUC requires identical train/test/excluded partitions.",
        call. = FALSE
      )
    }
    obs_aucs <- stats::setNames(as.numeric(obs_eval$metrics$AUC[1L]), "observed")
  } else {
    if (is.null(folds)) {
      stop("Supply `obs_fit` or `folds` to evaluate geographic null baselines.", call. = FALSE)
    }
    obs_aucs <- stats::setNames(NA_real_, "geo_only")
  }
  if (!inherits(folds, "esm_folds")) {
    stop("`folds` must be an `esm_folds` object.", call. = FALSE)
  }

  # Auto-detect coordinate system
  if (is.null(is_lonlat)) {
    if (!is.null(env_raster) && inherits(env_raster, "SpatRaster")) {
      is_lonlat <- isTRUE(terra::is.lonlat(env_raster))
    } else if (!is.null(folds$provenance$is_lonlat)) {
      is_lonlat <- isTRUE(folds$provenance$is_lonlat)
    } else if (!is.null(dataset$provenance$is_lonlat)) {
      is_lonlat <- isTRUE(dataset$provenance$is_lonlat)
    } else {
      is_lonlat <- FALSE
    }
  }
  is_lonlat <- isTRUE(is_lonlat)
  dist_unit <- if (is_lonlat) "metres_haversine_6378137" else "crs_units_planar"

  coords <- dataset$coords
  all_x <- as.numeric(coords$x)
  all_y <- as.numeric(coords$y)
  y_bin <- as.integer(dataset$y)
  n_obs <- length(y_bin)

  if (method == "conv_hull") {
    .fesm_check_convhull_lonlat(all_x[y_bin == 1L], is_lonlat)
  }

  predict_geo_once <- function(tr_rows, q_x, q_y) {
    tr_p <- tr_rows[y_bin[tr_rows] == 1L]
    if (length(tr_p) < 1L) {
      return(rep(NA_real_, length(q_x)))
    }
    if (method == "geo_dist") {
      geo_dist_predict_cpp(
        all_x[tr_p],
        all_y[tr_p],
        q_x,
        q_y,
        scale = as.numeric(scale),
        is_lonlat = is_lonlat,
        earth_radius_m = earth_r,
        n_threads = nt
      )$pred
    } else if (method == "geo_idw") {
      geo_idw_predict_cpp(
        all_x[tr_rows],
        all_y[tr_rows],
        y_bin[tr_rows],
        q_x,
        q_y,
        idp = as.numeric(idp),
        max_nbrs = as.integer(max_nbrs),
        is_lonlat = is_lonlat,
        earth_radius_m = earth_r,
        n_threads = nt
      )
    } else if (method == "circles") {
      rad <- if (!is.null(circle_radius_m)) {
        as.numeric(circle_radius_m)
      } else {
        geo_circles_radius_cpp(
          all_x[tr_p],
          all_y[tr_p],
          is_lonlat = is_lonlat,
          earth_radius_m = earth_r
        )
      }
      if (!is.finite(rad) || rad <= 0) {
        return(rep(NA_real_, length(q_x)))
      }
      geo_circles_predict_cpp(
        all_x[tr_p],
        all_y[tr_p],
        q_x,
        q_y,
        radius_m = rad,
        is_lonlat = is_lonlat,
        earth_radius_m = earth_r,
        n_threads = nt
      )
    } else {
      .fesm_check_convhull_lonlat(all_x[tr_p], is_lonlat)
      ch <- geo_convhull_predict_cpp(all_x[tr_p], all_y[tr_p], q_x, q_y, n_threads = nt)
      ch$pred
    }
  }

  # Strict 3-state fold replay (-1 excluded, 0 test, 1 train) across all PA replicates!
  oof_sum <- numeric(n_obs)
  oof_cnt <- integer(n_obs)
  fold_rows <- list()

  for (r in seq_len(folds$n_replicates)) {
    st <- .fesm_fold_state_mat(folds, r)
    rows <- attr(st, "row_idx")
    if (is.null(rows)) {
      rows <- which(dataset$pa_table[, r])
    }
    for (s in seq_len(ncol(st))) {
      tr_rows <- rows[st[, s] == 1L]
      te_rows <- rows[st[, s] == 0L]
      if (!length(tr_rows) || !length(te_rows)) {
        next
      }
      tr_pres <- tr_rows[y_bin[tr_rows] == 1L]
      te_pres <- te_rows[y_bin[te_rows] == 1L]
      te_abs <- te_rows[y_bin[te_rows] == 0L]
      if (!length(tr_pres)) {
        next
      }

      pr_te <- predict_geo_once(tr_rows, all_x[te_rows], all_y[te_rows])
      ok_p <- is.finite(pr_te)
      if (any(ok_p)) {
        oof_sum[te_rows[ok_p]] <- oof_sum[te_rows[ok_p]] + pr_te[ok_p]
        oof_cnt[te_rows[ok_p]] <- oof_cnt[te_rows[ok_p]] + 1L
      }

      # Exact fold SSB (mean min dist test pres -> train pres / test abs -> train pres)
      dp_f <- if (length(te_pres) > 0L) {
        mean(
          geo_dist_predict_cpp(
            all_x[tr_pres],
            all_y[tr_pres],
            all_x[te_pres],
            all_y[te_pres],
            scale = as.numeric(scale),
            is_lonlat = is_lonlat,
            earth_radius_m = earth_r,
            n_threads = 1L
          )$min_dist
        )
      } else {
        NA_real_
      }
      da_f <- if (length(te_abs) > 0L) {
        mean(
          geo_dist_predict_cpp(
            all_x[tr_pres],
            all_y[tr_pres],
            all_x[te_abs],
            all_y[te_abs],
            scale = as.numeric(scale),
            is_lonlat = is_lonlat,
            earth_radius_m = earth_r,
            n_threads = 1L
          )$min_dist
        )
      } else {
        NA_real_
      }
      ssb_f <- if (is.finite(dp_f) && is.finite(da_f) && da_f > 0) dp_f / da_f else NA_real_

      auc_f <- if (length(unique(y_bin[te_rows[ok_p]])) == 2L) {
        .fastesm_auc(y_bin[te_rows[ok_p]], pr_te[ok_p])
      } else {
        NA_real_
      }

      fold_rows[[length(fold_rows) + 1L]] <- data.frame(
        replicate = as.integer(r),
        split = as.integer(s),
        n_train_p = length(tr_pres),
        n_test_p = length(te_pres),
        n_test_a = length(te_abs),
        AUC_geo = auc_f,
        Dp = dp_f,
        Da = da_f,
        SSB = ssb_f,
        stringsAsFactors = FALSE
      )
    }
  }

  fold_df <- if (length(fold_rows) > 0L) do.call(rbind, fold_rows) else data.frame()
  rownames(fold_df) <- NULL
  oof_geo <- ifelse(oof_cnt > 0L, oof_sum / oof_cnt, NA_real_)
  ok_oof <- is.finite(oof_geo)
  auc_geo_pooled <- if (any(ok_oof) && length(unique(y_bin[ok_oof])) == 2L) {
    .fastesm_auc(y_bin[ok_oof], oof_geo[ok_oof])
  } else {
    NA_real_
  }
  auc_geo_fold_mean <- if (nrow(fold_df) > 0L && any(is.finite(fold_df$AUC_geo))) {
    mean(fold_df$AUC_geo[is.finite(fold_df$AUC_geo)])
  } else {
    NA_real_
  }

  auc_geo_use <- if (agg_mode == "pooled_oof") auc_geo_pooled else auc_geo_fold_mean
  geo_adj <- if (isTRUE(clamp_null) && is.finite(auc_geo_use)) {
    max(0.5, auc_geo_use)
  } else {
    auc_geo_use
  }

  dp_mean <- if (nrow(fold_df) > 0L && any(is.finite(fold_df$Dp))) {
    mean(fold_df$Dp[is.finite(fold_df$Dp)])
  } else {
    NA_real_
  }
  da_mean <- if (nrow(fold_df) > 0L && any(is.finite(fold_df$Da))) {
    mean(fold_df$Da[is.finite(fold_df$Da)])
  } else {
    NA_real_
  }
  ssb_overall <- if (is.finite(dp_mean) && is.finite(da_mean) && da_mean > 0) {
    dp_mean / da_mean
  } else {
    NA_real_
  }

  sum_df <- data.frame(
    algorithm = names(obs_aucs),
    AUC_model = as.numeric(obs_aucs),
    AUC_geo = rep(auc_geo_use, length(obs_aucs)),
    AUC_geo_fold = rep(auc_geo_fold_mean, length(obs_aucs)),
    cAUC = as.numeric(obs_aucs) + 0.5 - geo_adj,
    cAUC_unclamped = as.numeric(obs_aucs) + 0.5 - auc_geo_use,
    SSB = rep(ssb_overall, length(obs_aucs)),
    Dp = rep(dp_mean, length(obs_aucs)),
    Da = rep(da_mean, length(obs_aucs)),
    aggregation = rep(agg_mode, length(obs_aucs)),
    stringsAsFactors = FALSE
  )
  rownames(sum_df) <- NULL

  # Optional full-data SpatRaster projection
  proj_r <- NULL
  if (!is.null(env_raster)) {
    if (!inherits(env_raster, "SpatRaster")) {
      stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
    }
    r1 <- env_raster[[1L]]
    vals1 <- terra::values(r1, mat = FALSE)
    vc <- which(is.finite(vals1))
    xy_r <- terra::xyFromCell(r1, vc)
    pr_r <- predict_geo_once(seq_len(n_obs), as.numeric(xy_r[, 1L]), as.numeric(xy_r[, 2L]))
    out_v <- rep(NA_real_, terra::ncell(r1))
    out_v[vc] <- pr_r
    proj_r <- terra::rast(r1)
    terra::values(proj_r) <- out_v
    names(proj_r) <- paste0("geo_", method)
  }

  ssb_info <- list(
    SSB = ssb_overall,
    Dp = dp_mean,
    Da = da_mean,
    distance_unit = dist_unit,
    n_splits = nrow(fold_df)
  )

  out <- structure(
    list(
      summary = sum_df,
      fold_metrics = fold_df,
      oof_geo = oof_geo,
      ssb = ssb_info,
      projection = proj_r,
      provenance = list(
        stage = "geo_null",
        null_family = "geographic",
        method = method,
        clamp_null = isTRUE(clamp_null),
        scale = as.numeric(scale),
        idp = as.numeric(idp),
        max_nbrs = as.integer(max_nbrs),
        is_lonlat = is_lonlat,
        distance_unit = dist_unit,
        aggregation = agg_mode
      )
    ),
    class = "esm_geo_null"
  )
  .fesm_attach_meta(
    out,
    function_name = "esm_geo_null",
    algorithm = names(obs_aucs),
    engine_used = paste0("geo_", method),
    n_threads = nt,
    null_method = method,
    parity_ref = "Hijmans (2012) / dismo 1.3-16",
    extra = list(
      null_family = "geographic",
      clamp_null = isTRUE(clamp_null),
      distance_unit = dist_unit
    )
  )
}

#' @export
print.esm_geo_null <- function(x, ...) {
  p <- x$provenance
  cat(sprintf(
    "<esm_geo_null> method='%s' | clamp_null=%s | SSB=%.3f (%s)\n",
    p$method,
    p$clamp_null,
    x$ssb$SSB,
    p$distance_unit
  ))
  for (i in seq_len(nrow(x$summary))) {
    r <- x$summary[i, ]
    cat(sprintf(
      "  %-10s: AUC_model=%.3f | AUC_geo=%.3f | cAUC=%.3f (unclamped=%.3f)\n",
      r$algorithm,
      r$AUC_model,
      r$AUC_geo,
      r$cAUC,
      r$cAUC_unclamped
    ))
  }
  invisible(x)
}

#' Pairwise Distance Sampling (`esm_pwd_sample`)
#'
#' Removes spatial sorting bias (`SSB`) from test pseudo-absences via Hijmans
#' (2012) Pairwise Distance Sampling in compiled C++17, aligned with `dismo::pwdSample()`
#' (v1.3-16), with zero `dismo`/`raster`/`sp` dependencies (see also
#' `predicts::pwd_sample()`).
#'
#' Matches each test presence \eqn{p_i} (with distance \eqn{f_i} to nearest
#' training presence) greedily to unused test absence(s) \eqn{a_j} (distance
#' \eqn{s_j} to nearest training presence) satisfying the strict inequality
#' \eqn{|s_j - f_i| < \mathrm{tr} \cdot f_i}. Does not silently skip subsampling
#' when \eqn{\mathrm{SSB} \ge 1}.
#'
#' @param test_pres Test presence coordinates (`data.frame`/`matrix` with `x`/`y`
#'   or `lon`/`lat`, or `terra::SpatVector`).
#' @param test_abs Test absence/background coordinates.
#' @param train_pres Training presence coordinates.
#' @param tr Relative distance tolerance (default `0.33`, matching `dismo::pwdSample()`).
#' @param nearest Logical; if `TRUE` (default), pick the closest-matching
#'   eligible absence; if `FALSE`, pick uniformly at random among eligible
#'   absences.
#' @param n_pairs Number of greedy passes / absences per test presence (default `1L`).
#' @param is_lonlat Logical indicating geographic lon/lat coordinates (auto-detected
#'   from `SpatVector` if `NULL`; defaults to `FALSE` for plain tables).
#' @param order Optional integer permutation of `1:nrow(test_pres)` specifying the
#'   exact greedy traversal order (for deterministic parity testing; `NULL` uses
#'   a deterministic seeded permutation).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_pwd_sample"` containing `$matched_idx`
#'   (`nrow(test_pres) x n_pairs` integer matrix of 1-based indices into
#'   `test_abs`, `NA` for unmatched presences), `$unmatched_pres`, `$ssb_before`,
#'   `$ssb_after`, `$dp_before`, `$da_before`, `$dp_after`, `$da_after`,
#'   `$n_matched`, `$provenance`, and `esmverse_meta_v1`.
#' @references
#' Hijmans, R. J. (2012). Cross-validation of species distribution models:
#' removing spatial sorting bias and calibration with a null model. *Ecology*,
#' 93(3), 679-688. <https://doi.org/10.1890/11-0826.1>.
#' @keywords internal
esm_pwd_sample <- function(
  test_pres,
  test_abs,
  train_pres,
  tr = 0.33,
  nearest = TRUE,
  n_pairs = 1L,
  is_lonlat = NULL,
  order = NULL,
  seed = 1L
) {
  if (!is.numeric(tr) || length(tr) != 1L || !is.finite(tr) || tr <= 0) {
    stop("`tr` must be a single positive finite number.", call. = FALSE)
  }
  n_pairs <- max(1L, as.integer(n_pairs))
  if (is.null(is_lonlat)) {
    if (inherits(test_pres, "SpatVector")) {
      is_lonlat <- isTRUE(terra::is.lonlat(test_pres))
    } else if (inherits(train_pres, "SpatVector")) {
      is_lonlat <- isTRUE(terra::is.lonlat(train_pres))
    } else {
      is_lonlat <- FALSE
    }
  }
  is_lonlat <- isTRUE(is_lonlat)

  fp <- .fesm_parse_xy_plain(test_pres, "test_pres")
  fa <- .fesm_parse_xy_plain(test_abs, "test_abs")
  rp <- .fesm_parse_xy_plain(train_pres, "train_pres")
  np <- nrow(fp)
  if (np < 1L || nrow(fa) < 1L || nrow(rp) < 1L) {
    stop("`test_pres`, `test_abs`, and `train_pres` must each have >= 1 point.", call. = FALSE)
  }

  ord_use <- if (!is.null(order)) {
    o <- as.integer(order)
    if (length(o) != np || !setequal(o, seq_len(np))) {
      stop("`order` must be a permutation of `1:nrow(test_pres)`.", call. = FALSE)
    }
    o
  } else {
    .fesm_with_seed(as.integer(seed), sample.int(np))
  }

  raw <- pwd_sample_cpp(
    fp_x = fp$x,
    fp_y = fp$y,
    fa_x = fa$x,
    fa_y = fa$y,
    rp_x = rp$x,
    rp_y = rp$y,
    order_1b = ord_use,
    tr = as.numeric(tr),
    nearest = isTRUE(nearest),
    n_pairs = n_pairs,
    is_lonlat = is_lonlat,
    earth_radius_m = 6378137.0,
    seed = as.integer(seed)
  )

  mat <- raw$matched
  dp_all <- as.numeric(raw$dp)
  da_all <- as.numeric(raw$da)
  dp_before <- mean(dp_all)
  da_before <- mean(da_all)
  ssb_before <- if (is.finite(da_before) && da_before > 0) dp_before / da_before else NA_real_

  has_any <- apply(!is.na(mat), 1L, any)
  matched_pres <- which(has_any)
  unmatched_pres <- which(!has_any)
  matched_abs <- as.integer(mat[!is.na(mat)])
  dp_after <- if (length(matched_pres) > 0L) mean(dp_all[matched_pres]) else NA_real_
  da_after <- if (length(matched_abs) > 0L) mean(da_all[matched_abs]) else NA_real_
  ssb_after <- if (is.finite(dp_after) && is.finite(da_after) && da_after > 0) {
    dp_after / da_after
  } else {
    NA_real_
  }

  out <- structure(
    list(
      matched_idx = mat,
      matched_pres = matched_pres,
      unmatched_pres = unmatched_pres,
      n_matched = length(matched_abs),
      ssb_before = ssb_before,
      ssb_after = ssb_after,
      dp_before = dp_before,
      da_before = da_before,
      dp_after = dp_after,
      da_after = da_after,
      order_used = ord_use,
      provenance = list(
        stage = "pwd_sample",
        tr = as.numeric(tr),
        nearest = isTRUE(nearest),
        n_pairs = n_pairs,
        is_lonlat = is_lonlat,
        distance_unit = if (is_lonlat) "metres_haversine_6378137" else "crs_units_planar",
        seed = as.integer(seed)
      )
    ),
    class = "esm_pwd_sample"
  )
  .fesm_attach_meta(
    out,
    function_name = "esm_pwd_sample",
    engine_used = "pwd_sample_cpp",
    n_threads = 1L,
    seed = as.integer(seed),
    parity_ref = "Hijmans (2012) / dismo 1.3-16"
  )
}

#' @export
print.esm_pwd_sample <- function(x, ...) {
  cat(sprintf(
    "<esm_pwd_sample> matched=%d pairs (%d/%d presences) | SSB: %.3f -> %.3f (tr=%.2f)\n",
    x$n_matched,
    length(x$matched_pres),
    nrow(x$matched_idx),
    x$ssb_before,
    x$ssb_after,
    x$provenance$tr
  ))
  invisible(x)
}
