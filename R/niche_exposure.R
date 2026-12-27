# Internal helper: exact weighted empirical quantile (monotonic, weight-scale invariant)
.fesm_weighted_quantile <- function(x, w, prob) {
  ok <- is.finite(x) & is.finite(w) & (w > 0)
  if (!any(ok)) return(NA_real_)
  xv <- x[ok]; wv <- w[ok]
  ord <- order(xv)
  xv <- xv[ord]; wv <- wv[ord]
  tw <- sum(wv)
  if (!is.finite(tw) || tw <= 0) return(NA_real_)
  if (length(xv) == 1L) return(xv[1L])
  if (prob >= 1.0) return(xv[length(xv)])
  cw <- cumsum(wv)
  p_mid <- (cw - 0.5 * wv) / tw
  stats::approx(x = p_mid, y = xv, xout = prob, rule = 2L, ties = "ordered")$y
}

# Internal helper: build regularized SPD inverse + upper Cholesky factor R (R^T R = A)
.fesm_metric_cholesky <- function(S_w, sd_cur, metric, ridge, scale = TRUE, cnfa_sf = NULL, cnfa_sdg = NULL) {
  P <- length(sd_cur)
  if (metric == "euclidean") {
    if (isTRUE(scale)) {
      inv_v <- 1.0 / pmax(1e-12, sd_cur)^2
    } else {
      inv_v <- rep(1.0, P)
    }
    A <- diag(inv_v, nrow = P, ncol = P)
    R <- diag(sqrt(inv_v), nrow = P, ncol = P)
    return(list(A = A, R = R, S_reg = diag(1.0 / inv_v, nrow = P, ncol = P)))
  }

  if (metric == "cnfa") {
    sf <- pmax(1e-12, as.numeric(cnfa_sf))
    sg <- pmax(1e-12, as.numeric(cnfa_sdg))
    inv_v <- sf / (sg^2)
    A <- diag(inv_v, nrow = P, ncol = P)
    R <- diag(sqrt(inv_v), nrow = P, ncol = P)
    return(list(A = A, R = R, S_reg = diag(1.0 / inv_v, nrow = P, ncol = P)))
  }

  # Mahalanobis: A = (S_w + ridge * tr_scale * I)^{-1}
  S <- 0.5 * (S_w + t(S_w))
  tr_scale <- max(1.0, mean(diag(S), na.rm = TRUE))
  S_reg <- S + diag(max(0.0, as.numeric(ridge)) * tr_scale, nrow = P, ncol = P)
  U <- tryCatch(chol(S_reg), error = function(e) {
    S_reg2 <- S + diag(max(1e-6, as.numeric(ridge)) * tr_scale, nrow = P, ncol = P)
    S_reg <<- S_reg2
    chol(S_reg2)
  })
  # U^T U = S_reg => S_reg^{-1} = U^{-1} (U^{-1})^T
  # We want R^T R = A = S_reg^{-1}; let L_inv = t(backsolve(U, I)) so L_inv^T L_inv = S_reg^{-1},
  # or directly chol(A) which is exact upper triangular!
  U_inv <- backsolve(U, diag(1.0, nrow = P, ncol = P))
  A <- tcrossprod(U_inv)
  A <- 0.5 * (A + t(A))
  R <- tryCatch(chol(A), error = function(e) {
    diag(A) <- diag(A) + 1e-12
    chol(A)
  })
  list(A = A, R = R, S_reg = S_reg)
}

.fesm_lovo_displacement <- function(delta, weights, displacement, mc) {
  P <- ncol(delta)
  diagonal <- diag(mc$A)
  well_conditioned <- P > 1L && all(is.finite(diagonal) & diagonal > 0) &&
    isTRUE(rcond(mc$S_reg, norm = "O") > .Machine$double.eps)
  if (well_conditioned) {
    # The Schur complement gives the drop in squared distance for each variable.
    # All variables share one matrix product per tile of occupied cells.
    tile_rows <- 8192L
    starts <- seq.int(1L, nrow(delta), by = tile_rows)
    weighted_drops <- matrix(0, nrow = length(starts), ncol = P)
    for (tile in seq_along(starts)) {
      rows <- seq.int(starts[tile], min(nrow(delta), starts[tile] + tile_rows - 1L))
      projected <- delta[rows, , drop = FALSE] %*% mc$A
      weighted_drops[tile, ] <- colSums((projected * projected) * weights[rows])
    }
    return(colSums(weighted_drops) / diagonal)
  }

  # Retain the principal-submatrix calculation for numerically singular metrics.
  mean_d2_full <- sum((displacement^2) * weights)
  lovo_drop <- numeric(P)
  for (j in seq_len(P)) {
    if (P == 1L) {
      lovo_drop[j] <- mean_d2_full
    } else {
      idx_m <- setdiff(seq_len(P), j)
      S_sub <- mc$S_reg[idx_m, idx_m, drop = FALSE]
      A_sub <- tryCatch(solve(S_sub), error = function(e) {
        diag(S_sub) <- diag(S_sub) + 1e-6
        solve(S_sub)
      })
      dx_sub <- delta[, idx_m, drop = FALSE]
      d2_sub <- rowSums((dx_sub %*% A_sub) * dx_sub)
      lovo_drop[j] <- max(0.0, mean_d2_full - sum(d2_sub * weights))
    }
  }
  lovo_drop
}

#' C++17 OpenMP Niche-Relative Climatic Exposure Decomposition (`D`, `R`, `C`, `E`)
#'
#' Quantifies projected climate change relative to a species' current climatic
#' niche reference (weighted centroid \eqn{\mu} and empirical \eqn{q}-quantile
#' radial boundary \eqn{B_q} under positive-definite metric \eqn{A}),
#' describing local displacement, radial change and angular residual in the
#' `climniche` geometric framework:
#' - **Climatic Displacement** \eqn{D_i = d_A(f_i, c_i)}: total magnitude of
#'   local climatic change.
#' - **Signed Radial Change** \eqn{R_i = d_A(f_i, \mu) - d_A(c_i, \mu)}:
#'   negative when future climate moves *toward* the species' climatic niche
#'   centre (e.g., cold-edge warming) and positive when moving *away*
#'   (trailing-edge stress).
#' - **Angular Residual** \eqn{C_i = \sqrt{\max(0, D_i^2 - R_i^2)}}.
#'   Its square is \eqn{2 d_A(c_i, \mu) d_A(f_i, \mu) (1 - \cos\theta)}, where
#'   \eqn{\theta} is the angle between the two centred climates in metric \eqn{A}.
#' - **Niche Boundary Exceedance** \eqn{E_i = \max(0, d_A(f_i, \mu) - B_q)}:
#'   distance by which future conditions exceed the species' empirical radial
#'   niche limit (plus net change `exceedance_delta`).
#'
#' Optionally quantifies per-variable leave-one-variable-out squared
#' displacement contributions (`$var_contrib`) and supports multi-species batch
#' `SpatRaster` inputs sharing a single extraction of `env_cur`/`env_fut`.
#'
#' @param env_cur Baseline environmental predictors (`terra::SpatRaster` with
#'   `>= 2` continuous layers, or numeric matrix/`data.frame`).
#' @param env_fut Aligned future environmental predictors (same layers and
#'   geometry as `env_cur`). Named inputs must have matching, unique predictor
#'   names. Two unnamed matrices are matched by column position.
#' @param species Reference species niche definition: an `"esm_cnfa"` object,
#'   an `"esm_fit"` object, a single- or multi-layer `SpatRaster` (binary or
#'   continuous suitability weights), occurrence coordinates (`data.frame` /
#'   `matrix` / `sf`), or a length-`nrow(env_cur)` numeric weight vector.
#'   An `"esm_cnfa"` object supplies the niche reference. Its exposure summary
#'   and boundary use the baseline domain because occupancy weights are unavailable.
#' @param metric Climatic distance metric: `"mahalanobis"` (default; species
#'   weighted covariance), `"cnfa"` (CNFA sensitivity-weighted standardized
#'   metric), or `"euclidean"` (baseline-SD standardized Euclidean).
#' @param boundary_quantile Empirical quantile in `(0, 1]` defining the radial
#'   niche boundary \eqn{B_q} across occupied cells (default `0.95`).
#' @param scale Logical; standardize predictors by baseline domain SD when
#'   `metric = "euclidean"` (default `TRUE`).
#' @param ridge Non-negative diagonal ridge regularization for covariance
#'   inversion (default `1e-6`).
#' @param var_contrib Logical; compute exact leave-one-variable-out squared
#'   displacement contributions per predictor (default `TRUE`).
#' @param make_maps Logical; project spatial exposure `SpatRaster` maps when
#'   `env_cur` is a `SpatRaster` (default `TRUE`).
#' @param map_mask Footprint of projected maps: `"occupied"` (default; cells
#'   with positive species weight), `"valid_species"`, or `"all_valid"`.
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param scale_mode Standardisation reference. `"baseline_domain"` uses
#'   baseline-domain scaling for Euclidean and CNFA metrics and the raw-scale
#'   niche covariance for Mahalanobis. `"species_niche"` uses weighted niche
#'   standard deviations. `"pca_whitened"` uses all principal axes of the
#'   baseline correlation matrix, with a spectral floor for singular axes.
#'   PCA whitening is available for Euclidean and Mahalanobis metrics.
#'
#' @return An object of class `"esm_niche_exposure"` (or
#'   `"esm_niche_exposure_batch"` for multi-layer species stacks) with
#'   `$summary`, `$var_contrib`, `$leverage`, `$maps`, `$values` (matrix mode),
#'   `$centroid`, `$boundary_Bq`, `$metric_matrix`, and `$metadata`.
#'   `$metadata$component_labels` describes the `niche_shift` and
#'   `reconfiguration` output fields.
#'   Leverage divides the weighted mean temporal shift by baseline-domain
#'   spatial SD. A warning flags any variable contributing more than half of
#'   the total absolute standardised shift.
#'   Domain summaries identify their support and report `n_domain` for rows
#'   with finite exposure. Their `n_occupied` is `NA`.
#' @references
#' He, B. (2026). *climniche: Climate Exposure Relative to a Species' Climatic
#' Niche*. R package version 0.3.8.
#' <https://doi.org/10.32614/CRAN.package.climniche>.
#'
#' Rinnan, D. S. & Lawler, J. (2019). Climate-niche factor analysis: a spatial
#' approach to quantifying species vulnerability to climate change. *Ecography*,
#' 42(9), 1494-1503. <https://doi.org/10.1111/ecog.03937>.
#' @export
esm_niche_exposure <- function(env_cur,
                               env_fut,
                               species,
                               metric = c("mahalanobis", "cnfa", "euclidean"),
                               boundary_quantile = 0.95,
                               scale = TRUE,
                               ridge = 1e-6,
                               var_contrib = TRUE,
                               make_maps = TRUE,
                               map_mask = c("occupied", "valid_species", "all_valid"),
                               n_threads = 1L,
                               scale_mode = c("baseline_domain", "species_niche", "pca_whitened")) {
  metric <- match.arg(metric)
  map_mask <- match.arg(map_mask)
  scale_mode <- match.arg(scale_mode)
  if (metric == "cnfa" && scale_mode == "pca_whitened") {
    stop("CNFA sensitivity weights are defined on the original variables. Choose a domain or niche scale.",
         call. = FALSE)
  }
  if (!is.numeric(boundary_quantile) || length(boundary_quantile) != 1L ||
      !is.finite(boundary_quantile) || boundary_quantile <= 0 || boundary_quantile > 1) {
    stop("`boundary_quantile` must be a single finite probability in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) {
    stop("`ridge` must be a single non-negative finite number.", call. = FALSE)
  }
  nt <- .fesm_resolve_threads(n_threads)
  is_rast <- inherits(env_cur, "SpatRaster")
  match_predictors <- function(current, future) {
    if (is.null(current) && is.null(future)) return(invisible(NULL))
    valid_names <- function(x) {
      !is.null(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
    }
    if (!valid_names(current) || !valid_names(future) || !setequal(current, future)) {
      stop("Baseline and future environments must have the same unique predictor names.", call. = FALSE)
    }
  }

  if (is_rast) {
    if (!inherits(env_fut, "SpatRaster") ||
        !terra::compareGeom(env_cur[[1L]], env_fut[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
      stop("`env_fut` must be a `SpatRaster` aligned to `env_cur`.", call. = FALSE)
    }
    var_names <- names(env_cur)
    match_predictors(var_names, names(env_fut))
    r_tmpl <- env_cur[[1L]]
    nc_tot <- terra::ncell(r_tmpl)
    Xc_full <- terra::values(env_cur, mat = TRUE)
    Xf_full <- terra::values(env_fut[[var_names]], mat = TRUE)
    storage.mode(Xc_full) <- "double"
    storage.mode(Xf_full) <- "double"
    ok_cur <- rowSums(!is.finite(Xc_full)) == 0L
    valid_cells <- which(ok_cur)
    if (length(valid_cells) < 3L) stop("Fewer than 3 complete baseline environmental cells.", call. = FALSE)
    Xc <- Xc_full[valid_cells, , drop = FALSE]
    Xf <- Xf_full[valid_cells, , drop = FALSE]
  } else {
    Xc_all <- as.matrix(env_cur)
    Xf_all <- as.matrix(env_fut)
    if (!identical(dim(Xf_all), dim(Xc_all))) {
      stop("`env_fut` dimensions must match `env_cur`.", call. = FALSE)
    }
    storage.mode(Xc_all) <- "double"
    var_names <- colnames(Xc_all)
    match_predictors(var_names, colnames(Xf_all))
    if (is.null(var_names)) {
      var_names <- paste0("V", seq_len(ncol(Xc_all)))
    } else {
      Xf_all <- Xf_all[, var_names, drop = FALSE]
    }
    colnames(Xc_all) <- var_names
    storage.mode(Xf_all) <- "double"
    ok_cur <- rowSums(!is.finite(Xc_all)) == 0L
    valid_cells <- which(ok_cur)
    if (length(valid_cells) < 3L) stop("Fewer than 3 complete baseline environmental rows.", call. = FALSE)
    Xc <- Xc_all[valid_cells, , drop = FALSE]
    Xf <- Xf_all[valid_cells, , drop = FALSE]
    r_tmpl <- NULL
    nc_tot <- nrow(Xc_all)
  }

  P <- ncol(Xc)
  if (P < 1L) stop("`env_cur` must have at least 1 continuous predictor.", call. = FALSE)
  spatial_sd <- apply(Xc, 2L, stats::sd)
  sd_cur <- spatial_sd
  sd_cur[!is.finite(sd_cur) | sd_cur <= 0] <- 1.0

  pca_transform <- NULL
  if (scale_mode == "pca_whitened" && (metric != "euclidean" || isTRUE(scale))) {
    baseline_scaled <- sweep(Xc, 2L, sd_cur, "/")
    axes <- eigen(stats::cov(baseline_scaled), symmetric = TRUE)
    eigen_floor <- max(ridge, 1e-12) * max(1, axes$values[1L])
    pca_transform <- sweep(t(axes$vectors), 1L, sqrt(pmax(eigen_floor, axes$values)), "/")
    pca_transform <- sweep(pca_transform, 2L, sd_cur, "/")
  }

  # Core solver operating on pre-extracted Xc / Xf + weight vector sw (length = nrow(Xc))
  run_one <- function(sw, sp_valid, cnfa_obj = NULL, pre_mu = NULL, pre_Sw = NULL) {
    if (is.null(pre_mu)) {
      pos <- is.finite(sw) & sw > 0
      if (sum(pos) < 2L) stop("`esm_niche_exposure()` requires at least 2 occupied cells/rows with positive weights.", call. = FALSE)
      w_pos <- sw[pos]
      w_norm <- w_pos / sum(w_pos)
      X_pos <- Xc[pos, , drop = FALSE]
      mu <- as.numeric(colSums(X_pos * w_norm))
      names(mu) <- var_names
      dx <- sweep(X_pos, 2L, mu, "-")
      S_w <- crossprod(dx * sqrt(w_norm))
      rownames(S_w) <- colnames(S_w) <- var_names
    } else {
      mu <- as.numeric(pre_mu); names(mu) <- var_names
      S_w <- pre_Sw
      pos <- is.finite(sw) & sw > 0
      w_pos <- if (any(pos)) sw[pos] else rep(1.0, nrow(Xc))
      w_norm <- w_pos / sum(w_pos)
    }

    cnfa_sf <- NULL; cnfa_sdg <- NULL
    if (metric == "cnfa") {
      if (!is.null(cnfa_obj)) {
        cnfa_sf  <- cnfa_obj$s_factor[var_names]
        cnfa_sdg <- cnfa_obj$sd_g[var_names]
      } else {
        if (!exists("esm_cnfa", mode = "function")) {
          stop("`esm_cnfa()` is required when `metric = 'cnfa'` and `species` is not an `esm_cnfa` object.", call. = FALSE)
        }
        c_fit <- esm_cnfa(env_cur = Xc, species = sw, env_fut = NULL, make_maps = FALSE, n_threads = nt)
        cnfa_sf  <- c_fit$s_factor[var_names]
        cnfa_sdg <- c_fit$sd_g[var_names]
      }
    }

    reference_sd <- sd_cur
    metric_transform <- pca_transform
    if (scale_mode == "species_niche") {
      reference_sd <- sqrt(pmax(diag(S_w), 0))
      reference_sd[!is.finite(reference_sd) | reference_sd <= 0] <- 1
      cnfa_sdg <- reference_sd
      if (metric == "mahalanobis") {
        metric_transform <- diag(1 / reference_sd, nrow = P)
      }
    }

    working_covariance <- S_w
    if (!is.null(metric_transform)) {
      reference_sd <- rep(1, P)
      working_covariance <- metric_transform %*% S_w %*% t(metric_transform)
    }
    mc <- .fesm_metric_cholesky(working_covariance, sd_cur = reference_sd, metric = metric, ridge = ridge,
                                scale = scale, cnfa_sf = cnfa_sf, cnfa_sdg = cnfa_sdg)
    if (!is.null(metric_transform)) {
      mc$A <- crossprod(metric_transform, mc$A %*% metric_transform)
      mc$A <- 0.5 * (mc$A + t(mc$A))
      mc$R <- chol(mc$A)
      mc$S_reg <- chol2inv(mc$R)
    }
    R_chol <- mc$R
    A_mat  <- mc$A
    rownames(A_mat) <- colnames(A_mat) <- var_names

    # Baseline radial distances on occupied support -> weighted boundary B_q
    if (any(pos)) {
      dx_occ <- sweep(Xc[pos, , drop = FALSE], 2L, mu, "-")
      d0_occ <- sqrt(pmax(0.0, rowSums((dx_occ %*% A_mat) * dx_occ)))
      Bq <- .fesm_weighted_quantile(d0_occ, sw[pos], prob = boundary_quantile)
    } else {
      dx_all <- sweep(Xc, 2L, mu, "-")
      d0_all <- sqrt(pmax(0.0, rowSums((dx_all %*% A_mat) * dx_all)))
      Bq <- as.numeric(stats::quantile(d0_all[is.finite(d0_all)], probs = boundary_quantile, names = FALSE))
    }
    if (!is.finite(Bq) || Bq < 0) Bq <- 0.0

    # Evaluate radial change and angular residual across valid baseline rows.
    cpp_res <- niche_exposure_cpp(
      X_cur = Xc, X_fut = Xf, mu = mu, R_chol = R_chol,
      boundary_Bq = Bq, n_threads = nt
    )

    # A standalone CENFA reference supports domain summaries without occupancy weights.
    domain_only <- !any(pos)
    eval_mask <- is.finite(cpp_res$displacement) & (domain_only | pos)
    w_ev <- if (domain_only) rep(1.0, sum(eval_mask)) else sw[eval_mask]
    w_ev_n <- if (sum(w_ev) > 0) w_ev / sum(w_ev) else rep(1.0 / length(w_ev), length(w_ev))

    D_ev <- cpp_res$displacement[eval_mask]
    R_ev <- cpp_res$niche_shift[eval_mask]
    C_ev <- cpp_res$reconfiguration[eval_mask]
    E_ev <- cpp_res$exceedance[eval_mask]
    Ed_ev <- cpp_res$exceedance_delta[eval_mask]

    dX_ev <- Xf[eval_mask, , drop = FALSE] - Xc[eval_mask, , drop = FALSE]
    temporal_shift <- if (any(eval_mask)) colSums(dX_ev * w_ev_n) else rep(NA_real_, P)
    standard_shift <- temporal_shift / spatial_sd
    standard_shift[which(temporal_shift == 0 & spatial_sd == 0)] <- 0
    absolute_shift <- abs(standard_shift)
    share_pct <- rep(NA_real_, P)
    if (any(is.infinite(absolute_shift))) {
      share_pct <- 100 * is.infinite(absolute_shift) / sum(is.infinite(absolute_shift))
    } else if (any(eval_mask)) {
      shift_sum <- sum(absolute_shift)
      share_pct <- if (shift_sum > 0) 100 * absolute_shift / shift_sum else rep(0, P)
    }
    leverage <- data.frame(
      variable = var_names,
      temporal_shift = unname(temporal_shift),
      spatial_sd = unname(spatial_sd),
      temporal_shift_over_spatial_sd = unname(standard_shift),
      leverage_share_pct = unname(share_pct)
    )
    dominant <- which(share_pct > 50)
    if (length(dominant)) {
      warning(sprintf(
        "Predictor '%s' accounts for %.1f%% of the total absolute temporal shift scaled by baseline spatial SD.",
        var_names[dominant], share_pct[dominant]
      ), call. = FALSE)
    }

    wmean <- function(v) if (length(v) > 0L) sum(v * w_ev_n) else NA_real_
    wmed  <- function(v) if (length(v) > 0L) .fesm_weighted_quantile(v, w_ev_n, 0.5) else NA_real_

    sum_df <- data.frame(
      metric                = metric,
      n_occupied            = if (domain_only) NA_integer_ else as.integer(sum(eval_mask)),
      boundary_Bq           = Bq,
      mean_displacement     = wmean(D_ev),
      median_displacement   = wmed(D_ev),
      mean_niche_shift      = wmean(R_ev),
      median_niche_shift    = wmed(R_ev),
      mean_reconfiguration  = wmean(C_ev),
      median_reconfiguration = wmed(C_ev),
      mean_exceedance       = wmean(E_ev),
      mean_exceedance_delta = wmean(Ed_ev),
      pct_moving_away       = if (length(R_ev) > 0L) 100.0 * sum(w_ev_n[R_ev > 0]) else NA_real_,
      pct_moving_toward     = if (length(R_ev) > 0L) 100.0 * sum(w_ev_n[R_ev < 0]) else NA_real_,
      pct_exceeding         = if (length(E_ev) > 0L) 100.0 * sum(w_ev_n[E_ev > 0]) else NA_real_,
      stringsAsFactors      = FALSE
    )

    # Exact leave-one-variable-out squared displacement contribution per predictor
    vc_df <- NULL
    if (isTRUE(var_contrib) && sum(eval_mask) > 0L) {
      lovo_drop <- .fesm_lovo_displacement(dX_ev, w_ev_n, D_ev, mc)
      tot_drop <- sum(lovo_drop)
      rel_sh <- if (tot_drop > 0) 100.0 * lovo_drop / tot_drop else rep(0.0, P)
      m_shift <- as.numeric(colSums(dX_ev * w_ev_n)) / sd_cur
      vc_df <- data.frame(
        variable           = var_names,
        lovo_d2_drop       = lovo_drop,
        lovo_rel_share_pct = rel_sh,
        mean_std_shift     = m_shift,
        abs_mean_std_shift = abs(m_shift),
        stringsAsFactors   = FALSE
      )
      vc_df <- vc_df[order(-vc_df$lovo_d2_drop), , drop = FALSE]
      rownames(vc_df) <- NULL
    }

    effective_map_mask <- if (domain_only) "all_valid" else map_mask
    if (domain_only) {
      sum_df$support <- "baseline_domain"
      sum_df$n_domain <- as.integer(sum(eval_mask))
    }
    maps_r <- NULL
    vals_df <- NULL
    if (is_rast && isTRUE(make_maps)) {
      keep_m <- switch(effective_map_mask,
        occupied      = pos,
        valid_species = sp_valid,
        all_valid     = rep(TRUE, nrow(Xc))
      )
      mk_r <- function(v, nm) {
        full <- rep(NA_real_, nc_tot)
        full[valid_cells[keep_m]] <- v[keep_m]
        r <- terra::rast(r_tmpl); terra::values(r) <- full; names(r) <- nm; r
      }
      maps_r <- c(
        mk_r(cpp_res$displacement,     "displacement"),
        mk_r(cpp_res$niche_shift,      "niche_shift"),
        mk_r(cpp_res$reconfiguration,  "reconfiguration"),
        mk_r(cpp_res$exceedance,       "exceedance"),
        mk_r(cpp_res$exceedance_delta, "exceedance_delta")
      )
    } else if (!is_rast) {
      vals_df <- data.frame(
        displacement     = rep(NA_real_, nc_tot),
        niche_shift      = rep(NA_real_, nc_tot),
        reconfiguration  = rep(NA_real_, nc_tot),
        exceedance       = rep(NA_real_, nc_tot),
        exceedance_delta = rep(NA_real_, nc_tot),
        dist_cur         = rep(NA_real_, nc_tot),
        dist_fut         = rep(NA_real_, nc_tot),
        stringsAsFactors = FALSE
      )
      vals_df$displacement[valid_cells]     <- cpp_res$displacement
      vals_df$niche_shift[valid_cells]      <- cpp_res$niche_shift
      vals_df$reconfiguration[valid_cells]  <- cpp_res$reconfiguration
      vals_df$exceedance[valid_cells]       <- cpp_res$exceedance
      vals_df$exceedance_delta[valid_cells] <- cpp_res$exceedance_delta
      vals_df$dist_cur[valid_cells]         <- cpp_res$dist_cur
      vals_df$dist_fut[valid_cells]         <- cpp_res$dist_fut
    }

    structure(list(
      summary       = sum_df,
      var_contrib   = vc_df,
      leverage      = leverage,
      maps          = maps_r,
      values        = vals_df,
      centroid      = mu,
      boundary_Bq   = Bq,
      metric_matrix = A_mat,
      metadata      = list(
        metric = metric, boundary_quantile = boundary_quantile,
        scale = isTRUE(scale), scale_mode = scale_mode, ridge = ridge, map_mask = effective_map_mask,
        n_valid_cells = nrow(Xc), n_vars = P,
        component_labels = c(niche_shift = "signed radial change", reconfiguration = "angular residual")
      )
    ), class = "esm_niche_exposure")
  }

  # Helper to extract cell weight vector on raster mode
  resolve_rast_weights <- function(sp_in) {
    sw_full <- rep(0.0, nc_tot)
    sp_valid_full <- rep(TRUE, nc_tot)
    if (inherits(sp_in, "SpatRaster")) {
      sp_r <- sp_in[[1L]]
      if (!terra::compareGeom(r_tmpl, sp_r, lyrs = FALSE, stopOnError = FALSE)) {
        sp_r <- terra::project(sp_r, r_tmpl, method = "near")
      }
      sv <- as.numeric(terra::values(sp_r, mat = FALSE))
      sp_valid_full <- is.finite(sv)
      sw_full <- ifelse(is.finite(sv) & sv > 0, sv, 0.0)
    } else if (inherits(sp_in, "esm_fit")) {
      xy_s <- sp_in$pres_xy
      if (!is.null(sp_in$cal_coords) && length(sp_in$y) == nrow(sp_in$cal_coords)) {
        xy_s <- sp_in$cal_coords[which(sp_in$y == 1L), , drop = FALSE]
      }
      if (is.null(xy_s)) stop("`esm_fit` does not expose calibration presence coordinates.", call. = FALSE)
      xy_m <- as.matrix(xy_s[, 1:2, drop = FALSE])
      cs <- terra::cellFromXY(r_tmpl, xy_m)
      cs <- cs[is.finite(cs) & cs >= 1L & cs <= nc_tot]
      sw_full <- as.numeric(tabulate(cs, nbins = nc_tot))
    } else if (inherits(sp_in, "sf") || inherits(sp_in, "sfc")) {
      sv_v <- terra::project(terra::vect(sp_in), terra::crs(r_tmpl))
      cs <- terra::cells(r_tmpl, sv_v)[, "cell"]
      cs <- cs[is.finite(cs) & cs >= 1L & cs <= nc_tot]
      sw_full <- as.numeric(tabulate(cs, nbins = nc_tot))
    } else if (is.data.frame(sp_in) || is.matrix(sp_in)) {
      xy_m <- as.matrix(sp_in[, 1:2, drop = FALSE])
      cs <- terra::cellFromXY(r_tmpl, xy_m)
      cs <- cs[is.finite(cs) & cs >= 1L & cs <= nc_tot]
      sw_full <- as.numeric(tabulate(cs, nbins = nc_tot))
    } else if (is.numeric(sp_in) && length(sp_in) == nc_tot) {
      sp_valid_full <- is.finite(sp_in)
      sw_full <- ifelse(is.finite(sp_in) & sp_in > 0, as.numeric(sp_in), 0.0)
    } else {
      stop("Unsupported `species` input for `esm_niche_exposure()`.", call. = FALSE)
    }
    list(sw = sw_full[valid_cells], sp_valid = sp_valid_full[valid_cells])
  }

  # Dispatch: esm_cnfa object
  if (inherits(species, "esm_cnfa")) {
    # Recover raw-scale covariance from standardized CENFA Rs (cov_species) and sd_g
    sd_g <- as.numeric(species$sd_g[var_names])
    S_raw <- species$cov_species[var_names, var_names, drop = FALSE] * outer(sd_g, sd_g)
    mu_raw <- as.numeric(species$mu_s[var_names])
    return(run_one(sw = rep(0.0, nrow(Xc)), sp_valid = rep(TRUE, nrow(Xc)),
                   cnfa_obj = species, pre_mu = mu_raw, pre_Sw = S_raw))
  }

  # Dispatch: multi-layer SpatRaster batch (shares ONE extraction of env_cur / env_fut!)
  if (is_rast && inherits(species, "SpatRaster") && terra::nlyr(species) > 1L) {
    sp_names <- names(species)
    if (is.null(sp_names) || any(!nzchar(sp_names))) sp_names <- paste0("sp_", seq_len(terra::nlyr(species)))
    res_list <- vector("list", length(sp_names))
    names(res_list) <- sp_names
    sum_rows <- vector("list", length(sp_names))
    for (k in seq_along(sp_names)) {
      wk <- resolve_rast_weights(species[[k]])
      rk <- run_one(wk$sw, wk$sp_valid)
      res_list[[k]] <- rk
      sum_rows[[k]] <- cbind(data.frame(species = sp_names[k], stringsAsFactors = FALSE), rk$summary)
    }
    return(structure(list(
      results = res_list,
      summary = do.call(rbind, sum_rows),
      metadata = list(metric = metric, scale_mode = scale_mode,
                      boundary_quantile = boundary_quantile, n_species = length(sp_names))
    ), class = "esm_niche_exposure_batch"))
  }

  if (is_rast) {
    w1 <- resolve_rast_weights(species)
    return(run_one(w1$sw, w1$sp_valid))
  }

  # Matrix/data.frame path
  if (inherits(species, "esm_fit")) {
    stop("For matrix/data.frame `env_cur`, pass numeric species weights rather than an `esm_fit` object.", call. = FALSE)
  }
  sw_all <- as.numeric(species)
  if (length(sw_all) != nc_tot) stop("Length of numeric `species` weights must equal `nrow(env_cur)`.", call. = FALSE)
  sw_v <- ifelse(is.finite(sw_all[valid_cells]) & sw_all[valid_cells] > 0, sw_all[valid_cells], 0.0)
  run_one(sw_v, sp_valid = is.finite(sw_all[valid_cells]))
}

#' @noRd
esm_climniche <- esm_niche_exposure

#' @export
print.esm_niche_exposure <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<esm_niche_exposure> metric='%s' | n=%d | D=%.3f, R=%+.3f, C=%.3f, E=%.3f (%.1f%% moving away, %.1f%% exceeding B_q=%.3f)\n",
              s$metric, s$n_occupied, s$mean_displacement, s$mean_niche_shift,
              s$mean_reconfiguration, s$mean_exceedance, s$pct_moving_away,
              s$pct_exceeding, s$boundary_Bq))
  invisible(x)
}

#' @export
print.esm_niche_exposure_batch <- function(x, ...) {
  cat(sprintf("<esm_niche_exposure_batch> %d species (metric='%s')\n",
              x$metadata$n_species, x$metadata$metric))
  print(utils::head(x$summary[, c("species", "mean_displacement", "mean_niche_shift", "mean_reconfiguration", "mean_exceedance", "pct_exceeding")], 6L),
        row.names = FALSE)
  invisible(x)
}
