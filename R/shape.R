# Internal lazy self-healing XPtr cache helper for C++17 Shape KD-tree
.ensure_shape_xptr <- function(cal_mat, cache_env = NULL) {
  n_r <- nrow(cal_mat)
  n_c <- ncol(cal_mat)
  sig <- sprintf("%d|%d|%.15g|%.15g|%.15g", n_r, n_c, sum(cal_mat), cal_mat[1L], cal_mat[length(cal_mat)])
  if (is.environment(cache_env)) {
    xp <- cache_env$xptr
    if (!is.null(xp) && identical(cache_env$cal_mat, cal_mat) && isTRUE(shape_xptr_valid_cpp(xp))) {
      return(xp)
    }
    xp <- build_shape_xptr_cpp(cal_mat)
    cache_env$xptr <- xp
    cache_env$sig  <- sig
    cache_env$cal_mat <- cal_mat
    return(xp)
  }
  build_shape_xptr_cpp(cal_mat)
}

# Internal Cholesky/eigen whitening helper for exact Mahalanobis KD-tree Shape
.fesm_shape_mahal_prep <- function(cal_mat, cache_env = NULL,
                                   singular = c("error", "pseudoinverse")) {
  singular <- match.arg(singular)
  n_r <- nrow(cal_mat)
  n_c <- ncol(cal_mat)
  sig <- sprintf("M|%s|%d|%d|%.15g|%.15g|%.15g", singular, n_r, n_c,
                 sum(cal_mat), cal_mat[1L], cal_mat[length(cal_mat)])
  if (is.environment(cache_env) &&
      identical(cache_env$mahal_cal_mat, cal_mat) &&
      identical(cache_env$mahal_singular, singular) &&
      !is.null(cache_env$mahal_prep)) {
    prep_c <- cache_env$mahal_prep
    if (isTRUE(prep_c$valid) && !is.null(prep_c$U_cal) &&
        (is.null(prep_c$U_cal_xptr) || !isTRUE(exact_kdtree_xptr_valid_cpp(prep_c$U_cal_xptr)))) {
      prep_c$U_cal_xptr <- build_exact_kdtree_xptr_cpp(prep_c$U_cal)
      cache_env$mahal_prep <- prep_c
    }
    return(prep_c)
  }
  s_center <- colMeans(cal_mat)
  s_scale  <- apply(cal_mat, 2L, stats::sd)
  keep <- is.finite(s_scale) & s_scale > 0
  if (!any(keep)) {
    prep <- list(valid = FALSE, keep = keep, s_center = s_center, s_scale = s_scale)
  } else {
    Z <- sweep(cal_mat[, keep, drop = FALSE], 2L, s_center[keep], "-")
    Z <- sweep(Z, 2L, s_scale[keep], "/")
    S <- stats::cov(Z)
    p_k <- ncol(Z)
    rc <- tryCatch(rcond(S), error = function(e) 0.0)
    R_chol <- if (is.finite(rc) && rc >= .Machine$double.eps) {
      tryCatch(chol(S), error = function(e) NULL)
    } else {
      NULL
    }
    is_pinv <- FALSE
    V_pos <- NULL
    if (!is.null(R_chol)) {
      W <- backsolve(R_chol, diag(p_k))
    } else if (identical(singular, "error")) {
      stop(
        "Calibration covariance matrix is computationally singular (matching `flexsdm::extra_eval()` on collinear predictors). Remove collinear predictors or pass `singular = \"pseudoinverse\"` to opt into subspace projection with infinite off-manifold penalty.",
        call. = FALSE
      )
    } else {
      warning(
        "Calibration covariance matrix is computationally singular; falling back to eigen-truncated pseudo-inverse in the retained subspace and assigning `Inf` to projection rows with non-zero orthogonal residual.",
        call. = FALSE
      )
      eig <- eigen(S, symmetric = TRUE)
      pos <- eig$values > max(1e-12, 1e-12 * max(eig$values))
      if (!any(pos)) {
        W <- NULL
      } else {
        V_pos <- eig$vectors[, pos, drop = FALSE]
        W <- V_pos %*% diag(1.0 / sqrt(eig$values[pos]), nrow = sum(pos))
        is_pinv <- TRUE
      }
    }
    if (is.null(W)) {
      prep <- list(valid = FALSE, keep = keep, s_center = s_center, s_scale = s_scale)
    } else {
      U_cal <- Z %*% W
      base_stand <- mean(sqrt(rowSums(U_cal * U_cal)))
      prep <- list(
        valid = is.finite(base_stand) && base_stand > 0,
        keep = keep,
        const_cols = which(!keep),
        const_vals = s_center[!keep],
        s_center = s_center[keep],
        s_scale = s_scale[keep],
        W = W,
        U_cal = U_cal,
        base_stand = base_stand,
        is_pseudoinverse = is_pinv,
        V_pos = V_pos
      )
    }
  }
  if (is.environment(cache_env)) {
    cache_env$mahal_sig      <- sig
    cache_env$mahal_cal_mat  <- cal_mat
    cache_env$mahal_singular <- singular
    cache_env$mahal_prep     <- prep
    cache_env$mahal_xptr     <- NULL
  }
  prep
}

# Internal univariate vs combinatorial extrapolation flag matching flexsdm::extra_eval()
# 1L = combinatorial (within all univariate calibration ranges), 2L = univariate (at/outside range)
.fesm_univar_comb_vec <- function(pm, cal_min, cal_max) {
  nr <- nrow(pm)
  if (nr == 0L) return(integer(0))
  ok <- rowSums(!is.finite(pm)) == 0L
  out <- rep(NA_integer_, nr)
  if (!any(ok)) return(out)
  sub <- pm[ok, , drop = FALSE]
  is_uni <- rep(FALSE, nrow(sub))
  for (j in seq_len(ncol(sub))) {
    is_uni <- is_uni | (sub[, j] <= cal_min[j]) | (sub[, j] >= cal_max[j])
  }
  out[ok] <- ifelse(is_uni, 2L, 1L)
  out
}

#' Baseline-Referenced Shape Extrapolation Novelty (C++17 Exact KD-Tree)
#'
#' Computes exact multivariate extrapolation distance (`Shape`) strictly relative
#' to baseline calibration covariates (`cal_mat`), following Velazco et al.
#' (2024) / `flexsdm::extra_eval()`, accelerated with a cached C++17
#' axis-aligned KD-tree (`XPtr`, transparently self-healing across
#' `saveRDS()`/`readRDS()` and worker processes), fused multi-scenario OpenMP
#' evaluation (with automatic thread capping on small inputs), and
#' Mahalanobis Cholesky-whitening numerical agreement within `< 1e-11` vs
#' `flexsdm 1.3.9` (observed `max |Delta| <= 1.71e-13` on tested fixtures;
#' `metric = "mahalanobis"`).
#'
#' @param cal_mat Numeric matrix or `data.frame` of baseline calibration
#'   covariates (presence + pseudo-absence rows, continuous columns only).
#' @param proj_mat Numeric matrix/`data.frame` (`n_cells x p`) for a single
#'   scenario, named list of per-variable scenario matrices
#'   (`n_cells x n_scenarios`), OR a `terra::SpatRaster` stack containing the
#'   predictors in `cal_mat`.
#' @param n_threads Integer number of OpenMP threads (default `1L`; capped
#'   automatically on small `< 4096`-cell inputs).
#' @param cache_env Optional `environment` used to cache the compiled C++17
#'   KD-tree `XPtr` / Mahalanobis whitening across chunks or repeated calls.
#' @param metric Distance metric: `"euclidean"` (default; exact C++17 Euclidean
#'   KD-tree `Shape`), `"mahalanobis"` (Cholesky-whitened Mahalanobis `Shape`
#'   matching `flexsdm::extra_eval()` in `flexsdm 1.3.9` within `< 1e-11`,
#'   observed `max |Delta| <= 1.71e-13` on tested fixtures), or `"gower"`
#'   (compiled C++17 OpenMP mixed numeric + categorical Gower distance using
#'   uncapped calibration-range scaling on numeric variables and exact label
#'   match/mismatch on factors, normalized by mean pairwise calibration Gower
#'   distance `x 100`).
#' @param univar_comb Logical; if `TRUE`, also classifies every cell as
#'   combinatorial (`1L`) or univariate (`2L`) extrapolation matching
#'   `flexsdm::extra_eval(..., univar_comb = TRUE)` (default `FALSE`).
#' @param singular Handling of computationally singular calibration covariance
#'   matrices under Mahalanobis Shape (`metric = "mahalanobis"`): `"error"`
#'   (default, matching `flexsdm::extra_eval()` by stopping when `chol()` fails
#'   or `rcond(S) < .Machine$double.eps`) or `"pseudoinverse"` (explicit opt-in
#'   that warns, computes Mahalanobis distance in the retained subspace, and
#'   assigns `Inf` to projection rows with non-zero orthogonal residual so
#'   off-manifold points cannot read as analogue climates).
#' @param unseen_factor Handling of categorical factor levels in `proj_mat`
#'   absent from `cal_mat` when `metric = "gower"`: `"mismatch"` (default;
#'   scores `1.0` mismatch against every calibration row, matching
#'   `flexsdm::map_env_dist`) or `"inf"` (assigns `Inf` novelty strictly).
#'
#' @return When `univar_comb = FALSE` (default): a numeric vector (`n_cells`)
#'   for matrix/`data.frame` input, a numeric matrix (`n_cells x n_scenarios`)
#'   for list input, or a single-layer `terra::SpatRaster` (`"extrapolation"`)
#'   for `SpatRaster` input. When `univar_comb = TRUE`: a `list(shape, univar_comb)`
#'   for matrix/list input, or a two-layer `terra::SpatRaster`
#'   (`c("extrapolation", "uni_comb")`) for `SpatRaster` input.
#' @references
#' Velazco, S. J. E., Rose, M. B., De Marco, P., Regan, H. M. & Franklin, J.
#' (2024). How far can I extrapolate my species distribution model? Exploring
#' shape, a novel method. *Ecography*, 2024(3), e06992.
#' <https://doi.org/10.1111/ecog.06992>. (Parity reference:
#' `flexsdm::extra_eval()`.)
#' @examples
#' set.seed(1)
#' cal <- data.frame(bio1 = rnorm(80), bio12 = rnorm(80))
#' proj <- data.frame(
#'   bio1 = rnorm(40, mean = 1.5),
#'   bio12 = rnorm(40, mean = -1.0)
#' )
#' sh_euc <- esm_calc_shape(cal, proj)
#' sh_mah <- esm_calc_shape(
#'   cal, proj, metric = "mahalanobis", univar_comb = TRUE
#' )
#' range(sh_mah$shape)
#' table(sh_mah$univar_comb)
#' @export
esm_calc_shape <- function(cal_mat,
                           proj_mat,
                           n_threads = 1L,
                           cache_env = NULL,
                           metric = c("euclidean", "mahalanobis", "gower"),
                           univar_comb = FALSE,
                           singular = c("error", "pseudoinverse"),
                           unseen_factor = c("mismatch", "inf")) {
  metric <- match.arg(metric)
  singular <- match.arg(singular)
  unseen_factor <- match.arg(unseen_factor)

  # Mixed numeric + categorical C++17 Gower Shape branch
  if (identical(metric, "gower")) {
    return(.fesm_calc_shape_gower(
      cal_mat = cal_mat, proj_mat = proj_mat, n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
      cache_env = cache_env, univar_comb = isTRUE(univar_comb),
      unseen_factor = unseen_factor
    ))
  }

  if (is.data.frame(cal_mat)) {
    num_cols <- vapply(cal_mat, is.numeric, logical(1))
    cal_mat <- as.matrix(cal_mat[, num_cols, drop = FALSE])
  } else {
    cal_mat <- as.matrix(cal_mat)
  }
  storage.mode(cal_mat) <- "double"

  if (ncol(cal_mat) == 0L || nrow(cal_mat) == 0L) {
    stop("`cal_mat` must have at least one continuous column and one row.", call. = FALSE)
  }

  ok_cal <- rowSums(!is.finite(cal_mat)) == 0L
  cal_mat <- cal_mat[ok_cal, , drop = FALSE]
  if (nrow(cal_mat) == 0L) {
    stop("`cal_mat` has zero complete finite calibration rows.", call. = FALSE)
  }

  p <- ncol(cal_mat)
  vnames <- colnames(cal_mat)
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  cal_min <- apply(cal_mat, 2L, min)
  cal_max <- apply(cal_mat, 2L, max)

  # SpatRaster convenience wrapper (preserves geometry, CRS, NA mask, and flexsdm layer names)
  if (inherits(proj_mat, "SpatRaster")) {
    if (!is.null(vnames)) {
      miss <- setdiff(vnames, names(proj_mat))
      if (length(miss) > 0L) {
        stop(sprintf("`proj_mat` SpatRaster missing predictor(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
      }
      proj_r <- proj_mat[[vnames]]
    } else {
      proj_r <- proj_mat[[seq_len(p)]]
    }
    vals <- terra::values(proj_r, mat = TRUE)
    res <- esm_calc_shape(
      cal_mat = cal_mat, proj_mat = vals, n_threads = n_threads,
      cache_env = cache_env, metric = metric,
      univar_comb = univar_comb, singular = singular
    )
    r_sh <- terra::rast(proj_r[[1L]])
    if (isTRUE(univar_comb)) {
      terra::values(r_sh) <- res$shape
      names(r_sh) <- "extrapolation"
      r_uc <- terra::rast(proj_r[[1L]])
      terra::values(r_uc) <- res$univar_comb
      names(r_uc) <- "uni_comb"
      return(c(r_sh, r_uc))
    }
    terra::values(r_sh) <- res
    names(r_sh) <- "extrapolation"
    return(r_sh)
  }

  eval_mahal_matrix <- function(pm) {
    prep <- .fesm_shape_mahal_prep(cal_mat, cache_env = cache_env, singular = singular)
    nr <- nrow(pm)
    if (nr == 0L) return(numeric(0))
    if (!isTRUE(prep$valid)) return(rep(NA_real_, nr))
    ok <- rowSums(!is.finite(pm)) == 0L
    pm_k <- if (all(prep$keep)) pm else pm[, prep$keep, drop = FALSE]
    apply_orth_penalty <- function(sh_vals, Z_mat, pm_rows) {
      if (isTRUE(prep$is_pseudoinverse) && !is.null(prep$V_pos)) {
        R_orth <- Z_mat - (Z_mat %*% prep$V_pos) %*% t(prep$V_pos)
        orth_norm <- sqrt(rowSums(R_orth * R_orth))
        sh_vals[orth_norm > 1e-8 * sqrt(ncol(Z_mat))] <- Inf
      }
      if (length(prep$const_cols) > 0L) {
        for (idx_c in seq_along(prep$const_cols)) {
          jc <- prep$const_cols[idx_c]
          cv <- prep$const_vals[idx_c]
          tol_c <- 1e-12 * max(1.0, abs(cv))
          sh_vals[abs(pm_rows[, jc] - cv) > tol_c] <- Inf
        }
      }
      sh_vals
    }
    xp_m <- if (is.environment(cache_env)) cache_env$mahal_xptr else NULL
    if (is.null(xp_m) || !isTRUE(exact_kdtree_xptr_valid_cpp(xp_m))) {
      xp_m <- build_exact_kdtree_xptr_cpp(prep$U_cal)
      if (is.environment(cache_env)) {
        cache_env$mahal_xptr <- xp_m
      }
    }
    if (all(ok)) {
      Z_p <- pm_k
      for (j in seq_len(ncol(Z_p))) Z_p[, j] <- (Z_p[, j] - prep$s_center[j]) / prep$s_scale[j]
      U_p <- Z_p %*% prep$W
      sh <- shape_kdtree_xptr_query_cpp(xp_m, U_p, prep$base_stand, n_threads)
      return(apply_orth_penalty(sh, Z_p, pm))
    }
    out <- rep(NA_real_, nr)
    if (!any(ok)) return(out)
    Z_p <- pm_k[ok, , drop = FALSE]
    for (j in seq_len(ncol(Z_p))) Z_p[, j] <- (Z_p[, j] - prep$s_center[j]) / prep$s_scale[j]
    U_p <- Z_p %*% prep$W
    sh <- shape_kdtree_xptr_query_cpp(xp_m, U_p, prep$base_stand, n_threads)
    out[ok] <- apply_orth_penalty(sh, Z_p, pm[ok, , drop = FALSE])
    out
  }

  # Multi-scenario list of per-variable matrices
  if (is.list(proj_mat) && !is.data.frame(proj_mat)) {
    if (is.null(vnames)) vnames <- names(proj_mat)[seq_len(p)]
    miss <- setdiff(vnames, names(proj_mat))
    if (length(miss) > 0L) {
      stop(sprintf("`proj_mat` list is missing continuous variable(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
    }
    proj_sub <- lapply(vnames, function(v) {
      m <- proj_mat[[v]]
      if (!is.matrix(m)) m <- as.matrix(m)
      if (!is.double(m)) storage.mode(m) <- "double"
      m
    })
    names(proj_sub) <- vnames
    m1 <- proj_sub[[1L]]
    nr <- nrow(m1); nc <- ncol(m1); sc_nms <- colnames(m1)
    if (nr == 0L || nc == 0L) {
      empty_m <- matrix(NA_real_, nrow = nr, ncol = nc, dimnames = list(rownames(m1), sc_nms))
      if (isTRUE(univar_comb)) {
        return(list(shape = empty_m, univar_comb = matrix(NA_integer_, nrow = nr, ncol = nc, dimnames = list(rownames(m1), sc_nms))))
      }
      return(empty_m)
    }

    # Exact scenario deduplication
    mid <- max(1L, nr %/% 2L)
    sc_sigs <- character(nc)
    for (sc in seq_len(nc)) {
      parts <- vapply(seq_len(p), function(j) {
        col <- proj_sub[[j]][, sc]
        n_na <- sum(!is.finite(col))
        sm <- if (n_na == nr) NA_real_ else sum(col[is.finite(col)])
        sprintf("%d|%.12g|%.12g|%.12g", n_na, sm, col[1L], col[mid])
      }, character(1))
      sc_sigs[sc] <- paste(parts, collapse = ";")
    }

    u_cols <- integer(0)
    map_u  <- integer(nc)
    for (sc in seq_len(nc)) {
      dup_u <- 0L
      for (ui in seq_along(u_cols)) {
        prev <- u_cols[ui]
        if (identical(sc_sigs[sc], sc_sigs[prev])) {
          all_eq <- TRUE
          for (j in seq_len(p)) {
            if (!identical(proj_sub[[j]][, sc], proj_sub[[j]][, prev])) { all_eq <- FALSE; break }
          }
          if (all_eq) { dup_u <- ui; break }
        }
      }
      if (dup_u > 0L) {
        map_u[sc] <- dup_u
      } else {
        u_cols <- c(u_cols, sc)
        map_u[sc] <- length(u_cols)
      }
    }

    if (metric == "euclidean") {
      xp <- .ensure_shape_xptr(cal_mat, cache_env = cache_env)
      res_u <- shape_query_xptr_list_cpp(xp, proj_sub, as.integer(u_cols - 1L), n_threads)
    } else {
      res_u <- matrix(NA_real_, nrow = nr, ncol = length(u_cols))
      for (ui in seq_along(u_cols)) {
        sc <- u_cols[ui]
        pm_sc <- do.call(cbind, lapply(proj_sub, function(m) m[, sc]))
        res_u[, ui] <- eval_mahal_matrix(pm_sc)
      }
    }
    out <- if (length(u_cols) == nc) res_u else res_u[, map_u, drop = FALSE]
    dimnames(out) <- list(rownames(m1), sc_nms)

    if (isTRUE(univar_comb)) {
      uc_u <- matrix(NA_integer_, nrow = nr, ncol = length(u_cols))
      for (ui in seq_along(u_cols)) {
        sc <- u_cols[ui]
        pm_sc <- do.call(cbind, lapply(proj_sub, function(m) m[, sc]))
        uc_u[, ui] <- .fesm_univar_comb_vec(pm_sc, cal_min, cal_max)
      }
      uc <- if (length(u_cols) == nc) uc_u else uc_u[, map_u, drop = FALSE]
      dimnames(uc) <- list(rownames(m1), sc_nms)
      return(list(shape = out, univar_comb = uc))
    }
    return(out)
  }

  # Single-scenario matrix/data.frame
  if (is.data.frame(proj_mat) && !is.null(vnames) && all(vnames %in% names(proj_mat))) {
    proj_mat <- proj_mat[, vnames, drop = FALSE]
  }
  pm <- as.matrix(proj_mat)
  storage.mode(pm) <- "double"
  if (ncol(pm) != p) stop("`proj_mat` column count does not match `cal_mat`.", call. = FALSE)
  if (nrow(pm) == 0L) {
    if (isTRUE(univar_comb)) return(list(shape = numeric(0), univar_comb = integer(0)))
    return(numeric(0))
  }

  sh_vec <- if (metric == "euclidean") {
    xp <- .ensure_shape_xptr(cal_mat, cache_env = cache_env)
    col_list <- lapply(seq_len(p), function(j) matrix(pm[, j], ncol = 1L))
    as.numeric(shape_query_xptr_list_cpp(xp, col_list, 0L, n_threads)[, 1L])
  } else {
    eval_mahal_matrix(pm)
  }

  if (isTRUE(univar_comb)) {
    return(list(shape = sh_vec, univar_comb = .fesm_univar_comb_vec(pm, cal_min, cal_max)))
  }
  sh_vec
}

# Internal helper: Compiled C++17 OpenMP Mixed-Type Gower Shape
#' @noRd
.fesm_calc_shape_gower <- function(cal_mat, proj_mat, n_threads = 1L,
                                   cache_env = NULL, univar_comb = FALSE,
                                   unseen_factor = c("mismatch", "inf")) {
  unseen_factor <- match.arg(unseen_factor)
  unseen_inf <- identical(unseen_factor, "inf")

  if (is.matrix(cal_mat)) {
    cal_df <- as.data.frame(cal_mat, stringsAsFactors = FALSE)
  } else if (is.data.frame(cal_mat)) {
    cal_df <- cal_mat
  } else {
    stop("`cal_mat` must be a `data.frame` or matrix for `metric = 'gower'`.", call. = FALSE)
  }
  if (ncol(cal_df) == 0L || nrow(cal_df) == 0L) {
    stop("`cal_mat` must have at least one column and one row.", call. = FALSE)
  }
  vnames <- names(cal_df)

  is_num <- vapply(cal_df, is.numeric, logical(1))
  is_cat <- vapply(cal_df, function(x) is.factor(x) || is.character(x) || is.logical(x), logical(1))
  if (any(!(is_num | is_cat))) {
    stop("`cal_mat` columns for `metric = 'gower'` must be numeric, factor, character, or logical.", call. = FALSE)
  }
  num_vars <- vnames[is_num]
  cat_vars <- vnames[is_cat]

  # Drop incomplete / non-finite calibration rows (Audit D6: matches Euclidean/Mahalanobis NA policy)
  ok_cal <- rep(TRUE, nrow(cal_df))
  for (v in num_vars) ok_cal <- ok_cal & is.finite(as.numeric(cal_df[[v]]))
  for (v in cat_vars) ok_cal <- ok_cal & !is.na(cal_df[[v]])
  cal_df <- cal_df[ok_cal, , drop = FALSE]
  if (nrow(cal_df) == 0L) {
    stop("`cal_mat` has zero complete finite calibration rows.", call. = FALSE)
  }
  n_cal <- nrow(cal_df)

  # Prepare numeric calibration matrix & calibration ranges
  p_num <- length(num_vars)
  if (p_num > 0L) {
    cal_num <- as.matrix(cal_df[, num_vars, drop = FALSE])
    storage.mode(cal_num) <- "double"
    cal_min <- apply(cal_num, 2L, min)
    cal_max <- apply(cal_num, 2L, max)
    ranges <- cal_max - cal_min
    is_const_num <- as.integer(!is.finite(ranges) | ranges <= 0.0)
    inv_range <- ifelse(is_const_num == 1L, 0.0, 1.0 / ranges)
    const_vals <- cal_min
  } else {
    cal_num <- matrix(numeric(0), nrow = n_cal, ncol = 0L)
    cal_min <- numeric(0); cal_max <- numeric(0)
    is_const_num <- integer(0); inv_range <- numeric(0); const_vals <- numeric(0)
  }

  # Prepare categorical level maps strictly by level label
  p_cat <- length(cat_vars)
  cat_levels <- list()
  if (p_cat > 0L) {
    cal_cat <- matrix(0L, nrow = n_cal, ncol = p_cat)
    for (ci in seq_len(p_cat)) {
      v <- cat_vars[ci]
      ch <- as.character(cal_df[[v]])
      lv <- sort(unique(ch))
      cat_levels[[v]] <- lv
      cal_cat[, ci] <- match(ch, lv)
    }
  } else {
    cal_cat <- matrix(integer(0), nrow = n_cal, ncol = 0L)
  }

  # Mean pairwise calibration Gower distance (cached if cache_env supplied)
  base_stand <- NULL
  if (is.environment(cache_env) &&
      identical(cache_env$gower_cal_df, cal_df) &&
      !is.null(cache_env$gower_base_stand)) {
    base_stand <- cache_env$gower_base_stand
  }
  if (is.null(base_stand)) {
    base_stand <- gower_base_stand_cpp(cal_num, cal_cat, inv_range, is_const_num,
                                       max_n = 2000L, n_threads = n_threads)
    if (is.environment(cache_env)) {
      cache_env$gower_cal_df <- cal_df
      cache_env$gower_base_stand <- base_stand
    }
  }

  # Helper: encode projection data.frame (matching factor labels strictly against cat_levels)
  eval_gower_df <- function(pdf) {
    miss <- setdiff(vnames, names(pdf))
    if (length(miss) > 0L) {
      stop(sprintf("`proj_mat` missing predictor(s) for Gower Shape: %s", paste(miss, collapse = ", ")), call. = FALSE)
    }
    nr <- nrow(pdf)
    if (nr == 0L) {
      if (isTRUE(univar_comb)) return(list(shape = numeric(0), univar_comb = integer(0)))
      return(numeric(0))
    }
    if (p_num > 0L) {
      pn <- matrix(NA_real_, nrow = nr, ncol = p_num)
      for (ji in seq_len(p_num)) pn[, ji] <- as.numeric(pdf[[num_vars[ji]]])
    } else {
      pn <- matrix(numeric(0), nrow = nr, ncol = 0L)
    }
    if (p_cat > 0L) {
      pc <- matrix(NA_integer_, nrow = nr, ncol = p_cat)
      for (ci in seq_len(p_cat)) {
        v <- cat_vars[ci]
        ch <- as.character(pdf[[v]])
        code <- match(ch, cat_levels[[v]])
        # Missing NA stays NA_integer_; non-NA unseen level becomes -1L
        code[!is.na(ch) & is.na(code)] <- -1L
        pc[, ci] <- as.integer(code)
      }
    } else {
      pc <- matrix(integer(0), nrow = nr, ncol = 0L)
    }
    sh <- shape_gower_cpp(cal_num, pn, cal_cat, pc, inv_range, is_const_num,
                          const_vals, base_stand, unseen_inf = unseen_inf,
                          n_threads = n_threads)
    if (isTRUE(univar_comb)) {
      uc <- rep(NA_integer_, nr)
      ok_p <- is.finite(sh) | is.infinite(sh)
      if (any(ok_p)) {
        is_uni <- rep(FALSE, nr)
        if (p_num > 0L) {
          for (ji in seq_len(p_num)) {
            is_uni <- is_uni | (pn[, ji] < cal_min[ji]) | (pn[, ji] > cal_max[ji])
          }
        }
        if (p_cat > 0L) {
          for (ci in seq_len(p_cat)) {
            is_uni <- is_uni | (pc[, ci] == -1L)
          }
        }
        uc[ok_p] <- ifelse(is_uni[ok_p], 2L, 1L)
      }
      return(list(shape = sh, univar_comb = uc))
    }
    sh
  }

  # SpatRaster path: MUST use dataframe = TRUE so terra decodes factor labels, NEVER raw integer codes!
  if (inherits(proj_mat, "SpatRaster")) {
    miss <- setdiff(vnames, names(proj_mat))
    if (length(miss) > 0L) {
      stop(sprintf("`proj_mat` SpatRaster missing predictor(s) for Gower Shape: %s", paste(miss, collapse = ", ")), call. = FALSE)
    }
    proj_r <- proj_mat[[vnames]]
    pdf <- terra::values(proj_r, dataframe = TRUE)
    res <- eval_gower_df(pdf)
    r_sh <- terra::rast(proj_r[[1L]])
    if (isTRUE(univar_comb)) {
      terra::values(r_sh) <- res$shape
      names(r_sh) <- "extrapolation"
      r_uc <- terra::rast(proj_r[[1L]])
      terra::values(r_uc) <- res$univar_comb
      names(r_uc) <- "uni_comb"
      return(c(r_sh, r_uc))
    }
    terra::values(r_sh) <- res
    names(r_sh) <- "extrapolation"
    return(r_sh)
  }

  # Multi-scenario list of per-variable matrices
  if (is.list(proj_mat) && !is.data.frame(proj_mat)) {
    miss <- setdiff(vnames, names(proj_mat))
    if (length(miss) > 0L) {
      stop(sprintf("`proj_mat` list missing predictor(s) for Gower Shape: %s", paste(miss, collapse = ", ")), call. = FALSE)
    }
    m1 <- as.matrix(proj_mat[[vnames[1L]]])
    nr <- nrow(m1); nc <- ncol(m1); sc_nms <- colnames(m1)
    sh_mat <- matrix(NA_real_, nrow = nr, ncol = nc, dimnames = list(rownames(m1), sc_nms))
    uc_mat <- if (isTRUE(univar_comb)) matrix(NA_integer_, nrow = nr, ncol = nc, dimnames = list(rownames(m1), sc_nms)) else NULL
    for (sc in seq_len(nc)) {
      df_sc <- stats::setNames(lapply(vnames, function(v) {
        m <- as.matrix(proj_mat[[v]])
        m[, sc]
      }), vnames)
      df_sc <- as.data.frame(df_sc, stringsAsFactors = FALSE)
      res_sc <- eval_gower_df(df_sc)
      if (isTRUE(univar_comb)) {
        sh_mat[, sc] <- res_sc$shape
        uc_mat[, sc] <- res_sc$univar_comb
      } else {
        sh_mat[, sc] <- res_sc
      }
    }
    if (isTRUE(univar_comb)) return(list(shape = sh_mat, univar_comb = uc_mat))
    return(sh_mat)
  }

  # Single data.frame or matrix
  pdf <- if (is.matrix(proj_mat)) {
    d <- as.data.frame(proj_mat, stringsAsFactors = FALSE)
    if (is.null(colnames(proj_mat)) && ncol(d) == length(vnames)) names(d) <- vnames
    d
  } else if (is.data.frame(proj_mat)) {
    proj_mat
  } else {
    stop("Unsupported `proj_mat` type for `metric = 'gower'`.", call. = FALSE)
  }
  eval_gower_df(pdf)
}
