# Internal helper: exact Rinnan & Lawler (2019) CNFA / ENFA generalized eigensolver
.fesm_solve_cnfa_core <- function(
  st,
  var_names,
  has_fut = FALSE,
  vuln_method = c("geometric", "arithmetic"),
  vuln_w = c(1, 1)
) {
  vuln_method <- match.arg(vuln_method)
  P <- length(var_names)
  mar <- as.numeric(st$m_std)
  names(mar) <- var_names
  Rg <- st$Rg
  Rs <- st$Rs_cent
  rownames(Rg) <- colnames(Rg) <- var_names
  rownames(Rs) <- colnames(Rs) <- var_names

  m_val <- sqrt(sum(mar^2))
  eig_rs <- eigen(Rs, symmetric = TRUE)
  keep <- is.finite(eig_rs$values) & (eig_rs$values > 1e-9)
  if (!any(keep)) {
    stop("Species covariance matrix `Rs` is degenerate (all eigenvalues <= 1e-9).", call. = FALSE)
  }
  ev_k <- eig_rs$values[keep]
  V_k <- eig_rs$vectors[, keep, drop = FALSE]
  Rs12 <- V_k %*% diag(ev_k^(-0.5), length(ev_k)) %*% t(V_k)

  W <- Rs12 %*% Rg %*% Rs12
  W <- 0.5 * (W + t(W))
  z <- as.numeric(Rs12 %*% mar)
  zn <- sqrt(sum(z^2))
  if (zn > 1e-12) {
    y <- z / zn
    proj <- diag(P) - tcrossprod(y)
    H <- proj %*% W %*% proj
  } else {
    H <- W
  }
  H <- 0.5 * (H + t(H))
  eig_h <- eigen(H, symmetric = TRUE)
  s_orth <- Re(eig_h$values)[-P]
  denom_m <- as.numeric(t(mar) %*% Rs %*% mar)
  s_p <- if (denom_m > 1e-12) as.numeric((t(mar) %*% Rg %*% mar) / denom_m) else 1.0
  s_eig <- c(s_p, s_orth)

  U <- matrix(0.0, nrow = P, ncol = P)
  u_orth <- as.matrix((Rs12 %*% Re(eig_h$vectors))[, seq_len(P - 1L), drop = FALSE])
  norw <- sqrt(colSums(u_orth^2))
  norw[!is.finite(norw) | norw <= 1e-15] <- 1.0
  U[, -1L] <- sweep(u_orth, 2L, norw, "/")
  U[, 1L] <- mar
  nm_ax <- c("Marg", paste0("Spec", seq_len(P - 1L)))
  colnames(U) <- names(s_eig) <- nm_ax
  rownames(U) <- var_names

  cs_u <- colSums(abs(U))
  cs_u[!is.finite(cs_u) | cs_u <= 1e-15] <- 1.0
  V_abs <- sweep(abs(U), 2L, cs_u, "/")
  sf <- as.numeric(V_abs %*% s_eig)
  names(sf) <- var_names
  sens <- sqrt(mean(sf))

  out <- list(
    m_factor = mar,
    marginality = m_val,
    s_factor = sf,
    sensitivity = sens,
    specialization = sqrt(mean(s_eig)),
    eig = s_eig,
    co = U,
    cov_species = Rs,
    cov_global = Rg,
    mu_g = stats::setNames(as.numeric(st$mu_g), var_names),
    sd_g = stats::setNames(as.numeric(st$sd_g), var_names),
    mu_s = stats::setNames(as.numeric(st$mu_s), var_names),
    d_factor = NULL,
    departure = NA_real_,
    v_factor = NULL,
    vulnerability = NA_real_
  )

  if (isTRUE(has_fut)) {
    d_fac <- as.numeric(st$dep_std)
    names(d_fac) <- var_names
    if (all(is.finite(d_fac))) {
      D_val <- sqrt(sum(d_fac^2))
      d_plus <- d_fac + 1.0
      w1 <- vuln_w[1L]
      w2 <- vuln_w[2L]
      ws <- w1 + w2
      v_fac <- if (vuln_method == "geometric") {
        (pmax(0.0, sf)^w1 * pmax(0.0, d_plus)^w2)^(1.0 / ws)
      } else {
        (sf * w1 + d_plus * w2) / ws
      }
      names(v_fac) <- var_names
      out$d_factor <- d_fac
      out$departure <- D_val
      out$v_factor <- v_fac
      out$vulnerability <- sqrt(mean(v_fac))
    } else {
      out$d_factor <- stats::setNames(rep(NA_real_, P), var_names)
      out$departure <- NA_real_
      out$v_factor <- stats::setNames(rep(NA_real_, P), var_names)
      out$vulnerability <- NA_real_
    }
  }
  out
}

#' C++17 OpenMP Climate-Niche Factor Analysis (`CNFA` / `ENFA` / Departure / Vulnerability)
#'
#' Computes Rinnan & Lawler (2019) Climate-Niche Factor Analysis (`CNFA`) and
#' Ecological-Niche Factor Analysis (`ENFA`) directly on `terra::SpatRaster`
#' stacks (or matrices/`data.frame`s) using compiled C++17 + OpenMP covariance
#' accumulation and spatial map projection, eliminating legacy `raster`/`sp`
#' dependencies. The implementation follows the `CENFA` equations.
#' Baseline `CNFA` (`marginality`, `sensitivity`,
#' `specialization`, `s_factor`, and `sensitivity_map`) is computed strictly on
#' valid current-climate cells (invariant to missing cells in `env_fut`), while
#' climate `departure` and `vulnerability` use paired complete current-and-future
#' cells scaled by the baseline standard deviations.
#'
#' @param env_cur Baseline environmental predictors (`terra::SpatRaster` with
#'   `>= 2` continuous layers, or numeric matrix/`data.frame`).
#' @param species Species distribution input: either a single-layer binary/weighted
#'   `SpatRaster` aligned to `env_cur`, a multi-layer `SpatRaster` (runs
#'   multi-species batch CENFA sharing one environmental extraction), a 2-column
#'   occurrence coordinate matrix/`data.frame`, or a numeric weight vector matching
#'   `nrow(env_cur)`.
#' @param env_fut Optional aligned future environmental predictors (same layers
#'   and geometry as `env_cur`) to compute Climate Departure (Exposure) and
#'   Climate Vulnerability alongside CNFA Sensitivity.
#' @param vuln_method Vulnerability aggregation rule: `"geometric"` (default,
#'   matching `CENFA::vulnerability()`) or `"arithmetic"`.
#' @param vuln_weights Length-2 numeric weights `c(w_sensitivity, w_exposure)`
#'   (default `c(1, 1)`).
#' @param make_maps Logical; if `TRUE` and `env_cur` is a `SpatRaster`, projects
#'   spatial `sensitivity_map` (and `exposure_map`, `vulnerability_map` when
#'   `env_fut` is supplied) in C++17 OpenMP (default `TRUE`).
#' @param map_mask Footprint of projected spatial maps: `"valid_species"`
#'   (default; projects across all non-NA cells of the species raster / study
#'   domain, following the `CENFA 1.1.2` domain convention) or `"occupied"` (restricts
#'   output maps strictly to cells where `species > 0`).
#' @param mask_maps_to_species Optional legacy logical override: when non-`NULL`,
#'   `TRUE` sets `map_mask = "occupied"` and `FALSE` projects across all valid
#'   environmental cells.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_cnfa"` (or `"esm_cnfa_batch"` for
#'   multi-layer species stacks) containing `$marginality`, `$sensitivity`,
#'   `$specialization`, `$departure`, `$vulnerability`, per-variable factors
#'   (`$m_factor`, `$s_factor`, `$d_factor`, `$v_factor`), factor loadings
#'   (`$co`), eigenvalues (`$eig`), and optional `$maps` (`SpatRaster`).
#' @references
#' Rinnan, D. S. & Lawler, J. (2019). Climate-niche factor analysis: a spatial
#' approach to quantifying species vulnerability to climate change. *Ecography*,
#' 42(9), 1494-1503. <https://doi.org/10.1111/ecog.03937>. (Conceptual
#' reference: `CENFA`.)
#'
#' Basille, M., Calenge, C., Marboutin, É., Andersen, R. & Gaillard, J.-M.
#' (2008). Assessing habitat selection using multivariate statistics: some
#' refinements of the ecological-niche factor analysis. *Ecological Modelling*,
#' 211(1-2), 233-240. <https://doi.org/10.1016/j.ecolmodel.2007.09.006>.
#' @export
esm_cnfa <- function(
  env_cur,
  species,
  env_fut = NULL,
  vuln_method = c("geometric", "arithmetic"),
  vuln_weights = c(1, 1),
  make_maps = TRUE,
  map_mask = c("valid_species", "occupied"),
  mask_maps_to_species = NULL,
  n_threads = 1L
) {
  vuln_method <- match.arg(vuln_method)
  map_mask <- match.arg(map_mask)
  if (!is.null(mask_maps_to_species)) {
    map_mask <- if (isTRUE(mask_maps_to_species)) "occupied" else "all_valid"
  }
  if (
    length(vuln_weights) != 2L ||
      any(!is.finite(vuln_weights) | vuln_weights < 0) ||
      sum(vuln_weights) <= 0
  ) {
    stop("`vuln_weights` must be two non-negative finite numbers with positive sum.", call. = FALSE)
  }
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  is_rast <- inherits(env_cur, "SpatRaster")

  if (is_rast) {
    r_tmpl <- env_cur[[1L]]
    var_names <- names(env_cur)
    Xc_full <- terra::values(env_cur, mat = TRUE)
    storage.mode(Xc_full) <- "double"
    # Baseline CNFA support depends ONLY on current climate!
    ok_cur <- stats::complete.cases(Xc_full)
    Xf_full <- NULL
    if (!is.null(env_fut)) {
      if (
        !inherits(env_fut, "SpatRaster") ||
          !terra::compareGeom(env_cur[[1L]], env_fut[[1L]], lyrs = FALSE, stopOnError = FALSE)
      ) {
        stop("`env_fut` must be a `SpatRaster` aligned to `env_cur`.", call. = FALSE)
      }
      if (!all(var_names %in% names(env_fut))) {
        stop("`env_fut` missing layers present in `env_cur`.", call. = FALSE)
      }
      Xf_full <- terra::values(env_fut[[var_names]], mat = TRUE)
      storage.mode(Xf_full) <- "double"
    }
    valid_cells <- which(ok_cur)
    if (length(valid_cells) < 3L) {
      stop("Fewer than 3 complete baseline environmental cells.", call. = FALSE)
    }
    Xc <- Xc_full[valid_cells, , drop = FALSE]
    Xf <- if (!is.null(Xf_full)) Xf_full[valid_cells, , drop = FALSE] else NULL

    # Helper to execute single species directly from pre-extracted Xc / Xf (zero re-extraction in batch mode!)
    run_one_rast <- function(sp_in) {
      nc_tot <- terra::ncell(r_tmpl)
      sw_full <- rep(0.0, nc_tot)
      sp_valid_full <- rep(TRUE, nc_tot)
      if (inherits(sp_in, "SpatRaster")) {
        sp_r <- sp_in[[1L]]
        if (!terra::compareGeom(r_tmpl, sp_r, lyrs = FALSE, stopOnError = FALSE)) {
          sp_r <- terra::project(sp_r, r_tmpl, method = "near")
        }
        sv_raw <- as.numeric(terra::values(sp_r, mat = FALSE))
        sp_valid_full <- is.finite(sv_raw)
        sw_full <- ifelse(is.finite(sv_raw) & sv_raw > 0, sv_raw, 0.0)
      } else if (is.data.frame(sp_in) || is.matrix(sp_in) || inherits(sp_in, "sf")) {
        xy_s <- .extract_xy_pres(sp_in, target_crs = terra::crs(r_tmpl))
        cs <- terra::cellFromXY(r_tmpl, xy_s)
        cs <- cs[is.finite(cs) & cs >= 1L & cs <= nc_tot]
        sw_full <- as.numeric(tabulate(cs, nbins = nc_tot))
      } else if (is.numeric(sp_in) && length(sp_in) == nc_tot) {
        sp_valid_full <- is.finite(sp_in)
        sw_full <- ifelse(is.finite(sp_in) & sp_in > 0, as.numeric(sp_in), 0.0)
      } else {
        stop(
          "`species` must be a `SpatRaster`, occurrence coordinates, or cell-weight vector.",
          call. = FALSE
        )
      }
      sw <- sw_full[valid_cells]
      sp_valid <- sp_valid_full[valid_cells]
      if (sum(sw > 0) < 2L) {
        stop(
          "CENFA requires at least 2 occupied cells with positive species weights.",
          call. = FALSE
        )
      }
      wsum_sw <- sum(sw)
      kish_div_sw <- wsum_sw - (sum(sw * sw) / wsum_sw)
      if (!is.finite(kish_div_sw) || kish_div_sw <= 1e-12 * wsum_sw) {
        warning(
          "Kish effective-sample covariance denominator (sum(w) - sum(w^2) / sum(w)) is degenerate; using sum(w) fallback.",
          call. = FALSE
        )
      }
      has_fut <- !is.null(Xf)
      st <- cenfa_cov_stats_cpp(
        X_cur = Xc,
        sp_weights = as.numeric(sw),
        X_fut_opt = if (has_fut) Xf else NULL,
        n_threads = nt
      )
      core <- .fesm_solve_cnfa_core(
        st,
        var_names,
        has_fut = has_fut,
        vuln_method = vuln_method,
        vuln_w = vuln_weights
      )
      maps_r <- NULL
      if (isTRUE(make_maps)) {
        proj <- cenfa_project_maps_cpp(
          X_cur = Xc,
          mu_g = core$mu_g,
          sd_g = core$sd_g,
          m_std = core$m_factor,
          s_factor = core$s_factor,
          X_fut_opt = if (has_fut && all(is.finite(core$d_factor))) Xf else NULL,
          d_factor = if (has_fut && all(is.finite(core$d_factor))) core$d_factor else numeric(0),
          vuln_method = if (vuln_method == "geometric") 0L else 1L,
          vuln_w = as.numeric(vuln_weights),
          n_threads = nt
        )
        keep_m <- switch(
          map_mask,
          occupied = (sw > 0),
          valid_species = sp_valid,
          rep(TRUE, length(valid_cells))
        )
        mk_r <- function(v, nm) {
          full <- rep(NA_real_, nc_tot)
          full[valid_cells[keep_m]] <- v[keep_m]
          r <- terra::rast(r_tmpl)
          terra::values(r) <- full
          names(r) <- nm
          r
        }
        r_sens <- mk_r(proj$sensitivity_map, "sensitivity")
        if (has_fut && !is.null(proj$exposure_map)) {
          maps_r <- c(
            r_sens,
            mk_r(proj$exposure_map, "exposure"),
            mk_r(proj$vulnerability_map, "vulnerability")
          )
        } else {
          maps_r <- r_sens
        }
      }
      core$maps <- maps_r
      core$metadata <- list(
        n_valid_cells = nrow(Xc),
        n_valid_fut_cells = if (has_fut) as.integer(st$n_valid_fut) else NA_integer_,
        n_species_cells = sum(sw > 0),
        sum_weights = sum(sw),
        has_future = has_fut,
        vuln_method = vuln_method,
        vuln_weights = vuln_weights,
        map_mask = map_mask
      )
      class(core) <- "esm_cnfa"
      core
    }

    # Multi-species SpatRaster batch path sharing one extraction of env_cur/env_fut!
    if (inherits(species, "SpatRaster") && terra::nlyr(species) > 1L) {
      sp_names <- names(species)
      out_list <- vector("list", length(sp_names))
      names(out_list) <- sp_names
      sum_rows <- vector("list", length(sp_names))
      for (k in seq_along(sp_names)) {
        res_k <- run_one_rast(species[[k]])
        out_list[[k]] <- res_k
        sum_rows[[k]] <- data.frame(
          species = sp_names[k],
          marginality = res_k$marginality,
          sensitivity = res_k$sensitivity,
          specialization = res_k$specialization,
          departure = res_k$departure,
          vulnerability = res_k$vulnerability,
          stringsAsFactors = FALSE
        )
      }
      return(structure(
        list(results = out_list, summary = do.call(rbind, sum_rows)),
        class = "esm_cnfa_batch"
      ))
    }

    return(run_one_rast(species))
  }

  # Matrix / data.frame path (keep baseline CNFA strictly on current-climate complete rows!)
  Xc_all <- as.matrix(env_cur)
  storage.mode(Xc_all) <- "double"
  var_names <- colnames(Xc_all)
  if (is.null(var_names)) {
    var_names <- paste0("V", seq_len(ncol(Xc_all)))
  }
  Xf_all <- if (!is.null(env_fut)) {
    m <- as.matrix(env_fut[, var_names, drop = FALSE])
    storage.mode(m) <- "double"
    m
  } else {
    NULL
  }
  ok_cur <- stats::complete.cases(Xc_all)
  Xc <- Xc_all[ok_cur, , drop = FALSE]
  Xf <- if (!is.null(Xf_all)) Xf_all[ok_cur, , drop = FALSE] else NULL
  sw <- as.numeric(species)[ok_cur]
  sw[!is.finite(sw) | sw < 0] <- 0.0

  if (sum(sw > 0) < 2L) {
    stop("CENFA requires at least 2 occupied cells with positive species weights.", call. = FALSE)
  }
  wsum_sw <- sum(sw)
  kish_div_sw <- wsum_sw - (sum(sw * sw) / wsum_sw)
  if (!is.finite(kish_div_sw) || kish_div_sw <= 1e-12 * wsum_sw) {
    warning(
      "Kish effective-sample covariance denominator (sum(w) - sum(w^2) / sum(w)) is degenerate; using sum(w) fallback.",
      call. = FALSE
    )
  }
  has_fut <- !is.null(Xf)

  st <- cenfa_cov_stats_cpp(
    X_cur = Xc,
    sp_weights = as.numeric(sw),
    X_fut_opt = if (has_fut) Xf else NULL,
    n_threads = nt
  )
  core <- .fesm_solve_cnfa_core(
    st,
    var_names,
    has_fut = has_fut,
    vuln_method = vuln_method,
    vuln_w = vuln_weights
  )
  core$maps <- NULL
  core$metadata <- list(
    n_valid_cells = nrow(Xc),
    n_valid_fut_cells = if (has_fut) as.integer(st$n_valid_fut) else NA_integer_,
    n_species_cells = sum(sw > 0),
    sum_weights = sum(sw),
    has_future = has_fut,
    vuln_method = vuln_method,
    vuln_weights = vuln_weights,
    map_mask = map_mask
  )
  class(core) <- "esm_cnfa"
  core
}

#' @export
print.esm_cnfa <- function(x, ...) {
  cat(sprintf(
    "<esm_cnfa> marginality=%.4f | sensitivity=%.4f | specialization=%.4f",
    x$marginality,
    x$sensitivity,
    x$specialization
  ))
  if (is.finite(x$vulnerability)) {
    cat(sprintf(" | departure=%.4f | vulnerability=%.4f", x$departure, x$vulnerability))
  }
  cat("\n")
  invisible(x)
}

# Internal helper: exact closed-form Gaussian profile-likelihood Pagel's lambda in [0, 1] + Blomberg's K
.fesm_pagel_lambda_one <- function(y, V_cc) {
  y <- as.numeric(y)
  n <- length(y)
  na_res <- list(
    lambda = NA_real_,
    blomberg_K = NA_real_,
    logLik = NA_real_,
    logLik_0 = NA_real_,
    lr_stat = NA_real_,
    p_value = NA_real_
  )
  if (n < 3L || any(!is.finite(y)) || stats::var(y) <= 1e-15) {
    return(na_res)
  }
  V <- 0.5 * (V_cc + t(V_cc))
  d_scale <- mean(diag(V))
  if (!is.finite(d_scale) || d_scale <= 0) {
    return(na_res)
  }
  V_off <- V
  diag(V_off) <- 0.0
  V_diag <- diag(diag(V), n)
  ones <- rep(1.0, n)
  ridge <- 1e-8 * d_scale

  eval_ll <- function(lam) {
    C_lam <- V_diag + lam * V_off
    R <- tryCatch(chol(C_lam), error = function(e) NULL)
    if (is.null(R)) {
      diag(C_lam) <- diag(C_lam) + ridge
      R <- tryCatch(chol(C_lam), error = function(e) NULL)
      if (is.null(R)) {
        return(list(ll = -Inf, mu = NA_real_, s2 = NA_real_, quad_r = NA_real_, denom = NA_real_))
      }
    }
    log_det <- 2.0 * sum(log(diag(R)))
    u_1 <- backsolve(R, ones, transpose = TRUE)
    u_y <- backsolve(R, y, transpose = TRUE)
    denom <- sum(u_1^2)
    if (!is.finite(denom) || denom <= 0) {
      return(list(ll = -Inf, mu = NA_real_, s2 = NA_real_, quad_r = NA_real_, denom = NA_real_))
    }
    mu_hat <- sum(u_1 * u_y) / denom
    u_r <- u_y - mu_hat * u_1
    quad_r <- sum(u_r^2)
    s2 <- quad_r / n
    if (!is.finite(s2) || s2 <= 1e-30) {
      return(list(ll = -Inf, mu = mu_hat, s2 = s2, quad_r = quad_r, denom = denom))
    }
    ll <- -0.5 * (n * log(2.0 * pi) + n * log(s2) + log_det + n)
    list(ll = ll, mu = mu_hat, s2 = s2, quad_r = quad_r, denom = denom)
  }

  ll_only <- function(lam) eval_ll(lam)$ll

  # Coarse 11-point bracket + local golden-section refinement + exact [0, 1] endpoints
  g_lam <- seq(0.0, 1.0, length.out = 11L)
  g_ll <- vapply(g_lam, ll_only, numeric(1))
  e0 <- eval_ll(0.0)
  e1 <- eval_ll(1.0)
  if (!any(is.finite(g_ll)) || !is.finite(e0$ll)) {
    return(na_res)
  }

  bi <- which.max(g_ll)
  lo_b <- max(0.0, g_lam[bi] - 0.1)
  hi_b <- min(1.0, g_lam[bi] + 0.1)
  opt <- stats::optimize(ll_only, interval = c(lo_b, hi_b), maximum = TRUE, tol = 1e-6)

  cand_lam <- c(0.0, g_lam[bi], opt$maximum, 1.0)
  cand_ll <- c(e0$ll, g_ll[bi], opt$objective, e1$ll)
  best_i <- which.max(cand_ll)
  lam_hat <- cand_lam[best_i]
  ll_hat <- cand_ll[best_i]
  if (!is.finite(ll_hat)) {
    return(na_res)
  }

  lr_stat <- max(0.0, 2.0 * (ll_hat - e0$ll))
  p_val <- stats::pchisq(lr_stat, df = 1.0, lower.tail = FALSE)

  K_val <- NA_real_
  if (
    is.finite(e1$ll) &&
      is.finite(e1$quad_r) &&
      e1$quad_r > 1e-30 &&
      is.finite(e1$denom) &&
      e1$denom > 0
  ) {
    mse0 <- sum((y - e1$mu)^2) / (n - 1.0)
    mse <- e1$quad_r / (n - 1.0)
    exp_ratio <- (sum(diag(V)) - n / e1$denom) / (n - 1.0)
    if (is.finite(exp_ratio) && exp_ratio > 1e-15 && mse > 1e-30) {
      K_val <- (mse0 / mse) / exp_ratio
    }
  }

  list(
    lambda = lam_hat,
    blomberg_K = K_val,
    logLik = ll_hat,
    logLik_0 = e0$ll,
    lr_stat = lr_stat,
    p_value = p_val
  )
}

#' Phylogenetically Imputed ENFA
#'
#' Fits C++17 `esm_cnfa()` ecological-niche factor axes across well-sampled
#' species in a clade (`n_occ >= min_occ`) and performs closed-form Brownian /
#' Pagel-\eqn{\lambda} phylogenetic generalized least squares (PGLS) conditional
#' expectation (BLUP) across a single phylogeny (`ape::phylo`) or a posterior
#' tree set (`ape::multiPhylo`) to estimate niche centroids (`m_factor`),
#' sensitivity factors, and Mahalanobis chi-square survival suitability
#' projections (`stats::pchisq(D^2, df = P, lower.tail = FALSE)`) for
#' data-deficient species (`n_occ < min_occ`). When `1 <= n_occ < min_occ`, the
#' imputed marginality centroid is blended with the empirical occurrence centroid
#' via the shrinkage weight \eqn{w = n_{\mathrm{occ}} / (n_{\mathrm{occ}} + \mathrm{min\_occ})}.
#' Also computes a closed-form Gaussian profile-likelihood Pagel-\eqn{\lambda}
#' (and Blomberg's \eqn{K}) phylogenetic-signal diagnostic across well-sampled
#' clade members for each predictor (`$phylo_signal`).
#'
#' @param env_cur Baseline environmental `terra::SpatRaster` (`>= 2` layers).
#' @param species_list Named list of species occurrence data.frames (`x`, `y`)
#'   or single-layer presence `SpatRaster`s (which must match `env_cur` geometry
#'   exactly) covering both well-sampled and data-deficient clade members.
#' @param tree Rooted `ape::phylo` phylogeny or `ape::multiPhylo` (list of
#'   rooted `phylo` trees) containing all species in `species_list` (with finite
#'   non-negative branch lengths). When `multiPhylo` is supplied, marginality,
#'   sensitivity, and projected suitability are averaged across trees and
#'   per-cell posterior SD is returned in `$suitability_sd`.
#' @param min_occ Minimum number of occupied cells required to calibrate direct
#'   ENFA/CNFA (default `15L`); species with `< min_occ` cells receive
#'   phylogenetic PGLS imputation blended with empirical observations via
#'   \eqn{w = n_{\mathrm{occ}} / (n_{\mathrm{occ}} + \mathrm{min\_occ})}.
#' @param lambda Pagel's phylogenetic signal scaling in `[0, 1]` (default `1.0`
#'   = pure Brownian motion; values `< 1` shrink off-diagonal phylogenetic
#'   covariances smoothly toward clade mean).
#' @param project Logical; if `TRUE` (default), computes `[0, 1]` Mahalanobis
#'   chi-square survival habitat suitability rasters
#'   (`stats::pchisq(D^2, df = P, lower.tail = FALSE)`) on `env_cur` (or
#'   `env_proj` if supplied) for every species.
#' @param env_proj Optional projection `SpatRaster` (e.g., future climate);
#'   defaults to `env_cur`.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_phylo_impute_niche"` containing `$summary` (`data.frame`
#'   marking `method = "ENFA"` vs. `"imputed"`), `$niche_axes` (matrix of
#'   observed + posterior-mean imputed marginality vectors), `$s_factors`,
#'   `$suitability` (multi-layer `SpatRaster` of posterior-mean suitability when
#'   `project = TRUE`), `$suitability_sd` (multi-layer `SpatRaster` of per-cell
#'   posterior SD across trees when `multiPhylo` is supplied and `project = TRUE`,
#'   otherwise `NULL`), `$n_trees`, `$phylo_signal` (`data.frame` of per-predictor
#'   profile-likelihood Pagel's \eqn{\lambda}, Blomberg's \eqn{K}, log-likelihood,
#'   and LRT \eqn{p}-value vs. \eqn{\lambda = 0} across calibrated clade members),
#'   `$cnfa_models`, and `$metadata`.
#' @references
#' Mondanaro, A., Di Febbraro, M., Castiglione, S., Melchionna, M., Serio, C.,
#' Girardi, G., Belfiore, A. M. & Raia, P. (2023). ENphylo: A new method to
#' model the distribution of extremely rare species. *Methods in Ecology and
#' Evolution*, 14(3), 911-922. <https://doi.org/10.1111/2041-210X.14066>. (R
#' package `RRgeo`.)
#'
#' Pagel, M. (1999). Inferring the historical patterns of biological evolution.
#' *Nature*, 401(6756), 877-884. <https://doi.org/10.1038/44766>.
#'
#' Blomberg, S. P., Garland, T., Jr. & Ives, A. R. (2003). Testing for
#' phylogenetic signal in comparative data: behavioral traits are more labile.
#' *Evolution*, 57(4), 717-745.
#' <https://doi.org/10.1111/j.0014-3820.2003.tb00285.x>.
#'
#' Rinnan, D. S. & Lawler, J. (2019). Climate-niche factor analysis: a spatial
#' approach to quantifying species vulnerability to climate change. *Ecography*,
#' 42(9), 1494-1503. <https://doi.org/10.1111/ecog.03937>.
#' @export
esm_phylo_impute_niche <- function(
  env_cur,
  species_list,
  tree,
  min_occ = 15L,
  lambda = 1.0,
  project = TRUE,
  env_proj = NULL,
  n_threads = 1L
) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Package 'ape' is required for `esm_phylo_impute_niche()`.", call. = FALSE)
  }
  if (!inherits(env_cur, "SpatRaster")) {
    stop("`env_cur` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  if (!is.list(species_list) || is.null(names(species_list))) {
    stop("`species_list` must be a named list of species occurrences or rasters.", call. = FALSE)
  }

  # Accept single ape::phylo or ape::multiPhylo (or non-empty list of phylo objects)
  if (inherits(tree, "phylo")) {
    trees <- list(tree)
    is_multi <- FALSE
  } else if (
    inherits(tree, "multiPhylo") ||
      (is.list(tree) && length(tree) >= 1L && all(vapply(tree, inherits, logical(1), "phylo")))
  ) {
    if (length(tree) < 1L) {
      stop("`tree` multiPhylo must contain at least one phylogeny.", call. = FALSE)
    }
    trees <- as.list(tree)
    is_multi <- inherits(tree, "multiPhylo") || length(trees) > 1L
  } else {
    stop("`tree` must be an `ape::phylo` or `ape::multiPhylo` object.", call. = FALSE)
  }
  n_trees <- length(trees)

  sp_all <- names(species_list)
  phys <- vector("list", n_trees)
  for (ti in seq_len(n_trees)) {
    tr_i <- trees[[ti]]
    miss_t <- setdiff(sp_all, tr_i$tip.label)
    if (length(miss_t) > 0L) {
      stop(
        sprintf(
          "Species missing from `tree` (tree %d): %s",
          ti,
          paste(utils::head(miss_t, 5L), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    phys[[ti]] <- ape::keep.tip(tr_i, sp_all)
  }
  sp_ord <- phys[[1L]]$tip.label
  n_sp <- length(sp_ord)
  min_occ <- max(3L, as.integer(min_occ))
  lam <- min(1.0, max(0.0, as.numeric(lambda)))
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  var_names <- names(env_cur)
  P <- length(var_names)
  if (!is.null(env_proj)) {
    if (!inherits(env_proj, "SpatRaster")) {
      stop("`env_proj` must be a `terra::SpatRaster`.", call. = FALSE)
    }
    miss_p <- setdiff(var_names, names(env_proj))
    if (length(miss_p) > 0L) {
      stop(
        "`env_proj` is missing predictor layer(s): ",
        paste(miss_p, collapse = ", "),
        call. = FALSE
      )
    }
  }
  Xc_full <- terra::values(env_cur, mat = TRUE)
  storage.mode(Xc_full) <- "double"
  valid_cells <- which(stats::complete.cases(Xc_full))
  Xc <- Xc_full[valid_cells, , drop = FALSE]
  mu_g <- colMeans(Xc)
  sd_g <- apply(Xc, 2L, stats::sd)
  sd_g[!is.finite(sd_g) | sd_g <= 0] <- 1.0
  r_tmpl <- env_cur[[1L]]

  # Extract per-species cell weights and count occupied cells (strict geometry validation!)
  sw_list <- vector("list", n_sp)
  names(sw_list) <- sp_ord
  n_occ_v <- integer(n_sp)
  names(n_occ_v) <- sp_ord
  for (sp in sp_ord) {
    s_in <- species_list[[sp]]
    sw_f <- rep(0.0, terra::ncell(r_tmpl))
    if (inherits(s_in, "SpatRaster")) {
      if (!terra::compareGeom(r_tmpl, s_in[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
        stop(
          sprintf(
            "Species raster '%s' geometry does not match `env_cur`; align/resample before calling `esm_phylo_impute_niche()`.",
            sp
          ),
          call. = FALSE
        )
      }
      sv <- as.numeric(terra::values(s_in[[1L]], mat = FALSE))
      sw_f <- ifelse(is.finite(sv) & sv > 0, sv, 0.0)
    } else {
      xy <- .extract_xy_pres(s_in, target_crs = terra::crs(r_tmpl))
      cs <- terra::cellFromXY(r_tmpl, xy)
      cs <- cs[is.finite(cs) & cs >= 1L & cs <= terra::ncell(r_tmpl)]
      if (length(cs) > 0L) sw_f <- as.numeric(tabulate(cs, nbins = terra::ncell(r_tmpl)))
    }
    sw_v <- sw_f[valid_cells]
    sw_list[[sp]] <- sw_v
    n_occ_v[sp] <- sum(sw_v > 0)
  }

  cal_sp <- sp_ord[n_occ_v >= min_occ]
  imp_sp <- sp_ord[n_occ_v < min_occ]
  if (length(cal_sp) < 2L) {
    stop(
      sprintf(
        "Need at least 2 well-sampled species with >= %d occupied cells for phylogenetic imputation.",
        min_occ
      ),
      call. = FALSE
    )
  }

  # 1. Fit direct C++17 CNFA/ENFA on well-sampled clade members (tree-invariant, run once)
  cnfa_mods <- vector("list", length(cal_sp))
  names(cnfa_mods) <- cal_sp
  mar_mat <- matrix(NA_real_, nrow = n_sp, ncol = P, dimnames = list(sp_ord, var_names))
  sf_mat <- matrix(NA_real_, nrow = n_sp, ncol = P, dimnames = list(sp_ord, var_names))
  cov_list <- vector("list", n_sp)
  names(cov_list) <- sp_ord

  for (sp in cal_sp) {
    st <- cenfa_cov_stats_cpp(Xc, sw_list[[sp]], X_fut_opt = NULL, n_threads = nt)
    cm <- .fesm_solve_cnfa_core(st, var_names, has_fut = FALSE)
    cnfa_mods[[sp]] <- cm
    mar_mat[sp, ] <- cm$m_factor
    sf_mat[sp, ] <- cm$s_factor
    cov_list[[sp]] <- cm$cov_species
  }
  avg_cov_sp <- Reduce(`+`, lapply(cal_sp, function(s) cov_list[[s]])) / length(cal_sp)
  for (sp in imp_sp) {
    cov_list[[sp]] <- avg_cov_sp
  }

  # Precompute empirical observed z-centroids and shrinkage weights for data-deficient taxa
  obs_z_imp <- matrix(0.0, nrow = length(imp_sp), ncol = P, dimnames = list(imp_sp, var_names))
  w_emp_imp <- numeric(length(imp_sp))
  names(w_emp_imp) <- imp_sp
  for (idx_i in seq_along(imp_sp)) {
    sp <- imp_sp[idx_i]
    if (n_occ_v[sp] > 0L) {
      w_emp_imp[idx_i] <- n_occ_v[sp] / (n_occ_v[sp] + min_occ)
      obs_z_imp[idx_i, ] <- (colSums(Xc * sw_list[[sp]]) / sum(sw_list[[sp]]) - mu_g) / sd_g
    }
  }

  # Prepare projection environmental matrix once if project = TRUE
  r_suit <- NULL
  r_suit_sd <- NULL
  if (isTRUE(project)) {
    r_p <- if (is.null(env_proj)) env_cur else env_proj[[var_names]]
    Xp_full <- terra::values(r_p, mat = TRUE)
    storage.mode(Xp_full) <- "double"
    ok_p <- which(stats::complete.cases(Xp_full))
    Zp <- scale(Xp_full[ok_p, , drop = FALSE], center = mu_g, scale = sd_g)
    nc_p <- terra::ncell(r_p[[1L]])
    n_ok_p <- length(ok_p)

    # Precompute inverse species covariance for imputed species (shared across trees)
    S_avg_reg <- avg_cov_sp
    diag(S_avg_reg) <- diag(S_avg_reg) + 1e-4
    inv_S_avg <- solve(S_avg_reg)

    # Online Welford accumulators for imputed species suitability across trees
    imp_mean_suit <- matrix(
      0.0,
      nrow = n_ok_p,
      ncol = length(imp_sp),
      dimnames = list(NULL, imp_sp)
    )
    imp_m2_suit <- matrix(0.0, nrow = n_ok_p, ncol = length(imp_sp), dimnames = list(NULL, imp_sp))
  }

  # 2. Loop over trees: phylogenetic signal diagnostic + closed-form Pagel-lambda BLUP (+ online suitability)
  mar_imp_sum <- matrix(0.0, nrow = length(imp_sp), ncol = P, dimnames = list(imp_sp, var_names))
  sf_imp_sum <- matrix(0.0, nrow = length(imp_sp), ncol = P, dimnames = list(imp_sp, var_names))

  sig_lam <- matrix(NA_real_, nrow = n_trees, ncol = P, dimnames = list(NULL, var_names))
  sig_K <- matrix(NA_real_, nrow = n_trees, ncol = P, dimnames = list(NULL, var_names))
  sig_ll <- matrix(NA_real_, nrow = n_trees, ncol = P, dimnames = list(NULL, var_names))
  sig_ll0 <- matrix(NA_real_, nrow = n_trees, ncol = P, dimnames = list(NULL, var_names))
  sig_lr <- matrix(NA_real_, nrow = n_trees, ncol = P, dimnames = list(NULL, var_names))
  sig_p <- matrix(NA_real_, nrow = n_trees, ncol = P, dimnames = list(NULL, var_names))

  Y_cal_mar <- mar_mat[cal_sp, , drop = FALSE]
  Y_cal_sf <- sf_mat[cal_sp, , drop = FALSE]
  mean_cal_sf <- pmax(1e-4, colMeans(Y_cal_sf, na.rm = TRUE))
  ones_c <- rep(1.0, length(cal_sp))

  for (ti in seq_len(n_trees)) {
    V_phy <- ape::vcv.phylo(phys[[ti]])
    V_cc_raw <- V_phy[cal_sp, cal_sp, drop = FALSE]

    # Phylogenetic-signal diagnostic across calibrated clade members (profile-likelihood Pagel's lambda + Blomberg's K)
    for (j in seq_len(P)) {
      ps_j <- .fesm_pagel_lambda_one(Y_cal_mar[, j], V_cc_raw)
      sig_lam[ti, j] <- ps_j$lambda
      sig_K[ti, j] <- ps_j$blomberg_K
      sig_ll[ti, j] <- ps_j$logLik
      sig_ll0[ti, j] <- ps_j$logLik_0
      sig_lr[ti, j] <- ps_j$lr_stat
      sig_p[ti, j] <- ps_j$p_value
    }

    # Closed-form Pagel-lambda / Brownian PGLS conditional expectation (BLUP) for data-deficient taxa
    if (length(imp_sp) > 0L) {
      V_lam <- V_phy
      off_d <- row(V_lam) != col(V_lam)
      V_lam[off_d] <- V_lam[off_d] * lam
      diag(V_lam) <- diag(V_lam) + 1e-8

      V_cc <- V_lam[cal_sp, cal_sp, drop = FALSE]
      V_ic <- V_lam[imp_sp, cal_sp, drop = FALSE]
      inv_Vcc <- solve(V_cc)
      denom_r <- as.numeric(t(ones_c) %*% inv_Vcc %*% ones_c)

      impute_mat <- function(Y_cal) {
        mu_root <- as.numeric((t(ones_c) %*% inv_Vcc %*% Y_cal) / denom_r)
        resid_c <- sweep(Y_cal, 2L, mu_root, "-")
        sweep(V_ic %*% (inv_Vcc %*% resid_c), 2L, mu_root, "+")
      }

      mar_imp_t <- impute_mat(Y_cal_mar)
      sf_imp_t <- impute_mat(Y_cal_sf)
      sf_imp_t[] <- pmax(1e-4, sf_imp_t)

      # Blend with empirical mean where 1 <= n_occ < min_occ
      for (idx_i in seq_along(imp_sp)) {
        if (w_emp_imp[idx_i] > 0) {
          mar_imp_t[idx_i, ] <- w_emp_imp[idx_i] *
            obs_z_imp[idx_i, ] +
            (1.0 - w_emp_imp[idx_i]) * mar_imp_t[idx_i, ]
        }
      }

      mar_imp_sum <- mar_imp_sum + mar_imp_t
      sf_imp_sum <- sf_imp_sum + sf_imp_t

      if (isTRUE(project)) {
        for (idx_i in seq_along(imp_sp)) {
          # Wire PGLS-imputed per-variable sensitivity sf_imp_t into projection precision
          # (preserving clade correlation structure while scaling axis precision by sf_imp / mean_cal_sf)
          sf_scale <- sqrt(pmax(1e-4, sf_imp_t[idx_i, ]) / mean_cal_sf)
          diff_z <- sweep(Zp, 2L, mar_imp_t[idx_i, ], "-")
          diff_z_s <- sweep(diff_z, 2L, sf_scale, "*")
          md2 <- rowSums((diff_z_s %*% inv_S_avg) * diff_z_s)
          s_val <- stats::pchisq(md2, df = P, lower.tail = FALSE)
          delta <- s_val - imp_mean_suit[, idx_i]
          imp_mean_suit[, idx_i] <- imp_mean_suit[, idx_i] + delta / ti
          imp_m2_suit[, idx_i] <- imp_m2_suit[, idx_i] + delta * (s_val - imp_mean_suit[, idx_i])
        }
      }
    }
  }

  if (length(imp_sp) > 0L) {
    mar_mat[imp_sp, ] <- mar_imp_sum / n_trees
    sf_mat[imp_sp, ] <- sf_imp_sum / n_trees
  }

  # Summarize phylogenetic-signal diagnostics across trees
  safe_col_mean <- function(M) {
    vapply(
      seq_len(ncol(M)),
      function(j) {
        x <- M[, j]
        x <- x[is.finite(x)]
        if (length(x) > 0L) mean(x) else NA_real_
      },
      numeric(1)
    )
  }
  safe_col_sd <- function(M) {
    if (nrow(M) <= 1L) {
      return(rep(NA_real_, ncol(M)))
    }
    vapply(
      seq_len(ncol(M)),
      function(j) {
        x <- M[, j]
        x <- x[is.finite(x)]
        if (length(x) > 1L) stats::sd(x) else NA_real_
      },
      numeric(1)
    )
  }
  phylo_sig_df <- data.frame(
    predictor = var_names,
    lambda = safe_col_mean(sig_lam),
    lambda_sd = safe_col_sd(sig_lam),
    blomberg_K = safe_col_mean(sig_K),
    logLik = safe_col_mean(sig_ll),
    logLik_0 = safe_col_mean(sig_ll0),
    lr_stat = safe_col_mean(sig_lr),
    p_value = safe_col_mean(sig_p),
    n_calibrated = as.integer(length(cal_sp)),
    n_trees = as.integer(n_trees),
    stringsAsFactors = FALSE
  )
  rownames(phylo_sig_df) <- NULL

  # 3. Assemble [0, 1] Mahalanobis habitat suitability rasters (+ posterior SD for multiPhylo)
  if (isTRUE(project)) {
    suit_lyrs <- vector("list", n_sp)
    sd_lyrs <- if (is_multi) vector("list", n_sp) else NULL
    for (k in seq_len(n_sp)) {
      sp <- sp_ord[k]
      if (sp %in% cal_sp) {
        S_sp <- cov_list[[sp]]
        diag(S_sp) <- diag(S_sp) + 1e-4
        inv_S <- solve(S_sp)
        diff_z <- sweep(Zp, 2L, mar_mat[sp, ], "-")
        md2 <- rowSums((diff_z %*% inv_S) * diff_z)
        s_mean <- stats::pchisq(md2, df = P, lower.tail = FALSE)
        s_sd <- rep(0.0, n_ok_p)
      } else {
        idx_i <- match(sp, imp_sp)
        s_mean <- imp_mean_suit[, idx_i]
        s_sd <- if (n_trees > 1L) {
          sqrt(pmax(0.0, imp_m2_suit[, idx_i] / (n_trees - 1.0)))
        } else {
          rep(0.0, n_ok_p)
        }
      }
      full_v <- rep(NA_real_, nc_p)
      full_v[ok_p] <- s_mean
      rj <- terra::rast(r_p[[1L]])
      terra::values(rj) <- full_v
      names(rj) <- sp
      suit_lyrs[[k]] <- rj

      if (is_multi) {
        full_sd <- rep(NA_real_, nc_p)
        full_sd[ok_p] <- s_sd
        rsd <- terra::rast(r_p[[1L]])
        terra::values(rsd) <- full_sd
        names(rsd) <- sp
        sd_lyrs[[k]] <- rsd
      }
    }
    r_suit <- terra::rast(suit_lyrs)
    if (is_multi) r_suit_sd <- terra::rast(sd_lyrs)
  }

  sum_df <- data.frame(
    species = sp_ord,
    n_occ = as.integer(n_occ_v[sp_ord]),
    method = ifelse(sp_ord %in% cal_sp, "ENFA", "imputed"),
    marginality = sqrt(rowSums(mar_mat^2)),
    sensitivity = sqrt(rowMeans(sf_mat)),
    stringsAsFactors = FALSE
  )
  rownames(sum_df) <- NULL

  structure(
    list(
      summary = sum_df,
      niche_axes = mar_mat,
      s_factors = sf_mat,
      suitability = r_suit,
      suitability_sd = r_suit_sd,
      n_trees = as.integer(n_trees),
      phylo_signal = phylo_sig_df,
      cnfa_models = cnfa_mods,
      metadata = list(
        min_occ = min_occ,
        lambda = lam,
        n_calibrated = length(cal_sp),
        n_imputed = length(imp_sp),
        n_trees = as.integer(n_trees),
        predictors = var_names
      )
    ),
    class = "esm_phylo_impute_niche"
  )
}

#' @export
print.esm_phylo_impute_niche <- function(x, ...) {
  nt_str <- if (!is.null(x$n_trees) && x$n_trees > 1L) sprintf(" | %d trees", x$n_trees) else ""
  cat(sprintf(
    "<esm_phylo_impute_niche> %d species (%d ENFA calibrated, %d phylogenetically imputed | lambda=%.2f%s)\n",
    nrow(x$summary),
    x$metadata$n_calibrated,
    x$metadata$n_imputed,
    x$metadata$lambda,
    nt_str
  ))
  print(utils::head(x$summary, 10L), row.names = FALSE)
  invisible(x)
}
