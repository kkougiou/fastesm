# Internal helper: sanitize calibration & projection numeric matrices (or SpatRaster)
.prep_novelty_inputs <- function(cal_mat, proj_mat) {
  if (inherits(cal_mat, "esm_fit")) cal_mat <- cal_mat$cal_env
  if (is.data.frame(cal_mat)) {
    num_c <- vapply(cal_mat, is.numeric, logical(1))
    cal_m <- as.matrix(cal_mat[, num_c, drop = FALSE])
  } else {
    cal_m <- as.matrix(cal_mat)
  }
  storage.mode(cal_m) <- "double"
  if (nrow(cal_m) == 0L || ncol(cal_m) == 0L) {
    stop("`cal_mat` must have at least one continuous column and one row.", call. = FALSE)
  }
  ok_c <- stats::complete.cases(cal_m) & apply(cal_m, 1L, function(r) all(is.finite(r)))
  cal_m <- cal_m[ok_c, , drop = FALSE]
  if (nrow(cal_m) < 2L) stop("`cal_mat` needs at least 2 complete finite rows.", call. = FALSE)
  vnames <- colnames(cal_m)
  if (is.null(vnames)) vnames <- paste0("V", seq_len(ncol(cal_m)))
  colnames(cal_m) <- vnames

  is_rast <- inherits(proj_mat, "SpatRaster")
  r_tmpl <- NULL
  if (is_rast) {
    miss <- setdiff(vnames, names(proj_mat))
    if (length(miss) > 0L) {
      stop(sprintf("`proj_mat` SpatRaster is missing layer(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
    }
    r_tmpl <- proj_mat[[1L]]
    pm <- terra::values(proj_mat[[vnames]], mat = TRUE)
    storage.mode(pm) <- "double"
  } else {
    if (is.data.frame(proj_mat) && all(vnames %in% names(proj_mat))) {
      pm <- as.matrix(proj_mat[, vnames, drop = FALSE])
    } else {
      pm <- as.matrix(proj_mat)
      if (!is.null(colnames(pm)) && all(vnames %in% colnames(pm))) {
        pm <- pm[, vnames, drop = FALSE]
      }
    }
    storage.mode(pm) <- "double"
  }
  if (ncol(pm) != ncol(cal_m)) {
    stop("`proj_mat` column count does not match `cal_mat`.", call. = FALSE)
  }
  list(cal = cal_m, proj = pm, vars = vnames, is_rast = is_rast, r_tmpl = r_tmpl)
}

#' C++17 OpenMP Multivariate Environmental Similarity Surface (`MESS`)
#'
#' Computes Elith et al. (2010) Multivariate Environmental Similarity Surface
#' (`MESS`) and exact Most Dissimilar Variable (`MoD`) across projection cells
#' in C++17 + OpenMP using pre-sorted calibration empirical CDFs.
#'
#' @param cal_mat Numeric matrix/data.frame of calibration covariates, or an
#'   `"esm_fit"` object (uses `$cal_env`).
#' @param proj_mat Numeric matrix/data.frame (`n_cells x p`) or aligned
#'   `terra::SpatRaster` of projection covariates.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return When `proj_mat` is a `SpatRaster`, returns a 2-layer `SpatRaster`
#'   (`MESS` continuous similarity in `(-Inf, 100]` and `MoD` categorical
#'   limiting-variable layer). For matrix/`data.frame` input, returns a list
#'   with `$mess`, `$mod` (character variable name), `$mod_idx` (1-based integer),
#'   and `$vars`.
#' @references
#' Elith, J., Kearney, M. & Phillips, S. (2010). The art of modelling
#' range-shifting species. *Methods in Ecology and Evolution*, 1(4), 330-342.
#' <https://doi.org/10.1111/j.2041-210X.2010.00036.x>. (MESS.)
#' @export
esm_calc_mess <- function(cal_mat, proj_mat, n_threads = 1L) {
  inp <- .prep_novelty_inputs(cal_mat, proj_mat)
  p <- ncol(inp$cal)
  res <- mess_exdet_cpp(
    cal_mat   = inp$cal,
    proj_mat  = inp$proj,
    sigma_inv = matrix(0.0, 0L, 0L),
    chol_inv  = matrix(0.0, 0L, 0L),
    cal_mean  = colMeans(inp$cal),
    d2_max    = NA_real_,
    n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  )
  mod_chr <- ifelse(is.na(res$mod_mess), NA_character_, inp$vars[res$mod_mess])

  if (inp$is_rast) {
    r_m <- terra::rast(inp$r_tmpl); terra::values(r_m) <- res$mess; names(r_m) <- "MESS"
    r_d <- terra::rast(inp$r_tmpl); terra::values(r_d) <- res$mod_mess
    levels(r_d) <- data.frame(value = seq_len(p), MoD = inp$vars, stringsAsFactors = FALSE)
    names(r_d) <- "MoD"
    return(c(r_m, r_d))
  }
  list(mess = res$mess, mod = mod_chr, mod_idx = res$mod_mess, vars = inp$vars)
}

#' C++17 OpenMP Mesgaran ExDet Novelty (Type-1 Univariate & Type-2 Correlation)
#'
#' Computes Mesgaran et al. (2014) Extrapolation Detection (`ExDet`) decomposing
#' environmental novelty into Type-1 univariate range extrapolation (`NT1 < 0`)
#' and Type-2 novel multivariate correlation structure (`NT2 > 1`, regularized
#' Mahalanobis distance normalized by maximum calibration Mahalanobis distance),
#' together with the exact Most Influential Covariate (`MoD`) per cell. For
#' Type-1 novelty, `MoD` is the variable with the most negative univariate
#' excursion; for Type-2 novelty, `MoD` is the covariate whose omission yields
#' the largest reduction in regularized squared Mahalanobis distance
#' \eqn{D^2 - D_{-j}^2 = ((\Sigma_{\mathrm{reg}}^{-1} \Delta x)_j)^2 / (\Sigma_{\mathrm{reg}}^{-1})_{jj}},
#' equivalently maximizing Mesgaran et al.'s (2014) percentage reduction
#' \eqn{(D^2 - D_{-j}^2) / D^2}.
#'
#' @param cal_mat Numeric matrix/data.frame of calibration covariates, or an
#'   `"esm_fit"` object (uses `$cal_env`).
#' @param proj_mat Numeric matrix/data.frame (`n_cells x p`) or aligned
#'   `terra::SpatRaster` of projection covariates.
#' @param ridge Non-negative diagonal ridge regularization factor applied to the
#'   calibration covariance matrix before inversion so collinear or zero-variance
#'   predictors remain numerically stable (default `1e-8`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return When `proj_mat` is a `SpatRaster`, returns a 4-layer `SpatRaster`
#'   (`ExDet`, `NT1`, `NT2`, `MoD`). For matrix/`data.frame` input, returns a
#'   list with `$exdet`, `$nt1`, `$nt2`, `$class` (`"Type1_Univariate"`,
#'   `"Analogous"`, `"Type2_Correlation"`), `$mod`, `$mod_idx`, `$d2_max`, and
#'   `$vars`.
#' @references
#' Mesgaran, M. B., Cousens, R. D. & Webber, B. L. (2014). Here be dragons: a
#' tool for quantifying novelty due to covariate range and correlation change
#' when projecting species distribution models. *Diversity and Distributions*,
#' 20(10), 1147-1159. <https://doi.org/10.1111/ddi.12209>. (ExDet.)
#' @export
esm_calc_exdet <- function(cal_mat, proj_mat, ridge = 1e-8, n_threads = 1L) {
  inp <- .prep_novelty_inputs(cal_mat, proj_mat)
  cal <- inp$cal
  p   <- ncol(cal)
  mu  <- colMeans(cal)
  sd_v <- apply(cal, 2L, stats::sd)
  sd_v[!is.finite(sd_v)] <- 0.0
  # Identify active (non-constant) columns; standardize to correlation matrix R before
  # adding ridge so ExDet is strictly affine-invariant to arbitrary covariate scaling!
  tol_sd <- 1e-12 * pmax(1.0, abs(mu))
  act <- which(sd_v > tol_sd)
  sd_pass <- ifelse(sd_v > tol_sd, sd_v, 0.0)

  R_pinv_full <- matrix(0.0, nrow = p, ncol = p)
  null_basis  <- matrix(0.0, nrow = p, ncol = 0L)
  chol_inv    <- matrix(0.0, nrow = 0L, ncol = 0L)
  d2_max      <- NA_real_

  if (length(act) > 0L) {
    Z_act <- sweep(cal[, act, drop = FALSE], 2L, mu[act], "-")
    Z_act <- sweep(Z_act, 2L, sd_v[act], "/")
    R_mat <- stats::cov(Z_act)
    if (!is.matrix(R_mat)) R_mat <- matrix(R_mat, 1L, 1L)
    R_mat <- 0.5 * (R_mat + t(R_mat))
    ridge_val <- max(0.0, as.numeric(ridge))
    R_reg <- R_mat + diag(ridge_val, nrow = length(act), ncol = length(act))
    eig <- eigen(R_reg, symmetric = TRUE)
    ev <- eig$values
    V  <- eig$vectors
    max_ev <- max(ev[is.finite(ev)], 0.0)
    tol_ev <- max(1e-12, .Machine$double.eps * length(act)) * max(1.0, max_ev)
    keep <- is.finite(ev) & (ev > tol_ev)
    if (any(keep)) {
      Vk <- V[, keep, drop = FALSE]
      R_pinv_act <- Vk %*% (t(Vk) / ev[keep])
      R_pinv_act <- 0.5 * (R_pinv_act + t(R_pinv_act))
      R_pinv_full[act, act] <- R_pinv_act
      if (length(act) == p && all(keep)) {
        # Strictly positive definite full-rank precision matrix -> valid Schur-complement MoD
        ch_try <- tryCatch(chol(R_pinv_full), error = function(e) NULL)
        if (!is.null(ch_try)) chol_inv <- ch_try
      }
      d2_cal <- rowSums((Z_act %*% R_pinv_act) * Z_act)
      d2_max <- max(d2_cal[is.finite(d2_cal)], 0.0)
      if (!is.finite(d2_max) || d2_max <= 0.0) d2_max <- NA_real_
    }
    if (any(!keep)) {
      Vnull <- V[, !keep, drop = FALSE]
      nb <- matrix(0.0, nrow = p, ncol = ncol(Vnull))
      nb[act, ] <- Vnull
      null_basis <- nb
    }
  }

  res <- mess_exdet_cpp(
    cal_mat    = cal,
    proj_mat   = inp$proj,
    sigma_inv  = R_pinv_full,
    chol_inv   = chol_inv,
    cal_mean   = mu,
    d2_max     = d2_max,
    n_threads  = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
    cal_sd     = sd_pass,
    null_basis = null_basis
  )

  mod_chr <- ifelse(is.na(res$mod_exdet), NA_character_, inp$vars[res$mod_exdet])
  cls <- rep(NA_character_, length(res$exdet))
  ok <- is.finite(res$nt1)
  cls[ok & res$nt1 < 0] <- "Type1_Univariate"
  # Note: off-subspace queries on singular S produce nt2 = +Inf -> Type2_Correlation (parity with esm_calc_shape)
  cls[ok & res$nt1 >= 0 & !is.na(res$nt2) & res$nt2 > 1.0] <- "Type2_Correlation"
  cls[ok & res$nt1 >= 0 & (is.na(res$nt2) | res$nt2 <= 1.0)] <- "Analogous"

  if (inp$is_rast) {
    r_ex <- terra::rast(inp$r_tmpl); terra::values(r_ex) <- res$exdet; names(r_ex) <- "ExDet"
    r_n1 <- terra::rast(inp$r_tmpl); terra::values(r_n1) <- res$nt1;   names(r_n1) <- "NT1"
    r_n2 <- terra::rast(inp$r_tmpl); terra::values(r_n2) <- res$nt2;   names(r_n2) <- "NT2"
    r_md <- terra::rast(inp$r_tmpl); terra::values(r_md) <- res$mod_exdet
    levels(r_md) <- data.frame(value = seq_len(p), MoD = inp$vars, stringsAsFactors = FALSE)
    names(r_md) <- "MoD"
    return(c(r_ex, r_n1, r_n2, r_md))
  }

  list(
    exdet   = res$exdet,
    nt1     = res$nt1,
    nt2     = res$nt2,
    class   = cls,
    mod     = mod_chr,
    mod_idx = res$mod_exdet,
    d2_max  = d2_max,
    vars    = inp$vars
  )
}

#' Map the Dominant Environmental Limiting / Novelty Driver Per Pixel
#'
#' Identifies the exact predictor variable driving environmental novelty (`ExDet`
#' or `MESS`) at every cell of a transfer scenario relative to an `"esm_fit"`
#' calibration space.
#'
#' @param fit An `"esm_fit"` object (uses `fit$cal_env`) or numeric calibration
#'   matrix/data.frame.
#' @param scenario_env Aligned `terra::SpatRaster` or numeric `data.frame`/matrix
#'   for a transfer scenario.
#' @param metric Novelty criterion used to identify the dominant variable:
#'   `"exdet"` (default; Mesgaran Type-1/Type-2 Most Influential Variable, `NA`
#'   inside analogous climate space) or `"mess"` (Elith Most Dissimilar Variable
#'   everywhere).
#' @param ridge Diagonal ridge regularization passed to [esm_calc_exdet()].
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return A categorical single-layer `terra::SpatRaster` (`limiting_factor`,
#'   with `levels()` set to predictor names) when `scenario_env` is a
#'   `SpatRaster`, or a `data.frame` (`variable`, `var_idx`, `score`, `novelty_class`)
#'   otherwise.
#' @references
#' Elith, J., Kearney, M. & Phillips, S. (2010). The art of modelling
#' range-shifting species. *Methods in Ecology and Evolution*, 1(4), 330-342.
#' <https://doi.org/10.1111/j.2041-210X.2010.00036.x>.
#'
#' Mesgaran, M. B., Cousens, R. D. & Webber, B. L. (2014). Here be dragons: a
#' tool for quantifying novelty due to covariate range and correlation change
#' when projecting species distribution models. *Diversity and Distributions*,
#' 20(10), 1147-1159. <https://doi.org/10.1111/ddi.12209>.
#' @export
esm_limiting_factor <- function(fit,
                                scenario_env,
                                metric = c("exdet", "mess"),
                                ridge = 1e-8,
                                n_threads = 1L) {
  metric <- match.arg(metric)
  if (metric == "exdet") {
    out <- esm_calc_exdet(fit, scenario_env, ridge = ridge, n_threads = n_threads)
    if (inherits(out, "SpatRaster")) {
      r_lf <- out[["MoD"]]
      names(r_lf) <- "limiting_factor"
      return(r_lf)
    }
    return(data.frame(
      variable      = out$mod,
      var_idx       = out$mod_idx,
      score         = out$exdet,
      novelty_class = out$class,
      stringsAsFactors = FALSE
    ))
  } else {
    out <- esm_calc_mess(fit, scenario_env, n_threads = n_threads)
    if (inherits(out, "SpatRaster")) {
      r_lf <- out[["MoD"]]
      names(r_lf) <- "limiting_factor"
      return(r_lf)
    }
    return(data.frame(
      variable      = out$mod,
      var_idx       = out$mod_idx,
      score         = out$mess,
      novelty_class = ifelse(is.na(out$mess), NA_character_, ifelse(out$mess < 0, "Novel_MESS", "Analogous")),
      stringsAsFactors = FALSE
    ))
  }
}
