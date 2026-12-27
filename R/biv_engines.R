# Internal multi-algorithm compiled C++17 bivariate compilers & predictors
# Supports: glm, gam (mgcv), ann (nnet), gbm (gbm), maxnet (maxnet), sre (Surface Range Envelope)
# Continuous pairs compile to exact C++17 OpenMP evaluators (`engine_used = "cpp_exact"`).
# Factor-containing pairs route cleanly to exact upstream native predictors
# (`engine_used = "native_factor_fallback"`), recorded explicitly in provenance.

#' @noRd
.fesm_supported_algorithms <- function() {
  c("rf", "glm", "gam", "ann", "gbm", "maxnet", "sre", "mars", "svm", "firth_glm", "ppm", "qda")
}

#' @noRd
.fesm_check_algo_pkg <- function(algorithm) {
  if (algorithm == "gam" && !requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' must be installed when `algorithm = 'gam'`. Install with `install.packages('mgcv')`.",
         call. = FALSE)
  }
  if (algorithm == "ann" && !requireNamespace("nnet", quietly = TRUE)) {
    stop("Package 'nnet' must be installed when `algorithm = 'ann'`. Install with `install.packages('nnet')`.",
         call. = FALSE)
  }
  if (algorithm == "gbm" && !requireNamespace("gbm", quietly = TRUE)) {
    stop("Package 'gbm' must be installed when `algorithm = 'gbm'`. Install with `install.packages('gbm')`.",
         call. = FALSE)
  }
  if (algorithm == "maxnet" && !requireNamespace("maxnet", quietly = TRUE)) {
    stop("Package 'maxnet' must be installed when `algorithm = 'maxnet'`. Install with `install.packages('maxnet')`.",
         call. = FALSE)
  }
  for (pkg in intersect(algorithm, c("mars", "svm"))) {
    dependency <- if (pkg == "mars") "earth" else "kernlab"
    if (!requireNamespace(dependency, quietly = TRUE)) {
      stop("Package '", dependency, "' must be installed for algorithm '", pkg, "'.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' @noRd
.fesm_algo_pkg_version <- function(algorithm, backend = "ranger") {
  pkg <- switch(algorithm,
    rf     = backend,
    glm    = "fastesm",
    ppm =,
    qda =,
    firth_glm = "fastesm",
    gam    = "mgcv",
    ann    = "nnet",
    gbm    = "gbm",
    maxnet = "maxnet",
    sre    = "fastesm",
    mars   = "earth",
    svm    = "kernlab"
  )
  if (pkg == "fastesm") return(as.character(utils::packageVersion("fastesm")))
  if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_
}

#' @noRd
.fesm_case_weights <- function(y, class_balance) {
  y_int <- as.integer(y)
  n <- length(y_int)
  if (identical(class_balance, "none")) {
    return(rep(1.0, n))
  }
  n1 <- sum(y_int == 1L)
  n0 <- sum(y_int == 0L)
  if (n1 < 1L || n0 < 1L) return(rep(1.0, n))
  w <- ifelse(y_int == 1L, 0.5 / n1, 0.5 / n0)
  w * n
}

# --- Exact 1D Piecewise-Cubic Compiler for mgcv::gam smooths (tp, cr, bs, ps) ---
#' @noRd
.fesm_compile_mgcv_1d_smooth <- function(gam_obj, vname) {
  # Check if vname is represented by a 1D smooth in gam_obj$smooth
  sm_idx <- NA_integer_
  if (length(gam_obj$smooth) > 0L) {
    for (i in seq_along(gam_obj$smooth)) {
      if (identical(gam_obj$smooth[[i]]$term, vname)) {
        sm_idx <- i
        break
      }
    }
  }
  if (is.na(sm_idx)) {
    # Parametric linear (or quadratic) term fallback when unique values < 3
    cf <- stats::coef(gam_obj)
    b1 <- if (vname %in% names(cf) && is.finite(cf[[vname]])) as.numeric(cf[[vname]]) else 0.0
    return(list(knots = 0.0, inv_h = c(1.0, 1.0), c0 = c(0.0, 0.0), c1 = c(b1, b1), c2 = c(0.0, 0.0), c3 = c(0.0, 0.0)))
  }

  sm <- gam_obj$smooth[[sm_idx]]
  p_idx <- seq(sm$first.para, sm$last.para)
  beta_s <- as.numeric(stats::coef(gam_obj)[p_idx])
  beta_s[!is.finite(beta_s)] <- 0.0

  knots <- if (!is.null(sm$xp)) {
    sort(unique(as.numeric(sm$xp)))
  } else if (!is.null(sm$Xu)) {
    sh <- if (!is.null(sm$shift) && length(sm$shift) >= 1L && is.finite(sm$shift[1L])) as.numeric(sm$shift[1L]) else 0.0
    sort(unique(as.numeric(sm$Xu[, 1L]) + sh))
  } else if (!is.null(sm$knots)) {
    sort(unique(as.numeric(sm$knots)))
  } else {
    NULL
  }
  if (is.null(knots) || length(knots) < 2L) return(NULL)
  m <- length(knots)

  # Exact closed-form inverse of unit Vandermonde at t = (0, 1/3, 2/3, 1):
  # Store unscaled unit-interval coefficients + inv_h = 1/h -> zero h^3 cancellation!
  V_unit_inv <- solve(cbind(1.0, c(0, 1 / 3, 2 / 3, 1), c(0, 1 / 3, 2 / 3, 1)^2, c(0, 1 / 3, 2 / 3, 1)^3))

  inv_h <- numeric(m + 1L)
  c0 <- numeric(m + 1L)
  c1 <- numeric(m + 1L)
  c2 <- numeric(m + 1L)
  c3 <- numeric(m + 1L)
  span <- max(1e-3, knots[m] - knots[1L])

  hs <- numeric(m - 1L)
  for (j in seq_len(m - 1L)) {
    h <- knots[j + 1L] - knots[j]
    if (!is.finite(h) || h <= 0) return(NULL)
    hs[j] <- h
  }

  # Vectorized single mgcv::PredictMat() call across left tail, all (m - 1) interior intervals, and right tail
  h_left  <- -0.25 * span
  h_right <-  0.25 * span
  x_all <- numeric(2L + 4L * (m - 1L) + 2L)
  x_all[1L] <- knots[1L]
  x_all[2L] <- knots[1L] + h_left
  for (j in seq_len(m - 1L)) {
    h <- hs[j]
    off <- 2L + 4L * (j - 1L)
    x_all[off + 1L] <- knots[j] + 0.0
    x_all[off + 2L] <- knots[j] + h / 3.0
    x_all[off + 3L] <- knots[j] + 2.0 * h / 3.0
    x_all[off + 4L] <- knots[j] + h
  }
  off_r <- 2L + 4L * (m - 1L)
  x_all[off_r + 1L] <- knots[m]
  x_all[off_r + 2L] <- knots[m] + h_right

  nd_all <- data.frame(x = x_all)
  names(nd_all) <- vname
  y_all <- as.numeric(mgcv::PredictMat(sm, nd_all) %*% beta_s)
  if (any(!is.finite(y_all))) return(NULL)

  # Exterior tails for supported 1D cubic bases (cr, tp, bs, ps) are analytically linear:
  # encode exact linear extrapolation with c2 = c3 = 0 so far-tail predictions never amplify rounding residues.
  inv_h[1L] <- 1.0 / h_left
  c0[1L] <- y_all[1L]; c1[1L] <- y_all[2L] - y_all[1L]; c2[1L] <- 0.0; c3[1L] <- 0.0

  for (j in seq_len(m - 1L)) {
    off <- 2L + 4L * (j - 1L)
    cc <- as.numeric(V_unit_inv %*% y_all[(off + 1L):(off + 4L)])
    inv_h[j + 1L] <- 1.0 / hs[j]
    c0[j + 1L] <- cc[1L]; c1[j + 1L] <- cc[2L]; c2[j + 1L] <- cc[3L]; c3[j + 1L] <- cc[4L]
  }

  inv_h[m + 1L] <- 1.0 / h_right
  c0[m + 1L] <- y_all[off_r + 1L]; c1[m + 1L] <- y_all[off_r + 2L] - y_all[off_r + 1L]; c2[m + 1L] <- 0.0; c3[m + 1L] <- 0.0

  list(knots = knots, inv_h = inv_h, c0 = c0, c1 = c1, c2 = c2, c3 = c3)
}

#' @noRd
.fesm_compile_biv_gam <- function(gam_obj, v1, v2) {
  b0 <- unname(as.numeric(stats::coef(gam_obj)[1L]))
  if (!is.finite(b0)) return(NULL)
  s1 <- .fesm_compile_mgcv_1d_smooth(gam_obj, v1)
  s2 <- .fesm_compile_mgcv_1d_smooth(gam_obj, v2)
  if (is.null(s1) || is.null(s2)) return(NULL)
  list(intercept = b0, s1 = s1, s2 = s2)
}

# --- Exact Compiler for nnet::nnet ---
#' @noRd
.fesm_compile_biv_ann <- function(nn_obj, linout = FALSE) {
  n_vec <- as.integer(nn_obj$n)
  if (length(n_vec) != 3L || n_vec[1L] != 2L || n_vec[3L] != 1L) return(NULL)
  H <- n_vec[2L]
  nconn <- as.integer(nn_obj$nconn)
  conn <- as.integer(nn_obj$conn)
  wts <- as.numeric(nn_obj$wts)

  b1 <- numeric(H)
  w11 <- numeric(H)
  w12 <- numeric(H)
  if (H > 0L) {
    for (h in seq_len(H)) {
      u <- 2L + h
      s0 <- nconn[u + 1L] + 1L
      s1 <- nconn[u + 2L]
      if (s0 <= s1) {
        for (pos in s0:s1) {
          src <- conn[pos]
          if (src == 0L) b1[h] <- wts[pos]
          else if (src == 1L) w11[h] <- wts[pos]
          else if (src == 2L) w12[h] <- wts[pos]
        }
      }
    }
  }
  u_out <- 3L + H
  s0 <- nconn[u_out + 1L] + 1L
  s1 <- nconn[u_out + 2L]
  b2 <- 0.0; ws1 <- 0.0; ws2 <- 0.0; w2 <- numeric(H); has_skip <- FALSE
  if (s0 <= s1) {
    for (pos in s0:s1) {
      src <- conn[pos]
      if (src == 0L) b2 <- wts[pos]
      else if (src == 1L) { ws1 <- wts[pos]; has_skip <- TRUE }
      else if (src == 2L) { ws2 <- wts[pos]; has_skip <- TRUE }
      else if (src >= 3L && src <= 2L + H) w2[src - 2L] <- wts[pos]
    }
  }
  list(
    H = H, skip = has_skip, linout = isTRUE(linout),
    b1 = b1, w11 = w11, w12 = w12, b2 = b2, w2 = w2, ws1 = ws1, ws2 = ws2
  )
}

# --- Exact Compiler for maxnet::maxnet ---
#' @noRd
.fesm_compile_biv_maxnet <- function(mx_obj, v1, v2, clamp = TRUE, pred_type = "cloglog") {
  out_code <- match(pred_type, c("cloglog", "logistic", "exponential", "link")) - 1L
  if (is.na(out_code)) stop("Unsupported maxnet `pred_type`: ", pred_type, call. = FALSE)
  b <- mx_obj$betas
  nms <- names(b)
  F_n <- length(b)
  ftype <- integer(F_n)
  fvar <- integer(F_n)
  p1 <- numeric(F_n)
  p2 <- numeric(F_n)
  fmin <- if (F_n > 0L) as.numeric(mx_obj$featuremins[nms]) else numeric(0)
  fmax <- if (F_n > 0L) as.numeric(mx_obj$featuremaxs[nms]) else numeric(0)

  for (j in seq_len(F_n)) {
    nm <- nms[j]
    if (nm == v1) {
      ftype[j] <- 0L; fvar[j] <- 0L
    } else if (nm == v2) {
      ftype[j] <- 0L; fvar[j] <- 1L
    } else if (nm == sprintf("I(%s^2)", v1)) {
      ftype[j] <- 1L; fvar[j] <- 0L
    } else if (nm == sprintf("I(%s^2)", v2)) {
      ftype[j] <- 1L; fvar[j] <- 1L
    } else if (nm == sprintf("%s:%s", v1, v2) || nm == sprintf("%s:%s", v2, v1)) {
      ftype[j] <- 2L; fvar[j] <- 0L
    } else if (startsWith(nm, "hinge(")) {
      m <- regexec("^hinge\\(([^)]+)\\):([^:]+):([^:]+)$", nm)
      parts <- regmatches(nm, m)[[1L]]
      if (length(parts) != 4L) return(NULL)
      ftype[j] <- 3L
      fvar[j] <- if (parts[2L] == v1) 0L else if (parts[2L] == v2) 1L else return(NULL)
      p1[j] <- as.numeric(parts[3L])
      p2[j] <- as.numeric(parts[4L])
    } else if (startsWith(nm, "thresholds(")) {
      m <- regexec("^thresholds\\(([^)]+)\\):([^:]+)$", nm)
      parts <- regmatches(nm, m)[[1L]]
      if (length(parts) != 3L) return(NULL)
      ftype[j] <- 4L
      fvar[j] <- if (parts[2L] == v1) 0L else if (parts[2L] == v2) 1L else return(NULL)
      p1[j] <- as.numeric(parts[3L])
    } else {
      return(NULL)
    }
  }

  vmin0 <- unname(as.numeric(mx_obj$varmin[v1]))
  vmax0 <- unname(as.numeric(mx_obj$varmax[v1]))
  vmin1 <- unname(as.numeric(mx_obj$varmin[v2]))
  vmax1 <- unname(as.numeric(mx_obj$varmax[v2]))
  if (any(!is.finite(c(vmin0, vmax0, vmin1, vmax1)))) return(NULL)

  list(
    clamp = isTRUE(clamp),
    out_type = as.integer(out_code),
    alpha = as.numeric(mx_obj$alpha),
    entropy = as.numeric(mx_obj$entropy),
    vmin0 = vmin0, vmax0 = vmax0, vmin1 = vmin1, vmax1 = vmax1,
    ftype = ftype, fvar = fvar,
    beta = unname(as.numeric(b)),
    p1 = p1, p2 = p2, fmin = fmin, fmax = fmax
  )
}

# --- Gate-passing earth and kernlab compilers ---
#' @noRd
.fesm_compile_biv_mars <- function(model) {
  selected <- model$selected.terms
  direction <- model$dirs[selected, , drop = FALSE]
  cut <- model$cuts[selected, , drop = FALSE]
  coefficients <- as.numeric(model$glm.coefficients)
  if (ncol(direction) != 2L || length(coefficients) != nrow(direction)) {
    stop("Unsupported earth basis dimensions for a continuous bivariate model.", call. = FALSE)
  }
  list(coefficients = coefficients, direction = as.numeric(direction), cut = as.numeric(cut))
}

#' @noRd
.fesm_compile_biv_svm <- function(model) {
  support <- kernlab::xmatrix(model)[[1L]]
  scaling <- kernlab::scaling(model)
  center <- c(0, 0)
  scale <- c(1, 1)
  if (length(scaling$scaled) && any(scaling$scaled)) {
    center[scaling$scaled] <- scaling$x.scale$`scaled:center`
    scale[scaling$scaled] <- scaling$x.scale$`scaled:scale`
  }
  probability <- kernlab::prob.model(model)[[1L]]
  if (ncol(support) != 2L || !identical(kernlab::lev(model), c("0", "1")) ||
      is.null(probability$A) || is.null(probability$B)) {
    stop("SVM compilation requires a binary 0/1 probability model with two predictors.", call. = FALSE)
  }
  list(sv = as.numeric(support), coef = as.numeric(kernlab::coef(model)[[1L]]),
       center = center, scale = scale, sigma = kernlab::kpar(kernlab::kernelf(model))$sigma,
       offset = as.numeric(kernlab::b(model)), A = probability$A, B = probability$B)
}

#' @noRd
.fesm_validate_new_algo_args <- function(algorithm, args) {
  allowed <- if (algorithm == "mars") c("degree", "nprune", "penalty") else c("C", "sigma", "scaled", "tol")
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))) ||
                       anyDuplicated(names(args)) || any(!names(args) %in% allowed))) {
    stop("Unsupported or unnamed ", algorithm, " hyperparameters; allowed: ",
         paste(allowed, collapse = ", "), ".", call. = FALSE)
  }
  for (name in setdiff(names(args), "scaled")) {
    value <- args[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0 || (name %in% c("degree", "nprune", "C", "sigma", "tol") && value <= 0)) {
      stop("`", name, "` must be a finite ", if (name == "penalty") "non-negative" else "positive",
           " scalar.", call. = FALSE)
    }
    if (name %in% c("degree", "nprune") && value != as.integer(value)) {
      stop("`", name, "` must be an integer.", call. = FALSE)
    }
  }
  if (!is.null(args$degree) && !args$degree %in% 1:2) stop("MARS `degree` must be 1 or 2.", call. = FALSE)
  if (!is.null(args$scaled) && (!is.logical(args$scaled) || length(args$scaled) != 1L || is.na(args$scaled))) {
    stop("SVM `scaled` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(TRUE)
}

# Prepare unconstrained marginal smooths once per predictor and training fold.
# mgcv still assembles the pair design, imposes constraints and estimates
# smoothing parameters under the requested criterion.
.fesm_gam_basis_settings <- function(algo_args) {
  basis <- if (is.null(algo_args$bs)) "cr" else as.character(algo_args$bs)[1L]
  basis <- match.arg(basis, c("cr", "tp", "bs", "ps"))
  minimum <- if (identical(basis, "bs")) 5L else 3L
  dimension <- if (is.null(algo_args$k)) max(4L, minimum) else max(minimum, as.integer(algo_args$k))
  list(basis = basis, minimum = minimum, dimension = dimension)
}

.fesm_fold_gam_bases <- function(x, y, state, algo_args) {
  settings <- .fesm_gam_basis_settings(algo_args)
  lapply(seq_len(ncol(state)), function(split) {
    train <- which(state[, split] == 1L)
    if (!any(state[, split] == 0L) ||
        !any(y[train] == 1L) || !any(y[train] == 0L)) return(NULL)
    marginal <- lapply(names(x), function(variable) {
      values <- x[[variable]][train]
      if (!is.numeric(values) || !all(is.finite(values))) return(NULL)
      k <- min(settings$dimension, length(unique(values)) - 1L)
      if (k < settings$minimum) return(NULL)
      smooth <- do.call(mgcv::s, list(as.name(variable), k = k, bs = settings$basis))
      data <- stats::setNames(list(values), variable)
      # Let the regular GAM path handle upstream basis failures.
      tryCatch(mgcv::smooth.construct(smooth, data, NULL), error = function(error) NULL)
    })
    stats::setNames(marginal, names(x))
  })
}

#' @exportS3Method mgcv::smooth.construct
smooth.construct.fesm_cached.smooth.spec <- function(object, data, knots) {
  object$xt
}

# --- Single-Pair Non-RF Fitter ---
#' @noRd
.fesm_validate_glm_ridge <- function(ridge, numeric_only) {
  if (is.null(ridge)) return(0.0)
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) {
    stop("GLM `ridge` must be a finite non-negative number.", call. = FALSE)
  }
  if (ridge > 0 && !numeric_only) {
    stop("Positive GLM `ridge` requires all numeric predictors.", call. = FALSE)
  }
  ridge
}

.fesm_fit_biv_nonrf <- function(algorithm,
                                x_df,
                                y,
                                class_balance = "equal_weight",
                                algo_args = list(),
                                seed = 1L,
                                keep_raw_model = TRUE,
                                gam_basis = NULL) {
  y_int <- as.integer(y)
  n1 <- sum(y_int == 1L)
  n0 <- sum(y_int == 0L)
  if (n1 < 1L || (algorithm != "sre" && n0 < 1L)) {
    stop("Cannot fit bivariate model: training data lacks presences or pseudo-absences.", call. = FALSE)
  }

  v1 <- names(x_df)[1L]
  v2 <- names(x_df)[2L]
  is_num1 <- is.numeric(x_df[[1L]])
  is_num2 <- is.numeric(x_df[[2L]])
  both_num <- is_num1 && is_num2
  w_case <- .fesm_case_weights(y_int, class_balance)

  if (algorithm %in% c("ppm", "qda")) {
    if (!both_num) stop("PPM and QDA require numeric predictors.", call. = FALSE)
    if (algorithm == "ppm") {
      compiled <- .fesm_fit_ppm(x_df, y_int, algo_args)
    } else {
      controls <- .fesm_qda_controls(algo_args)
      compiled <- fit_biv_qda_cpp(
        as.matrix(x_df), as.numeric(y_int), w_case, controls$mode == "posterior",
        controls$shrink, controls$eigen_floor
      )
    }
    return(structure(list(
      algorithm = algorithm, vars = c(v1, v2), engine_used = "cpp_exact",
      compiled = compiled, raw_model = if (keep_raw_model) compiled else NULL,
      class_balance_effective = if (algorithm == "ppm") "none" else class_balance
    ), class = "fesm_biv_model"))
  }

  # Track observed factor levels in this training fold so spatial-block CV never
  # crashes on single-level training factors or unseen test-fold factor levels.
  trained_xlevels <- list()
  fac1_ok <- TRUE
  fac2_ok <- TRUE
  if (!is_num1) {
    obs1 <- sort(unique(as.character(x_df[[1L]][!is.na(x_df[[1L]])])))
    fac1_ok <- length(obs1) >= 2L
    if (fac1_ok) {
      x_df[[1L]] <- factor(as.character(x_df[[1L]]), levels = obs1)
      trained_xlevels[[v1]] <- obs1
    }
  }
  if (!is_num2) {
    obs2 <- sort(unique(as.character(x_df[[2L]][!is.na(x_df[[2L]])])))
    fac2_ok <- length(obs2) >= 2L
    if (fac2_ok) {
      x_df[[2L]] <- factor(as.character(x_df[[2L]]), levels = obs2)
      trained_xlevels[[v2]] <- obs2
    }
  }
  active_vars <- c(if (is_num1 || fac1_ok) v1, if (is_num2 || fac2_ok) v2)

  if (algorithm == "firth_glm") {
    controls <- .fesm_firth_controls(algo_args)
    fit <- if (both_num) {
      fit_biv_firth_cpp(as.matrix(x_df), as.numeric(y_int), w_case,
                        controls$poly, controls$inter, controls$maxit, controls$maxstep, controls$tol)
    } else {
      .fesm_firth_factor_fit(x_df, as.numeric(y_int), w_case, controls, active_vars)
    }
    engine <- if (fit$status == "rank_deficient") "rejected_rank_deficient" else if (both_num) {
      "cpp_exact"
    } else "native_factor_fallback"
    return(structure(list(
      algorithm = algorithm, vars = c(v1, v2), engine_used = engine,
      compiled = if (both_num) fit else NULL,
      raw_model = if (!both_num) fit else NULL, trained_xlevels = trained_xlevels,
      stop_status = fit$status, firth_poly = fit$poly, firth_inter = fit$inter,
      firth_fallback = isTRUE(fit$fallback), firth_max_score = fit$max_score
    ), class = "fesm_biv_model"))
  }

  if (algorithm == "glm") {
    poly <- if (is.null(algo_args$poly)) 2L else as.integer(algo_args$poly)
    if (!(poly %in% c(1L, 2L))) stop("GLM `poly` must be 1 or 2.", call. = FALSE)
    inter <- if (is.null(algo_args$inter)) TRUE else isTRUE(algo_args$inter)
    ridge <- .fesm_validate_glm_ridge(algo_args$ridge, both_num)
    if (both_num) {
      X_m <- cbind(as.numeric(x_df[[1L]]), as.numeric(x_df[[2L]]))
      fit <- fit_biv_glm_batch_cpp(
        X = X_m, y = as.numeric(y_int), w_case = w_case,
        v1_idx0 = 0L, v2_idx0 = 1L,
        poly = poly, inter = inter, max_iter = 50L, tol = 1e-12,
        ridge = ridge, n_threads = 1L
      )
      return(structure(list(
        algorithm = "glm", vars = c(v1, v2), engine_used = "cpp_exact",
        compiled = list(beta = as.numeric(fit[1L, ]), poly = poly, inter = inter),
        raw_model = NULL, stop_status = attr(fit, "stop_status")[[1L]]
      ), class = "fesm_biv_model"))
    }
    df_fit <- x_df
    df_fit$.y <- y_int
    terms_v <- character(0)
    if (v1 %in% active_vars) terms_v <- c(terms_v, if (is_num1 && poly == 2L) sprintf("%s + I(%s^2)", v1, v1) else v1)
    if (v2 %in% active_vars) terms_v <- c(terms_v, if (is_num2 && poly == 2L) sprintf("%s + I(%s^2)", v2, v2) else v2)
    fml_s <- if (length(terms_v) == 0L) {
      ".y ~ 1"
    } else if (length(terms_v) == 2L && isTRUE(inter)) {
      sprintf(".y ~ %s + %s + %s:%s", terms_v[1L], terms_v[2L], v1, v2)
    } else {
      sprintf(".y ~ %s", paste(terms_v, collapse = " + "))
    }
    mod <- suppressWarnings(do.call(stats::glm, list(
      formula = stats::as.formula(fml_s, env = baseenv()), data = df_fit,
      family = stats::binomial(), weights = w_case
    )))
    return(structure(list(
      algorithm = "glm", vars = c(v1, v2), engine_used = "native_factor_fallback",
      compiled = NULL, raw_model = mod, trained_xlevels = trained_xlevels,
      stop_status = if (!isTRUE(mod$converged)) "non_convergent" else if (isTRUE(mod$boundary)) "boundary" else "converged"
    ), class = "fesm_biv_model"))
  }

  if (algorithm == "gam") {
    .fesm_check_algo_pkg("gam")
    settings <- .fesm_gam_basis_settings(algo_args)
    method <- if (is.null(algo_args$method)) "REML" else as.character(algo_args$method)[1L]
    df_fit <- x_df
    df_fit$.y <- y_int

    term_for <- function(vn, is_num, use_cache) {
      if (!is_num) return(vn)
      nu <- length(unique(df_fit[[vn]][is.finite(df_fit[[vn]])]))
      k_use <- min(settings$dimension, nu - 1L)
      if (k_use < settings$minimum) return(vn)
      if (use_cache && !is.null(gam_basis[[vn]])) {
        return(sprintf("s(%s, k = %d, bs = 'fesm_cached', xt = cached[[%dL]])",
                       vn, k_use, match(vn, names(gam_basis))))
      }
      sprintf("s(%s, k = %d, bs = '%s')", vn, k_use, settings$basis)
    }
    make_formula <- function(use_cache) {
      gam_terms <- character(0)
      if (v1 %in% active_vars) gam_terms <- c(gam_terms, term_for(v1, is_num1, use_cache))
      if (v2 %in% active_vars) gam_terms <- c(gam_terms, term_for(v2, is_num2, use_cache))
      formula_env <- asNamespace("mgcv")
      if (use_cache) {
        formula_env <- new.env(parent = formula_env)
        formula_env$cached <- gam_basis
      }
      stats::as.formula(
        if (length(gam_terms) == 0L) ".y ~ 1" else sprintf(".y ~ %s", paste(gam_terms, collapse = " + ")),
        env = formula_env
      )
    }
    # Missing rows change mgcv's model-frame support and invalidate the cache.
    use_cache <- length(gam_basis) > 0L && both_num &&
      all(is.finite(x_df[[1L]])) && all(is.finite(x_df[[2L]]))
    fml <- make_formula(use_cache)
    mod <- tryCatch(
      suppressWarnings(do.call(mgcv::gam, list(
        formula = fml, data = df_fit, family = stats::binomial(),
        weights = w_case, method = method
      ))),
      error = function(e) {
        if (use_cache) {
          fml <- make_formula(FALSE)
          uncached <- tryCatch(
            suppressWarnings(mgcv::gam(fml, data = df_fit, family = stats::binomial(),
                                       weights = w_case, method = method)),
            error = function(error) NULL
          )
          if (!is.null(uncached)) return(uncached)
        }
        # Upstream mgcv::gam() P-IRLS can abort ("inner loop 3; can't correct
        # step size") under quasi-complete separation on small-n CV folds.
        # Fall back to lightly ridge-damped smooth GAM, then damped linear GAM.
        res_fb <- tryCatch(
          suppressWarnings(do.call(mgcv::gam, list(
            formula = fml, data = df_fit, family = stats::binomial(),
            weights = w_case, method = method, select = TRUE,
            control = mgcv::gam.control(irls.reg = 1e-3)
          ))),
          error = function(e2) NULL
        )
        if (!is.null(res_fb)) return(res_fb)
        fml_lin <- stats::as.formula(
          if (length(active_vars) == 0L) ".y ~ 1" else sprintf(".y ~ %s", paste(active_vars, collapse = " + ")),
          env = asNamespace("mgcv")
        )
        suppressWarnings(do.call(mgcv::gam, list(
          formula = fml_lin, data = df_fit, family = stats::binomial(),
          weights = w_case, control = mgcv::gam.control(irls.reg = 1e-2)
        )))
      }
    )
    comp <- if (both_num) .fesm_compile_biv_gam(mod, v1, v2) else NULL
    eng <- if (!is.null(comp)) "cpp_exact" else "native_factor_fallback"
    return(structure(list(
      algorithm = "gam", vars = c(v1, v2), engine_used = eng,
      compiled = comp, raw_model = if (identical(eng, "cpp_exact") && !isTRUE(keep_raw_model)) NULL else mod,
      trained_xlevels = trained_xlevels
    ), class = "fesm_biv_model"))
  }

  if (algorithm == "ann") {
    .fesm_check_algo_pkg("ann")
    size <- if (is.null(algo_args$size)) 5L else max(0L, as.integer(algo_args$size))
    decay <- if (is.null(algo_args$decay)) 0.01 else as.numeric(algo_args$decay)
    maxit <- if (is.null(algo_args$maxit)) 200L else max(10L, as.integer(algo_args$maxit))
    skip <- isTRUE(algo_args$skip)
    entropy <- if (is.null(algo_args$entropy)) TRUE else isTRUE(algo_args$entropy)
    df_fit <- x_df
    df_fit$.y <- y_int
    fml <- stats::as.formula(if (length(active_vars) == 0L) ".y ~ 1" else sprintf(".y ~ %s", paste(active_vars, collapse = " + ")), env = baseenv())
    mod <- .fesm_with_seed(seed, suppressWarnings(do.call(nnet::nnet, list(
      formula = fml, data = df_fit, weights = w_case, size = size, decay = decay,
      linout = FALSE, entropy = entropy, skip = skip, maxit = maxit, trace = FALSE
    ))))
    comp <- if (both_num) .fesm_compile_biv_ann(mod, linout = FALSE) else NULL
    eng <- if (!is.null(comp)) "cpp_exact" else "native_factor_fallback"
    return(structure(list(
      algorithm = "ann", vars = c(v1, v2), engine_used = eng,
      compiled = comp, raw_model = if (identical(eng, "cpp_exact") && !isTRUE(keep_raw_model)) NULL else mod,
      trained_xlevels = trained_xlevels
    ), class = "fesm_biv_model"))
  }

  if (algorithm == "gbm") {
    .fesm_check_algo_pkg("gbm")
    n_trees <- if (is.null(algo_args$n_trees)) 200L else max(1L, as.integer(algo_args$n_trees))
    depth <- if (is.null(algo_args$interaction_depth)) 3L else max(1L, as.integer(algo_args$interaction_depth))
    shrink <- if (is.null(algo_args$shrinkage)) 0.05 else as.numeric(algo_args$shrinkage)
    min_obs_req <- if (is.null(algo_args$n_minobsinnode)) 5L else max(1L, as.integer(algo_args$n_minobsinnode))
    bag_req <- if (is.null(algo_args$bag_fraction)) 0.75 else as.numeric(algo_args$bag_fraction)
    max_grid <- if (is.null(algo_args$max_grid_cells)) 2e6 else as.numeric(algo_args$max_grid_cells)

    n_row <- nrow(x_df)
    bag_use <- bag_req
    min_obs_use <- min(min_obs_req, max(1L, as.integer(floor((n_row * bag_use - 1) / 2))))
    if (n_row * bag_use <= 2 * min_obs_use + 1) {
      bag_use <- min(1.0, max(bag_use, (2 * min_obs_use + 2) / max(1, n_row)))
      if (n_row * bag_use <= 2 * min_obs_use + 1) min_obs_use <- 1L
    }

    df_fit <- x_df
    df_fit$.y <- y_int
    fml <- stats::as.formula(if (length(active_vars) == 0L) ".y ~ 1" else sprintf(".y ~ %s", paste(active_vars, collapse = " + ")), env = baseenv())
    mod <- .fesm_with_seed(seed, suppressWarnings(do.call(gbm::gbm, list(
      formula = fml, data = df_fit, distribution = "bernoulli", weights = w_case,
      n.trees = n_trees, interaction.depth = depth, shrinkage = shrink,
      n.minobsinnode = min_obs_use, bag.fraction = bag_use, verbose = FALSE
    ))))
    comp <- if (both_num) compile_biv_gbm_cpp(mod$trees, mod$initF, n_trees, max_grid) else NULL
    eng <- if (!is.null(comp)) "cpp_exact" else "native_factor_fallback"
    return(structure(list(
      algorithm = "gbm", vars = c(v1, v2), engine_used = eng,
      compiled = comp, raw_model = if (identical(eng, "cpp_exact") && !isTRUE(keep_raw_model)) NULL else mod,
      n_trees = n_trees, trained_xlevels = trained_xlevels
    ), class = "fesm_biv_model"))
  }

  if (algorithm == "maxnet") {
    .fesm_check_algo_pkg("maxnet")
    classes <- if (is.null(algo_args$classes)) "lqhp" else as.character(algo_args$classes)[1L]
    regmult <- if (is.null(algo_args$regmult)) 1.0 else as.numeric(algo_args$regmult)
    clamp <- if (is.null(algo_args$clamp)) TRUE else isTRUE(algo_args$clamp)
    pred_type <- if (is.null(algo_args$pred_type)) "cloglog" else as.character(algo_args$pred_type)[1L]

    if (length(active_vars) == 0L) {
      p_const <- mean(y_int == 1L)
      return(structure(list(
        algorithm = "maxnet", vars = c(v1, v2), engine_used = "native_factor_fallback",
        compiled = NULL, raw_model = list(.const_prob = p_const), clamp = clamp,
        pred_type = pred_type, trained_xlevels = trained_xlevels,
        class_balance_effective = class_balance
      ), class = "fesm_biv_model"))
    }

    y_mx <- y_int
    x_mx <- x_df[, active_vars, drop = FALSE]
    active_mx <- active_vars
    cb_eff <- class_balance

    idx1 <- which(y_int == 1L)
    idx0 <- which(y_int == 0L)
    n1 <- length(idx1)
    n0 <- length(idx0)
    if (identical(class_balance, "downsampled") && n1 != n0) {
      n_min <- min(n1, n0)
      if (n_min >= 2L) {
        keep_idx <- .fesm_with_seed(seed, {
          if (n0 > n1) c(idx1, sort(sample(idx0, n1, replace = FALSE)))
          else c(sort(sample(idx1, n0, replace = FALSE)), idx0)
        })
        y_sub <- y_int[keep_idx]
        x_sub <- x_df[keep_idx, active_vars, drop = FALSE]
        keep_v <- vapply(active_vars, function(v) length(unique(x_sub[[v]])) >= 2L, logical(1))
        if (any(keep_v)) {
          y_mx <- y_sub
          active_mx <- active_vars[keep_v]
          x_mx <- x_sub[, active_mx, drop = FALSE]
          cb_eff <- "downsampled"
        } else {
          warning(
            "`maxnet` balanced downsampling collapsed all predictors to constant values; falling back to unweighted fit (`class_balance_effective = 'none'`).",
            call. = FALSE
          )
          cb_eff <- "none"
        }
      } else {
        warning(
          "`maxnet` balanced downsampling requires >= 2 rows per class; falling back to unweighted fit (`class_balance_effective = 'none'`).",
          call. = FALSE
        )
        cb_eff <- "none"
      }
    } else if (identical(class_balance, "equal_weight") && n1 != n0) {
      warning(
        "`maxnet` does not support inverse-frequency case weights (`class_balance = 'equal_weight'`); fitting unweighted (`class_balance_effective = 'none'`). Use `class_balance = 'downsampled'` for balanced background subsampling.",
        call. = FALSE
      )
      cb_eff <- "none"
    }

    fit_maxnet_ladder <- function(y_use, x_use) {
      fml <- maxnet::maxnet.formula(y_use, x_use, classes = classes)
      tryCatch(
        suppressWarnings(maxnet::maxnet(p = y_use, data = x_use, f = fml, regmult = regmult)),
        error = function(e) {
          for (fb_cls in setdiff(c("lq", "l"), classes)) {
            res_fb <- tryCatch({
              fml_fb <- maxnet::maxnet.formula(y_use, x_use, classes = fb_cls)
              suppressWarnings(maxnet::maxnet(p = y_use, data = x_use, f = fml_fb, regmult = regmult))
            }, error = function(e2) NULL)
            if (!is.null(res_fb)) return(res_fb)
          }
          stop(e)
        }
      )
    }

    mod <- tryCatch(
      fit_maxnet_ladder(y_mx, x_mx),
      error = function(e) {
        if (identical(cb_eff, "downsampled")) {
          warning(
            sprintf("`maxnet` downsampled fit failed (%s); falling back to unweighted fit (`class_balance_effective = 'none'`).", conditionMessage(e)),
            call. = FALSE
          )
          cb_eff <<- "none"
          active_mx <<- active_vars
          fit_maxnet_ladder(y_int, x_df[, active_vars, drop = FALSE])
        } else {
          stop(e)
        }
      }
    )
    comp <- if (both_num) .fesm_compile_biv_maxnet(mod, v1, v2, clamp = clamp, pred_type = pred_type) else NULL
    eng <- if (!is.null(comp)) "cpp_exact" else "native_factor_fallback"
    return(structure(list(
      algorithm = "maxnet", vars = c(v1, v2), engine_used = eng,
      compiled = comp, raw_model = if (identical(eng, "cpp_exact") && !isTRUE(keep_raw_model)) NULL else mod,
      clamp = clamp, pred_type = pred_type,
      trained_xlevels = trained_xlevels, active_vars = active_mx,
      class_balance_effective = cb_eff
    ), class = "fesm_biv_model"))
  }

  if (algorithm == "mars") {
    .fesm_check_algo_pkg(algorithm)
    .fesm_validate_new_algo_args(algorithm, algo_args)
    df_fit <- x_df
    df_fit$.y <- y_int
    args <- list(formula = if (length(active_vars) == 0L) stats::as.formula(".y ~ 1", env = baseenv()) else stats::reformulate(active_vars, response = ".y", env = baseenv()),
                 data = df_fit, weights = w_case, degree = 2L,
                 glm = list(family = stats::binomial()), trace = 0)
    args[names(algo_args)] <- algo_args
    mod <- .fesm_with_seed(seed, withCallingHandlers(do.call(earth::earth, args),
      warning = function(w) {
        # Fractional case weights are intentional; retain convergence warnings.
        if (grepl("non-integer #successes in a binomial glm", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }))
    comp <- if (both_num) .fesm_compile_biv_mars(mod) else NULL
    eng <- if (both_num) "cpp_exact" else "native_factor_fallback"
    return(structure(list(algorithm = algorithm, vars = c(v1, v2),
      engine_used = eng,
      compiled = comp, raw_model = if (identical(eng, "cpp_exact") && !isTRUE(keep_raw_model)) NULL else mod,
      trained_xlevels = trained_xlevels), class = "fesm_biv_model"))
  }

  if (algorithm == "svm") {
    .fesm_check_algo_pkg(algorithm)
    .fesm_validate_new_algo_args(algorithm, algo_args)
    if (length(active_vars) == 0L) {
      return(structure(list(
        algorithm = algorithm, vars = c(v1, v2), engine_used = "native_factor_fallback",
        compiled = NULL, raw_model = list(.const_prob = mean(y_int == 1L)),
        trained_xlevels = trained_xlevels
      ), class = "fesm_biv_model"))
    }
    args <- list(type = "C-svc", kernel = "rbfdot", prob.model = TRUE,
                 kpar = list(sigma = algo_args$sigma %||% 0.5),
                 C = algo_args$C %||% 1, scaled = algo_args$scaled %||% TRUE,
                 tol = algo_args$tol %||% 0.001)
    if (class_balance != "none") {
      args$class.weights <- c("0" = w_case[which(y_int == 0L)[1L]],
                              "1" = w_case[which(y_int == 1L)[1L]])
    }
    if (both_num) {
      args$x <- as.matrix(x_df)
      args$y <- factor(y_int, levels = 0:1)
    } else {
      df_fit <- x_df
      df_fit$.y <- factor(y_int, levels = 0:1)
      args$x <- stats::reformulate(active_vars, response = ".y", env = baseenv())
      args$data <- df_fit
    }
    mod <- .fesm_with_seed(seed, do.call(kernlab::ksvm, args))
    comp <- if (both_num) .fesm_compile_biv_svm(mod) else NULL
    eng <- if (both_num) "cpp_exact" else "native_factor_fallback"
    return(structure(list(algorithm = algorithm, vars = c(v1, v2),
      engine_used = eng,
      compiled = comp, raw_model = if (identical(eng, "cpp_exact") && !isTRUE(keep_raw_model)) NULL else mod,
      trained_xlevels = trained_xlevels), class = "fesm_biv_model"))
  }

  if (algorithm == "sre") {
    quant <- if (is.null(algo_args$quant)) 0.025 else as.numeric(algo_args$quant)
    if (!is.finite(quant) || quant < 0 || quant >= 0.5) {
      stop("SRE `quant` must be in [0, 0.5).", call. = FALSE)
    }
    occ_idx <- which(y_int == 1L)
    if (both_num) {
      q1 <- as.numeric(stats::quantile(x_df[[1L]][occ_idx], probs = c(quant, 1.0 - quant), na.rm = TRUE))
      q2 <- as.numeric(stats::quantile(x_df[[2L]][occ_idx], probs = c(quant, 1.0 - quant), na.rm = TRUE))
      return(structure(list(
        algorithm = "sre", vars = c(v1, v2), engine_used = "cpp_exact",
        compiled = list(bounds = c(q1[1L], q1[2L], q2[1L], q2[2L]), quant = quant),
        raw_model = NULL
      ), class = "fesm_biv_model"))
    }
    spec1 <- if (is_num1) as.numeric(stats::quantile(x_df[[1L]][occ_idx], probs = c(quant, 1.0 - quant), na.rm = TRUE)) else unique(as.character(x_df[[1L]][occ_idx]))
    spec2 <- if (is_num2) as.numeric(stats::quantile(x_df[[2L]][occ_idx], probs = c(quant, 1.0 - quant), na.rm = TRUE)) else unique(as.character(x_df[[2L]][occ_idx]))
    return(structure(list(
      algorithm = "sre", vars = c(v1, v2), engine_used = "native_factor_fallback",
      compiled = NULL,
      raw_model = list(v1 = v1, v2 = v2, is_num1 = is_num1, is_num2 = is_num2, spec1 = spec1, spec2 = spec2, quant = quant)
    ), class = "fesm_biv_model"))
  }

  stop("Unsupported algorithm: ", algorithm, call. = FALSE)
}

# --- Single-Pair Non-RF Predictor (used during CV and native_factor_fallback) ---
#' @noRd
.fesm_pred_biv_nonrf <- function(mod, newdata, maxnet_clamp_override = NULL, link = FALSE) {
  v1 <- mod$vars[1L]
  v2 <- mod$vars[2L]
  nr <- nrow(newdata)
  if (nr == 0L) return(numeric(0))
  if (identical(mod$engine_used, "rejected_rank_deficient")) return(rep(NA_real_, nr))

  if (identical(mod$engine_used, "cpp_exact")) {
    vm <- list(
      matrix(as.numeric(newdata[[v1]]), nrow = nr, ncol = 1L),
      matrix(as.numeric(newdata[[v2]]), nrow = nr, ncol = 1L)
    )
    names(vm) <- c(v1, v2)
    res <- switch(mod$algorithm,
      ppm =,
      qda =,
      firth_glm = predict_biv_surface_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0), link_scale = link
      )$predictions,
      glm = predict_biv_glm_esm_cpp(
        vm, matrix(mod$compiled$beta, nrow = 1L), 0L, 1L, 1.0, numeric(0),
        poly = mod$compiled$poly, inter = mod$compiled$inter,
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      gam = predict_biv_gam_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      ann = predict_biv_ann_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      gbm = predict_biv_gbm_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      maxnet = predict_biv_maxnet_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      mars = predict_biv_mars_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      svm = predict_biv_svm_esm_cpp(
        vm, list(mod$compiled), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions,
      sre = predict_biv_sre_esm_cpp(
        vm, matrix(mod$compiled$bounds, nrow = 1L), 0L, 1L, 1.0, numeric(0),
        agg_mode = 0L, return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
      )$predictions
    )
    return(as.numeric(res[, 1L]))
  }

  # Native factor fallback path (preserves NA cleanly & guards unseen factor levels)
  nd <- newdata[, c(v1, v2), drop = FALSE]
  ok <- stats::complete.cases(nd)
  out <- rep(NA_real_, nr)
  if (!any(ok)) return(out)

  if (is.list(mod$raw_model) && !is.null(mod$raw_model$.const_prob)) {
    out[ok] <- as.numeric(mod$raw_model$.const_prob)
    return(out)
  }

  # Mask rows with factor levels unseen during training so CV folds / projections never error
  xlev <- mod$trained_xlevels
  if (is.null(xlev) && is.list(mod$raw_model) && !is.null(mod$raw_model$xlevels)) {
    xlev <- mod$raw_model$xlevels
  }
  if (is.list(xlev) && length(xlev) > 0L) {
    for (vn in intersect(names(xlev), c(v1, v2))) {
      lv_ok <- as.character(xlev[[vn]])
      ch_v <- as.character(nd[[vn]])
      ok <- ok & (ch_v %in% lv_ok)
    }
    if (!any(ok)) return(out)
  }
  nd_ok <- nd[ok, , drop = FALSE]
  if (is.list(xlev) && length(xlev) > 0L) {
    for (vn in intersect(names(xlev), c(v1, v2))) {
      nd_ok[[vn]] <- factor(as.character(nd_ok[[vn]]), levels = as.character(xlev[[vn]]))
    }
  }

  pr_ok <- switch(mod$algorithm,
    firth_glm = .fesm_firth_factor_score(mod$raw_model, nd_ok, link),
    glm = as.numeric(suppressWarnings(stats::predict(mod$raw_model, newdata = nd_ok, type = "response"))),
    gam = as.numeric(suppressWarnings(stats::predict(mod$raw_model, newdata = nd_ok, type = "response"))),
    ann = as.numeric(stats::predict(mod$raw_model, newdata = nd_ok, type = "raw")),
    gbm = as.numeric(suppressMessages(stats::predict(mod$raw_model, newdata = nd_ok, n.trees = mod$n_trees, type = "response"))),
    maxnet = {
      nd_mx <- if (!is.null(mod$active_vars)) nd_ok[, mod$active_vars, drop = FALSE] else nd_ok
      cl_use <- if (is.null(maxnet_clamp_override)) mod$clamp else isTRUE(maxnet_clamp_override)
      as.numeric(stats::predict(mod$raw_model, newdata = nd_mx, clamp = cl_use, type = mod$pred_type))
    },
    mars = as.numeric(stats::predict(mod$raw_model, newdata = nd_ok, type = "response")),
    svm = as.numeric(kernlab::predict(mod$raw_model, newdata = nd_ok, type = "probabilities")[, "1"]),
    sre = {
      rm <- mod$raw_model
      ok1 <- if (rm$is_num1) (nd_ok[[v1]] >= rm$spec1[1L] & nd_ok[[v1]] <= rm$spec1[2L]) else (as.character(nd_ok[[v1]]) %in% rm$spec1)
      ok2 <- if (rm$is_num2) (nd_ok[[v2]] >= rm$spec2[1L] & nd_ok[[v2]] <= rm$spec2[2L]) else (as.character(nd_ok[[v2]]) %in% rm$spec2)
      as.numeric(ok1 & ok2)
    }
  )
  out[ok] <- pr_ok
  out
}

# --- Compile Retained Non-RF Bivariate Models into a Unified esm_biv_bundle ---
#' @noRd
.fesm_compile_biv_bundle <- function(models,
                                     weights,
                                     vars,
                                     algorithm,
                                     factor_levels = list()) {
  K <- length(models)
  if (K == 0L) stop("Cannot compile empty `esm_biv_bundle`.", call. = FALSE)
  weights <- as.numeric(weights)
  engines <- vapply(models, function(m) m$engine_used, character(1))
  v1_chr <- vapply(models, function(m) m$vars[1L], character(1))
  v2_chr <- vapply(models, function(m) m$vars[2L], character(1))

  cpp_idx <- which(engines == "cpp_exact")
  nat_idx <- which(engines != "cpp_exact")

  cpp_payload <- NULL
  if (length(cpp_idx) > 0L) {
    c_mods <- models[cpp_idx]
    c_v1 <- v1_chr[cpp_idx]
    c_v2 <- v2_chr[cpp_idx]
    c_vars <- unique(c(c_v1, c_v2))
    v1_0 <- match(c_v1, c_vars) - 1L
    v2_0 <- match(c_v2, c_vars) - 1L

    payload_data <- switch(algorithm,
      glm = list(
        beta_mat = do.call(rbind, lapply(c_mods, function(m) m$compiled$beta)),
        poly = c_mods[[1L]]$compiled$poly,
        inter = c_mods[[1L]]$compiled$inter
      ),
      ppm =,
      qda =,
      firth_glm = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      gam    = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      ann    = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      gbm    = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      maxnet = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      mars   = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      svm    = list(compiled_list = lapply(c_mods, function(m) m$compiled)),
      sre    = list(bounds = do.call(rbind, lapply(c_mods, function(m) m$compiled$bounds)))
    )
    cpp_payload <- list(
      slot_idx = cpp_idx,
      vars     = c_vars,
      v1_idx0  = as.integer(v1_0),
      v2_idx0  = as.integer(v2_0),
      weights  = weights[cpp_idx],
      data     = payload_data
    )
  }

  native_payload <- if (length(nat_idx) > 0L) {
    list(
      slot_idx = nat_idx,
      models   = models[nat_idx],
      weights  = weights[nat_idx]
    )
  } else NULL

  structure(
    list(
      algorithm      = algorithm,
      prediction_scale = .fesm_prediction_scale(algorithm),
      vars           = vars,
      weights        = weights,
      var1           = v1_chr,
      var2           = v2_chr,
      engine_used    = engines,
      n_models       = K,
      n_cpp_exact    = length(cpp_idx),
      n_native_fb    = length(nat_idx),
      factor_levels  = factor_levels,
      cpp_payload    = cpp_payload,
      native_payload = native_payload
    ),
    class = "esm_biv_bundle"
  )
}

# --- Unified Fused Predictor for esm_biv_bundle ---
#' @noRd
.fesm_weighted_median <- function(scores, weights) {
  keep <- which(is.finite(scores) & is.finite(weights) & weights > 0)
  if (!length(keep)) return(NA_real_)
  sorted <- keep[order(scores[keep])]
  cumulative <- cumsum(weights[sorted])
  half <- 0.5 * sum(weights[keep])
  tolerance <- 1e-14 * max(1, half)
  hit <- which(cumulative >= half - tolerance)[1L]
  if (hit < length(sorted) && abs(cumulative[hit] - half) <= tolerance) {
    return(0.5 * (scores[sorted[hit]] + scores[sorted[hit + 1L]]))
  }
  scores[sorted[hit]]
}

.fesm_predict_biv_bundle <- function(bundle,
                                     env_data,
                                     scale = 1.0,
                                     agg = c("mean", "weighted_mean", "committee", "median", "unweighted_mean"),
                                     pair_thresholds = NULL,
                                     return_sd = FALSE,
                                     n_threads = 1L,
                                     maxnet_clamp_override = NULL) {
  agg <- match.arg(agg)
  # Match bivrfexact::predict_biv_esm(): "mean" and "weighted_mean" both use model weights (agg_code = 0)
  agg_code <- switch(agg,
    mean            = 0L,
    weighted_mean   = 0L,
    committee       = 1L,
    median          = 2L,
    unweighted_mean = 3L
  )
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  # Normalize env_data to list of (N x S) matrices (supports data.frame or var_mats list)
  is_df <- is.data.frame(env_data)
  if (is_df) {
    N <- nrow(env_data)
    S <- 1L
    scen_names <- NULL
    vm_all <- lapply(names(env_data), function(vn) {
      col <- env_data[[vn]]
      if (is.factor(col) || is.character(col)) {
        matrix(as.character(col), nrow = N, ncol = 1L)
      } else {
        matrix(as.numeric(col), nrow = N, ncol = 1L)
      }
    })
    names(vm_all) <- names(env_data)
  } else {
    vm_all <- env_data
    m0 <- vm_all[[1L]]
    if (!is.matrix(m0)) {
      vm_all <- lapply(vm_all, function(v) matrix(v, ncol = 1L))
      m0 <- vm_all[[1L]]
    }
    N <- nrow(m0)
    S <- ncol(m0)
    scen_names <- colnames(m0)
  }

  K <- bundle$n_models
  if (is.null(pair_thresholds)) {
    p_thr <- rep(0.5, K)
  } else {
    if (!length(pair_thresholds) %in% c(1L, K)) {
      stop(sprintf("`pair_thresholds` must have length 1 or %d (the retained model count).", K), call. = FALSE)
    }
    p_thr <- rep(as.numeric(pair_thresholds), length.out = K)
  }

  call_cpp <- function(cp, p_thr_sub, agg_c, ret_sd, ret_pm, predictors = vm_all) {
    vm_sub <- lapply(cp$vars, function(vn) {
      m <- predictors[[vn]]
      if (!is.double(m)) storage.mode(m) <- "double"
      m
    })
    switch(bundle$algorithm,
      ppm =,
      qda =,
      firth_glm = predict_biv_surface_esm_cpp(
        vm_sub, cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      glm = predict_biv_glm_esm_cpp(
        vm_sub, cp$data$beta_mat, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        poly = cp$data$poly, inter = cp$data$inter,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      gam = predict_biv_gam_esm_cpp(
        vm_sub, cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      ann = predict_biv_ann_esm_cpp(
        vm_sub, cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      gbm = predict_biv_gbm_esm_cpp(
        vm_sub, cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      maxnet = {
        cl_list <- cp$data$compiled_list
        if (!is.null(maxnet_clamp_override)) {
          cl_flag <- isTRUE(maxnet_clamp_override)
          cl_list <- lapply(cl_list, function(cm) {
            cm$clamp <- cl_flag
            cm
          })
        }
        predict_biv_maxnet_esm_cpp(
          vm_sub, cl_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
          agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
        )
      },
      mars = predict_biv_mars_esm_cpp(
        vm_sub, cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      svm = predict_biv_svm_esm_cpp(
        vm_sub, cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      ),
      sre = predict_biv_sre_esm_cpp(
        vm_sub, cp$data$bounds, cp$v1_idx0, cp$v2_idx0, cp$weights, p_thr_sub,
        agg_mode = agg_c, return_sd = ret_sd, return_pair_mat = ret_pm, n_threads = n_threads
      )
    )
  }

  # Fast path: 100% compiled C++17 OpenMP pairs (zero R-level allocation)
  if (bundle$n_native_fb == 0L) {
    cp <- bundle$cpp_payload
    res <- call_cpp(cp, p_thr[cp$slot_idx], agg_code, isTRUE(return_sd), FALSE)
    pr <- res$predictions * scale
    if (!is.null(scen_names)) colnames(pr) <- scen_names
    if (is_df) pr <- as.numeric(pr[, 1L])
    if (isTRUE(return_sd)) {
      sdm <- res$sd * scale
      if (!is.null(scen_names)) colnames(sdm) <- scen_names
      if (is_df) sdm <- as.numeric(sdm[, 1L])
      return(list(predictions = pr, sd = sdm))
    }
    return(pr)
  }

  # Keep the existing per-row arithmetic, including NA renormalisation and
  # centred SDs. The pair scores exist only for the current flattened query tile.
  tot <- N * S
  w_eff <- if (agg == "unweighted_mean") rep(1.0, K) else as.numeric(bundle$weights)
  w_eff[!is.finite(w_eff) | w_eff < 0] <- 0.0
  w_sum <- sum(w_eff)
  required_vars <- unique(c(bundle$var1, bundle$var2))
  tile_rows <- 8192L
  pred_v <- rep(NA_real_, tot)
  sd_v <- if (isTRUE(return_sd)) rep(NA_real_, tot) else NULL

  predict_tile <- function(rows) {
    n_tile <- length(rows)
    vm_tile <- lapply(vm_all[required_vars], function(variable) matrix(variable[rows], ncol = 1L))
    pair_scores <- matrix(NA_real_, nrow = n_tile, ncol = K)
    if (!is.null(bundle$cpp_payload)) {
      cp <- bundle$cpp_payload
      res_c <- call_cpp(cp, p_thr[cp$slot_idx], 0L, FALSE, TRUE, vm_tile)
      pair_scores[, cp$slot_idx] <- res_c$pair_mat
    }
    np <- bundle$native_payload
    for (i in seq_along(np$slot_idx)) {
      sl <- np$slot_idx[i]
      mod <- np$models[[i]]
      v1 <- mod$vars[1L]; v2 <- mod$vars[2L]
      c1 <- as.vector(vm_tile[[v1]])
      c2 <- as.vector(vm_tile[[v2]])
      if (v1 %in% names(bundle$factor_levels)) c1 <- factor(as.character(c1), levels = bundle$factor_levels[[v1]])
      else c1 <- as.numeric(c1)
      if (v2 %in% names(bundle$factor_levels)) c2 <- factor(as.character(c2), levels = bundle$factor_levels[[v2]])
      else c2 <- as.numeric(c2)
      nd_pair <- data.frame(a = c1, b = c2, stringsAsFactors = FALSE)
      names(nd_pair) <- c(v1, v2)
      pair_scores[, sl] <- .fesm_pred_biv_nonrf(mod, nd_pair, maxnet_clamp_override = maxnet_clamp_override)
    }

    # True environmental NA propagates strictly; partial NA from unseen factor
    # levels at complete-input pixels re-normalises over valid bivariate pairs.
    input_any_na <- rep(FALSE, n_tile)
    for (vn in required_vars) {
      vv <- as.vector(vm_tile[[vn]])
      if (is.character(vv)) input_any_na <- input_any_na | is.na(vv)
      else input_any_na <- input_any_na | !is.finite(as.numeric(vv))
    }
    any_na <- rowSums(!is.finite(pair_scores)) > 0L

    tile_prediction <- rep(NA_real_, n_tile)
    tile_sd <- if (isTRUE(return_sd)) rep(NA_real_, n_tile) else NULL
    ok <- !any_na & !input_any_na & (w_sum > 0)
    if (any(ok)) {
      pm_ok <- pair_scores[ok, , drop = FALSE]
      if (agg %in% c("weighted_mean", "mean", "unweighted_mean")) {
        mu <- as.numeric(pm_ok %*% w_eff) / w_sum
        tile_prediction[ok] <- mu
        if (isTRUE(return_sd)) {
          diff_m <- pm_ok - mu
          tile_sd[ok] <- sqrt(pmax(0.0, as.numeric((diff_m * diff_m) %*% w_eff) / w_sum))
        }
      } else if (agg == "committee") {
        ind_m <- sweep(pm_ok, 2L, p_thr, `>=`) * 1.0
        mu <- as.numeric(ind_m %*% w_eff) / w_sum
        tile_prediction[ok] <- mu
        if (isTRUE(return_sd)) {
          diff_m <- ind_m - mu
          tile_sd[ok] <- sqrt(pmax(0.0, as.numeric((diff_m * diff_m) %*% w_eff) / w_sum))
        }
      } else {
        tile_prediction[ok] <- apply(pm_ok, 1L, .fesm_weighted_median, weights = w_eff)
        if (isTRUE(return_sd)) {
          mu <- as.numeric(pm_ok %*% w_eff) / w_sum
          diff_m <- pm_ok - mu
          tile_sd[ok] <- sqrt(pmax(0.0, as.numeric((diff_m * diff_m) %*% w_eff) / w_sum))
        }
      }
    }
    # Partial-pair fallback strictly for complete-input rows with unseen factor levels
    part_idx <- which(any_na & !input_any_na)
    if (length(part_idx) > 0L) {
      for (ri in part_idx) {
        row_p <- pair_scores[ri, ]
        fin_j <- is.finite(row_p) & (w_eff > 0)
        if (!any(fin_j)) next
        wp <- w_eff[fin_j]; ws <- sum(wp); rp <- row_p[fin_j]
        if (agg %in% c("weighted_mean", "mean", "unweighted_mean")) {
          mu <- sum(rp * wp) / ws
          tile_prediction[ri] <- mu
          if (isTRUE(return_sd)) tile_sd[ri] <- sqrt(max(0.0, sum(((rp - mu)^2) * wp) / ws))
        } else if (agg == "committee") {
          ind_p <- as.numeric(rp >= p_thr[fin_j])
          mu <- sum(ind_p * wp) / ws
          tile_prediction[ri] <- mu
          if (isTRUE(return_sd)) tile_sd[ri] <- sqrt(max(0.0, sum(((ind_p - mu)^2) * wp) / ws))
        } else {
          tile_prediction[ri] <- .fesm_weighted_median(rp, wp)
          if (isTRUE(return_sd)) {
            mu <- sum(rp * wp) / ws
            tile_sd[ri] <- sqrt(max(0.0, sum(((rp - mu)^2) * wp) / ws))
          }
        }
      }
    }
    list(prediction = tile_prediction, sd = tile_sd)
  }

  if (tot > 0) {
    for (start in seq.int(1, tot, by = tile_rows)) {
      rows <- seq.int(start, min(tot, start + tile_rows - 1L))
      tile <- predict_tile(rows)
      pred_v[rows] <- tile$prediction
      if (isTRUE(return_sd)) sd_v[rows] <- tile$sd
    }
  }

  pr_mat <- matrix(pred_v * scale, nrow = N, ncol = S)
  if (!is.null(scen_names)) colnames(pr_mat) <- scen_names
  if (is_df) pr_mat <- as.numeric(pr_mat[, 1L])
  if (isTRUE(return_sd)) {
    sd_mat <- matrix(sd_v * scale, nrow = N, ncol = S)
    if (!is.null(scen_names)) colnames(sd_mat) <- scen_names
    if (is_df) sd_mat <- as.numeric(sd_mat[, 1L])
    return(list(predictions = pr_mat, sd = sd_mat))
  }
  pr_mat
}

#' @export
print.esm_biv_bundle <- function(x, ...) {
  cat(sprintf("<esm_biv_bundle> algorithm='%s' | %d bivariate models (%d cpp_exact, %d native_factor_fallback)\n",
              x$algorithm, x$n_models, x$n_cpp_exact, x$n_native_fb))
  invisible(x)
}
