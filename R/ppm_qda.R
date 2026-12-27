.fesm_ppm_controls <- function(args) {
  poly <- args$poly %||% 2L
  inter <- args$inter %||% TRUE
  lambda <- args$lambda %||% 1e-2
  alpha <- args$alpha %||% 0
  include_offset <- args$include_offset %||% FALSE
  if (!.fesm_explain_integer(poly, 1L) || !poly %in% c(1L, 2L) ||
      !is.logical(inter) || length(inter) != 1L || is.na(inter) ||
      !is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      !is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1 ||
      !is.logical(include_offset) || length(include_offset) != 1L || is.na(include_offset)) {
    stop("Invalid PPM polynomial, interaction, penalty or effort controls.", call. = FALSE)
  }
  if (alpha > 0) {
    if (lambda == 0) stop("PPM with `alpha > 0` requires a positive `lambda`.", call. = FALSE)
    if (!requireNamespace("glmnet", quietly = TRUE)) {
      stop("Package 'glmnet' is required for PPM with `alpha > 0`.", call. = FALSE)
    }
  }
  list(poly = as.integer(poly), inter = inter, lambda = lambda, alpha = alpha,
       include_offset = include_offset)
}

.fesm_qda_controls <- function(args) {
  mode <- match.arg(args$mode %||% "ellipsoid_distance", c("ellipsoid_distance", "posterior"))
  shrink <- args$shrink %||% 0.1
  eigen_floor <- args$eigen_floor %||% 1e-6
  if (!is.numeric(shrink) || length(shrink) != 1L || !is.finite(shrink) ||
      shrink < 0 || shrink > 1 || !is.numeric(eigen_floor) ||
      length(eigen_floor) != 1L || !is.finite(eigen_floor) || eigen_floor <= 0) {
    stop("QDA requires `shrink` in [0, 1] and a positive `eigen_floor`.", call. = FALSE)
  }
  list(mode = mode, shrink = shrink, eigen_floor = eigen_floor)
}

.fesm_ppm_observations <- function(args, dataset, n) {
  quadrature <- args$quad_weights %||% dataset$quad_weights %||% rep.int(1, n)
  offset <- args$log_effort_offset %||% dataset$log_effort_offset %||% numeric(n)
  if (!is.numeric(quadrature) || !is.null(dim(quadrature)) || length(quadrature) != n ||
      any(!is.finite(quadrature) | quadrature <= 0)) {
    stop("`quad_weights` must provide one positive finite weight per observation.", call. = FALSE)
  }
  if (!is.numeric(offset) || !is.null(dim(offset)) || length(offset) != n || any(!is.finite(offset))) {
    stop("`log_effort_offset` must provide one finite offset per observation.", call. = FALSE)
  }
  list(quad_weights = quadrature, log_effort_offset = offset)
}

.fesm_fold_algo_args <- function(args, replicate, rows = seq_len(replicate$nr)) {
  if (!is.null(replicate$ppm)) {
    args$quad_weights <- replicate$ppm$quad_weights[rows]
    args$log_effort_offset <- replicate$ppm$log_effort_offset[rows]
  }
  args
}

.fesm_fit_ppm <- function(x, y, args) {
  controls <- .fesm_ppm_controls(args)
  obs <- .fesm_ppm_observations(args, NULL, length(y))
  x <- as.matrix(x)
  if (controls$alpha == 0) {
    return(fit_biv_ppm_cpp(
      x, as.numeric(y), obs$quad_weights, obs$log_effort_offset,
      controls$poly, controls$inter, controls$lambda
    ))
  }
  center <- colMeans(x)
  spread <- apply(x, 2L, stats::sd)
  spread[!is.finite(spread) | spread == 0] <- 1
  z <- scale(x, center = center, scale = spread)
  terms <- c(1L, 2L, if (controls$poly == 2L) c(3L, 4L), if (controls$inter) 5L)
  design <- cbind(z, z^2, z[, 1L] * z[, 2L])[, terms, drop = FALSE]
  # The weighted Poisson objective uses densities y / q and quadrature weights q.
  # glmnet divides its objective by sum(q), so scale the penalty accordingly.
  penalty <- controls$lambda / sum(obs$quad_weights)
  arguments <- list(
    x = design, y = y / obs$quad_weights, family = "poisson", weights = obs$quad_weights,
    offset = obs$log_effort_offset, alpha = controls$alpha, lambda = penalty,
    standardize = FALSE
  )
  if ("control" %in% names(formals(glmnet::glmnet))) {
    arguments$control <- list(thresh = 1e-12)
  } else {
    arguments$thresh <- 1e-12
  }
  model <- do.call(glmnet::glmnet, arguments)
  if (model$jerr != 0L) stop("The elastic-net PPM did not converge.", call. = FALSE)
  coefficients <- as.numeric(stats::coef(model))
  beta <- numeric(6L)
  beta[c(1L, terms + 1L)] <- coefficients
  list(beta = beta, center = center, scale = spread, response = "exp", status = "converged")
}

.fesm_use_ppm_offset <- function(fit, include_offset) {
  if (!is.logical(include_offset) || length(include_offset) != 1L || is.na(include_offset)) {
    stop("`include_offset` must be TRUE or FALSE.", call. = FALSE)
  }
  if (include_offset && !identical(fit$algorithm, "ppm")) {
    stop("`include_offset = TRUE` requires a point-process (`ppm`) fit.", call. = FALSE)
  }
  include_offset
}

.fesm_apply_ppm_offset <- function(values, offset, positive = TRUE) {
  if (!is.numeric(offset) || length(offset) != length(values) ||
      (!is.null(dim(offset)) && !is.null(dim(values)) && !identical(dim(offset), dim(values))) ||
      any(is.infinite(offset))) {
    stop("Supply an aligned numeric `log_effort_offset` for the prediction rows and scenarios.",
         call. = FALSE)
  }
  offset <- as.numeric(offset)
  adjusted <- exp(log(as.numeric(values)) + offset)
  if (positive) {
    adjusted[!is.na(adjusted) & adjusted == 0] <- .Machine$double.xmin * .Machine$double.eps
  }
  if (any(is.infinite(adjusted))) {
    stop("Observed-effort intensity exceeds the finite numeric range.", call. = FALSE)
  }
  values[] <- adjusted
  values
}
