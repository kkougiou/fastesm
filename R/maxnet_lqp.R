#' C++17 numerical reimplementation of maxnet::maxnet() for numeric LQP features.
#' @details
#' Steven Phillips, maxnet 0.1.4 (MIT). See inst/COPYRIGHTS.
#' Source conventions from maxnet 0.1.4: a 0.001 * range floor, a 200-step
#' lambda path from 10^4 to 10^0 scaled by weighted prevalence, pmin = 1e-8
#' (logit bound 18.42068073395), and presence-only SD with denominator n - 1.
#' @references
#' Phillips, S. J. & Dudík, M. (2008). Modeling of species distributions with
#' Maxent: new extensions and a comprehensive evaluation. *Ecography*, 31(2),
#' 161-175. <https://doi.org/10.1111/j.0906-7590.2008.5203.x>. (Table 3 and
#' p. 168: regularisation and addition of presences missing from the
#' background.)
#'
#' Phillips, S. J., Anderson, R. P., Dudík, M., Schapire, R. E. & Blair, M. E.
#' (2017). Opening the black box: an open-source release of Maxent.
#' *Ecography*, 40(7), 887-893. <https://doi.org/10.1111/ecog.03049>.
#' (Accepted manuscript p. 9: W = 100.)
#' @noRd
.fesm_lqp_compiled <- function(fit, clamp = TRUE) {
  if (!is.null(fit$error)) stop(fit$error, call. = FALSE)
  keep <- which(fit$beta != 0)
  list(clamp = clamp, out_type = 0L, alpha = fit$alpha, entropy = fit$entropy,
       vmin0 = fit$lower[1], vmax0 = fit$upper[1], vmin1 = fit$lower[2], vmax1 = fit$upper[2],
       ftype = c(0L, 0L, 1L, 1L, 2L)[keep], fvar = c(0L, 1L, 0L, 1L, 0L)[keep],
       beta = fit$beta[keep], p1 = numeric(length(keep)), p2 = numeric(length(keep)),
       fmin = fit$lower[keep], fmax = fit$upper[keep])
}
.fesm_lqp_model <- function(fit, vars, balance, clamp = TRUE) {
  structure(list(algorithm = "maxnet", vars = vars, engine_used = "cpp_exact",
                 compiled = .fesm_lqp_compiled(fit, clamp), raw_model = NULL, clamp = clamp,
                 pred_type = "cloglog", trained_xlevels = list(), active_vars = vars,
                 class_balance_effective = balance, effective_features = "lqp",
                 actual = "maxnet_lqp_fit_cpp"), class = "fesm_biv_model")
}
# Resolve the same training-only subsample as the reference ladder. If it
# collapses, let that ladder issue its original warnings and select features.
.fesm_try_lqp <- function(x, y, balance, args, seed, threads) {
  fallback <- function(reason) list(reason = reason, model = NULL)
  if (!identical(args$classes, "lqp") || !identical(args$pred_type %||% "cloglog", "cloglog") ||
      length(setdiff(names(args), c("classes", "clamp", "pred_type", "regmult")))) {
    return(fallback("unsupported MaxNet features or controls"))
  }
  if (!all(vapply(x, is.numeric, TRUE)) || !all(is.finite(as.matrix(x))) ||
      any(make.names(names(x)) != names(x))) return(fallback("unsupported predictor"))
  rows <- seq_along(y)
  pos <- which(y == 1L)
  neg <- which(y == 0L)
  n1 <- length(pos)
  n0 <- length(neg)
  if (min(n1, n0) < 2L) return(fallback("small class"))
  if (balance == "equal_weight" && n1 != n0) return(fallback("MaxNet case weights"))
  if (balance == "downsampled" && n1 != n0) {
    rows <- .fesm_with_seed(seed, {
      if (n0 > n1) c(pos, sort(sample(neg, n1))) else c(sort(sample(pos, n0)), neg)
    })
  }
  data <- x[rows, , drop = FALSE]
  if (any(vapply(data, function(v) length(unique(v)) < 2L, TRUE))) {
    return(fallback("inactive predictor"))
  }
  task <- list(x = as.matrix(data), y = as.numeric(y[rows]))
  result <- maxnet_lqp_fit_cpp(list(task), args$regmult %||% 1, threads)
  fit <- result$fits[[1]]
  if (!is.null(fit$error)) return(fallback(fit$error))
  model <- .fesm_lqp_model(fit, names(x), balance, isTRUE(args$clamp %||% TRUE))
  list(model = model, reason = NA_character_, actual_threads = result$actual_threads)
}
