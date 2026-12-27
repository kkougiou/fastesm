.fesm_firth_controls <- function(algo_args) {
  poly <- algo_args$poly %||% 2L
  inter <- algo_args$inter %||% TRUE
  maxit <- algo_args$maxit %||% 50L
  maxstep <- algo_args$maxstep %||% 5.0
  tol <- algo_args$tol %||% 1e-8
  if (!.fesm_explain_integer(poly, 1L) || !poly %in% c(1L, 2L) ||
      !is.logical(inter) || length(inter) != 1L || is.na(inter) ||
      !.fesm_explain_integer(maxit, 1L) ||
      !is.numeric(maxstep) || length(maxstep) != 1L || !is.finite(maxstep) || maxstep <= 0 ||
      !is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("Invalid Firth polynomial, interaction or solver controls.", call. = FALSE)
  }
  list(poly = as.integer(poly), inter = inter, maxit = as.integer(maxit), maxstep = maxstep, tol = tol)
}

.fesm_firth_factor_frame <- function(x, center, scale) {
  frame <- data.frame(x1 = x[[1L]], x2 = x[[2L]])
  for (j in which(vapply(frame, is.numeric, logical(1)))) {
    frame[[j]] <- (frame[[j]] - center[j]) / scale[j]
  }
  frame
}

.fesm_firth_factor_fit <- function(x, y, weights, controls, active) {
  if (length(active) < 2L) return(list(status = "rank_deficient", fallback = TRUE))
  numeric <- vapply(x, is.numeric, logical(1))
  center <- rep(0, 2L)
  scale <- rep(1, 2L)
  for (j in which(numeric)) {
    center[j] <- mean(x[[j]])
    spread <- stats::sd(x[[j]])
    if (is.finite(spread) && spread > 0) scale[j] <- spread
  }
  frame <- .fesm_firth_factor_frame(x, center, scale)
  poly <- if (any(numeric)) controls$poly else 1L
  inter <- controls$inter
  repeat {
    labels <- names(frame)
    terms <- c(labels, if (poly == 2L) paste0("I(", labels[numeric], "^2)") else NULL,
               if (inter) paste(labels, collapse = ":") else NULL)
    formula <- stats::reformulate(terms, env = baseenv())
    design <- stats::model.matrix(formula, frame)
    fit <- fit_firth_design_cpp(design, y, weights, controls$maxit, controls$maxstep, controls$tol)
    if (fit$status != "rank_deficient" || (poly == 1L && !inter)) break
    if (inter) inter <- FALSE else poly <- 1L
  }
  fit$center <- center
  fit$scale <- scale
  fit$formula <- formula
  fit$contrasts <- attr(design, "contrasts")
  fit$poly <- poly
  fit$inter <- inter
  fit$fallback <- poly != controls$poly || inter != controls$inter
  fit
}

.fesm_firth_factor_score <- function(model, newdata, link) {
  frame <- .fesm_firth_factor_frame(newdata, model$center, model$scale)
  design <- stats::model.matrix(model$formula, frame, contrasts.arg = model$contrasts)
  eta <- as.numeric(design %*% model$beta)
  if (link) eta else stats::plogis(eta)
}
