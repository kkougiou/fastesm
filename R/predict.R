#' Predict from a fitted ESM
#'
#' @param object An object returned by [esm_fit()] or [esm_ensemble()].
#' @param newdata A data frame of predictor columns, or a named list of
#'   predictor vectors or matrices. In matrix inputs, columns are scenarios.
#' @param include_offset For a point-process fit, include the log effort
#'   offset supplied in `newdata$log_effort_offset`. Defaults to the fit's
#'   setting, which is `FALSE` by default.
#' @param n_threads Number of prediction threads.
#' @param ... Reserved for additional arguments to the generic.
#' @return A numeric vector or matrix on the fit's `prediction_scale`.
#' @importFrom stats predict
#' @export
predict.esm_fit <- function(object, newdata,
                            include_offset = isTRUE(object$provenance$algo_args$include_offset),
                            n_threads = 1L, ...) {
  esm_predict(object, newdata, include_offset = include_offset, n_threads = n_threads)
}

#' @rdname predict.esm_fit
#' @export
predict.esm_ensemble <- predict.esm_fit

esm_predict <- function(fit, newdata, include_offset = isTRUE(fit$provenance$algo_args$include_offset),
                        n_threads = 1L) {
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  if (inherits(fit, "esm_fit") && is.null(fit$bundle)) {
    stop("Prediction requires a compiled full-data bundle.", call. = FALSE)
  }
  if (!is.list(newdata) || length(newdata) == 0L || is.null(names(newdata))) {
    stop("`newdata` must be a data frame or a named list of predictors.", call. = FALSE)
  }
  .fesm_fit_prediction_scale(fit)
  include_offset <- .fesm_use_ppm_offset(fit, include_offset)
  predictions <- .fesm_predict_any_chunk(fit, newdata, n_threads = n_threads)
  if (include_offset) {
    predictions <- .fesm_apply_ppm_offset(predictions, newdata[["log_effort_offset"]])
  }
  predictions
}
