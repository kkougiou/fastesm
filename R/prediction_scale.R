# Canonical response scale. Existing Maxnet link and exponential output modes
# have an additional compatibility guard for legacy fits in evaluate.R.
.fesm_prediction_scale <- function(algorithm, algo_args = list()) {
  if (identical(algorithm, "ppm")) return("intensity")
  if (identical(algorithm, "qda") && !identical(algo_args$mode, "posterior")) {
    return("niche_distance")
  }
  "probability"
}

.fesm_fit_prediction_scale <- function(fit) {
  prediction_scale <- fit$prediction_scale
  if (inherits(fit, "esm_ensemble") && length(fit$fits) > 0L) {
    scales <- unique(vapply(fit$fits, .fesm_fit_prediction_scale, character(1)))
    if (length(scales) != 1L ||
        (!is.null(prediction_scale) && !identical(prediction_scale, scales))) {
      stop("Ensemble members have incompatible `prediction_scale` values.", call. = FALSE)
    }
    prediction_scale <- scales
  }
  if (is.null(prediction_scale)) {
    algorithm <- fit$algorithm %||% fit$provenance$algorithm
    prediction_scale <- .fesm_prediction_scale(algorithm, fit$provenance$algo_args)
  }
  if (!is.character(prediction_scale) || length(prediction_scale) != 1L ||
      !prediction_scale %in% c("probability", "intensity", "niche_distance")) {
    stop("Invalid fitted `prediction_scale`.", call. = FALSE)
  }
  prediction_scale
}
