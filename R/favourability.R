#' Convert probabilities to favourability using the effective training prior
#'
#' For a probability p and effective training prior pi, return
#' \eqn{p(1-\pi) / [p(1-\pi) + (1-p)\pi]}. A balanced prior returns
#' the input unchanged. Supply original probabilities only, once per prediction.
#' Down-sampled `ranger` and `randomForest` fits with equal class mass
#' have an effective prior of 0.50. Older fits retain their recorded priors.
#' The training prior refers to the sampling design or weighted class mass,
#' not the fraction of presences before balancing. An ensemble needs evidence
#' for every retained member. MaxNet cloglog and logistic outputs, mixed priors
#' and undocumented fits require an explicit prior and calibration evidence.
#' No manual prior makes an intensity, niche distance or vote share eligible.
#' Lifecycle: experimental (added in v2.4.0).
#'
#' @param p Numeric probabilities in `[0, 1]`, optionally with missing values.
#' @param fit An `esm_fit` or `esm_ensemble` supplying the prediction scale and
#'   recorded metadata for these full-data predictions.
#' @param prevalence Optional raw prevalence. Conflicting values trigger a
#'   warning and are ignored. This never supplies the effective prior.
#' @param effective_prior Optional documented prior strictly between zero and one.
#'   It cannot override a known common training prior.
#' @param evidence Non-empty description of calibration or sampling supporting
#'   a manual prior. The caller is responsible for this evidence.
#' @param details If true, return the probabilities after adjustment, the
#'   effective prior and its evidence as a list.
#' @return Favourability in the shape of `p`, or a list with `favourability`,
#'   `effective_prior` and `evidence` when `details = TRUE`.
#' @examples
#' # A legacy probability fit with independently documented training counts.
#' fit <- structure(list(algorithm = "glm", prediction_scale = "probability"),
#'                  class = "esm_fit")
#' esm_favourability(
#'   c(0, .25, 1, NA), fit, effective_prior = .25,
#'   evidence = "Unweighted rows, 25 presences of 100"
#' )
#' @export
esm_favourability <- function(p, fit, prevalence = NULL, effective_prior = NULL,
                             evidence = NULL, details = FALSE) {
  if (!is.numeric(p) || any(is.nan(p)) || any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("Expected numeric probabilities in [0, 1] or NA.", call. = FALSE)
  }
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("details must be TRUE or FALSE.", call. = FALSE)
  }
  valid_prior <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x < 1
  }
  if (!is.null(prevalence) && !valid_prior(prevalence)) {
    stop("Raw prevalence must be strictly between zero and one.", call. = FALSE)
  }
  if (!is.null(effective_prior) && !valid_prior(effective_prior)) {
    stop("Effective prior must be strictly between zero and one.", call. = FALSE)
  }
  tab <- .prior_evidence(fit)
  known <- unique(tab$prior)
  if (length(known) == 1L) {
    if (!is.null(effective_prior) && effective_prior != known) {
      stop("Manual prior conflicts with the fitted training prior.", call. = FALSE)
    }
    prior <- known
    evidence <- tab
  } else {
    if (is.null(effective_prior) || !is.character(evidence) || length(evidence) != 1L ||
        is.na(evidence) || !nzchar(trimws(evidence))) {
      stop("Mixed or unknown prior: supply effective_prior and explicit evidence.", call. = FALSE)
    }
    prior <- as.numeric(effective_prior)
  }
  if (!is.null(prevalence) && prevalence != prior) {
    warning("Raw prevalence differs from the effective prior, ignoring raw prevalence.",
            call. = FALSE)
  }
  value <- p
  if (prior != .5) {
    numerator <- p * (1 - prior)
    value <- numerator / (numerator + (1 - p) * prior)
  }
  if (!details) return(value)
  result <- list(favourability = value, effective_prior = prior, evidence = evidence)
  .fesm_attach_meta(result, function_name = "esm_favourability")
}
