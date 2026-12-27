##============================================================================##
## 1. Effective class mass for each retained full-data model ----
##============================================================================##

.training_prior <- function(rep_data, rep_names, reps, pairs, models, algorithm,
                            balance, fallback) {
  counts <- vapply(rep_data, function(rd) {
    c(sum(rd$y_rep == 0L), sum(rd$y_rep == 1L))
  }, numeric(2))
  tab <- data.frame(replicate = rep_names[reps], pair_id = pairs,
                    n0 = counts[1L, reps], n1 = counts[2L, reps],
                    mass0 = NA_real_, mass1 = NA_real_, method = "unknown",
                    fallback_equal = fallback, stringsAsFactors = FALSE)
  if (algorithm == "rf") {
    for (i in seq_along(models)) {
      sampling <- attr(models[[i]], ".fesm_sampling")
      if (is.null(sampling)) next
      tab$method[i] <- sampling$method
      tab$mass0[i] <- sampling$mass[1L]
      tab$mass1[i] <- sampling$mass[2L]
    }
  } else if (algorithm %in% c("glm", "firth_glm", "gam", "ann", "gbm", "mars", "qda")) {
    # Use the same case weights and replicate rows as the full-data fit.
    masses <- vapply(rep_data, function(rd) {
      y <- rd$y_rep
      w <- .fesm_case_weights(y, balance)
      c(sum(w[y == 0L]), sum(w[y == 1L]))
    }, numeric(2))
    tab$mass0 <- masses[1L, reps]
    tab$mass1 <- masses[2L, reps]
    tab$method <- if (balance == "none") "empirical" else "weighted"
  } else if (algorithm == "maxnet") {
    tab$method <- vapply(models, function(m) m$class_balance_effective %||% "unknown", "")
  }
  # Round-off in sums of reciprocal weights must not trigger a second adjustment.
  tab$prior <- tab$mass1 / (tab$mass0 + tab$mass1)
  equal <- abs(tab$mass1 - tab$mass0) <= 8 * .Machine$double.eps * pmax(tab$mass1, tab$mass0)
  tab$prior[which(equal)] <- .5
  tab
}

##============================================================================##
## 2. Establish scale eligibility before considering any manual evidence ----
##============================================================================##

.prior_evidence <- function(fit) {
  if (!inherits(fit, c("esm_fit", "esm_ensemble")) ||
      !identical(.fesm_fit_prediction_scale(fit), "probability")) {
    stop("An eligible probability fit is required.", call. = FALSE)
  }
  prov <- fit$provenance
  if (inherits(fit, "esm_ensemble")) {
    method <- fit$method %||% prov$method
    if (!length(fit$fits) || !isTRUE(method %in% c("mean", "weighted_mean", "median"))) {
      stop("This ensemble does not supply an eligible probability.", call. = FALSE)
    }
    tabs <- lapply(fit$fits, .prior_evidence)
    if (any(vapply(tabs, is.null, logical(1)))) return(NULL)
    return(do.call(rbind, lapply(seq_along(tabs), function(i) {
      data.frame(member = i, tabs[[i]])
    })))
  }
  algo <- fit$algorithm %||% prov$algorithm
  if (!isTRUE(algo %in% c("rf", "glm", "firth_glm", "gam", "ann", "gbm", "mars",
                          "svm", "qda", "maxnet")) ||
      !identical(.fesm_prediction_scale(algo, prov$algo_args), "probability") ||
      (algo == "maxnet" && !(prov$algo_args$pred_type %||% "cloglog") %in% c("cloglog", "logistic"))) {
    stop("This algorithm or response is not an eligible probability.", call. = FALSE)
  }
  if (algo %in% c("maxnet", "svm") || isTRUE(prov$oof_only)) return(NULL)

  # A requested balance flag alone says nothing about which fits survived filtering.
  tab <- prov$training_prior
  fields <- c("replicate", "pair_id", "n0", "n1", "mass0", "mass1", "method",
              "fallback_equal", "prior")
  retained <- fit$pair_weights
  if (!is.data.frame(tab) || !all(fields %in% names(tab)) || !nrow(tab) ||
      !isTRUE(nrow(tab) == prov$n_retained_biv_models) || !is.data.frame(retained) ||
      !is.logical(prov$fallback_equal) || length(prov$fallback_equal) != 1L ||
      !identical(prov$fallback_equal, prov$fallback_equal_weights)) return(NULL)
  retained <- retained[retained$retained, , drop = FALSE]
  if (!identical(retained$replicate, tab$replicate) ||
      !identical(retained$pair_id, tab$pair_id) || anyNA(tab[fields]) ||
      anyDuplicated(tab[c("replicate", "pair_id")]) ||
      !all(tab$fallback_equal == prov$fallback_equal) ||
      !all(tab$method %in% c("empirical", "weighted", "stratified"))) return(NULL)
  if (!all(is.finite(tab$mass0) & is.finite(tab$mass1) & tab$mass0 > 0 & tab$mass1 > 0) ||
      !all(tab$n0 > 0 & tab$n1 > 0)) return(NULL)
  # Verify counts against the actual row indices, including PA replicate exclusions.
  for (id in unique(tab$replicate)) {
    rows <- fit$oof_by_rep[[id]]$row_idx
    y <- fit$y[rows]
    take <- tab$replicate == id
    if (!isTRUE(all(tab$n0[take] == sum(y == 0L) & tab$n1[take] == sum(y == 1L)))) {
      return(NULL)
    }
  }
  empirical <- tab$method == "empirical"
  if (any(empirical & (tab$mass0 != tab$n0 | tab$mass1 != tab$n1)) ||
      any(tab$method == "weighted" & tab$prior != .5)) return(NULL)
  stratified <- tab$method == "stratified"
  if (any(stratified & (tab$mass0 != floor(tab$mass0) | tab$mass1 != floor(tab$mass1)))) {
    return(NULL)
  }
  if (identical(prov$class_balance_effective, "none") && !all(empirical)) return(NULL)
  if (identical(prov$class_balance_effective, "equal_weight") &&
      !all(tab$method == "weighted")) return(NULL)
  if (identical(prov$class_balance_effective, "downsampled") &&
      !all(tab$method == "stratified" | (empirical & tab$n0 == tab$n1))) return(NULL)
  observed <- tab$mass1 / (tab$mass0 + tab$mass1)
  if (!all(abs(observed - tab$prior) <= 8 * .Machine$double.eps) ||
      !all(tab$prior > 0 & tab$prior < 1)) return(NULL)
  tab
}
