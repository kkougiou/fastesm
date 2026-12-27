#' Spatial-CV Random Forest Hyperparameter Tuning for RF-ESM
#'
#' Systematically tunes Random Forest ESM hyperparameters (`min_node_size`,
#' `sample_fraction`, and bivariate model `weighting`) on identical
#' spatial/environmental cross-validation folds, ranking candidates by pooled
#' out-of-fold discrimination or calibration performance and returning the best
#' fitted `"esm_fit"` and `"esm_eval"` objects.
#'
#' @param dataset An `"esm_dataset"` object from [esm_sample_pseudoabs()].
#' @param vars Optional predictor names or `"esm_varselect"` object.
#' @param folds Optional `"esm_folds"` object (created once and shared identically
#'   across every candidate grid point so candidate comparisons use the same
#'   validation splits; use nested CV when estimating final out-of-sample error).
#' @param min_node_size Integer vector of candidate terminal node sizes
#'   (default `c(3L, 5L, 10L)`).
#' @param sample_fraction Numeric vector of candidate bootstrap/subsample
#'   fractions in `(0, 1]` (default `c(0.632, 0.8)`).
#' @param weighting Character vector of candidate OOF pair-weighting criteria
#'   from `c("somers_d", "max_tss", "cbi", "equal")` (default
#'   `c("somers_d", "max_tss")`).
#' @param metric Primary pooled OOF selection metric: `"AUC"` (default),
#'   `"MaxTSS"`, `"CBI"`, or `"AUC_PR"`.
#' @param class_balance Class-imbalance strategy passed to [esm_fit()].
#' @param num_trees Number of trees for the final best refit (default `500L`).
#' @param cv_num_trees Number of trees during hyperparameter grid search CV
#'   (default `150L`).
#' @param n_threads Integer OpenMP threads per RF fit (default `1L`).
#' @param n_workers Optional integer number of parallel PSOCK workers passed to
#'   [esm_fit()] (default `1L`).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_tune"` containing `$results` (ranked
#'   candidate grid `data.frame`), `$best_params` (named list), `$best_fit`
#'   (`"esm_fit"`), `$best_eval` (`"esm_eval"`), `$metric`, and `$provenance`.
#' @references
#' Valavi, R., Elith, J., Lahoz-Monfort, J. J. & Guillera-Arroita, G. (2021).
#' Modelling species presence-only data with random forests. *Ecography*,
#' 44(12), 1731-1742. <https://doi.org/10.1111/ecog.05615>.
#'
#' Wright, M. N. & Ziegler, A. (2017). ranger: A fast implementation of random
#' forests for high dimensional data in C++ and R. *Journal of Statistical
#' Software*, 77(1), 1-17. <https://doi.org/10.18637/jss.v077.i01>.
#' @keywords internal
esm_tune_rf <- function(dataset,
                        vars = NULL,
                        folds = NULL,
                        min_node_size = c(3L, 5L, 10L),
                        sample_fraction = c(0.632, 0.8),
                        weighting = c("somers_d", "max_tss"),
                        metric = c("AUC", "MaxTSS", "CBI", "AUC_PR"),
                        class_balance = c("downsampled", "equal_weight", "none"),
                        num_trees = 500L,
                        cv_num_trees = 150L,
                        n_threads = 1L,
                        n_workers = 1L,
                        seed = 1L) {
  if (!inherits(dataset, "esm_dataset")) stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  n_workers <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
  metric <- match.arg(metric)
  class_balance <- match.arg(class_balance)
  valid_w <- c("somers_d", "max_tss", "cbi", "equal")
  weighting <- unique(as.character(weighting))
  if (length(weighting) == 0L || any(!(weighting %in% valid_w))) {
    stop("`weighting` entries must be among 'somers_d', 'max_tss', 'cbi', 'equal'.", call. = FALSE)
  }

  if (is.null(folds)) {
    folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
  }

  grid <- expand.grid(
    min_node_size   = unique(as.integer(min_node_size)),
    sample_fraction = unique(as.numeric(sample_fraction)),
    weighting       = weighting,
    stringsAsFactors = FALSE
  )
  n_g <- nrow(grid)
  res_rows <- vector("list", n_g)

  for (gi in seq_len(n_g)) {
    mns <- grid$min_node_size[gi]
    sfr <- grid$sample_fraction[gi]
    wtg <- grid$weighting[gi]
    fit_g <- suppressWarnings(esm_fit(
      dataset         = dataset,
      vars            = vars,
      folds           = folds,
      backend         = "ranger",
      class_balance   = class_balance,
      weighting       = wtg,
      num_trees       = max(50L, as.integer(cv_num_trees)),
      cv_num_trees    = max(50L, as.integer(cv_num_trees)),
      min_node_size   = mns,
      sample_fraction = sfr,
      n_threads       = n_threads,
      n_workers       = n_workers,
      seed            = as.integer(seed)
    ))
    ev_g <- esm_evaluate(fit_g)
    m <- ev_g$metrics
    res_rows[[gi]] <- data.frame(
      grid_id         = gi,
      min_node_size   = mns,
      sample_fraction = sfr,
      weighting       = wtg,
      AUC             = m$AUC,
      MaxTSS          = m$MaxTSS,
      CBI             = m$CBI,
      AUC_PR          = m$AUC_PR,
      Brier           = m$Brier,
      ECE             = m$ECE,
      n_retained      = fit_g$provenance$n_retained_biv_models,
      stringsAsFactors = FALSE
    )
  }

  res_df <- do.call(rbind, res_rows)
  # Rank descending by primary metric, breaking ties by MaxTSS then AUC
  ord <- order(
    ifelse(is.finite(res_df[[metric]]), res_df[[metric]], -Inf),
    ifelse(is.finite(res_df$MaxTSS),    res_df$MaxTSS,    -Inf),
    ifelse(is.finite(res_df$AUC),       res_df$AUC,       -Inf),
    decreasing = TRUE
  )
  res_df <- res_df[ord, , drop = FALSE]
  rownames(res_df) <- NULL

  best_row <- res_df[1L, , drop = FALSE]
  best_params <- list(
    min_node_size   = best_row$min_node_size,
    sample_fraction = best_row$sample_fraction,
    weighting       = best_row$weighting
  )

  # Refit final best configuration with full `num_trees`
  best_fit <- esm_fit(
    dataset         = dataset,
    vars            = vars,
    folds           = folds,
    backend         = "ranger",
    class_balance   = class_balance,
    weighting       = best_params$weighting,
    num_trees       = as.integer(num_trees),
    cv_num_trees    = max(50L, as.integer(cv_num_trees)),
    min_node_size   = best_params$min_node_size,
    sample_fraction = best_params$sample_fraction,
    n_threads       = n_threads,
    n_workers       = n_workers,
    seed            = as.integer(seed)
  )
  best_eval <- esm_evaluate(best_fit)

  structure(
    list(
      results     = res_df,
      best_params = best_params,
      best_fit    = best_fit,
      best_eval   = best_eval,
      metric      = metric,
      provenance  = list(
        stage         = "tune_rf",
        n_candidates  = n_g,
        metric        = metric,
        class_balance = class_balance,
        num_trees     = as.integer(num_trees),
        cv_num_trees  = as.integer(cv_num_trees),
        seed          = as.integer(seed)
      )
    ),
    class = "esm_tune"
  )
}

#' @export
print.esm_tune <- function(x, ...) {
  if (!is.null(x$algorithm)) {
    cat(sprintf("<esm_tune> algorithm='%s' | %d candidates | metric='%s'\n",
                x$algorithm, nrow(x$results), x$metric))
    cat(sprintf("  Best candidate %d: score=%.6g\n", x$results$cand_id[1L], x$results$score[1L]))
    print(x$best_args)
    return(invisible(x))
  }
  bp <- x$best_params
  cat(sprintf("<esm_tune> %d candidates evaluated | metric='%s'\n", nrow(x$results), x$metric))
  cat(sprintf("  Best: min_node_size=%d | sample_fraction=%.3f | weighting='%s' (%s=%.3f)\n",
              bp$min_node_size, bp$sample_fraction, bp$weighting, x$metric, x$results[[x$metric]][1L]))
  invisible(x)
}
