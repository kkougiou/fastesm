# Unified candidate tuning and aligned pooled-OOF comparison.

#' @noRd
.fesm_default_grid_v070 <- function(algorithm) {
  values <- switch(algorithm,
    rf = list(min_node_size = c(3L, 5L, 10L), sample_fraction = c(0.632, 0.8)),
    glm = list(poly = 1:2, inter = c(FALSE, TRUE)),
    gam = list(k = c(4L, 6L), bs = c("cr", "tp")),
    ann = list(size = c(3L, 5L), decay = c(0.01, 0.1)),
    gbm = list(n_trees = c(100L, 200L), interaction_depth = c(1L, 3L), shrinkage = c(0.05, 0.1)),
    maxnet = list(classes = c("lq", "lqh"), regmult = c(1, 2)),
    sre = list(quant = c(0, 0.025, 0.05)),
    mars = list(degree = 1:2, nprune = c(5L, 9L)),
    svm = list(C = c(0.5, 1, 2), sigma = c(0.1, 0.5)))
  do.call(expand.grid, c(values, list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)))
}

#' @noRd
.fesm_tune_score_v070 <- function(metrics, metric) {
  if (metric == "boyce_tss") {
    value <- (metrics$CBI + metrics$MaxTSS) / 2
    value[!is.finite(metrics$CBI) | !is.finite(metrics$MaxTSS)] <- NA_real_
    return(value)
  }
  metrics[[switch(metric, somers_d = "Somers_D", auc = "AUC", max_tss = "MaxTSS", cbi = "CBI")]]
}

#' @noRd
.fesm_tune_memory_v070 <- function(dataset, algorithm, workers, fit_args, budget_gb) {
  if (!is.numeric(budget_gb) || length(budget_gb) != 1L || !is.finite(budget_gb) ||
      budget_gb <= 0 || budget_gb > 130) stop("`memory_budget_gb` must be in (0, 130].", call. = FALSE)
  n <- nrow(dataset$env_data)
  pairs <- choose(ncol(dataset$env_data), 2)
  copies <- 16 * as.numeric(utils::object.size(dataset))
  model_bytes <- if (algorithm == "svm") 16 * n^2 else if (algorithm == "rf") {
    64 * n * pairs * max(1000, fit_args$num_trees %||% 1000)
  } else 256 * n * pairs
  estimated_gb <- workers * (0.25 + (copies + model_bytes) / 1e9)
  if (!is.finite(estimated_gb) || estimated_gb > budget_gb) {
    stop("Estimated tuning memory exceeds `memory_budget_gb`; reduce workers or data size.", call. = FALSE)
  }
  # Query system-wide committed memory natively in C++17 (zero powershell.exe spawn)
  committed_gb <- NA_real_
  max_commit_gb <- 130.0
  opt_max_c <- getOption("fastesm.max_commit_gb", NULL)
  if (!is.null(opt_max_c)) {
    if (!is.numeric(opt_max_c) || length(opt_max_c) != 1L || !is.finite(opt_max_c) || opt_max_c <= 0) {
      stop("`options(fastesm.max_commit_gb = ...)` must be a positive finite number.", call. = FALSE)
    }
    max_commit_gb <- as.numeric(opt_max_c)
  }
  if (workers > 1L) {
    mi <- tryCatch(host_memory_info_cpp(), error = function(e) NULL)
    if (is.list(mi) && isTRUE(mi$available) && is.finite(mi$committed_gb)) {
      committed_gb <- as.numeric(mi$committed_gb)
      if (is.null(opt_max_c) && is.finite(mi$commit_limit_gb) && mi$commit_limit_gb > 0) {
        max_commit_gb <- min(130.0, max(1.0, as.numeric(mi$commit_limit_gb) * 0.85))
      }
    }
    if (.Platform$OS.type == "windows" && !is.finite(committed_gb)) {
      stop("Cannot verify system committed memory for parallel tuning; use `n_workers = 1`.", call. = FALSE)
    }
    if (is.finite(committed_gb) && (committed_gb + estimated_gb > max_commit_gb)) {
      stop(sprintf("Parallel tuning would exceed the %.1f GB committed-memory guardrail.", max_commit_gb), call. = FALSE)
    }
  }
  list(estimated_gb = estimated_gb, budget_gb = budget_gb, committed_gb_before = committed_gb,
       max_commit_gb = max_commit_gb,
       policy = "Conservative preflight estimate; not an operating-system memory limit.")
}

#' @noRd
.fesm_tune_candidate_v070 <- function(id, dataset, vars, folds, algorithm, grid,
                                       common_args, algo_args, seed, keep_fit = FALSE) {
  candidate <- lapply(grid[id, , drop = FALSE], function(x) if (is.factor(x)) as.character(x) else x)
  fit_args <- c(list(dataset = dataset, vars = vars, folds = folds, algorithm = algorithm,
                     n_workers = 1L, seed = as.integer(seed + id)), common_args)
  if (algorithm == "rf") fit_args[names(candidate)] <- candidate else {
    algo_args[names(candidate)] <- candidate
    fit_args$algo_args <- algo_args
  }
  messages <- character()
  outcome <- tryCatch(withCallingHandlers({
    fitted <- do.call(esm_fit, fit_args)
    evaluated <- esm_evaluate(fitted)
    list(metrics = evaluated$metrics, fit = if (keep_fit) fitted else NULL,
         evaluation = if (keep_fit) evaluated else NULL, error = "")
  }, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) list(metrics = NULL, fit = NULL, evaluation = NULL, error = conditionMessage(e)))
  outcome$warnings <- paste(unique(messages), collapse = " | ")
  outcome
}

#' Tune Bivariate ESM Algorithms on Shared Cross-Validation Folds
#'
#' Evaluates a parameter grid using the same observations, pseudo-absence
#' replicates and fold states for every candidate. The winning configuration
#' is refitted with its original candidate seed and fitting settings.
#'
#' @details Candidate scores are pooled OOF model-selection summaries. Selecting
#' hyperparameters, ensemble weights or thresholds on these predictions can
#' produce optimistic performance estimates. Use independent outer folds when
#' estimating generalisation performance. Ties are resolved by original grid
#' order. Undefined scores remain `NA` and cannot win. Candidate warnings and
#' errors are retained in `$results`; they are not emitted repeatedly.
#'
#' @param dataset An `esm_dataset`.
#' @param algorithm One algorithm supported by [esm_fit()].
#' @param vars Predictor names or an `esm_varselect` object.
#' @param folds An `esm_folds` object. Created once when `NULL`.
#' @param grid Non-empty parameter `data.frame`; `NULL` uses a small default
#'   grid. RF columns are fitting arguments; other algorithms use `algo_args`
#'   names. Each row is one candidate, without implicit grid expansion.
#' @param metric Selection metric, maximised across candidates. `boyce_tss`
#'   is `(CBI + MaxTSS) / 2`, preserving negative CBI. It is `NA` if either
#'   component is undefined; both components remain in `$results`.
#' @param algo_args Fixed non-RF hyperparameters, overridden by grid columns.
#' @param refit Return the winning `esm_fit` and its evaluation when `TRUE`.
#' @param n_workers Candidate workers, between 1 and 12. Inner fitting is serial.
#' @param n_threads Threads per fit when serial; pinned to one within workers.
#' @param memory_budget_gb Conservative estimated memory budget for all workers,
#'   in decimal GB. The maximum is 130. On Windows, parallel execution also
#'   checks current system-wide committed memory before creating the cluster.
#' @param seed Integer seed; candidate `i` uses `seed + i`.
#' @param ... Additional fixed arguments to [esm_fit()], such as `weighting`,
#'   `num_trees` and `cv_num_trees`.
#' @param weight_aggregation Pair-weight aggregation passed unchanged to every
#'   [esm_fit()] candidate and the winning refit.
#' @return An `esm_tune` with ranked `$results`, `$best_args`, `$best_fit`,
#'   `$best_eval`, `$algorithm`, `$metric`, `$folds` and `$provenance`.
#' @references
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015).
#' Overcoming limitations of modelling rare species by using ensembles of small
#' models. *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#'
#' Allouche, O., Tsoar, A. & Kadmon, R. (2006). Assessing the accuracy of species
#' distribution models: prevalence, kappa and the true skill statistic (TSS).
#' *Journal of Applied Ecology*, 43(6), 1223-1232.
#' <https://doi.org/10.1111/j.1365-2664.2006.01214.x>.
#' @examples
#' set.seed(7)
#' env <- data.frame(x1 = rnorm(60), x2 = rnorm(60))
#' ds <- structure(list(env_data = env, y = rep(0:1, 30),
#'   coords = data.frame(x = 1:60, y = rep(1:6, 10)),
#'   pa_table = matrix(TRUE, 60, 1), provenance = list(is_lonlat = FALSE)),
#'   class = "esm_dataset")
#' folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3)
#' tuned <- esm_tune(ds, "glm", folds = folds,
#'   grid = data.frame(poly = 1:2), weighting = "equal")
#' tuned$best_args
#' @export
esm_tune <- function(dataset, algorithm = "rf", vars = NULL, folds = NULL,
                     grid = NULL, metric = c("somers_d", "auc", "max_tss", "cbi", "boyce_tss"),
                     algo_args = list(), refit = TRUE, n_workers = 1L, n_threads = 1L,
                     memory_budget_gb = 8, seed = 1L,
                     weight_aggregation = c("pooled_oof", "mean_fold"), ...) {
  if (!inherits(dataset, "esm_dataset")) stop("`dataset` must be an esm_dataset.", call. = FALSE)
  algorithm <- match.arg(algorithm, .fesm_supported_algorithms())
  metric <- match.arg(metric)
  weight_aggregation <- match.arg(weight_aggregation)
  .fesm_check_algo_pkg(algorithm)
  if (is.null(grid)) grid <- .fesm_default_grid_v070(algorithm)
  if (!is.data.frame(grid) || nrow(grid) < 1L || ncol(grid) < 1L ||
      anyDuplicated(names(grid)) || any(!nzchar(names(grid))) || anyNA(grid)) {
    stop("`grid` must be a non-empty data.frame with unique named columns and no missing values.", call. = FALSE)
  }
  rf_args <- c("min_node_size", "sample_fraction", "mtry", "num_trees", "cv_num_trees", "weighting", "class_balance")
  allowed <- switch(algorithm, rf = rf_args, glm = c("poly", "inter", "ridge"),
    gam = c("k", "bs", "method"), ann = c("size", "decay", "maxit", "skip", "entropy"),
    gbm = c("n_trees", "interaction_depth", "shrinkage", "n_minobsinnode", "bag_fraction", "max_grid_cells"),
    maxnet = c("classes", "regmult", "clamp", "pred_type"), sre = "quant",
    mars = c("degree", "nprune", "penalty"), svm = c("C", "sigma", "scaled", "tol"))
  if (any(!names(grid) %in% allowed)) stop("Unsupported grid column(s): ", paste(setdiff(names(grid), allowed), collapse = ", "), call. = FALSE)
  common <- list(...)
  if (length(common) && (is.null(names(common)) || any(!nzchar(names(common))) || anyDuplicated(names(common)) ||
      any(!names(common) %in% names(formals(esm_fit))))) stop("`...` must contain named esm_fit arguments.", call. = FALSE)
  protected <- c("dataset", "vars", "folds", "algorithm", "seed", "n_workers", "n_threads", "algo_args")
  if (any(names(common) %in% protected)) stop("Reserved fitting argument in `...`.", call. = FALSE)
  if (!is.list(algo_args)) stop("`algo_args` must be a list.", call. = FALSE)
  n_workers <- .fesm_resolve_workers(n_workers, max_workers = 12L)
  n_threads <- .fesm_resolve_threads(n_threads)
  if (length(seed) != 1L || !is.finite(seed) || seed < 0 || seed != floor(seed) ||
      seed + nrow(grid) > .Machine$integer.max) stop("Invalid seed or candidate-seed overflow.", call. = FALSE)
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit)) stop("`refit` must be TRUE or FALSE.", call. = FALSE)
  workers <- min(n_workers, nrow(grid))
  common$weight_aggregation <- weight_aggregation
  common$n_threads <- if (workers > 1L) 1L else n_threads
  memory_args <- common
  if (algorithm == "rf") memory_args$num_trees <- max(c(common$num_trees %||% 1000, grid$num_trees, grid$cv_num_trees))
  memory <- .fesm_tune_memory_v070(dataset, algorithm, workers, memory_args, memory_budget_gb)
  run_search <- function() {
    if (is.null(folds)) folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
    if (!inherits(folds, "esm_folds")) stop("`folds` must be an esm_folds object.", call. = FALSE)
    arguments <- list(dataset = dataset, vars = vars, folds = folds, algorithm = algorithm,
                      grid = grid, common_args = common, algo_args = algo_args, seed = seed)
    if (workers > 1L) {
      cl <- parallel::makeCluster(workers)
      on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
      .fesm_init_psock_cluster(cl)
      tune_wf <- function(id, ...) {
        asNamespace("fastesm")$.fesm_tune_candidate_v070(id, ...)
      }
      environment(tune_wf) <- baseenv()
      candidates <- do.call(parallel::parLapply, c(list(cl = cl, X = seq_len(nrow(grid)), fun = tune_wf), arguments))
    } else {
      candidates <- do.call(lapply, c(list(X = seq_len(nrow(grid)), FUN = .fesm_tune_candidate_v070), arguments))
    }
    metrics <- c("AUC", "Somers_D", "MaxTSS", "CBI", "SFBI", "Brier", "ECE")
    rows <- lapply(seq_along(candidates), function(i) {
      result <- candidates[[i]]
      values <- stats::setNames(as.list(rep(NA_real_, length(metrics))), metrics)
      if (!is.null(result$metrics)) values <- as.list(result$metrics[1L, metrics])
      cbind(data.frame(cand_id = i, candidate_seed = as.integer(seed + i)), grid[i, , drop = FALSE],
            as.data.frame(values), data.frame(warnings = result$warnings, error = result$error))
    })
    results <- do.call(rbind, rows)
    score_column <- switch(metric, somers_d = "Somers_D", auc = "AUC", max_tss = "MaxTSS", cbi = "CBI", boyce_tss = "(CBI + MaxTSS) / 2")
    results$score <- .fesm_tune_score_v070(results, metric)
    results <- results[order(-results$score, results$cand_id, na.last = TRUE), , drop = FALSE]
    rownames(results) <- NULL
    if (!any(is.finite(results$score))) stop("No candidate has a finite selection score. ",
      paste(unique(results$error[nzchar(results$error)]), collapse = " | "), call. = FALSE)
    best_id <- results$cand_id[1L]
    best_args <- lapply(grid[best_id, , drop = FALSE], function(x) if (is.factor(x)) as.character(x) else x)
    best <- if (refit) do.call(.fesm_tune_candidate_v070, c(list(id = best_id, keep_fit = TRUE), arguments)) else NULL
    if (refit && is.null(best$fit)) stop("Winning refit failed: ", best$error, call. = FALSE)
    structure(list(best_args = best_args, best_fit = best$fit, best_eval = best$evaluation,
      results = results, algorithm = algorithm, metric = metric, folds = folds,
      provenance = list(stage = "tune", seed = as.integer(seed), candidate_seeds = as.integer(seed + seq_len(nrow(grid))),
        n_workers = workers, memory = memory, score_column = score_column,
        weight_aggregation = weight_aggregation,
        shared_folds = TRUE, refit_identical_recipe = TRUE, best_candidate_id = best_id,
        best_warnings = best$warnings, score_role = "pooled OOF model-selection summary")), class = "esm_tune")
  }
  .fesm_with_seed(seed, run_search())
}

#' @noRd
.fesm_compare_models_v070 <- function(models) {
  if (inherits(models, "esm_multi_fit")) models <- models$fits
  if (!is.list(models) || !length(models) || is.null(names(models)) ||
      any(!nzchar(names(models))) || anyDuplicated(names(models)) ||
      !all(vapply(models, function(x) inherits(x, "esm_fit") || inherits(x, "esm_ensemble"), logical(1)))) {
    stop("Supply an esm_multi_fit or a uniquely named list of esm_fit/esm_ensemble objects.", call. = FALSE)
  }
  reference <- models[[1L]]
  for (model in models) {
    for (field in c("y", "vars", "pa_table", "folds", "cal_data")) {
      if (is.null(reference[[field]]) || !identical(model[[field]], reference[[field]])) {
        stop("Models must have identical aligned `", field, "`.", call. = FALSE)
      }
    }
    if (!identical(is.finite(model$oof_ens), is.finite(reference$oof_ens))) {
      stop("Models must share identical finite OOF support.", call. = FALSE)
    }
  }
  models
}

#' @noRd
.fesm_pretty_model_label <- function(x) {
  map <- c(
    rf = "RF", glm = "GLM", gam = "GAM", ann = "ANN", gbm = "GBM",
    maxnet = "MaxEnt", sre = "SRE", mars = "MARS", svm = "SVM",
    consensus_weighted_mean = "Consensus: Weighted",
    consensus_mean          = "Consensus: Mean",
    consensus_median        = "Consensus: Median",
    consensus_committee     = "Consensus: Committee",
    consensus_mean_thr      = "Consensus: Mean (Thr.)",
    consensus_mean_sup      = "Consensus: Mean (Sup.)"
  )
  out <- vapply(as.character(x), function(nm) {
    if (nm %in% names(map)) unname(map[[nm]]) else nm
  }, character(1), USE.NAMES = FALSE)
  if (anyDuplicated(out)) make.unique(out, sep = " ") else out
}

#' @noRd
.fesm_cor_v070 <- function(predictions) {
  count <- ncol(predictions)
  answer <- matrix(NA_real_, count, count, dimnames = list(colnames(predictions), colnames(predictions)))
  ok <- rowSums(is.finite(predictions)) == count
  for (i in seq_len(count)) for (j in seq_len(count)) {
    if (sum(ok) > 1L && stats::sd(predictions[ok, i]) > 0 && stats::sd(predictions[ok, j]) > 0) {
      answer[i, j] <- stats::cor(predictions[ok, i], predictions[ok, j])
    }
  }
  answer
}

#' Compare Aligned Algorithms and Consensus Ensembles
#'
#' Summarises pooled OOF performance and prediction correlations on aligned
#' observations. Optional consensus rules are evaluated on the same support.
#'
#' @details Metrics are descriptive model-selection summaries, not independent
#' estimates after tuning or ensemble weighting. Mean rank gives equal weight
#' to each metric defined for every model; Brier and ECE rank lower values
#' first, while the other metrics rank higher values first. Ties receive mean
#' ranks. Undefined metrics are reported and excluded from mean rank for all
#' models. Constant predictions have undefined Pearson correlation (`NA`).
#'
#' @param models An `esm_multi_fit` or a uniquely named list of `esm_fit` and
#'   `esm_ensemble` objects sharing calibration data, response and folds.
#' @param consensus_methods Optional consensus rules added to an `esm_multi_fit`.
#' @param ensemble_args Named arguments forwarded to [esm_ensemble()].
#' @param scenarios Optional named list of aligned predictor data.frames or
#'   for separate projection correlation matrices on common finite rows.
#' @param n_threads Prediction threads for optional scenarios.
#' @param sfbi_method SFBI method forwarded unchanged to [esm_evaluate()].
#' @param plot Return a comparison plot when `TRUE` (requires ggplot2).
#' @param correlation_heatmap Add the OOF correlation heatmap when patchwork
#'   is installed. The heatmap is also returned separately.
#' @param base_family Plot font; defaults to Palatino Linotype on Windows.
#' @return A list with `$table`, `$cor_matrix`, `$projection_cor`, `$plot`,
#'   `$metric_plot`, `$cor_plot`, `$evaluations`, `$models` and `$provenance`.
#' @references
#' Allouche, O., Tsoar, A. & Kadmon, R. (2006). Assessing the accuracy of species
#' distribution models: prevalence, kappa and the true skill statistic (TSS).
#' *Journal of Applied Ecology*, 43(6), 1223-1232.
#' <https://doi.org/10.1111/j.1365-2664.2006.01214.x>.
#'
#' Hirzel, A. H., Le Lay, G., Helfer, V., Randin, C. & Guisan, A. (2006).
#' Evaluating the ability of habitat suitability models to predict species
#' presences. *Ecological Modelling*, 199(2), 142-152.
#' <https://doi.org/10.1016/j.ecolmodel.2006.05.017>.
#' @examples
#' set.seed(7)
#' env <- data.frame(x1 = rnorm(60), x2 = rnorm(60))
#' ds <- structure(list(env_data = env, y = rep(0:1, 30),
#'   coords = data.frame(x = 1:60, y = rep(1:6, 10)),
#'   pa_table = matrix(TRUE, 60, 1), provenance = list(is_lonlat = FALSE)),
#'   class = "esm_dataset")
#' folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3)
#' multi <- esm_fit_multi(ds, algorithms = c("glm", "sre"), folds = folds,
#'                        weighting = "equal", sfbi_method = "kde")
#' comparison <- esm_compare_algorithms(
#'   multi, sfbi_method = "kde", plot = FALSE
#' )
#' comparison$table[, c("model", "AUC", "MaxTSS", "Brier")]
#' @export
esm_compare_algorithms <- function(models, consensus_methods = NULL, ensemble_args = list(),
                                   scenarios = NULL, n_threads = 1L,
                                   sfbi_method = c("gam", "kde", "kde_pe_proxy", "none"),
                                   plot = TRUE, correlation_heatmap = FALSE, base_family = NULL) {
  sfbi_method <- match.arg(sfbi_method)
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  multi <- inherits(models, "esm_multi_fit")
  if (length(consensus_methods)) {
    if (!multi) stop("`consensus_methods` requires an esm_multi_fit.", call. = FALSE)
    rules <- c("weighted_mean", "mean", "median", "committee", "mean_thr", "mean_sup")
    if (any(!consensus_methods %in% rules) || anyDuplicated(consensus_methods)) stop("Invalid consensus rules.", call. = FALSE)
    if (!is.list(ensemble_args) || any(names(ensemble_args) %in% c("multi_fit", "method"))) stop("Invalid ensemble_args.", call. = FALSE)
    added <- lapply(consensus_methods, function(rule) do.call(esm_ensemble,
      c(list(multi_fit = models, method = rule), ensemble_args)))
    names(added) <- paste0("consensus_", consensus_methods)
    models <- c(models$fits, added)
  }
  models <- .fesm_compare_models_v070(models)
  evaluations <- lapply(models, esm_evaluate, sfbi_method = sfbi_method)
  metrics <- c("AUC", "Somers_D", "MaxTSS", "CBI", "SFBI", "Brier", "ECE")
  table <- data.frame(model = names(models), do.call(rbind,
    lapply(evaluations, function(x) x$metrics[1L, metrics])), row.names = NULL)
  rank_metrics <- metrics[vapply(table[metrics], function(x) all(is.finite(x)), logical(1))]
  ranks <- lapply(rank_metrics, function(metric) rank(if (metric %in% c("Brier", "ECE")) table[[metric]] else -table[[metric]], ties.method = "average"))
  table$mean_rank <- if (length(ranks)) rowMeans(do.call(cbind, ranks)) else NA_real_
  predictions <- do.call(cbind, lapply(models, `[[`, "oof_ens"))
  cor_matrix <- .fesm_cor_v070(predictions)
  projection_cor <- NULL
  if (!is.null(scenarios)) {
    if (is.data.frame(scenarios)) scenarios <- list(scenario = scenarios)
    if (!is.list(scenarios) || !length(scenarios) || is.null(names(scenarios))) stop("`scenarios` must be a named list of predictor data.frames.", call. = FALSE)
    projection_cor <- lapply(scenarios, function(data) {
      if (!is.data.frame(data)) stop("Correlation scenarios must contain predictor data.frames.", call. = FALSE)
      values <- do.call(cbind, lapply(models, .fesm_predict_any_chunk, env_data = data, n_threads = n_threads))
      .fesm_cor_v070(values)
    })
  }
  chart <- metric_plot <- cor_plot <- NULL
  if (isTRUE(plot)) {
    .need_ggplot2()
    .data <- ggplot2::.data
    fam <- .fesm_default_font(base_family)
    order_models <- table$model[order(table$mean_rank, table$model, na.last = TRUE)]
    pretty_map <- stats::setNames(.fesm_pretty_model_label(order_models), order_models)
    order_labels <- unname(pretty_map)
    role_map <- stats::setNames(
      ifelse(grepl("^consensus_", names(models)) |
             vapply(models, inherits, logical(1), "esm_ensemble"),
             "Consensus ensemble", "Single algorithm"),
      names(models)
    )
    metric_labels <- c(
      AUC = "AUC (+)", Somers_D = "Somers' D (+)",
      MaxTSS = "MaxTSS (+)", CBI = "Boyce CBI (+)",
      SFBI = "SFBI (+)", Brier = "Brier (-)",
      ECE = "ECE (-)", mean_rank = "Mean rank (-)"
    )
    plot_data <- do.call(rbind, lapply(c(metrics, "mean_rank"), function(metric) {
      vals <- table[[metric]]
      fmt_lbl <- ifelse(is.finite(vals),
                        if (metric == "mean_rank") sprintf("%.1f", vals) else sprintf("%.2f", vals),
                        "")
      data.frame(
        model = factor(unname(pretty_map[table$model]), levels = rev(order_labels)),
        role = factor(unname(role_map[table$model]),
                      levels = c("Single algorithm", "Consensus ensemble")),
        metric = factor(unname(metric_labels[[metric]]), levels = unname(metric_labels)),
        value = vals,
        label = fmt_lbl,
        stringsAsFactors = FALSE
      )
    }))
    n_mod <- length(order_labels)
    zebra <- data.frame(
      ymin = seq_len(n_mod) - 0.5,
      ymax = seq_len(n_mod) + 0.5,
      even = seq_len(n_mod) %% 2L == 0L
    )
    zebra_even <- zebra[zebra$even, , drop = FALSE]
    metric_plot <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data[["value"]], y = .data[["model"]])) +
      ggplot2::geom_rect(
        data = zebra_even,
        ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data[["ymin"]], ymax = .data[["ymax"]]),
        inherit.aes = FALSE, fill = "#F8FAFC", colour = NA
      ) +
      ggplot2::geom_point(
        ggplot2::aes(colour = .data[["role"]], shape = .data[["role"]]),
        size = 3.0, na.rm = TRUE
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = .data[["label"]], colour = .data[["role"]]),
        hjust = -0.28, vjust = 0.5, size = 2.6, fontface = "bold",
        family = fam, na.rm = TRUE, show.legend = FALSE
      ) +
      ggplot2::facet_wrap(~metric, scales = "free_x", ncol = 4) +
      ggplot2::scale_colour_manual(
        values = c("Single algorithm" = "#1B4F72", "Consensus ensemble" = "#C85A32"),
        name = NULL, drop = TRUE
      ) +
      ggplot2::scale_shape_manual(
        values = c("Single algorithm" = 16L, "Consensus ensemble" = 18L),
        name = NULL, drop = TRUE
      ) +
      ggplot2::scale_x_continuous(
        n.breaks = 3,
        expand = ggplot2::expansion(mult = c(0.10, 0.34))
      ) +
      ggplot2::labs(
        x = "Pooled out-of-fold score / mean rank", y = NULL,
        caption = "Ordered top-to-bottom by mean rank (lower is better; equal metric weights; (+) higher better, (-) lower better). Descriptive model-selection summary."
      ) +
      .fesm_theme_light(base_family = base_family) +
      ggplot2::theme(
        panel.grid.major.y = ggplot2::element_line(colour = "#E2E8F0", linewidth = 0.25),
        panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
        strip.background = ggplot2::element_rect(fill = "#F1F5F9", colour = "#CBD5E1", linewidth = 0.45),
        panel.spacing.x = ggplot2::unit(0.95, "lines"),
        panel.spacing.y = ggplot2::unit(0.75, "lines"),
        axis.text.y = ggplot2::element_text(size = 8.8, colour = "#0F172A"),
        axis.text.x = ggplot2::element_text(size = 8.0),
        plot.caption = ggplot2::element_text(size = 8.0, colour = "#475569", hjust = 0)
      )
    heat <- as.data.frame(as.table(cor_matrix), responseName = "correlation", stringsAsFactors = FALSE)
    names(heat)[1:2] <- c("model1", "model2")
    heat$m1_lbl <- factor(unname(pretty_map[heat$model1]), levels = order_labels)
    heat$m2_lbl <- factor(unname(pretty_map[heat$model2]), levels = rev(order_labels))
    heat$txt <- ifelse(is.finite(heat$correlation), sprintf("%.2f", heat$correlation), "")
    heat$txt_col <- ifelse(is.finite(heat$correlation) & abs(heat$correlation) > 0.62, "#FFFFFF", "#0F172A")
    cell_sz <- if (n_mod > 8L) 2.4 else 2.85
    cor_plot <- ggplot2::ggplot(heat, ggplot2::aes(x = .data[["m1_lbl"]], y = .data[["m2_lbl"]], fill = .data[["correlation"]])) +
      ggplot2::geom_tile(colour = "#FFFFFF", linewidth = 0.55) +
      ggplot2::geom_text(
        ggplot2::aes(label = .data[["txt"]], colour = .data[["txt_col"]]),
        size = cell_sz, fontface = "bold", family = fam, na.rm = TRUE
      ) +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_fill_gradient2(
        low = "#B84A27", mid = "#FAF8F5", high = "#1B4F72",
        limits = c(-1, 1), na.value = "#E2E8F0", name = "OOF Pearson r",
        guide = ggplot2::guide_colorbar(
          title.position = "top", title.hjust = 0.5,
          barwidth = ggplot2::unit(6, "cm"), barheight = ggplot2::unit(0.35, "cm"),
          frame.colour = "#334155", frame.linewidth = 0.4, ticks.colour = "#334155"
        )
      ) +
      ggplot2::coord_equal() +
      ggplot2::labs(x = NULL, y = NULL, title = "Pairwise OOF prediction correlation") +
      .fesm_theme_light(base_family = base_family) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
        axis.text.x = ggplot2::element_text(angle = 38, hjust = 1, size = 8.4),
        axis.text.y = ggplot2::element_text(size = 8.4)
      )
    chart <- if (isTRUE(correlation_heatmap) && requireNamespace("patchwork", quietly = TRUE)) {
      patchwork::wrap_plots(metric_plot, cor_plot, ncol = 1, heights = c(1.35, 1.05))
    } else metric_plot
  }
  list(table = table[order(table$mean_rank, table$model, na.last = TRUE), , drop = FALSE],
       cor_matrix = cor_matrix, projection_cor = projection_cor, plot = chart,
       metric_plot = metric_plot, cor_plot = cor_plot, evaluations = evaluations, models = models,
       provenance = list(stage = "compare_algorithms", rank_metrics = rank_metrics,
         excluded_rank_metrics = setdiff(metrics, rank_metrics),
         sfbi_method = sfbi_method, finite_oof_n = sum(is.finite(models[[1L]]$oof_ens)),
         score_role = "aligned pooled OOF model-selection summary"))
}
