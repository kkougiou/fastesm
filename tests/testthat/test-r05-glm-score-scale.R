test_that("bivariate GLMs reject unsupported ridge and report how each fit stops", {
  fit_glm <- fastesm:::fit_biv_glm_batch_cpp
  predictors <- cbind(x = rep(c(-1, 1), each = 8L), z = rep(c(-1, 1), 8L))
  y <- rep(c(0, 1), each = 8L)
  one_step <- fit_glm(predictors, y, rep(1, length(y)), 0L, 1L, poly = 1L,
                      inter = FALSE, max_iter = 1L)
  converged <- fit_glm(predictors, y, rep(1, length(y)), 0L, 1L, poly = 1L,
                       inter = FALSE, ridge = 0.1)
  expect_identical(attr(one_step, "stop_status"), "iteration_limit")
  expect_identical(attr(converged, "stop_status"), "converged")
  expect_true(all(is.finite(one_step)))

  dataset <- structure(list(
    coords = data.frame(x = seq_along(y), y = rep(0, length(y))),
    env_data = as.data.frame(predictors), y = as.integer(y),
    pa_table = matrix(TRUE, length(y), 1L, dimnames = list(NULL, "PA1")),
    n_pres = 8L, n_pa_per_rep = 8L, n_replicates = 1L, provenance = list(stage = "test")
  ), class = "esm_dataset")
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 2L, seed = 12L)
  fit <- esm_fit(dataset, folds = folds, algorithm = "glm", weighting = "equal",
                 algo_args = list(poly = 1L, inter = FALSE, ridge = 0.1))
  expect_identical(fit$glm_stop_status$full_fit, "converged")
  expect_true(all(fit$glm_stop_status$cv_splits[[1L]] == "converged"))
  expect_equal(nrow(fit$glm_stop_status), fit$provenance$n_total_biv_models)
  expect_equal(fit$provenance$n_models_above_min_weight, 1L)

  expect_warning(fallback <- esm_fit(
    dataset, folds = folds, algorithm = "glm", weighting = "equal", min_weight = 2,
    algo_args = list(poly = 1L, inter = FALSE, ridge = 0.1)
  ), "falling back to equal weights")
  expect_equal(fallback$provenance$n_models_above_min_weight, 0L)
  expect_equal(fallback$provenance$n_retained_biv_models, 1L)

  dataset$env_data$z <- factor(dataset$env_data$z)
  expect_error(esm_fit(dataset, folds = folds, algorithm = "glm", algo_args = list(ridge = 0.1)),
               "requires all numeric predictors")
})

test_that("an unbounded Maxnet score supports rank metrics without probability scores", {
  fit <- structure(list(
    algorithm = "maxnet", y = c(1L, 1L, 0L, 0L), oof_ens = c(-2, -1, -4, -3),
    provenance = list(n_replicates = 1L, algo_args = list(pred_type = "link"))
  ), class = "esm_fit")
  evaluation <- esm_evaluate(fit)
  expect_identical(evaluation$metrics$AUC, 1)
  expect_identical(evaluation$metrics$AUC_PR, 1)
  expect_identical(evaluation$metrics$Brier, NA_real_)
  expect_identical(evaluation$metrics$LogLoss, NA_real_)
  expect_identical(evaluation$metrics$Tjur_R2, NA_real_)
  expect_identical(evaluation$metrics$CRPS_ens, NA_real_)
  expect_identical(evaluation$metrics$SFBI, NA_real_)
  expect_equal(nrow(evaluation$calibration_bins), 0L)
  expect_identical(evaluation$provenance$cal_glm_status, "score_outside_probability_scale")
  expect_identical(evaluation$provenance$sfbi_method_used, "unavailable_on_score_scale")
  expect_error(esm_ensemble(list(maxnet = fit)), "\u005b0, 1\u005d", fixed = TRUE)

  fit$oof_ens <- c(0.9, 0.8, 0.1, 0.2)
  expect_identical(esm_evaluate(fit, sfbi_method = "none")$metrics$Brier, NA_real_)
  legacy_consensus <- structure(list(
    y = fit$y, oof_ens = fit$oof_ens, fits = list(fit), provenance = list(n_replicates = 1L)
  ), class = "esm_ensemble")
  expect_identical(esm_evaluate(legacy_consensus)$metrics$Brier, NA_real_)
  fit$provenance$algo_args$pred_type <- "cloglog"
  expect_equal(esm_evaluate(fit, sfbi_method = "none")$metrics$Brier, 0.025)
})
