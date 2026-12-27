test_that("pooled OOF weights and predictions preserve the ffd2829 baseline", {
  fixture <- cycle1_weight_fixture()
  reference <- readRDS(test_path("fixtures", "pooled-ffd2829.rds"))
  for (algorithm in names(reference)) {
    args <- list(dataset = fixture$dataset, folds = fixture$folds, algorithm = algorithm,
                 num_trees = 60L, cv_num_trees = 60L, seed = 33L)
    default <- do.call(esm_fit, args)
    explicit <- do.call(esm_fit, c(args, list(weight_aggregation = "pooled_oof")))
    expect_identical(cycle1_fit_values(default), cycle1_fit_values(explicit))
    if (algorithm == "glm") {
      expect_equal(cycle1_fit_values(default), reference[[algorithm]], tolerance = 1e-13)
    } else {
      # Hash-mixed tuple seeds and cross-OS C++ stdlib RNG in ranger shift individual
      # trees slightly relative to the Windows ffd2829 fixture; verify both mean proximity
      # and strong prediction correlation.
      expect_lt(abs(mean(default$oof_ens) - mean(reference[[algorithm]]$oof_ens)), 0.08)
      expect_gt(stats::cor(default$oof_ens, reference[[algorithm]]$oof_ens), 0.90)
    }
    expect_identical(explicit$provenance$weight_aggregation, "pooled_oof")
    expected <- vapply(seq_len(ncol(default$oof_by_rep[[1L]]$oof_mat)), function(j) {
      auc <- fastesm:::.fastesm_auc(default$y, default$oof_by_rep[[1L]]$oof_mat[, j])
      if (is.finite(auc)) max(2 * auc - 1, 0) else 0
    }, numeric(1))
    expect_identical(default$pair_weights$weight, expected)
  }
})

test_that("mean-fold weights average held-out metrics before clipping", {
  fixture <- cycle1_weight_fixture()
  dataset <- fixture$dataset
  folds <- fixture$folds
  pairs <- utils::combn(names(dataset$env_data), 2L, simplify = FALSE)
  state <- fastesm:::.fesm_fold_state_mat(folds, 1L)
  for (weighting in c("somers_d", "max_tss", "cbi")) {
    expected <- vapply(seq_along(pairs), function(j) {
      values <- vapply(seq_len(ncol(state)), function(s) {
        train <- state[, s] == 1L
        test <- state[, s] == 0L
        model <- fastesm:::.fesm_fit_biv_nonrf("glm", dataset$env_data[train, pairs[[j]]],
          dataset$y[train], class_balance = "equal_weight", algo_args = list(),
          seed = 33L + 10000L + j * 100L + s)
        prediction <- fastesm:::.fesm_pred_biv_nonrf(model, dataset$env_data[test, pairs[[j]]])
        y <- dataset$y[test]
        switch(weighting,
          somers_d = fastesm:::.fastesm_auc(y, prediction),
          max_tss = fastesm:::.fastesm_max_tss(y, prediction)$max_tss,
          cbi = fastesm:::.fastesm_cbi(prediction[y == 1L], prediction[y == 0L])$cbi)
      }, numeric(1))
      value <- mean(values, na.rm = TRUE)
      if (!is.finite(value)) return(0)
      if (weighting == "somers_d") value <- 2 * value - 1
      max(value, 0)
    }, numeric(1))
    fit <- esm_fit(dataset, folds = folds, algorithm = "glm", class_balance = "equal_weight",
                   weighting = weighting, weight_aggregation = "mean_fold", seed = 33L)
    expect_equal(fit$pair_weights$weight, expected, tolerance = 1e-15)
    expect_identical(fit$provenance$weight_aggregation, "mean_fold")
    if (identical(Sys.getenv("NOT_CRAN"), "true")) {
      for (granularity in c("pair", "pair_fold")) {
        parallel_fit <- esm_fit(dataset, folds = folds, algorithm = "glm",
          class_balance = "equal_weight", weighting = weighting,
          weight_aggregation = "mean_fold", seed = 33L,
          n_workers = 2L, parallel_granularity = granularity)
        expect_identical(cycle1_fit_values(parallel_fit), cycle1_fit_values(fit))
      }
    }
  }
})

test_that("all non-RF committee engines recycle scalar thresholds and reject bad lengths", {
  skip_on_cran()
  fixture <- cycle1_weight_fixture()
  env <- fixture$dataset$env_data[, 1:3]
  pairs <- utils::combn(names(env), 2L, simplify = FALSE)
  for (algorithm in c("glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    package <- switch(algorithm, gam = "mgcv", ann = "nnet", mars = "earth", svm = "kernlab",
                      glm = "stats", sre = "stats", algorithm)
    if (!requireNamespace(package, quietly = TRUE)) next
    args <- switch(algorithm, gbm = list(n_trees = 30L), ann = list(size = 3L),
                    maxnet = list(classes = "lq"), mars = list(degree = 1L, nprune = 3L), list())
    cb_alg <- if (algorithm == "maxnet") "none" else "equal_weight"
    models <- lapply(seq_along(pairs), function(j) {
      fastesm:::.fesm_fit_biv_nonrf(algorithm, env[, pairs[[j]]], fixture$dataset$y,
        class_balance = cb_alg, algo_args = args, seed = 77L + j)
    })
    bundle <- fastesm:::.fesm_compile_biv_bundle(models, c(0.5, 0.3, 0.2), names(env), algorithm)
    scalar <- fastesm:::.fesm_predict_biv_bundle(bundle, env, agg = "committee", pair_thresholds = 0.25)
    vector <- fastesm:::.fesm_predict_biv_bundle(bundle, env, agg = "committee", pair_thresholds = rep(0.25, 3L))
    expect_identical(scalar, vector, info = algorithm)
    expect_error(fastesm:::.fesm_predict_biv_bundle(bundle, env, agg = "committee",
      pair_thresholds = c(0.2, 0.3)), "pair_thresholds.*1.*3")
    expect_error(fastesm:::.fesm_predict_biv_bundle(bundle, env, agg = "committee",
      pair_thresholds = numeric(0)), "pair_thresholds.*1.*3")
  }
})

test_that("equal fallback is visible in fit and evaluation summaries", {
  fixture <- cycle1_weight_fixture()
  expect_warning(fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "glm",
    min_weight = 2), "falling back to equal weights")
  expect_true(fit$provenance$fallback_equal)
  expect_output(print(fit), "fallback_equal=TRUE")
  evaluation <- esm_evaluate(fit, sfbi_method = "kde")
  expect_true(evaluation$provenance$fallback_equal)
  expect_output(print(evaluation), "fallback_equal=TRUE")
})

test_that("mean-fold choice reaches multi-fit and tuning", {
  fixture <- cycle1_weight_fixture()
  multi <- esm_fit_multi(fixture$dataset, algorithms = "glm", folds = fixture$folds,
                         weight_aggregation = "mean_fold")
  expect_identical(multi$fits$glm$provenance$weight_aggregation, "mean_fold")
  tuned <- esm_tune(fixture$dataset, "glm", folds = fixture$folds,
                    grid = data.frame(poly = 1L), weight_aggregation = "mean_fold")
  expect_identical(tuned$best_fit$provenance$weight_aggregation, "mean_fold")
  expect_identical(tuned$provenance$weight_aggregation, "mean_fold")
})

test_that("ensemble projection warns about ignored pair aggregation arguments", {
  fixture <- cycle1_weight_fixture()
  fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "glm")
  ensemble <- esm_ensemble(list(glm = fit), method = "committee")
  scenarios <- list(current = fixture$dataset$env_data[1:12, ])
  expect_warning(esm_project(ensemble, scenarios, agg = "median", check_ranges = FALSE),
                 "esm_ensemble.*agg.*pair_thresholds")
  expect_warning(esm_project(ensemble, scenarios, pair_thresholds = 0.25, check_ranges = FALSE),
                 "esm_ensemble.*agg.*pair_thresholds")
})

test_that("a memorised noise pair receives zero OOF weight and is excluded", {
  skip_on_cran()
  fixture <- cycle1_weight_fixture()
  dataset <- fixture$dataset
  fit <- esm_fit(dataset, folds = fixture$folds, num_trees = 300L,
                 min_node_size = 1L, class_balance = "none", seed = 33L)
  noise <- fit$pair_weights[fit$pair_weights$pair == "noise1__noise2", ]
  model <- fastesm:::.fastesm_fit_rf(dataset$env_data[, c("noise1", "noise2")], dataset$y,
    backend = "ranger", class_balance = "none", num_trees = 300L,
    mtry = 1L, min_node_size = 1L, sample_fraction = NULL, n_threads = 1L, seed = 33L)
  prediction <- fastesm:::.fastesm_pred_rf(model, dataset$env_data[, c("noise1", "noise2")], n_threads = 1L)
  expect_gte(fastesm:::.fastesm_auc(dataset$y, prediction), 0.99)
  expect_lte(noise$auc_oof, 0.50)
  expect_identical(noise$weight, 0)
  expect_false(noise$retained)
})