test_that("pooled null scores match evaluation and skip probability calibration", {
  fit <- structure(list(
    algorithm = "glm",
    y = c(1L, 0L, 1L, 0L, 0L, 1L, 0L, 1L, NA_integer_, 0L, 1L),
    oof_ens = c(0.5, 0.4, 0.7, 0.7, 0.6, 0.95, 0.15, 0.25, 1, NA_real_, Inf),
    provenance = list(n_replicates = 1L)
  ), class = "esm_fit")
  reference <- esm_evaluate(fit, sfbi_method = "none", eval_design = "pa")$metrics
  scorer <- fastesm:::.fesm_null_pooled_metrics
  testthat::local_mocked_bindings(glm = function(...) stop("Calibration must not run"),
                                  .package = "stats")
  scores <- scorer(fit)
  expect_identical(scores, as.list(reference[names(scores)]))
  fit$oof_ens[which(fit$y == 0L)] <- NA_real_
  expect_error(scorer(fit), "lack finite presences or pseudo-absences", fixed = TRUE)
})

test_that("the PSOCK predictor bank preserves ordered fits and exact out-of-fold predictions", {
  skip_on_cran()
  fixture <- cycle1_weight_fixture(n_pa = 60L)
  algorithms <- c("rf", "glm", "maxnet")
  if (!requireNamespace("maxnet", quietly = TRUE)) algorithms <- setdiff(algorithms, "maxnet")
  for (algorithm in algorithms) {
    settings <- list(dataset = fixture$dataset, folds = fixture$folds,
                     algorithm = algorithm, seed = 7501L, class_balance = "none",
                     weighting = "equal", num_trees = 24L)
    if (algorithm == "maxnet") settings$algo_args <- list(classes = "lq")
    serial <- do.call(esm_fit, settings)
    for (granularity in c("pair", "pair_fold")) {
      parallel <- do.call(esm_fit, c(settings, list(n_workers = 4L, parallel_granularity = granularity)))
      expect_identical(cycle1_fit_values(parallel), cycle1_fit_values(serial),
                       info = paste(algorithm, granularity))
    }
  }
})

test_that("tiled Schur contributions match explicit leave-one-variable-out calculations", {
  set.seed(302L)
  delta <- matrix(stats::rnorm(8197L * 3L), ncol = 3L)
  weights <- stats::runif(nrow(delta))
  weights <- weights / sum(weights)
  covariance <- matrix(c(2, 0.4, -0.3, 0.4, 3, 0.9, -0.3, 0.9, 4), nrow = 3L)
  metric_config <- fastesm:::.fesm_metric_cholesky
  schur <- fastesm:::.fesm_lovo_displacement
  direct_lovo <- function(metric, displacement) {
    vapply(seq_len(ncol(delta)), function(j) {
      reduced <- metric$S_reg[-j, -j, drop = FALSE]
      inv <- tryCatch(solve(reduced), error = function(error) {
        diag(reduced) <- diag(reduced) + 1e-6
        solve(reduced)
      })
      d <- delta[, -j, drop = FALSE]
      max(0, sum(weights * displacement^2) - sum(weights * rowSums((d %*% inv) * d)))
    }, numeric(1L))
  }
  configurations <- lapply(c("mahalanobis", "euclidean", "cnfa"), function(name) {
    metric_config(covariance, sqrt(diag(covariance)), name, ridge = 0.1,
                  cnfa_sf = c(0.6, 0.7, 0.9), cnfa_sdg = c(1.1, 0.9, 1.4))
  })
  eigen_cov <- eigen(covariance, symmetric = TRUE)
  whitening <- diag(1 / sqrt(eigen_cov$values)) %*% t(eigen_cov$vectors)
  transformed <- metric_config(whitening %*% covariance %*% t(whitening), rep(1, 3),
                               "mahalanobis", ridge = 0.1)
  precision <- crossprod(whitening, transformed$A %*% whitening)
  configurations[[4L]] <- list(A = precision, S_reg = solve(precision))
  singular <- matrix(c(1, 1, 0, 1, 1, 0, 0, 0, 1), nrow = 3L)
  configurations[[5L]] <- list(A = solve(singular + diag(1e-6, 3L)), S_reg = singular)
  for (metric in configurations) {
    displacement <- sqrt(rowSums((delta %*% metric$A) * delta))
    expect_lte(max(abs(schur(delta, weights, displacement, metric) - direct_lovo(metric, displacement))), 1e-12)
  }
})

test_that("mixed projection is exact across tile and scenario boundaries", {
  fixture <- cycle1_weight_fixture(n_pa = 55L)
  env <- fixture$dataset$env_data
  env$noise1 <- factor(ifelse(env$noise1 < 0, "short", "tall"))
  fixture$dataset$env_data <- env
  fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "glm",
                 weighting = "equal", algo_args = list(poly = 1L, inter = FALSE))
  bundle <- fit$bundle
  expect_gt(bundle$n_cpp_exact, 0L)
  expect_gt(bundle$n_native_fb, 0L)
  bundle$weights <- seq_len(bundle$n_models) / bundle$n_models
  bundle$cpp_payload$weights <- bundle$weights[bundle$cpp_payload$slot_idx]
  bundle$native_payload$weights <- bundle$weights[bundle$native_payload$slot_idx]
  env$noise1 <- as.character(env$noise1)
  env$noise1[3L] <- "unseen"
  env$signal1[5L] <- NA_real_
  rows <- rep(seq_len(nrow(env)), length.out = 9001L)
  matrices <- lapply(env, function(x) cbind(current = x[rows], future = rev(x[rows])))
  predict_bundle <- fastesm:::.fesm_predict_biv_bundle
  for (method in c("mean", "weighted_mean", "unweighted_mean", "committee", "median")) {
    whole <- predict_bundle(bundle, matrices, agg = method, return_sd = TRUE)
    chunks <- split(seq_along(rows), ceiling(seq_along(rows) / 3000L))
    projected <- lapply(chunks, function(ix) {
      predictors <- lapply(matrices, function(x) x[ix, , drop = FALSE])
      predict_bundle(bundle, predictors, agg = method, return_sd = TRUE)
    })
    for (field in c("predictions", "sd")) {
      expect_equal(whole[[field]], do.call(rbind, lapply(projected, `[[`, field)), tolerance = 1e-14)
    }
    expect_true(is.finite(whole$predictions[3L, "current"]))
    expect_true(is.na(whole$predictions[5L, "current"]))
  }
})
