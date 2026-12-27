test_that("Poisson quadrature removes known sampling effort and matches weighted likelihood", {
  set.seed(509L)
  support <- expand.grid(x = seq(-1, 1, length.out = 31L), y = seq(-1, 1, length.out = 30L))
  x <- as.matrix(support)
  q <- 1 + x[, 2L]^2
  effort <- 1.15 * x[, 1L]
  truth <- exp(1 + .3 * x[, 1L] - .4 * x[, 2L])
  events <- stats::rpois(nrow(x), q * truth * exp(effort))

  corrected <- fastesm:::fit_biv_ppm_cpp(x, events, q, effort, 1L, FALSE, 0)
  uncorrected <- fastesm:::fit_biv_ppm_cpp(x, events, q, numeric(nrow(x)), 1L, FALSE, 0)
  predict_intensity <- function(fit) {
    z <- scale(x, center = fit$center, scale = fit$scale)
    exp(as.numeric(cbind(1, z) %*% fit$beta[1:3]))
  }
  oracle <- stats::glm.fit(cbind(1, x), events, family = stats::poisson(), offset = log(q) + effort)
  expect_identical(corrected$status, "converged")
  expect_equal(predict_intensity(corrected), oracle$fitted.values / (q * exp(effort)), tolerance = 1e-8)
  corrected_error <- sqrt(mean(log(predict_intensity(corrected) / truth)^2))
  biased_error <- sqrt(mean(log(predict_intensity(uncorrected) / truth)^2))
  expect_lt(corrected_error, 0.06)
  expect_gt(biased_error, 0.6)
})

test_that("QDA covariance, distance and posterior agree with analytical reference", {
  presence <- cbind(c(-2, -1, 0, 1, 2), c(-2, -1, 0, 1, 2))
  background <- rbind(c(0, 1), c(3, 0), c(4, 1), c(4, -2), c(3, -1), c(6, 2))
  x <- rbind(presence, background)
  response <- rep(c(1, 0), c(nrow(presence), nrow(background)))
  weights <- fastesm:::.fesm_case_weights(response, "equal_weight")
  shrink <- 0.1
  floor <- 0.4
  regularise <- function(data) {
    empirical <- stats::cov(data)
    target <- diag(pmax(diag(empirical), floor))
    decomposition <- eigen((1 - shrink) * empirical + shrink * target, symmetric = TRUE)
    decomposition$vectors %*% diag(pmax(decomposition$values, floor)) %*% t(decomposition$vectors)
  }
  cov_p <- regularise(presence)
  cov_b <- regularise(background)
  fit <- fastesm:::fit_biv_qda_cpp(x, response, weights, FALSE, shrink, floor)
  posterior <- fastesm:::fit_biv_qda_cpp(x, response, weights, TRUE, shrink, floor)
  query <- rbind(colMeans(presence), c(.5, .5), c(1, 1), c(1, -1), c(200, 200))
  evaluate <- function(compiled, link) {
    as.numeric(fastesm:::predict_biv_surface_esm_cpp(
      list(query[, 1L, drop = FALSE], query[, 2L, drop = FALSE]),
      list(compiled), 0L, 1L, 1, numeric(),
      link_scale = link
    )$predictions)
  }
  link <- -.5 * stats::mahalanobis(query, colMeans(presence), cov_p)
  expect_equal(fit$presence$covariance, cov_p, tolerance = 1e-14)
  expect_equal(fit$presence$eigenvalues[2L], floor, tolerance = 1e-14)
  expect_equal(posterior$background$covariance, cov_b, tolerance = 1e-14)
  expect_equal(evaluate(fit, TRUE), link, tolerance = 1e-14)
  proximity <- evaluate(fit, FALSE)
  expect_equal(proximity[1:4], exp(link[1:4]), tolerance = 1e-14)
  expect_identical(proximity[1L], 1)
  expect_true(all(diff(proximity) < 0))
  expect_gt(proximity[5L], 0)
  log_density_b <- -.5 * (stats::mahalanobis(query, colMeans(background), cov_b) + log(det(cov_b)))
  log_density_p <- link - .5 * log(det(cov_p))
  expect_equal(evaluate(posterior, FALSE), stats::plogis(log_density_p - log_density_b),
               tolerance = 1e-13)
})

test_that("PPM and QDA preserve scales across public evaluation, projection and explanations", {
  fixture <- cycle1_weight_fixture(n_pa = 65L)
  dataset <- fixture$dataset
  variables <- c("signal1", "signal2")
  data <- dataset$env_data[, variables]
  effort <- 0.3 + .8 * data$signal1
  dataset$quad_weights <- 0.6 + data$signal2^2
  dataset$log_effort_offset <- effort
  ppm <- esm_fit(dataset, vars = variables, folds = fixture$folds, algorithm = "ppm",
                 algo_args = list(poly = 1L, inter = FALSE, lambda = .02), weighting = "equal")
  qda <- esm_fit(dataset, vars = variables, folds = fixture$folds, algorithm = "qda",
                 weighting = "equal")
  posterior <- esm_fit(dataset, vars = variables, folds = fixture$folds, algorithm = "qda",
                       algo_args = list(mode = "posterior"), weighting = "equal")
  expect_identical(ppm$prediction_scale, "intensity")
  expect_identical(qda$prediction_scale, "niche_distance")
  expect_identical(posterior$prediction_scale, "probability")
  expect_identical(posterior$bundle$prediction_scale, "probability")
  expect_error(esm_ensemble(list(ppm, posterior)), "prediction_scale")
  expect_error(esm_ensemble(list(qda, posterior)), "prediction_scale")
  expect_error(esm_fit(dataset, vars = variables, folds = fixture$folds, algorithm = "ppm",
                       algo_args = list(quad_weights = numeric(1L))), "quad_weights")

  query <- data[rep(seq_len(nrow(data)), length.out = 4300L), ]
  query$log_effort_offset <- rep(effort, length.out = nrow(query))
  mixed_input <- as.list(query)
  for (model in list(ppm, qda, posterior)) {
    one <- stats::predict(model, query, n_threads = 1L)
    two <- stats::predict(model, query, n_threads = 2L)
    expect_true(identical(one, two, num.eq = FALSE, single.NA = FALSE))
    for (scale in c("response", "link")) {
      shap <- esm_shapley(model, data, newdata = data[seq_len(12L), ], scale = scale)
      expect_lte(shap$metadata$max_efficiency_err, 1e-11)
      ale <- esm_ale(model, data, vars = "signal1", n_bins = 6L, scale = scale)
      expect_true(all(is.finite(ale$effects[[1L]]$ale)))
    }
  }
  pred <- stats::predict(ppm, mixed_input)
  observed <- stats::predict(ppm, query, include_offset = TRUE)
  expect_null(dim(observed))
  expect_identical(dim(pred), c(nrow(query), 1L))
  expect_equal(observed, as.numeric(pred) * exp(query$log_effort_offset), tolerance = 1e-14)
  expect_error(stats::predict(ppm, data, include_offset = TRUE), "log_effort_offset")
  expect_error(stats::predict(qda, query, include_offset = TRUE), "point-process")

  env_eval <- esm_evaluate(ppm, sfbi_method = "none")
  obs_eval <- esm_evaluate(ppm, sfbi_method = "none", include_offset = TRUE)
  raw_observed <- ppm
  raw_observed$oof_ens <- ppm$oof_ens * exp(effort)
  expect_equal(obs_eval$thresholds, esm_evaluate(raw_observed, sfbi_method = "none")$thresholds,
               tolerance = 1e-14)
  expect_true(all(is.na(env_eval$metrics[c("Brier", "CRPS_ens", "cal_slope")])))
  expect_true(is.na(esm_evaluate(qda, sfbi_method = "none")$metrics$Brier))
  expect_true(is.finite(esm_evaluate(posterior, sfbi_method = "none")$metrics$Brier))

  projection <- esm_project(ppm, list(current = query), regimes = list(),
                           include_offset = TRUE, chunk_cells = 600L)
  expect_equal(as.numeric(projection$suitability), as.numeric(observed), tolerance = 1e-14)
  expect_error(esm_project(ppm, list(current = query), eval = env_eval, include_offset = TRUE),
               "different `include_offset`")
  expect_error(esm_project(qda, list(current = query), regimes = list(), agg = "committee"),
               "requires probability-scale")
  expect_true(isTRUE(projection$provenance$include_offset))
})

test_that("PPM slices quadrature and effort for both PSOCK fitting granularities", {
  fixture <- cycle1_weight_fixture(n_pa = 52L)
  dataset <- fixture$dataset
  data <- dataset$env_data
  dataset$quad_weights <- 0.5 + data$signal1^2
  dataset$log_effort_offset <- sin(data$signal2)
  estimate <- function(workers, granularity) {
    esm_fit(dataset, vars = c("signal1", "signal2", "noise1"), folds = fixture$folds,
            algorithm = "ppm", algo_args = list(poly = 2L), weighting = "equal",
            n_workers = workers, parallel_granularity = granularity)
  }
  serial <- estimate(1L, "pair")
  for (granularity in c("pair", "pair_fold")) {
    parallel <- estimate(2L, granularity)
    expect_identical(parallel$oof_ens, serial$oof_ens)
    expect_identical(parallel$insample_ens, serial$insample_ens)
  }
})

test_that("optional elastic net returns a finite compiled intensity surface", {
  skip_if_not_installed("glmnet")
  fixture <- cycle1_weight_fixture(n_pa = 52L)
  fit <- esm_fit(fixture$dataset, vars = c("signal1", "signal2"), folds = fixture$folds,
                 algorithm = "ppm", weighting = "equal",
                 algo_args = list(poly = 1L, inter = FALSE, alpha = .5, lambda = .04))
  expect_true(all(is.finite(fit$oof_ens) & fit$oof_ens > 0))
})

test_that("fractional bivariate weights preserve positive QDA response tails", {
  set.seed(551L)
  predictors <- data.frame(a = stats::rnorm(180L), b = stats::rnorm(180L), c = stats::rnorm(180L))
  response <- stats::rbinom(180L, 1L, stats::plogis(0.35 * predictors$a + 0.25 * predictors$b))
  dataset <- structure(list(
    y = response, env_data = predictors, coords = data.frame(x = seq_len(180L), y = 0),
    pa_table = matrix(TRUE, 180L, 1L, dimnames = list(NULL, "PA1")),
    provenance = list(is_lonlat = FALSE)
  ), class = "esm_dataset")
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L)
  fit <- esm_fit(dataset, folds = folds, algorithm = "qda")
  expect_true(all(fit$bundle$weights > 0 & fit$bundle$weights < 0.5))
  far <- data.frame(a = 200, b = 200, c = 200)
  expect_identical(stats::predict(fit, far), .Machine$double.xmin * .Machine$double.eps)
})
