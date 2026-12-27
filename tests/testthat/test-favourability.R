##============================================================================##
## 1. Retained training rows, sampling and weighting ----
##============================================================================##

.prior_fit <- function(balance = "downsampled", algorithm = "rf", ...) {
  set.seed(808)
  y <- rep(c(1L, 0L, 0L, 0L), 30)
  x <- data.frame(a = rnorm(120) + y * 1.5, b = runif(120) + y * .2)
  ds <- structure(list(coords = data.frame(x = 1:120, y = 120:1), env_data = x, y = y,
                       pa_table = matrix(TRUE, 120, 1, dimnames = list(NULL, "PA1")),
                       n_pres = 30L, n_pa_per_rep = 90L, n_replicates = 1L,
                       provenance = list(stage = "synthetic")), class = "esm_dataset")
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3, seed = 808)
  esm_fit(ds, vars = names(x), folds = folds, num_trees = 40, seed = 808,
          class_balance = balance, algorithm = algorithm, ...)
}

test_that("a realised balanced prior leaves probabilities bit-identical", {
  p <- matrix(c(0, .1, .7, .99, 1, NA_real_), 2, dimnames = list(c("a", "b"), NULL))
  for (fit in list(.prior_fit(), .prior_fit("equal_weight"),
                   .prior_fit("downsampled", "glm"))) {
    expect_identical(esm_favourability(p, fit), p)
    expect_warning(out <- esm_favourability(p, fit, prevalence = .25, details = TRUE),
                   "ignoring")
    expect_identical(out$favourability, p)
    expect_identical(out$effective_prior, .5)
    expect_equal(out$evidence$n1, 30)
    expect_equal(out$evidence$n0, 90)
    expect_equal(out$evidence$mass1, out$evidence$mass0)
    expect_error(esm_favourability(p, fit, effective_prior = .25, evidence = "raw"),
                 "conflict")
  }
})

test_that("ranger draws the rounded minority count for each class with replacement", {
  for (fraction in c(1, .8, .2625, .15)) {
    fit <- .prior_fit(sample_fraction = if (fraction == 1) NULL else fraction)
    y <- fit$y
    target <- max(1L, round(30 * fraction))
    reference <- ranger::ranger(
      x = fit$cal_data, y = factor(y, levels = 0:1), probability = TRUE,
      sample.fraction = rep(target / length(y), 2L), replace = TRUE,
      num.trees = 10L, seed = 808L, num.threads = 1L, keep.inbag = TRUE
    )
    draws <- vapply(reference$inbag.counts, function(bag) {
      c(sum(bag[y == 0L]), sum(bag[y == 1L]))
    }, numeric(2))
    expect_true(all(draws == target))
    expect_warning(out <- esm_favourability(.4, fit, prevalence = .25, details = TRUE),
                   "ignoring")
    expect_equal(c(out$evidence$mass0, out$evidence$mass1), draws[, 1])
    expect_identical(out$effective_prior, .5)
    expect_identical(out$favourability, .4)
    expect_identical(esm_favourability(fit$insample_ens, fit), fit$insample_ens)
  }
})

test_that("balanced inputs and tiny minorities use stratified positive counts", {
  for (n1 in c(2L, 60L, 118L)) {
    y <- as.integer(seq_len(120L) <= n1)
    model <- fastesm:::.fastesm_fit_rf(
      data.frame(x = seq_along(y), z = rev(seq_along(y))), y,
      sample_fraction = .05, num_trees = 10L, seed = 809L
    )
    expect_identical(attr(model, ".fesm_sampling")$method, "stratified")
    expected <- max(1, round(.05 * min(n1, 120 - n1)))
    expect_equal(attr(model, ".fesm_sampling")$mass, rep(expected, 2L))
  }
})

test_that("the unweighted result agrees with independent odds on the logit scale", {
  fit <- .prior_fit("none")
  p <- c(low = 0, middle = .25, high = 1, missing = NA_real_, near = .9999)
  expected <- plogis(qlogis(p) - qlogis(.25))
  expect_equal(esm_favourability(p, fit), expected, tolerance = 1e-14)
  expect_identical(esm_favourability(p, fit, details = TRUE)$effective_prior, .25)
  for (bad in list(Inf, NaN, -.1, 1.01, "0.2", TRUE)) {
    expect_error(esm_favourability(bad, fit), "probabil")
  }
  for (bad in list(0, 1, -1, NA_real_, Inf, c(.3, .4))) {
    expect_error(esm_favourability(p, fit, effective_prior = bad, evidence = "test"), "prior")
    expect_error(esm_favourability(p, fit, prevalence = bad), "prevalence")
  }
})

##============================================================================##
## 2. Response scales and uncertain priors ----
##============================================================================##

test_that("unsupported responses cannot be relabelled with a manual prior", {
  fit <- .prior_fit()
  for (algorithm in c("ppm", "qda", "sre")) {
    bad <- fit
    bad$algorithm <- bad$provenance$algorithm <- algorithm
    expect_error(esm_favourability(.4, bad, effective_prior = .4, evidence = "manual"),
                 "probability")
  }
  mx <- fit
  mx$algorithm <- mx$provenance$algorithm <- "maxnet"
  mx$provenance$algo_args <- list(pred_type = "cloglog")
  expect_error(esm_favourability(.4, mx), "evidence")
  expect_error(esm_favourability(.4, mx, effective_prior = .3), "evidence")
  expect_equal(esm_favourability(.4, mx, effective_prior = .3,
                                 evidence = "calibrated validation sample 30/100"),
               plogis(qlogis(.4) - qlogis(.3)))
  mx$provenance$algo_args$pred_type <- "link"
  expect_error(esm_favourability(.4, mx, effective_prior = .3, evidence = "manual"),
               "probability")
})

test_that("mixed, legacy and fallback fits cannot infer a prior from a mean or a flag", {
  fit <- .prior_fit("equal_weight")
  unweighted <- .prior_fit("none")
  ens <- structure(list(fits = list(fit, unweighted), method = "mean"), class = "esm_ensemble")
  expect_error(esm_favourability(.4, ens), "evidence")
  expect_error(esm_favourability(.4, ens, effective_prior = .5, evidence = " "), "evidence")
  expect_identical(esm_favourability(.4, ens, effective_prior = .5,
                                     evidence = "independent balanced calibration"), .4)
  ens$fits[[2]] <- fit
  expect_identical(esm_favourability(.4, ens), .4)
  ens$method <- "committee"
  expect_error(esm_favourability(.4, ens), "probability")
  legacy <- fit
  inconsistent <- fit
  inconsistent$provenance$training_prior$n0 <- 91
  expect_error(esm_favourability(.4, inconsistent), "evidence")
  inconsistent <- fit
  inconsistent$provenance$training_prior$method <- "empirical"
  expect_error(esm_favourability(.4, inconsistent), "evidence")
  legacy$provenance$training_prior <- NULL
  expect_error(esm_favourability(.4, legacy, prevalence = .5), "evidence")
  expect_warning(fallback <- .prior_fit("equal_weight", min_weight = 2), "falling back")
  expect_true(fallback$provenance$fallback_equal)
  expect_identical(esm_favourability(.4, fallback), .4)
  fallback$provenance$training_prior$mass1 <- 2
  expect_error(esm_favourability(.4, fallback), "evidence")
  fit$provenance$training_prior <- fit$provenance$training_prior[0, ]
  expect_error(esm_favourability(.4, fit), "evidence")
})

test_that("a stratified randomForest fit and actual MaxNet output have distinct evidence", {
  skip_if_not_installed("randomForest")
  skip_if_not_installed("maxnet")
  rf <- .prior_fit(backend = "randomForest")
  expect_equal(rf$provenance$training_prior$mass0, 30)
  expect_identical(esm_favourability(.2, rf), .2)
  mx <- .prior_fit(algorithm = "maxnet", algo_args = list(pred_type = "cloglog"))
  expect_error(esm_favourability(.2, mx), "evidence")
  expect_identical(esm_favourability(.2, mx, effective_prior = .5,
                                     evidence = "balanced validation calibration"), .2)
})
