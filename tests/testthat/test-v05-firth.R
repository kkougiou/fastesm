test_that("weighted Firth fits solve the Jeffreys score on separated data", {
  fit_native <- fastesm:::fit_biv_firth_cpp
  for (n_presence in c(3L, 4L, 20L)) {
    set.seed(2800L + n_presence)
    observed <- c(rep(1, n_presence), rep(0, 3L * n_presence))
    n <- length(observed)
    x <- cbind(ifelse(observed == 1, 1, -1) * stats::runif(n, .6, 2.5), stats::rnorm(n))
    for (balance in c("downsampled", "equal_weight", "none")) {
      weights <- fastesm:::.fesm_case_weights(observed, balance)
      for (poly in c(1L, 2L)) {
        fitted <- fit_native(x, observed, weights, poly, FALSE, 150L, 5, 1e-9)
        z <- sweep(sweep(x, 2L, fitted$center), 2L, fitted$scale, "/")
        design <- if (poly == 1L) cbind(1, z) else cbind(1, z, z^2)
        coefficients <- fitted$beta[seq_len(ncol(design))]
        score <- function(beta) {
          p <- stats::plogis(design %*% beta)[, 1L]
          v <- weights * p * (1 - p)
          information <- crossprod(design, design * v)
          leverage <- rowSums((design %*% solve(information)) * design) * v
          crossprod(design, weights * (observed - p) + leverage * (0.5 - p))[, 1L]
        }
        objective <- function(beta) {
          link <- as.numeric(design %*% beta)
          p <- stats::plogis(link)
          information <- crossprod(design, design * (weights * p * (1 - p)))
          determinant <- determinant(information, logarithm = TRUE)
          if (determinant$sign != 1L) return(Inf)
          signed <- ifelse(observed == 1, link, -link)
          sum(weights * (pmax(0, -signed) + log1p(exp(-abs(signed))))) - 0.5 * as.numeric(determinant$modulus)
        }
        oracle <- stats::optim(rep(0, ncol(design)), objective, function(beta) -score(beta),
                               method = "BFGS", control = list(reltol = 1e-14, maxit = 1000L))
        expect_identical(fitted$status, "converged")
        expect_lt(max(abs(score(coefficients))), 1e-8)
        expect_lt(max(abs(coefficients - oracle$par)), 1e-6)
      }
    }
  }
})

test_that("Firth rank fallback retains independent linear main effects", {
  x <- seq(-2, 2, length.out = 14L)
  y <- rep(c(0, 1), 7L)
  native <- fastesm:::fit_biv_firth_cpp
  linear <- native(cbind(x, x^2), y, rep(1, length(y)), 2L, TRUE, 100L, 5, 1e-8)
  expect_true(linear$fallback)
  expect_identical(linear$poly, 1L)
  expect_false(linear$inter)
  expect_identical(linear$status, "converged")
  rejected <- native(cbind(x, x), y, rep(1, length(y)), 2L, TRUE, 100L, 5, 1e-8)
  expect_identical(rejected$status, "rank_deficient")
})

test_that("Firth fitting supports projection, exact explanations, ALE and nulls", {
  fixture <- cycle1_weight_fixture(n_pa = 60L)
  data <- fixture$dataset$env_data
  fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "firth_glm",
                 algo_args = list(poly = 1L, inter = FALSE), seed = 7521L, weighting = "equal")
  expect_identical(fit$prediction_scale, "probability")
  expect_true(all(fit$firth_stop_status$retained))
  expect_true(all(fit$firth_stop_status$full_fit == "converged"))
  eval <- esm_evaluate(fit, sfbi_method = "none", eval_design = "pa")
  expect_true(is.finite(eval$metrics$Brier))
  query <- data[rep(seq_len(nrow(data)), length.out = 5200L), ]
  one <- esm_project(fit, scenarios = list(current = query), baseline = "current", n_threads = 1L)
  two <- esm_project(fit, scenarios = list(current = query), baseline = "current", n_threads = 2L)
  expect_true(identical(one$suitability, two$suitability, num.eq = FALSE, single.NA = FALSE))
  expect_true(all(one$suitability >= 0 & one$suitability <= 1))
  for (scale in c("response", "link")) {
    explanation <- esm_shapley(fit, data, newdata = data[seq_len(12L), ], scale = scale)
    expect_lte(explanation$metadata$max_efficiency_err, 1e-11)
    effect <- esm_ale(fit, data, vars = "signal1", n_bins = 6L, scale = scale)
    expect_true(all(is.finite(effect$effects[[1L]]$ale)))
  }
  empirical_null <- esm_null_test(fixture$dataset, folds = fixture$folds, obs_fit = fit,
                                 method = "random", n_rep = 2L, seed = 53L)
  expect_true(all(empirical_null$null_dist$accepted))

  algorithms <- c("rf", "firth_glm")
  if (requireNamespace("maxnet", quietly = TRUE)) algorithms <- c(algorithms, "maxnet")
  multi <- esm_fit_multi(fixture$dataset, folds = fixture$folds, algorithms = algorithms,
                         algo_args = list(firth_glm = list(poly = 1L, inter = FALSE), maxnet = list(classes = "lq")),
                         num_trees = 24L, weighting = "equal", sfbi_method = "none")
  expect_identical(unname(multi$prediction_scale), rep("probability", length(algorithms)))
  consensus <- esm_ensemble(multi, method = "weighted_mean", weighting = "equal")
  expect_identical(consensus$prediction_scale, "probability")
  expect_true(is.finite(esm_evaluate(consensus, sfbi_method = "none")$metrics$Brier))
})

test_that("Firth factor fallback handles unseen levels and retains valid pairs", {
  fixture <- cycle1_weight_fixture(n_pa = 55L)
  data <- fixture$dataset$env_data
  data$signal2 <- data$signal1
  data$noise1 <- factor(ifelse(data$noise1 > 0, "tall", "short"))
  fixture$dataset$env_data <- data
  fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "firth_glm",
                 algo_args = list(poly = 1L, inter = FALSE), weighting = "equal")
  invalid <- fit$pair_weights$var1 == "signal1" & fit$pair_weights$var2 == "signal2"
  expect_identical(fit$pair_weights$weight[invalid], 0)
  expect_false(fit$pair_weights$retained[invalid])
  expect_gt(fit$bundle$n_native_fb, 0L)
  query <- data[seq_len(10L), ]
  query$noise1 <- as.character(query$noise1)
  query$noise1[3L] <- "unseen"
  prediction <- esm_project(fit, scenarios = list(current = query), baseline = "current")
  expect_true(is.finite(fastesm:::.fesm_predict_biv_bundle(fit$bundle, query)[3L]))
  expect_true(is.na(prediction$suitability[3L, 1L]))
  for (scale in c("response", "link")) {
    shapley <- esm_shapley(fit, data, newdata = data[seq_len(10L), ], scale = scale)
    expect_lte(shapley$metadata$max_efficiency_err, 1e-11)
  }
})
