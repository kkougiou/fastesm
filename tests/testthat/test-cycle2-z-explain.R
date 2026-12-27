skip_on_cran()

test_that("conditional explanations expose aligned support and preserve efficiency", {
  fixture <- cycle2_explain_fixture("glm")
  result <- esm_shapley(fixture$fit, fixture$background, fixture$query,
    type = "conditional", return_interactions = TRUE)
  expect_equal(dim(result$ess), dim(result$shapley))
  expect_true(all(is.finite(result$shapley)))
  expect_lte(max(abs(result$baseline + rowSums(result$shapley) - result$pred)), 1e-12)
})

test_that("ALE exposes the contracted effect collection", {
  fixture <- cycle2_explain_fixture("glm")
  result <- esm_ale(fixture$fit, fixture$background, n_bins = 4L)
  expect_s3_class(result, "esm_ale")
  expect_named(result$effects, names(fixture$background))

})

test_that("all nine conditional pair games match independent weighted definitions", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    for (categorical in c(FALSE, TRUE)) {
      fixture <- cycle2_explain_fixture(algorithm, factor_pair = categorical)
      background <- fixture$background
      query <- fixture$query[c(1L, 3L), ]
      query$v1[2L] <- mean(background$v1) + 10 * sd(background$v1)
      weights <- seq_len(nrow(background))
      for (method in c("kde", "knn")) {
        result <- esm_shapley(fixture$fit, background, query, background_weights = weights,
          type = "conditional", cond_method = method, k_min = 5L, k_nn = 5L, bw_mult = 0.8,
          return_interactions = TRUE)
        oracle <- cycle2_conditional_pair_oracle(fixture$fit, background, query, weights, method, 5L, 0.8)
        expect_lte(max(abs(result$shapley - oracle$shapley)), 1e-12, label = paste(algorithm, categorical, method))
        expect_lte(max(abs(result$ess - oracle$ess)), 1e-12)
        expect_true(all(is.finite(result$shapley)))
        expect_lte(max(abs(result$baseline + rowSums(result$shapley) - result$pred)), 1e-12)
      }
    }
  }
})

test_that("conditional support respects absent categories and Cartesian independence", {
  fixture <- cycle2_explain_fixture("glm", factor_pair = TRUE)
  background <- fixture$background[fixture$background$v3 != "c", ]
  query <- fixture$query[1L, ]
  query$v3 <- factor("c", levels = levels(fixture$background$v3))
  result <- esm_shapley(fixture$fit, background, query, type = "conditional")
  expect_identical(unname(result$ess[1L, "v3"]), 0)
  expect_true(all(is.finite(result$shapley)))
  fixture <- cycle2_explain_fixture("glm")
  background <- expand.grid(v1 = c(-1, 0, 1), v2 = c(-2, 0, 2), v3 = c(-0.5, 0.5))
  first <- esm_shapley(fixture$fit, background, fixture$query)
  conditional <- esm_shapley(fixture$fit, background, fixture$query, type = "conditional")
  expect_lte(max(abs(first$shapley - conditional$shapley)), 1e-12)
  balanced <- expand.grid(v1 = c(-1, 1), v2 = c(-2, 2), v3 = c(-0.5, 0.5))
  first <- esm_shapley(fixture$fit, balanced, fixture$query)
  neighbours <- esm_shapley(fixture$fit, balanced, fixture$query,
    type = "conditional", cond_method = "knn", k_nn = 4L)
  expect_lte(max(abs(first$shapley - neighbours$shapley)), 1e-12)
  expect_error(esm_shapley(fixture$fit, background, fixture$query, type = "conditional", bw_mult = 0), "bw_mult")
  expect_error(esm_shapley(fixture$fit, background, fixture$query, k_nn = 0L), "Neighbour")
})

test_that("conditional bootstrap matches expanded common multinomial draws", {
  fixture <- cycle2_explain_fixture("glm", factor_pair = TRUE)
  forest <- cycle2_explain_fixture("rf", factor_pair = TRUE)
  ensemble <- esm_ensemble(list(glm = fixture$fit, rf = forest$fit), method = "mean", weighting = "equal")
  weights <- seq_len(nrow(fixture$background))
  counts <- fastesm:::fesm_background_counts_cpp(weights, 4L, 17L)
  for (object in list(fixture$fit, ensemble)) for (method in c("kde", "knn")) {
    result <- esm_shapley(object, fixture$background, fixture$query, background_weights = weights,
      type = "conditional", cond_method = method, k_min = 5L, k_nn = 5L,
      background_boot = 4L, seed = 17L)
    draws <- vapply(seq_len(ncol(counts)), function(index) {
      expanded <- fixture$background[rep(seq_len(nrow(counts)), counts[, index]), , drop = FALSE]
      as.numeric(esm_shapley(object, expanded, fixture$query, type = "conditional",
        cond_method = method, k_min = 5L, k_nn = 5L)$shapley)
    }, numeric(length(result$shapley)))
    expect_lte(max(abs(as.numeric(result$shapley_se) - apply(draws, 1L, stats::sd))), 1e-12)
    expect_lte(max(abs(as.numeric(result$shapley_ci_lo) - apply(draws, 1L, stats::quantile, 0.025))), 1e-12)
    point <- esm_shapley(object, fixture$background, fixture$query, background_weights = weights,
      type = "conditional", cond_method = method, k_min = 5L, k_nn = 5L)
    expect_equal(result$shapley, point$shapley, tolerance = 1e-14)
  }
})

test_that("all nine ALE estimators match weighted R finite-difference oracles", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_explain_fixture(algorithm)
    weights <- seq_len(nrow(fixture$background))
    one <- esm_ale(fixture$fit, fixture$background, n_bins = 4L, background_weights = weights)
    two <- esm_ale(fixture$fit, fixture$background, order = 2L, n_bins = 4L, background_weights = weights)
    predict_all <- function(query) as.numeric(fastesm:::.fesm_predict_any_chunk(fixture$fit, query))
    for (variable in names(one$effects)) {
      # Oracle accepts arbitrary observed partners for first-order finite differences.
      selected <- fixture$background[, c(variable, setdiff(names(fixture$background), variable)), drop = FALSE]
      edge_list <- lapply(names(selected), function(name) one$effects[[name]]$x)
      expected <- cycle2_esm_ale_oracle(predict_all, selected, weights, edge_list, 1L, 1L)
      expect_lte(max(abs(one$effects[[variable]]$ale - expected)), 1e-12, label = paste(algorithm, variable))
    }
    for (effect in two$effects) {
      selected <- effect$variables
      predict_pair <- function(query) {
        full <- fixture$background[rep(1L, nrow(query)), , drop = FALSE]
        full[, selected] <- query
        predict_all(full)
      }
      expected <- cycle2_esm_ale_oracle(predict_pair, fixture$background[, selected], weights, effect$x, 2L)
      expect_lte(max(abs(effect$ale - expected)), 1e-12, label = paste(algorithm, paste(selected, collapse = ":")))
      expect_identical(effect$imputed, effect$bin_weight == 0)
    }
  }
})

test_that("numeric ALE retains categorical partners and linear consensus weights", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_explain_fixture(algorithm, factor_pair = TRUE)
    result <- esm_ale(fixture$fit, fixture$background, vars = "v1", n_bins = 4L)
    expected <- cycle2_esm_ale_oracle(function(query) as.numeric(fastesm:::.fesm_predict_any_chunk(fixture$fit, query)),
      fixture$background, rep(1, nrow(fixture$background)), list(result$effects$v1$x, 0:1), 1L, 1L)
    expect_lte(max(abs(result$effects$v1$ale - expected)), 1e-12, label = algorithm)
    expect_error(esm_ale(fixture$fit, fixture$background), "numeric")
  }
  glm <- cycle2_explain_fixture("glm")
  forest <- cycle2_explain_fixture("rf")
  fit <- esm_ensemble(list(glm = glm$fit, rf = forest$fit), method = "weighted_mean", weighting = "equal")
  fit$weights <- c(0.23, 0.77)
  for (order in 1:2) {
    first <- esm_ale(glm$fit, glm$background, order = order, n_bins = 4L)
    second <- esm_ale(forest$fit, glm$background, order = order, n_bins = 4L)
    combined <- esm_ale(fit, glm$background, order = order, n_bins = 4L)
    for (name in names(combined$effects)) expect_lte(max(abs(combined$effects[[name]]$ale -
      0.23 * first$effects[[name]]$ale - 0.77 * second$effects[[name]]$ale)), 1e-12)
  }
})
test_that("conditional output streams ESS and handles empty or missing query blocks", {
  skip_if_not_installed("terra")
  fixture <- cycle2_explain_fixture("glm")
  raster <- terra::rast(nrows = 3L, ncols = 2L, nlyrs = 3L,
    xmin = 0, xmax = 2, ymin = 0, ymax = 3)
  names(raster) <- names(fixture$background)
  query <- fixture$background[1:6, ]
  query[1:2, ] <- NA_real_
  terra::values(raster) <- as.matrix(query)
  first <- esm_shapley(fixture$fit, fixture$background, query, type = "conditional", background_boot = 4L)
  disk <- esm_shapley(fixture$fit, fixture$background, raster, type = "conditional", background_boot = 4L, chunk_rows = 1L)
  for (field in c("shapley", "ess", "shapley_se", "shapley_ci_lo", "shapley_ci_hi")) {
    expect_equal(unname(terra::values(disk[[field]])), unname(first[[field]]), tolerance = 0)
  }
  empty <- esm_shapley(fixture$fit, fixture$background, query[FALSE, ], type = "conditional")
  expect_identical(dim(empty$ess), c(0L, 3L))
  expect_identical(dim(empty$shapley), c(0L, 3L))
})

test_that("ALE handles constants, missing backgrounds and extreme weight rescaling", {
  fixture <- cycle2_explain_fixture("glm")
  background <- fixture$background
  weights <- rep(c(0, 1, 2), length.out = nrow(background))
  strip_meta <- function(x) { attr(x, "esmverse_meta") <- NULL; x }
  one <- esm_ale(fixture$fit, background, order = 2L, n_bins = 4L, background_weights = weights)
  huge <- esm_ale(fixture$fit, background, order = 2L, n_bins = 4L, background_weights = weights * 1e200)
  expect_equal(strip_meta(one), strip_meta(huge), tolerance = 1e-12)
  missing <- rbind(background, transform(background[1L, ], v1 = NA_real_))
  expect_identical(strip_meta(one), strip_meta(esm_ale(fixture$fit, missing, order = 2L, n_bins = 4L,
    background_weights = c(weights, 1))))
  constant <- transform(background, v1 = 2)
  expect_identical(esm_ale(fixture$fit, constant, vars = "v1")$effects$v1$ale, 0)
  two <- esm_ale(fixture$fit, constant, vars = c("v1", "v2"), order = 2L)
  expect_true(all(two$effects[[1L]]$ale == 0))
  expect_error(esm_ale(fixture$fit, background, n_bins = 0L), "n_bins")
  expect_error(esm_ale(fixture$fit, background, background_weights = -weights), "non-negative")
})

test_that("all new compiled entry points reject foreign pointer types", {
  foreign_symbol <- getDLLRegisteredRoutines(getLoadedDLLs()[["fastesm"]])$.Call[[1L]]$address
  expect_error(fastesm:::fesm_enable_conditional_cpp(foreign_symbol, 1), "valid prepared")
  expect_error(fastesm:::fesm_query_conditional_cpp(foreign_symbol,
    matrix(0, 1L, 2L), FALSE, 1L, 1L, FALSE, 1L), "valid prepared")
  expect_error(fastesm:::fesm_query_conditional_axis_cpp(foreign_symbol, 0, 1L, 1L, FALSE), "axis|pointer")
})

test_that("conditional and ALE results are identical with eight threads", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  strip_meta <- function(x) { attr(x, "esmverse_meta") <- NULL; x }
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_explain_fixture(algorithm)
    for (method in c("kde", "knn")) {
      one <- esm_shapley(fixture$fit, fixture$background, fixture$query,
        type = "conditional", cond_method = method, background_boot = 4L, n_threads = 1L)
      eight <- esm_shapley(fixture$fit, fixture$background, fixture$query,
        type = "conditional", cond_method = method, background_boot = 4L, n_threads = 8L)
      expect_identical(strip_meta(one), strip_meta(eight), info = paste(algorithm, method))
    }
    for (order in 1:2) expect_identical(
      strip_meta(esm_ale(fixture$fit, fixture$background, order = order, n_bins = 4L, n_threads = 1L)),
      strip_meta(esm_ale(fixture$fit, fixture$background, order = order, n_bins = 4L, n_threads = 8L)))
  }
})
test_that("supported link-scale ALE matches native or analytic model predictions", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("glm", "gam", "ann", "gbm", "maxnet", "mars", "svm")) {
    fixture <- cycle2_explain_fixture(algorithm)
    fit <- fixture$fit
    evaluate <- function(query) {
      values <- vapply(seq_len(fit$bundle$n_models), function(index) {
        variables <- c(fit$bundle$var1[index], fit$bundle$var2[index])
        if (algorithm == "glm") {
          beta <- fit$bundle$cpp_payload$data$beta_mat[index, ]
          return(beta[1L] + beta[2L] * query[[variables[1L]]] + beta[3L] * query[[variables[2L]]])
        }
        model <- list(algorithm = algorithm, raw_model = fit$raw_models$models[[index]],
          n_trees = 12L, clamp = TRUE)
        fastesm:::.fesm_explain_native_predict(model, query[, variables, drop = FALSE], "link")
      }, numeric(nrow(query)))
      as.numeric(values %*% (fit$bundle$weights / sum(fit$bundle$weights)))
    }
    one <- esm_ale(fit, fixture$background, scale = "link", n_bins = 4L)
    for (variable in names(one$effects)) {
      data <- fixture$background[, c(variable, setdiff(fit$vars, variable)), drop = FALSE]
      edges <- lapply(names(data), function(name) one$effects[[name]]$x)
      expected <- cycle2_esm_ale_oracle(evaluate, data, rep(1, nrow(data)), edges)
      expect_lte(max(abs(one$effects[[variable]]$ale - expected)), 1e-12, label = paste(algorithm, variable))
    }
    if (algorithm %in% c("glm", "gam", "maxnet")) {
      two <- esm_ale(fit, fixture$background, order = 2L, scale = "link", n_bins = 4L)
      expect_lte(max(abs(unlist(lapply(two$effects, function(effect) effect$ale)))), 1e-12)
    }
  }
})
test_that("conditional named backgrounds retain their independently computed results", {
  fixture <- cycle2_explain_fixture("glm")
  backgrounds <- list(study = fixture$background, restricted = fixture$background[5:21, ])
  result <- esm_shapley(fixture$fit, backgrounds, fixture$query,
    type = "conditional", cond_method = "knn", background_boot = 4L)
  expect_s3_class(result, "esm_shapley_comparison")
  strip_meta <- function(x) { attr(x, "esmverse_meta") <- NULL; x }
  for (name in names(backgrounds)) {
    expected <- esm_shapley(fixture$fit, backgrounds[[name]], fixture$query,
      type = "conditional", cond_method = "knn", background_boot = 4L)
    expect_identical(strip_meta(result$by_background[[name]]), strip_meta(expected))
  }
})
test_that("ALE reversed axes use canonical empty-bin source indices", {
  first <- list(engine_used = "cpp_exact", vars = c("v1", "v2"),
    compiled = list(beta = c(0.1, 0.3, -0.2, 0.8), poly = 1L, inter = TRUE))
  second <- list(engine_used = "cpp_exact", vars = c("v2", "v1"),
    compiled = list(beta = c(-0.2, -0.1, 0.4, -0.6), poly = 1L, inter = TRUE))
  bundle <- fastesm:::.fesm_compile_biv_bundle(list(first, second), c(1, 3), c("v1", "v2"), "glm")
  fit <- structure(list(algorithm = "glm", bundle = bundle, vars = c("v1", "v2"),
    factor_levels = list()), class = "esm_fit")
  background <- data.frame(v1 = rep(0:3, 5L), v2 = rep(3:0, 5L))
  result <- esm_ale(fit, background, order = 2L, n_bins = 3L)
  effect <- result$effects[[1L]]
  expected <- cycle2_esm_ale_oracle(function(query) as.numeric(fastesm:::.fesm_predict_any_chunk(fit, query)),
    background, rep(1, nrow(background)), effect$x, 2L)
  expect_lte(max(abs(effect$ale - expected)), 1e-12)
  expect_true(any(effect$imputed))
  source <- effect$imputation_source[effect$imputed]
  expect_true(all(!effect$imputed[source]))
})