skip_on_cran()

make_engine_data_v070 <- function(n = 100L) {
  set.seed(70)
  env <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  y <- rbinom(n, 1, plogis(env$x1 - env$x2 + 0.3 * env$x1 * env$x2))
  structure(list(env_data = env, y = as.integer(y),
    coords = data.frame(x = seq_len(n), y = seq_len(n) %% 11),
    pa_table = matrix(TRUE, n, 1, dimnames = list(NULL, "PA1")),
    provenance = list(stage = "sample_pseudoabs", is_lonlat = FALSE)), class = "esm_dataset")
}

native_new_engine_v070 <- function(model, newdata) {
  if (model$algorithm == "mars") {
    as.numeric(stats::predict(model$raw_model, newdata = newdata, type = "response"))
  } else {
    as.numeric(kernlab::predict(model$raw_model, newdata = as.matrix(newdata),
                               type = "probabilities")[, "1"])
  }
}

check_upstream_engines_v070 <- function(comparison_threads = 2L) {
  skip_if_not_installed("earth")
  skip_if_not_installed("kernlab")
  ds <- make_engine_data_v070()
  set.seed(71)
  query <- as.data.frame(matrix(rnorm(15000, sd = 2.5), 5000, 3))
  names(query) <- names(ds$env_data)
  vm <- lapply(query, function(x) matrix(x, ncol = 1))
  pairs <- list(c("x1", "x2"), c("x1", "x3"))
  for (algorithm in c("mars", "svm")) {
    seed_before <- .Random.seed
    models <- lapply(pairs, function(pair) fastesm:::.fesm_fit_biv_nonrf(
      algorithm, ds$env_data[, pair], ds$y, class_balance = "equal_weight", seed = 72))
    expect_identical(.Random.seed, seed_before)
    bundle <- fastesm:::.fesm_compile_biv_bundle(models, c(0.7, 0.3), names(query), algorithm)
    native <- vapply(seq_along(pairs), function(k) native_new_engine_v070(
      models[[k]], query[1:180, pairs[[k]], drop = FALSE]), numeric(180))
    for (agg in c("mean", "weighted_mean", "unweighted_mean", "median", "committee")) {
      one <- fastesm:::.fesm_predict_biv_bundle(bundle, vm, agg = agg,
        pair_thresholds = c(0.4, 0.6), return_sd = TRUE, n_threads = 1)
      eight <- fastesm:::.fesm_predict_biv_bundle(bundle, vm, agg = agg,
        pair_thresholds = c(0.4, 0.6), return_sd = TRUE, n_threads = comparison_threads)
      expect_identical(one, eight)
      oracle <- switch(agg, mean = native %*% c(0.7, 0.3),
        weighted_mean = native %*% c(0.7, 0.3), unweighted_mean = rowMeans(native),
        median = native[, 1], committee = (native[, 1] >= 0.4) * 0.7 + (native[, 2] >= 0.6) * 0.3)
      expect_lt(max(abs(one$predictions[1:180] - as.numeric(oracle))), 1e-10)
      expect_true(all(is.finite(one$sd)))
    }
    expect_identical(.Random.seed, seed_before)
    bad <- vm
    bad$x2[3, 1] <- NA_real_
    bad$x3[4, 1] <- Inf
    result <- fastesm:::.fesm_predict_biv_bundle(bundle, bad)
    expect_true(all(is.na(result[c(3, 4), 1])))
    fn <- getFromNamespace(paste0("predict_biv_", algorithm, "_esm_cpp"), "fastesm")
    cp <- bundle$cpp_payload
    result <- fn(vm[cp$vars], cp$data$compiled_list, cp$v1_idx0, cp$v2_idx0,
      cp$weights, numeric(), return_pair_mat = TRUE)
    expect_equal(result$pair_mat[1:180, ], native, tolerance = 1e-10)
    expect_error(fn(vm, list(), 0L, 1L, 1, numeric()), "model count")
    expect_error(fn(vm, list(models[[1]]$compiled), 0L, 3L, 1, numeric()), "out of bounds")
    expect_error(fn(list(matrix(1, 2), matrix(1, 3)), list(models[[1]]$compiled),
      0L, 1L, 1, numeric()), "dimensions")
    expect_error(fn(vm, list(models[[1]]$compiled), 0L, 1L, 1, c(0.2, 0.3)), "thresholds")
    malformed <- models[[1]]$compiled
    malformed[[if (algorithm == "mars") "direction" else "scale"]] <- numeric()
    expect_error(fn(vm, list(malformed), 0L, 1L, 1, numeric()), "dimensions")
  }
}

test_that("MARS and SVM preserve upstream probabilities, aggregation and RNG state", {
  check_upstream_engines_v070(2L)
})

test_that("Upstream engine parity and 1T/8T identity hold on maintainer runs", {
  skip_on_cran()
  check_upstream_engines_v070(8L)
})

test_that("MARS retains linear bases and binomial tail conventions", {
  skip_if_not_installed("earth")
  ds <- make_engine_data_v070()
  x <- ds$env_data[, 1:2]
  m <- earth::earth(x, ds$y, degree = 1, linpreds = TRUE,
                    glm = list(family = stats::binomial()))
  compiled <- fastesm:::.fesm_compile_biv_mars(m)
  q <- data.frame(x1 = c(-100, 0, 100), x2 = c(1, 0, -1))
  ans <- fastesm:::predict_biv_mars_esm_cpp(lapply(q, function(x) matrix(x, ncol = 1)),
    list(compiled), 0L, 1L, 1, numeric())$predictions
  expect_equal(as.numeric(ans), as.numeric(predict(m, q, type = "response")), tolerance = 1e-12)
  for (eta in c(-100, -30, 0, 30, 100)) {
    basis <- list(coefficients = eta, direction = c(0, 0), cut = c(0, 0))
    ans <- fastesm:::predict_biv_mars_esm_cpp(list(matrix(0), matrix(0)),
      list(basis), 0L, 1L, 1, numeric())$predictions[1]
    expect_identical(ans, stats::binomial()$linkinv(eta))
  }
})

test_that("SVM handles disabled scaling and a constant predictor", {
  skip_if_not_installed("kernlab")
  ds <- make_engine_data_v070()
  for (constant in c(FALSE, TRUE)) {
    x <- ds$env_data[, 1:2]
    if (constant) x$x2 <- 5
    for (scaled in c(FALSE, TRUE)) {
      model <- suppressWarnings(fastesm:::.fesm_fit_biv_nonrf("svm", x, ds$y,
        algo_args = list(scaled = scaled), seed = 72))
      expect_equal(fastesm:::.fesm_pred_biv_nonrf(model, x[1:30, ]),
        native_new_engine_v070(model, x[1:30, ]), tolerance = 1e-10)
      if (constant || !scaled) expect_identical(model$compiled$scale, c(1, 1))
    }
  }
  x <- ds$env_data[, 1:2] * 10 + 1e6
  model <- fastesm:::.fesm_fit_biv_nonrf("svm", x, ds$y,
    algo_args = list(scaled = FALSE, sigma = 0.001), seed = 73)
  # C10: Evaluate the fitted coefficients with direct squared distances at large offsets.
  compiled <- model$compiled
  support <- matrix(compiled$sv, ncol = 2L)
  expected <- vapply(seq_len(30L), function(i) {
    query <- (as.numeric(as.matrix(x[i, , drop = FALSE])) - compiled$center) / compiled$scale
    distances <- rowSums(sweep(support, 2L, query, "-")^2)
    decision <- sum(compiled$coef * exp(-compiled$sigma * distances)) - compiled$offset
    stats::plogis(-(compiled$A * decision + compiled$B))
  }, numeric(1L))
  expect_equal(fastesm:::.fesm_pred_biv_nonrf(model, x[1:30, ]), expected, tolerance = 1e-10)
})

test_that("MARS and SVM factor pairs preserve native provenance", {
  skip_if_not_installed("earth")
  skip_if_not_installed("kernlab")
  ds <- make_engine_data_v070()
  x <- data.frame(x1 = ds$env_data$x1, habitat = factor(rep(c("a", "b", "c", "d"), 25)))
  for (algorithm in c("mars", "svm")) {
    model <- fastesm:::.fesm_fit_biv_nonrf(algorithm, x, ds$y, seed = 74)
    expect_identical(model$engine_used, "native_factor_fallback")
    expect_null(model$compiled)
    native <- if (algorithm == "mars") as.numeric(predict(model$raw_model, x, type = "response")) else
      as.numeric(kernlab::predict(model$raw_model, x, type = "probabilities")[, "1"])
    expect_equal(fastesm:::.fesm_pred_biv_nonrf(model, x), native, tolerance = 1e-12)
    x_bad <- x
    x_bad$x1[2] <- NA_real_
    expect_true(is.na(fastesm:::.fesm_pred_biv_nonrf(model, x_bad)[2]))
  }
})

test_that("promoted engines integrate with shared folds, consensus and ODMAP", {
  skip_if_not_installed("earth")
  skip_if_not_installed("kernlab")
  ds <- make_engine_data_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3, seed = 75)
  multi <- esm_fit_multi(ds, algorithms = c("mars", "svm"), folds = folds,
                         weighting = "equal", seed = 76)
  expect_identical(multi$algorithms, c("mars", "svm"))
  for (model in multi$fits) {
    expect_gt(model$provenance$n_cpp_exact, 0L)
    odmap <- esm_extract_odmap(model)
    expect_true(any(grepl(model$provenance$backend, unlist(odmap), fixed = TRUE)))
    expect_identical(model$folds, folds)
  }
  ensemble <- esm_ensemble(multi, method = "mean", weighting = "equal")
  predicted <- fastesm:::.fesm_predict_any_chunk(ensemble, ds$env_data, n_threads = 1)
  expect_length(predicted, nrow(ds$env_data))
  expect_true(all(is.finite(predicted)))
  expect_error(esm_fit(ds, folds = folds, algorithm = "mars", algo_args = list(degree = 3)), "degree")
  expect_error(esm_fit(ds, folds = folds, algorithm = "svm", algo_args = list(sigma = 0)), "sigma")
  expect_error(esm_fit(ds, folds = folds, algorithm = "svm", algo_args = list(kernel = "linear")), "Unsupported")
})


test_that("deterministic MARS and SVM native calls do not initialise R RNG", {
  local({
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) original_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if (had_seed) assign(".Random.seed", original_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    })
    mars <- list(coefficients = 0, direction = c(0, 0), cut = c(0, 0))
    svm <- list(sv = c(0, 0), coef = 1, center = c(0, 0), scale = c(1, 1),
                sigma = 0.5, offset = 0, A = 1, B = 0)
    vm <- list(matrix(0, 5000), matrix(0, 5000))
    if (had_seed) rm(".Random.seed", envir = .GlobalEnv)
    invisible(fastesm:::predict_biv_mars_esm_cpp(vm, list(mars), 0L, 1L, 1, numeric(), n_threads = 2))
    invisible(fastesm:::predict_biv_svm_esm_cpp(vm, list(svm), 0L, 1L, 1, numeric(), n_threads = 2))
    absent <- !exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    expect_true(absent)
  })
})
