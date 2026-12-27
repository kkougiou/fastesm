skip_on_cran()

cycle2_shapley_fixture <- function(algorithm = "glm", factor_pair = FALSE) {
  set.seed(120404L)
  data <- data.frame(v1 = rnorm(84L), v2 = rnorm(84L), v3 = rnorm(84L))
  if (factor_pair) data$v3 <- factor(rep(c("a", "b", "c"), length.out = nrow(data)))
  response <- rbinom(nrow(data), 1L, plogis(0.7 * data$v1 - 0.4 * data$v2))
  dataset <- structure(list(env_data = data,
    coords = data.frame(x = seq_len(nrow(data)), y = rep(0, nrow(data))),
    y = response, pa_table = matrix(TRUE, nrow(data), 1L, dimnames = list(NULL, "PA1")),
    n_pres = sum(response == 1L), n_pa_per_rep = sum(response == 0L), n_replicates = 1L,
    provenance = list(synthetic = TRUE)), class = "esm_dataset")
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L, seed = 120404L)
  arguments <- switch(algorithm, glm = list(poly = 1L, inter = FALSE),
    gam = list(k = 3L), ann = list(size = 2L, maxit = 40L),
    gbm = list(n_trees = 12L, n_minobsinnode = 2L, bag_fraction = 1),
    maxnet = list(classes = "l"), mars = list(degree = 1L, nprune = 3L),
    svm = list(C = 1, sigma = 0.1), list())
  fit <- esm_fit(dataset, folds = folds, algorithm = algorithm, algo_args = arguments,
    weighting = "equal", num_trees = 12L, cv_num_trees = 8L,
    keep_raw_models = TRUE, seed = 120404L)
  list(fit = fit, background = data[1:21, ], query = data[31:35, ])
}

cycle2_permutation_oracle <- function(fit, background, query, weights = NULL) {
  if (is.null(weights)) weights <- rep(1, nrow(background))
  weights <- weights / sum(weights)
  variables <- names(background)
  count <- length(variables)
  coalitions <- lapply(0:(2^count - 1L), function(mask) {
    which(as.logical(intToBits(mask)[seq_len(count)]))
  })
  output <- matrix(0, nrow(query), count, dimnames = list(NULL, variables))
  baseline <- sum(weights * as.numeric(fastesm:::.fesm_predict_any_chunk(fit, background)))
  for (row in seq_len(nrow(query))) {
    game <- vapply(coalitions, function(present) {
      modified <- background
      for (variable in present) modified[[variable]][] <- query[[variable]][row]
      sum(weights * as.numeric(fastesm:::.fesm_predict_any_chunk(fit, modified)))
    }, numeric(1))
    for (variable in seq_len(count)) {
      for (index in seq_along(coalitions)) {
        coalition <- coalitions[[index]]
        if (variable %in% coalition) next
        added <- index + 2^(variable - 1L)
        size <- length(coalition)
        multiplier <- factorial(size) * factorial(count - size - 1L) / factorial(count)
        output[row, variable] <- output[row, variable] + multiplier * (game[added] - game[index])
      }
    }
  }
  list(baseline = baseline, shapley = output,
    pred = as.numeric(fastesm:::.fesm_predict_any_chunk(fit, query)))
}

test_that("all nine interventional explanations match the exact coalition game", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) {
    skip_if_not_installed(package)
  }
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_shapley_fixture(algorithm)
    weights <- seq_len(nrow(fixture$background))
    result <- esm_shapley(fixture$fit, fixture$background, fixture$query,
      background_weights = weights, return_interactions = TRUE)
    oracle <- cycle2_permutation_oracle(fixture$fit, fixture$background, fixture$query, weights)
    expect_s3_class(result, "esm_shapley")
    expect_equal(result$baseline, oracle$baseline, tolerance = 1e-12, info = algorithm)
    expect_equal(unname(result$shapley), unname(oracle$shapley), tolerance = 1e-12, info = algorithm)
    expect_equal(as.numeric(result$pred), oracle$pred, tolerance = 1e-12, info = algorithm)
    expect_lt(max(abs(result$baseline + rowSums(result$shapley) - result$pred)), 1e-12)
  }
})

test_that("link and nonlinear consensus guards are explicit", {
  fixture <- cycle2_shapley_fixture("glm")
  for (algorithm in c("rf", "sre")) {
    other <- cycle2_shapley_fixture(algorithm)
    expect_error(esm_shapley(other$fit, other$background, other$query, scale = "link"), "link")
    ensemble <- esm_ensemble(list(glm = fixture$fit, other = other$fit), method = "mean", weighting = "equal")
    expect_error(esm_shapley(ensemble, other$background, other$query, scale = "link"), "link")
  }
  other <- cycle2_shapley_fixture("sre")
  for (method in c("median", "committee", "mean_thr", "mean_sup")) {
    ensemble <- esm_ensemble(list(glm = fixture$fit, sre = other$fit), method = method, weighting = "equal")
    expect_error(esm_shapley(ensemble, fixture$background, fixture$query), "linear")
  }
})

test_that("additive link models have zero pair interactions", {
  for (package in c("mgcv", "maxnet")) skip_if_not_installed(package)
  for (algorithm in c("glm", "gam", "maxnet")) {
    fixture <- cycle2_shapley_fixture(algorithm)
    result <- esm_shapley(fixture$fit, fixture$background, fixture$query,
      scale = "link", return_interactions = TRUE)
    expect_lte(max(abs(result$interactions)), 1e-14, label = algorithm)
    expect_lt(max(abs(result$baseline + rowSums(result$shapley) - result$pred)), 1e-12)
  }
})
test_that("hybrid factor pairs contribute their full coalition values", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_shapley_fixture(algorithm, factor_pair = TRUE)
    result <- esm_shapley(fixture$fit, fixture$background, fixture$query,
      return_interactions = TRUE)
    oracle <- cycle2_permutation_oracle(fixture$fit, fixture$background, fixture$query)
    expect_equal(unname(result$shapley), unname(oracle$shapley), tolerance = 1e-12, info = algorithm)
    expect_equal(as.numeric(result$pred), oracle$pred, tolerance = 1e-12, info = algorithm)
    if (!algorithm %in% c("rf", "sre")) {
      linked <- esm_shapley(fixture$fit, fixture$background, fixture$query, scale = "link")
      expect_true(all(is.finite(linked$shapley)), info = algorithm)
      expect_lt(max(abs(linked$baseline + rowSums(linked$shapley) - linked$pred)), 1e-12)
    }
  }
})

test_that("bootstrap draws are shared across linear consensus members", {
  fixture <- cycle2_shapley_fixture("glm")
  forest <- cycle2_shapley_fixture("rf")
  fit <- esm_ensemble(list(glm = fixture$fit, rf = forest$fit), method = "weighted_mean", weighting = "equal")
  weights <- seq_len(nrow(fixture$background))
  seed <- 91L
  replicates <- 50L
  set.seed(778L)
  random_state <- .Random.seed
  result <- esm_shapley(fit, fixture$background, fixture$query,
    background_weights = weights, background_boot = replicates, seed = seed)
  expect_identical(.Random.seed, random_state)
  point <- esm_shapley(fit, fixture$background, fixture$query, background_weights = weights)
  expect_identical(result$shapley, point$shapley)
  expect_identical(result$pred, point$pred)
  expect_identical(result$baseline, point$baseline)
  oracle <- cycle2_permutation_oracle(fit, fixture$background, fixture$query, weights)
  expect_lte(max(abs(result$shapley - oracle$shapley)), 1e-12)
  expect_lte(max(abs(result$pred - oracle$pred)), 1e-12)
  counts <- fastesm:::fesm_background_counts_cpp(weights, replicates, seed)
  sibling <- bivrfexact:::bivrf_bootstrap_counts_cpp(weights, replicates, seed)
  expect_identical(counts, sibling)
  draws <- array(0, c(nrow(fixture$query), ncol(fixture$query), replicates))
  global <- matrix(0, ncol(fixture$query), replicates)
  for (replicate in seq_len(replicates)) {
    draw <- esm_shapley(fit, fixture$background, fixture$query,
      background_weights = counts[, replicate])
    draws[, , replicate] <- draw$shapley
    global[, replicate] <- colMeans(abs(draw$shapley))
  }
  expect_equal(unname(result$shapley_se), apply(draws, c(1L, 2L), stats::sd), tolerance = 1e-12)
  expect_equal(unname(result$shapley_ci_lo), apply(draws, c(1L, 2L), stats::quantile,
    probs = 0.025, names = FALSE), tolerance = 1e-12)
  expect_equal(unname(result$shapley_ci_hi), apply(draws, c(1L, 2L), stats::quantile,
    probs = 0.975, names = FALSE), tolerance = 1e-12)
  ordered <- result$global_importance[match(names(fixture$query), result$global_importance$predictor), ]
  expect_equal(ordered$mean_abs_shap_se, apply(global, 1L, stats::sd), tolerance = 1e-12)
})

test_that("weighted exact explanations agree with public permshap", {
  skip_on_cran()
  skip_if_not_installed("kernelshap")
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_shapley_fixture(algorithm)
    weights <- seq_len(nrow(fixture$background))
    result <- esm_shapley(fixture$fit, fixture$background, fixture$query, background_weights = weights)
    oracle <- kernelshap::permshap(fixture$fit, X = fixture$query,
      bg_X = fixture$background, bg_w = weights,
      pred_fun = function(object, X, ...) as.numeric(fastesm:::.fesm_predict_any_chunk(object, X)),
      verbose = FALSE)
    expect_lte(max(abs(result$shapley - oracle$S)), 1e-10, label = algorithm)
    expect_lte(abs(result$baseline - unname(oracle$baseline)), 1e-10)
  }
})

test_that("raster blocks preserve NA cells, precision and comparison alignment", {
  fixture <- cycle2_shapley_fixture("glm")
  values <- fixture$query[c(1:5, 1:5, 1:2), ]
  values[1:4, ] <- NA_real_
  raster <- terra::rast(nrows = 3L, ncols = 4L, nlyrs = 3L,
    xmin = 0, xmax = 4, ymin = 0, ymax = 3)
  terra::values(raster) <- as.matrix(values)
  names(raster) <- names(values)
  filename <- tempfile(fileext = ".tif")
  on.exit(unlink(filename), add = TRUE)
  table <- esm_shapley(fixture$fit, fixture$background, values, background_boot = 4L,
    return_interactions = TRUE)
  streamed <- esm_shapley(fixture$fit, fixture$background, raster,
    background_boot = 4L, return_interactions = TRUE, chunk_rows = 1L, filename = filename)
  expect_true(file.exists(filename))
  expect_true(terra::compareGeom(raster[[1L]], streamed$pred))
  for (field in c("shapley", "shapley_se", "shapley_ci_lo", "shapley_ci_hi", "interactions")) {
    expect_equal(unname(terra::values(streamed[[field]])), unname(table[[field]]), tolerance = 0)
  }
  expect_equal(as.numeric(terra::values(streamed$pred)), table$pred, tolerance = 0)
  expect_equal(streamed$global_importance, table$global_importance, tolerance = 1e-12)
  backgrounds <- list(study = fixture$background, target = fixture$background[5:21, ])
  comparison <- esm_shapley(fixture$fit, backgrounds, values)
  raster_comparison <- esm_shapley(fixture$fit, backgrounds, raster, chunk_rows = 1L)
  expect_s3_class(comparison, "esm_shapley_comparison")
  expect_equal(raster_comparison$contrast, comparison$contrast, tolerance = 1e-12)
  expect_true(all(comparison$contrast$driver_flip_rate >= 0 & comparison$contrast$driver_flip_rate <= 1))
  empty <- esm_shapley(fixture$fit, fixture$background, fixture$query[FALSE, ])
  expect_equal(dim(empty$shapley), c(0L, 3L))
  expect_true(is.finite(empty$baseline))
})

test_that("invalid references and controls fail before evaluation", {
  fixture <- cycle2_shapley_fixture("glm")
  expect_error(esm_shapley(fixture$fit, fixture$background, background_boot = 1L), "background_boot")
  expect_error(esm_shapley(fixture$fit, fixture$background, ci_level = 1), "ci_level")
  expect_error(esm_shapley(fixture$fit, fixture$background, background_weights = rep(0, 21)), "positive")
  expect_error(esm_shapley(fixture$fit, fixture$background, background_weights = -rep(1, 21)), "non-negative")
  expect_error(esm_shapley(fixture$fit, fixture$background, n_threads = 0L), "n_threads")
  expect_error(esm_shapley(fixture$fit, list(fixture$background, fixture$background)), "names")
  expect_error(esm_shapley(fixture$fit, fixture$background, filename = tempfile()), "raster")
})

test_that("eight-thread point, bootstrap and background comparisons are identical", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  strip_meta <- function(x) {
    attr(x, "esmverse_meta") <- NULL
    if (is.list(x) && !is.null(x$by_background)) {
      x$by_background <- lapply(x$by_background, strip_meta)
    }
    x
  }
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_shapley_fixture(algorithm)
    first <- esm_shapley(fixture$fit, fixture$background, fixture$query,
      background_boot = 50L, return_interactions = TRUE, n_threads = 1L)
    eighth <- esm_shapley(fixture$fit, fixture$background, fixture$query,
      background_boot = 50L, return_interactions = TRUE, n_threads = 8L)
    expect_identical(strip_meta(first), strip_meta(eighth), info = algorithm)
    expect_identical(attr(first, "esmverse_meta")$n_threads, 1L)
    expect_identical(attr(eighth, "esmverse_meta")$n_threads, fastesm:::.fesm_resolve_threads(8L))
  }
  glm <- cycle2_shapley_fixture("glm")
  forest <- cycle2_shapley_fixture("rf")
  ensemble <- esm_ensemble(list(glm = glm$fit, rf = forest$fit), method = "mean", weighting = "equal")
  expect_identical(strip_meta(esm_shapley(ensemble, glm$background, glm$query, background_boot = 50L, n_threads = 1L)),
    strip_meta(esm_shapley(ensemble, glm$background, glm$query, background_boot = 50L, n_threads = 8L)))
  comparison <- list(study = fixture$background, target = fixture$background[5:21, ])
  expect_identical(strip_meta(esm_shapley(fixture$fit, comparison, fixture$query, background_boot = 50L, n_threads = 1L)),
    strip_meta(esm_shapley(fixture$fit, comparison, fixture$query, background_boot = 50L, n_threads = 8L)))
})
test_that("compiled marginal fast paths match weighted two-player definitions", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  set.seed(40412L)
  support <- data.frame(x = rnorm(30L), z = rnorm(30L))
  training <- support[rep(seq_len(nrow(support)), 3L), ]
  # Both outcomes at every support point prevent separation in subset GLMs.
  response <- c(rep(0L, 30L), rep(1L, 30L),
    rbinom(30L, 1L, plogis(support$x * support$z + 0.3 * support$x)))
  background <- training[1:19, ]
  query <- rbind(training[30:32, ], data.frame(x = c(-8, 8, 0), z = c(8, -8, 0)))
  weights <- seq_len(nrow(background)) / sum(seq_len(nrow(background)))
  configurations <- list(glm = list(poly = 2L, inter = TRUE), gam = list(k = 4L),
    ann = list(size = 3L, skip = TRUE, maxit = 40L),
    gbm = list(n_trees = 10L, bag_fraction = 1, n_minobsinnode = 2L),
    gbm_walk = list(n_trees = 10L, bag_fraction = 1, n_minobsinnode = 2L, max_grid_cells = 1),
    maxnet = list(classes = "lqhp", clamp = TRUE), mars = list(degree = 2L, nprune = 5L),
    svm = list(C = 1, sigma = 0.1), sre = list())
  for (label in names(configurations)) {
    algorithm <- sub("_walk", "", label, fixed = TRUE)
    cb_alg <- if (algorithm == "maxnet") "none" else "equal_weight"
    model <- fastesm:::.fesm_fit_biv_nonrf(algorithm, training, response,
      class_balance = cb_alg, algo_args = configurations[[label]], seed = 41L)
    expect_identical(model$engine_used, "cpp_exact")
    if (label == "gbm_walk") expect_equal(model$compiled$mode, 1L)
    for (linked in if (algorithm == "sre") FALSE else c(FALSE, TRUE)) {
      evaluate <- function(data) fastesm:::fesm_predict_pair_cpp(algorithm, model$compiled,
        as.matrix(data), linked, 1L)
      actual <- evaluate(query)
      if (!linked) expect_lte(max(abs(actual - fastesm:::.fesm_pred_biv_nonrf(model, query))), 1e-12,
        label = paste(label, "response parity"))
      if (linked && algorithm != "glm") {
        native_link <- fastesm:::.fesm_explain_native_predict(model, query, "link")
        expect_lte(max(abs(actual - native_link)), 1e-12, label = paste(label, "native link"))
      }
      baseline <- sum(weights * evaluate(background))
      expected <- t(vapply(seq_len(nrow(query)), function(row) {
        left <- right <- background
        left[[1L]] <- query[[1L]][row]
        right[[2L]] <- query[[2L]][row]
        e1 <- sum(weights * evaluate(left))
        e2 <- sum(weights * evaluate(right))
        c(0.5 * (e1 - baseline + actual[row] - e2),
          0.5 * (e2 - baseline + actual[row] - e1))
      }, numeric(2)))
      counts <- fastesm:::fesm_background_counts_cpp(weights, 4L, 7L)
      pointer <- fastesm:::fesm_prepare_shapley_cpp(algorithm, model$compiled,
        as.matrix(background), weights, counts, linked)
      result <- fastesm:::fesm_query_shapley_cpp(pointer, as.matrix(query), TRUE, 1L)
      expect_lte(max(abs(result$shapley - expected)), 1e-12, label = paste(label, linked))
      expect_lte(abs(result$baseline - baseline), 1e-12)
      expect_lte(max(abs(result$baseline + rowSums(result$shapley) - actual)), 1e-12)
      empty <- fastesm:::fesm_query_shapley_cpp(pointer, matrix(numeric(), 0L, 2L), TRUE, 1L)
      expect_identical(dim(empty$shapley), c(0L, 2L))
      expect_identical(dim(empty$bootstrap_shapley), c(0L, 2L, 4L))
    }
  }
})

test_that("compiled explanations reject foreign pointers and cyclic tree payloads", {
  foreign_symbol <- getDLLRegisteredRoutines(getLoadedDLLs()[["fastesm"]])$.Call[[1L]]$address
  expect_error(fastesm:::fesm_query_shapley_cpp(foreign_symbol,
    matrix(0, 1L, 2L), FALSE, 1L), "valid prepared")
  malformed <- list(mode = 1L, initF = 0, n_trees = 1L,
    tree_offsets = 0L, split_var = 0L, left_node = 0L, right_node = 0L, split_pred = 0)
  expect_error(fastesm:::fesm_predict_pair_cpp("gbm", malformed,
    matrix(0, 1L, 2L), FALSE, 1L), "cycle")
})
