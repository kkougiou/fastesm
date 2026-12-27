skip_on_cran()

cycle2_null_fixture <- function() {
  set.seed(120303L)
  raster <- terra::rast(nrows = 12L, ncols = 12L, xmin = 0, xmax = 12,
                       ymin = 0, ymax = 12, crs = "EPSG:3857")
  xy <- terra::crds(raster)
  env <- c(terra::setValues(raster, xy[, 1L]), terra::setValues(raster, xy[, 2L]))
  names(env) <- c("v1", "v2")
  presences <- sample(which(xy[, 1L] > 4 & xy[, 2L] > 4), 18L)
  dataset <- esm_sample_pseudoabs(data.frame(x = xy[presences, 1L], y = xy[presences, 2L]),
    env, n_pa = 45L, n_replicates = 1L, seed = 120303L)
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L, seed = 5L)
  fit <- esm_fit(dataset, folds = folds, algorithm = "glm", weighting = "equal",
    algo_args = list(poly = 1L, inter = FALSE), seed = 120303L)
  list(dataset = dataset, folds = folds, env = env, fit = fit)
}

test_that("null tests inherit observed algorithm settings and return six metrics", {
  fixture <- cycle2_null_fixture()
  result <- esm_null_test(fixture$dataset, obs_fit = fixture$fit,
                          n_rep = 2L, seed = 41L)
  expect_identical(result$provenance$algorithm, "glm")
  expect_identical(result$provenance$partition_mode, "refit_folds")
  expect_true(all(c("AUC", "Somers_D", "AUC_PR", "MaxTSS", "CBI", "OR10") %in%
                    result$summary$metric))
  expect_identical(result$null_dist$Somers_D, 2 * result$null_dist$AUC - 1)
  omission <- result$summary[result$summary$metric == "OR10", ]
  expect_true(is.finite(omission$observed))
  expect_equal(omission$p_value,
    (sum(result$null_dist$OR10 <= omission$observed + 1e-12) + 1) / 3)
})

test_that("bias-matched raster pools are reusable and reject invalid weights", {
  fixture <- cycle2_null_fixture()
  bias <- ifelse(terra::values(fixture$env[[1L]], mat = FALSE) > 8, 50, 1)
  first <- esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    method = "bias_matched", bias_surface = bias, env_raster = fixture$env,
    n_rep = 2L, return_pool = TRUE, seed = 51L)
  expect_s3_class(first$pool, "esm_null_pool")
  reused <- esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    method = "bias_matched", bias_surface = bias, bg_pool = first$pool,
    n_rep = 2L, seed = 51L)
  expect_identical(first$null_dist, reused$null_dist)
  expect_identical(first$summary, reused$summary)
  for (invalid in list(-bias, bias * 0, replace(bias, 1L, Inf), rep(1, 3L))) {
    expect_error(esm_null_test(fixture$dataset, obs_fit = fixture$fit,
      method = "bias_matched", bias_surface = invalid, env_raster = fixture$env,
      n_rep = 1L), "bias_surface")
  }
  scarce <- rep(0, length(bias)); scarce[1:2] <- 1
  expect_error(esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    method = "bias_matched", bias_surface = scarce, env_raster = fixture$env,
    n_rep = 1L), "positive")
})
test_that("empirical null folds retain the exact observed held-out records", {
  fixture <- cycle2_null_fixture()
  settings <- fastesm:::.fesm_null_settings(fixture$fit, NULL, list(), TRUE)
  pool <- fastesm:::.fesm_null_pack(fixture$env)
  selected <- fastesm:::.fesm_null_select_pool(pool, fixture$fit$vars, fixture$dataset$n_pres)
  payload <- fastesm:::.fesm_null_empirical_payload(fixture$dataset, fixture$folds,
    settings, fixture$fit$vars, "random", NULL, pool, selected)
  set.seed(91L)
  sampled <- fastesm:::.fesm_null_empirical_dataset(payload, "random")
  original <- fastesm:::.fesm_fold_state_mat(fixture$folds, 1L)
  original_rows <- attr(original, "row_idx")
  new_state <- sampled$folds$state_list[[1L]]
  for (split in seq_len(ncol(original))) {
    expected <- fixture$dataset$env_data[original_rows[original[, split] == 0L], , drop = FALSE]
    actual <- sampled$dataset$env_data[attr(new_state, "row_idx")[new_state[, split] == 0L], , drop = FALSE]
    expect_identical(unname(as.matrix(actual)), unname(as.matrix(expected)))
    n_pres <- fixture$dataset$n_pres
    expect_false(any(new_state[seq_len(n_pres), split] == 1L))
  }
  result <- esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    partition_mode = "empirical_folds", n_rep = 2L, seed = 92L)
  expect_true(all(result$null_dist$accepted))
  expect_true(all(is.finite(result$null_dist$OR10)))
  expect_identical(result$provenance$partition_mode, "empirical_folds")
  expect_identical(result$observed, fastesm:::.fesm_null_fold_metrics(fixture$fit))
})

test_that("OR10 agrees with an independent binomial GLM fold oracle", {
  fixture <- cycle2_null_fixture()
  fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "glm",
    weighting = "equal", class_balance = "none", algo_args = list(poly = 1L, inter = FALSE), seed = 37L)
  state <- fastesm:::.fesm_fold_state_mat(fixture$folds, 1L)
  rows <- attr(state, "row_idx")
  data <- fixture$dataset$env_data
  data$response <- fixture$dataset$y
  rates <- vapply(seq_len(ncol(state)), function(split) {
    train <- rows[state[, split] == 1L]; test <- rows[state[, split] == 0L]
    model <- stats::glm(response ~ v1 + v2, data = data[train, ], family = stats::binomial())
    train_prediction <- stats::predict(model, data[train, ], type = "response")
    test_prediction <- stats::predict(model, data[test, ], type = "response")
    threshold <- stats::quantile(train_prediction[data$response[train] == 1L], 0.1, names = FALSE)
    mean(test_prediction[data$response[test] == 1L] < threshold)
  }, numeric(1))
  expect_equal(fastesm:::.fesm_null_or10(fit), mean(rates), tolerance = 0)
})

test_that("new null paths preserve master RNG and one-versus-two worker identity", {
  skip_on_cran()
  fixture <- cycle2_null_fixture()
  before <- .Random.seed
  for (mode in c("refit_folds", "empirical_folds")) {
    one <- esm_null_test(fixture$dataset, obs_fit = fixture$fit, n_rep = 2L,
      partition_mode = mode, seed = 61L)
    two <- esm_null_test(fixture$dataset, obs_fit = fixture$fit, n_rep = 2L,
      partition_mode = mode, seed = 61L, n_workers = 2L)
    expect_identical(one$null_dist, two$null_dist)
    expect_identical(one$summary, two$summary)
  }
  expect_identical(.Random.seed, before)
})
test_that("all nine algorithms and consensus methods run from observed fits", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  fixture <- cycle2_null_fixture()
  arguments <- list(rf = list(), glm = list(poly = 1L, inter = FALSE),
    gam = list(k = 3L), ann = list(size = 2L, maxit = 40L),
    gbm = list(n_trees = 12L, n_minobsinnode = 2L, bag_fraction = 1),
    maxnet = list(classes = "l"), mars = list(degree = 1L, nprune = 3L),
    svm = list(C = 1, sigma = 0.1), sre = list())
  fits <- list()
  for (algorithm in names(arguments)) {
    fits[[algorithm]] <- esm_fit(fixture$dataset, folds = fixture$folds,
      algorithm = algorithm, algo_args = arguments[[algorithm]], weighting = "equal",
      num_trees = 12L, cv_num_trees = 8L, seed = 120305L)
    for (mode in c("refit_folds", "empirical_folds")) {
      result <- esm_null_test(fixture$dataset, obs_fit = fits[[algorithm]],
        partition_mode = mode, n_rep = 1L, seed = 71L)
      expect_true(all(result$null_dist$accepted), info = paste(algorithm, mode))
      expect_true(all(is.finite(result$null_dist$OR10)), info = paste(algorithm, mode))
    }
  }
  for (method in c("mean", "weighted_mean", "median", "committee", "mean_thr", "mean_sup")) {
    ensemble <- esm_ensemble(fits[c("glm", "sre")], method = method, weighting = "equal")
    for (mode in c("refit_folds", "empirical_folds")) {
      result <- esm_null_test(fixture$dataset, obs_fit = ensemble,
        partition_mode = mode, n_rep = 1L, seed = 72L)
      expect_true(all(result$null_dist$accepted), info = paste(method, mode))
      expect_true(all(is.finite(result$null_dist$OR10)), info = paste(method, mode))
    }
  }
  multi <- esm_fit_multi(fixture$dataset, folds = fixture$folds,
    algorithms = c("glm", "sre"), weighting = "equal", seed = 73L)
  result <- esm_null_test(fixture$dataset, obs_fit = multi, n_rep = 1L, seed = 74L)
  expect_named(result$by_algorithm, c("glm", "sre"))
  expect_setequal(result$summary$algorithm, c("glm", "sre"))
})

test_that("bias-matched sampling concentrates on the high-weight region", {
  fixture <- cycle2_null_fixture()
  pool <- fastesm:::.fesm_null_pack(fixture$env)
  selected <- fastesm:::.fesm_null_select_pool(pool, c("v1", "v2"), 18L)
  weights <- ifelse(selected$data$v1 > 8, 50, 1)
  payload <- list(method = "bias_matched", base_coords = fixture$dataset$coords,
    base_env = fixture$dataset$env_data, pres_xy = NULL, pa_xy_all = NULL,
    bg_pool = selected$data, use_bg_pool = TRUE, grid_info = NULL,
    has_env_buffer = FALSE, min_retain = 0.9, max_attempts = 100L,
    vars = c("v1", "v2"), n_pres = 18L, n_pa_rep = 45L, n_pa_replicates = 1L,
    fold_spec = list(), fit_args = list(), bias_weights = weights,
    partition_mode = "refit_folds", draw_only = TRUE, base_seed = 75L, rng_kind = RNGkind())
  means <- vapply(1:30, function(index) {
    draw <- fastesm:::.fesm_null_worker(index, payload)
    expect_equal(sum(draw$y == 1L), 18L)
    mean(draw$env_data$v1[draw$y == 1L])
  }, numeric(1))
  expect_gt(mean(means), 8)
})

test_that("empirical nulls are bit-identical with four PSOCK workers", {
  skip_on_cran()
  fixture <- cycle2_null_fixture()
  one <- esm_null_test(fixture$dataset, obs_fit = fixture$fit, n_rep = 4L,
    partition_mode = "empirical_folds", seed = 81L)
  four <- esm_null_test(fixture$dataset, obs_fit = fixture$fit, n_rep = 4L,
    partition_mode = "empirical_folds", seed = 81L, n_workers = 4L)
  expect_identical(one$null_dist, four$null_dist)
  expect_identical(one$summary, four$summary)
})

test_that("empirical bias, raster alignment and observed identities are checked", {
  skip_on_cran()
  fixture <- cycle2_null_fixture()
  bias <- terra::setValues(fixture$env[[1L]],
    ifelse(terra::values(fixture$env[[1L]], mat = FALSE) > 8, 50, 1))
  first <- esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    method = "bias_matched", bias_surface = bias, env_raster = fixture$env,
    partition_mode = "empirical_folds", n_rep = 2L, return_pool = TRUE, seed = 83L)
  second <- esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    method = "bias_matched", bias_surface = terra::values(bias, mat = FALSE),
    bg_pool = first$pool, partition_mode = "empirical_folds", n_rep = 2L, seed = 83L)
  expect_true(all(first$null_dist$accepted))
  expect_identical(first$null_dist, second$null_dist)
  expect_error(esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    method = "bias_matched", bias_surface = terra::shift(bias, dx = 1),
    env_raster = fixture$env, n_rep = 1L), "align exactly")
  changed <- fixture$dataset
  changed$coords$x[1L] <- changed$coords$x[1L] + 1
  expect_error(esm_null_test(changed, obs_fit = fixture$fit, n_rep = 1L), "coordinates")
  expect_error(esm_null_test(fixture$dataset, obs_fit = fixture$fit,
    vars = rev(fixture$fit$vars), n_rep = 1L), "predictors and order")
})

test_that("structured empirical nulls retain sampled background memberships", {
  skip_on_cran()
  fixture <- cycle2_null_fixture()
  presence <- fixture$dataset$coords[fixture$dataset$y == 1L, c("x", "y")]
  dataset <- esm_sample_pseudoabs(presence, fixture$env, n_pa = 126L,
    n_replicates = 1L, seed = 84L)
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L, seed = 85L)
  fit <- esm_fit(dataset, folds = folds, algorithm = "glm", weighting = "equal",
    algo_args = list(poly = 1L, inter = FALSE), seed = 86L)
  for (method in c("shift_rotate", "torus")) {
    result <- esm_null_test(dataset, obs_fit = fit, method = method,
      env_raster = fixture$env, partition_mode = "empirical_folds",
      n_rep = 2L, max_attempts = 500L, seed = 87L)
    expect_true(any(result$null_dist$accepted), info = method)
    expect_true(all(is.finite(result$null_dist$OR10[result$null_dist$accepted])), info = method)
  }
})


test_that("empirical PA replicates preserve shared observation identities", {
  skip_on_cran()
  fixture <- cycle2_null_fixture()
  presence <- fixture$dataset$coords[fixture$dataset$y == 1L, c("x", "y")]
  dataset <- esm_sample_pseudoabs(presence, fixture$env, n_pa = 60L,
    n_replicates = 2L, seed = 88L)
  colnames(dataset$pa_table) <- NULL
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L, seed = 89L)
  fit <- esm_fit(dataset, folds = folds, algorithm = "glm", weighting = "equal",
    algo_args = list(poly = 1L, inter = FALSE), seed = 90L)
  expect_true(is.finite(fastesm:::.fesm_null_fold_metrics(fit)[["OR10"]]))
  settings <- fastesm:::.fesm_null_settings(fit, NULL, list(), TRUE)
  pool <- fastesm:::.fesm_null_pack(fixture$env)
  selected <- fastesm:::.fesm_null_select_pool(pool, fit$vars, dataset$n_pres)
  payload <- fastesm:::.fesm_null_empirical_payload(dataset, folds, settings,
    fit$vars, "random", NULL, pool, selected)
  set.seed(91L)
  sampled <- fastesm:::.fesm_null_empirical_dataset(payload, "random")
  expect_identical(sampled$dataset$y[seq_along(dataset$y)], dataset$y)
  expect_identical(unname(as.matrix(sampled$dataset$env_data[seq_along(dataset$y), ])),
    unname(as.matrix(dataset$env_data)))
  for (replicate in 1:2) {
    old <- fastesm:::.fesm_fold_state_mat(folds, replicate)
    new <- fastesm:::.fesm_fold_state_mat(sampled$folds, replicate)
    for (split in seq_len(ncol(old))) {
      expect_identical(attr(new, "row_idx")[new[, split] == 0L],
        attr(old, "row_idx")[old[, split] == 0L])
    }
  }
  other <- esm_fit(dataset, folds = folds, algorithm = "sre", weighting = "equal", seed = 90L)
  ensemble <- esm_ensemble(list(glm = fit, sre = other), method = "committee", weighting = "equal")
  result <- esm_null_test(dataset, obs_fit = ensemble, partition_mode = "empirical_folds",
    n_rep = 2L, seed = 92L)
  expect_true(all(result$null_dist$accepted))
  expect_true(all(is.finite(result$null_dist$OR10)))
})
