make_synth_esm_dataset_v060 <- function(n = 140L, with_factor = FALSE, seed = 42L) {
  set.seed(seed)
  coords <- data.frame(x = runif(n, 0, 100000), y = runif(n, 0, 100000))
  x1 <- scale(coords$x)[, 1L] + rnorm(n, sd = 0.5)
  x2 <- scale(coords$y)[, 1L] + rnorm(n, sd = 0.5)
  x3 <- rnorm(n)
  eta <- 1.4 * x1 - 1.1 * x2 + 0.3 * x1 * x2
  if (with_factor) {
    land <- factor(sample(c("alpine", "forest", "shrub"), n, replace = TRUE))
    eta <- eta + ifelse(land == "alpine", 1.0, -0.3)
    env <- data.frame(x1 = x1, x2 = x2, x3 = x3, land = land)
  } else {
    env <- data.frame(x1 = x1, x2 = x2, x3 = x3)
  }
  y <- rbinom(n, 1L, stats::plogis(eta))
  if (sum(y == 1L) < 15L) y[order(eta, decreasing = TRUE)[1:20]] <- 1L
  if (sum(y == 0L) < 15L) y[order(eta)[1:20]] <- 0L
  structure(
    list(
      y = as.integer(y),
      coords = coords,
      env_data = env,
      pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
      provenance = list(stage = "sample_pseudoabs", is_lonlat = FALSE)
    ),
    class = "esm_dataset"
  )
}

test_that("T02 all 7 algorithms fit, evaluate, project, and extract ODMAP cleanly", {
  skip_on_cran()
  ds <- make_synth_esm_dataset_v060(n = 140L, seed = 42L)
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 7L)

  scens <- list(
    cur = data.frame(x1 = rnorm(60), x2 = rnorm(60), x3 = rnorm(60)),
    fut = data.frame(x1 = rnorm(60, 0.8), x2 = rnorm(60, -0.6), x3 = rnorm(60))
  )

  algos <- c("rf", "glm", "gam", "ann", "sre")
  if (requireNamespace("gbm", quietly = TRUE)) algos <- c(algos, "gbm")
  if (requireNamespace("maxnet", quietly = TRUE)) algos <- c(algos, "maxnet")

  for (alg in algos) {
    a_args <- switch(alg,
      gbm    = list(n_trees = 40L, interaction_depth = 2L),
      ann    = list(size = 3L, maxit = 100L),
      gam    = list(k = 4L, bs = "cr"),
      maxnet = list(classes = "lqh"),
      list()
    )
    fit <- esm_fit(ds, folds = folds, algorithm = alg, algo_args = a_args,
                   num_trees = 40L, cv_num_trees = 30L, seed = 11L)
    expect_s3_class(fit, "esm_fit")
    expect_identical(fit$algorithm, alg)
    expect_identical(fit$provenance$n_native_factor_fallback, 0L)
    expect_gt(fit$provenance$n_cpp_exact, 0L)

    ev <- esm_evaluate(fit, sfbi_method = "kde")
    expect_s3_class(ev, "esm_eval")
    auc_floor <- if (alg == "sre") 0.55 else 0.70
    expect_true(is.finite(ev$metrics$AUC) && ev$metrics$AUC > auc_floor)

    pr <- esm_project(fit, scenarios = scens, eval = ev, return_sd = TRUE,
                      check_ranges = FALSE, n_threads = 2L)
    expect_s3_class(pr, "esm_projection")
    expect_equal(dim(pr$suitability), c(60L, 2L))
    expect_equal(dim(pr$suitability_sd), c(60L, 2L))
    expect_true(all(pr$suitability >= 0 & pr$suitability <= 1, na.rm = TRUE))

    od <- esm_extract_odmap(pr)
    expect_s3_class(od, "esm_odmap")
    expect_equal(nrow(od), 65L)
  }
})

test_that("T02 serial vs parallel (pair and pair_fold) are bit-identical under 3-state buffered CV", {
  skip_on_cran()
  ds <- make_synth_esm_dataset_v060(n = 120L, seed = 19L)
  folds_buf <- esm_make_folds(ds, method = "spatial_block", k = 3L, buffer_m = 12000, seed = 5L)
  expect_true(any(folds_buf$state_list[[1L]] == -1L))

  for (alg in c("rf", "glm")) {
    f_ser <- esm_fit(ds, folds = folds_buf, algorithm = alg, num_trees = 40L,
                     n_workers = 1L, seed = 33L)
    f_par <- esm_fit(ds, folds = folds_buf, algorithm = alg, num_trees = 40L,
                     n_workers = 2L, parallel_granularity = "pair", seed = 33L)
    f_pf  <- esm_fit(ds, folds = folds_buf, algorithm = alg, num_trees = 40L,
                     n_workers = 2L, parallel_granularity = "pair_fold", seed = 33L)
    expect_identical(f_ser$oof_ens, f_par$oof_ens)
    expect_identical(f_ser$oof_ens, f_pf$oof_ens)
    expect_identical(f_ser$insample_ens, f_par$insample_ens)
    expect_identical(f_ser$insample_ens, f_pf$insample_ens)
    expect_identical(f_ser$pair_weights$weight, f_pf$pair_weights$weight)
  }
})

test_that("T02 esm_fit_multi + all 6 esm_ensemble rules work across evaluate, project, and ODMAP", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  skip_if_not_installed("nnet")
  ds <- make_synth_esm_dataset_v060(n = 140L, seed = 55L)
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 3L)

  mf <- esm_fit_multi(ds, algorithms = c("rf", "glm", "gam", "ann", "sre"),
                      folds = folds, num_trees = 40L, cv_num_trees = 30L,
                      algo_args = list(ann = list(size = 3L, maxit = 100L)), seed = 9L)
  expect_s3_class(mf, "esm_multi_fit")
  expect_equal(nrow(mf$summary), 5L)
  expect_identical(mf$summary$algorithm, c("rf", "glm", "gam", "ann", "sre"))

  scens <- list(
    cur = data.frame(x1 = rnorm(50), x2 = rnorm(50), x3 = rnorm(50)),
    fut = data.frame(x1 = rnorm(50, 0.5), x2 = rnorm(50, -0.5), x3 = rnorm(50))
  )

  for (rule in c("weighted_mean", "mean", "median", "committee", "mean_thr", "mean_sup")) {
    ens <- esm_ensemble(mf, method = rule, weighting = "somers_d")
    expect_s3_class(ens, "esm_ensemble")
    expect_identical(ens$method, rule)
    ev <- esm_evaluate(ens, sfbi_method = "kde")
    expect_true(is.finite(ev$metrics$AUC) && ev$metrics$AUC > 0.65)
    pr <- esm_project(ens, scenarios = scens, eval = ev, return_sd = TRUE, check_ranges = FALSE)
    expect_s3_class(pr, "esm_projection")
    expect_true(all(pr$suitability >= 0 & pr$suitability <= 1, na.rm = TRUE))
    expect_true(all(pr$suitability_sd >= 0, na.rm = TRUE))
    od <- esm_extract_odmap(ens)
    expect_true(grepl(rule, od$Content[od$Element == "Ensemble / model averaging"], fixed = TRUE))
  }
})

test_that("T02 categorical predictors route cleanly to native_factor_fallback and sanitize unseen levels", {
  ds <- make_synth_esm_dataset_v060(n = 140L, with_factor = TRUE, seed = 88L)
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 2L)

  fit <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 12L)
  expect_gt(fit$provenance$n_cpp_exact, 0L)
  expect_gt(fit$provenance$n_native_factor_fallback, 0L)

  sc_df <- data.frame(
    x1 = rnorm(20), x2 = rnorm(20), x3 = rnorm(20),
    land = c("alpine", "forest", "unseen_biome", rep("shrub", 17L)),
    stringsAsFactors = FALSE
  )
  pr <- esm_project(fit, scenarios = list(cur = sc_df), check_ranges = FALSE)
  expect_true(is.na(pr$suitability[3L, 1L]))
  expect_true(is.infinite(pr$shape[3L, 1L]))
  expect_true(all(is.finite(pr$suitability[-3L, 1L])))
})


test_that("esm_extract_odmap is algorithm-aware and esm_ensemble preserves union cal_env", {
  set.seed(19)
  n <- 120L
  env <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n), x4 = rnorm(n))
  y <- stats::rbinom(n, 1L, stats::plogis(1.4 * env$x1 - 1.0 * env$x2 + 0.7 * env$x3))
  ds <- structure(
    list(y = y, coords = data.frame(x = stats::runif(n), y = stats::runif(n)), env_data = env,
         pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
         provenance = list(stage = "sample_pseudoabs")),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  fit_glm <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 1L)
  od_glm <- esm_extract_odmap(fit_glm)
  mod_rows <- od_glm$Element %in% c("Target output", "Algorithms", "Variable importance", "Response curves", "Coefficients / parameters")
  txt_glm <- paste(od_glm$Content[mod_rows], collapse = " ")
  expect_false(grepl("RF-ESM", txt_glm, fixed = TRUE))
  expect_false(grepl("bivrfexact", txt_glm, fixed = TRUE))
  expect_true(grepl("GLM-ESM", txt_glm, fixed = TRUE))

  # Simulate fits_in[[1L]] having fewer active_vars/cal_env columns than fits_in[[2L]]
  fit_sub <- esm_fit(ds, vars = c("x1", "x2", "x3", "x4"), folds = folds, algorithm = "sre", seed = 1L)
  fit_sub$active_vars <- c("x1", "x2")
  fit_sub$cal_env <- fit_sub$cal_env[, c("x1", "x2"), drop = FALSE]
  ens <- esm_ensemble(list(sre = fit_sub, glm = fit_glm), method = "mean")
  expect_true(all(c("x1", "x2", "x3", "x4") %in% colnames(ens$cal_env)))
  expect_true(all(c("x1", "x2", "x3", "x4") %in% ens$provenance$shape_vars))
  od_ens <- esm_extract_odmap(ens)
  txt_ens <- paste(od_ens$Content, collapse = " ")
  expect_false(grepl("RF-ESM", txt_ens, fixed = TRUE))
})
