skip_on_cran()

make_audit_dataset_v070 <- function() {
  set.seed(710)
  n <- 120L
  env <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  y <- as.integer(rep(c(0, 1), length.out = n))
  structure(list(
    y = y, coords = data.frame(x = runif(n, 0, 20000), y = runif(n, 0, 20000)),
    env_data = env,
    pa_table = matrix(TRUE, n, 2L, dimnames = list(NULL, c("PA1", "PA2"))),
    provenance = list(stage = "synthetic", is_lonlat = FALSE)
  ), class = "esm_dataset")
}

test_that("T00 exact Shape cache identity preserves changed calibration geometry", {
  a <- matrix(c(0, 1, 2, 3, 1, 3, 0, 2), ncol = 2)
  b <- a
  b[c(2, 3), 1] <- b[c(3, 2), 1]
  cache <- new.env(parent = emptyenv())
  first <- fastesm:::.fesm_shape_mahal_prep(a, cache)
  changed <- fastesm:::.fesm_shape_mahal_prep(b, cache)
  fresh <- fastesm:::.fesm_shape_mahal_prep(b)
  expect_false(identical(first, changed))
  expect_identical(changed, fresh)
  query <- matrix(c(1.2, 1.7), nrow = 1)
  for (metric in c("euclidean", "mahalanobis")) {
    esm_calc_shape(a, query, cache_env = cache, metric = metric)
    expect_equal(esm_calc_shape(b, query, cache_env = cache, metric = metric),
                 esm_calc_shape(b, query, metric = metric), tolerance = 0)
  }
})

test_that("T00 unchanged constant SRE predictions have zero permutation importance", {
  ds <- make_audit_dataset_v070()
  ds$env_data <- data.frame(
    land = factor(rep(c("forest", "shrub"), 60L)),
    cover = factor(rep(c("open", "closed", "closed", "open"), 30L))
  )
  ds$y <- rep(c(1L, 1L, 0L, 0L), 30L)
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L)
  fit <- esm_fit(ds, folds = folds, algorithm = "sre", weighting = "equal")
  result <- esm_varimp_perm(fit, n_perm = 2L, metric = "cor")
  expect_identical(result$summary$mean_imp, c(0, 0))
  expect_identical(result$summary$rel_imp_pct, c(0, 0))
})

test_that("T00 ensemble rejects observation, PA and CV misalignment", {
  ds <- make_audit_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L)
  fit <- esm_fit(ds, folds = folds, algorithm = "glm", weighting = "equal")
  expect_s3_class(esm_ensemble(list(a = fit, b = fit), weighting = "equal"), "esm_ensemble")
  changed <- fit
  changed$cal_data <- changed$cal_data[c(3:120, 1:2), , drop = FALSE]
  expect_error(esm_ensemble(list(a = fit, b = changed)), "calibration data")
  changed <- fit
  changed$cal_env[1, 1] <- changed$cal_env[1, 1] + 1
  expect_error(esm_ensemble(list(a = fit, b = changed)), "cal_env values")
  changed <- fit
  changed$pa_table[1, 1] <- FALSE
  expect_error(esm_ensemble(list(a = fit, b = changed)), "pa_table")
  changed <- fit
  changed$folds$state_list[[1]][1, 1] <- -1L
  expect_error(esm_ensemble(list(a = fit, b = changed)), "folds")
})

test_that("T00 bootstrap retains recipes and response/PA/CV strata", {
  ds <- make_audit_dataset_v070()
  ds$pa_table[seq(1, 120, by = 8), 2] <- FALSE
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L)
  fit <- esm_fit(ds, folds = folds, algorithm = "glm",
                 algo_args = list(poly = 2L, inter = TRUE), weighting = "equal")
  idx <- fastesm:::.fesm_bootstrap_indices(fit, 19L)
  expect_identical(fit$y[idx], fit$y)
  expect_identical(fit$pa_table[idx, , drop = FALSE], fit$pa_table)
  for (r in seq_len(folds$n_replicates)) {
    states <- fastesm:::.fesm_fold_state_mat(folds, r)
    rows <- attr(states, "row_idx")
    expect_identical(as.integer(states[match(idx[rows], rows), , drop = FALSE]), as.integer(states))
  }
  refitted <- fastesm:::.fesm_bootstrap_refit(fit, 19L)
  expect_identical(refitted$refit_args, fit$refit_args)
  expect_identical(refitted$folds, fit$folds)
  expect_identical(refitted$pa_table, fit$pa_table)
  suite <- esm_fit_multi(ds, folds = folds, algorithms = c("glm", "sre"),
                        algo_args = list(glm = list(poly = 2L), sre = list(quant = 0.1)), weighting = "equal")
  ensemble <- esm_ensemble(suite, method = "committee", weighting = "equal", threshold_method = "msss")
  boot <- fastesm:::.fesm_bootstrap_refit(ensemble, 20L)
  expect_identical(boot$method, ensemble$method)
  expect_identical(boot$provenance$threshold_method, "msss")
  expect_identical(lapply(boot$input_fits, `[[`, "refit_args"),
                   lapply(ensemble$input_fits, `[[`, "refit_args"))
  rf <- esm_fit(ds, folds = folds, algorithm = "rf", backend = "ranger",
                num_trees = 37L, cv_num_trees = 13L, mtry = 2L,
                min_node_size = 3L, sample_fraction = 0.73,
                class_balance = "none", weighting = "max_tss")
  rf_boot <- fastesm:::.fesm_bootstrap_refit(rf, 21L)
  expect_identical(rf_boot$refit_args, rf$refit_args)
  expect_identical(rf_boot$provenance$num_trees, 37L)
  expect_identical(rf_boot$provenance$weighting, "max_tss")
  legacy <- fit
  legacy$refit_args <- NULL
  expect_error(fastesm:::.fesm_bootstrap_refit(legacy, 19L), "refit the original")
})

test_that("T00 unavailable Moran statistics are retained for two and three folds", {
  ds <- make_audit_dataset_v070()
  for (k in 2:3) {
    folds <- esm_make_folds(ds, method = "spatial_block_opt", k = k, num_grids = 10L,
                           small_n_threshold = 0L, seed = 3L)
    expect_identical(folds$method_used, "spatial_block_opt")
    for (grid in folds$block_grid) {
      expect_true(all(is.na(grid$candidates$moran)))
      expect_false(grid$moran_used)
      expect_true(all(is.finite(grid$candidates$composite_rank)))
    }
  }
})

test_that("T00 GBM cancellation guard preserves the small adjacent leaf", {
  tree <- list(c(0L, -1L, -1L), c(0, 1e16, 1), c(1L, -1L, -1L), c(2L, -1L, -1L))
  safe <- fastesm:::compile_biv_gbm_cpp(list(tree), 0, 1L)
  flat <- fastesm:::compile_biv_gbm_cpp(list(tree), 0, 1L, max_grid_cells = 0)
  expect_equal(safe$mode, 1L)
  vm <- list(matrix(c(-1, 0, 1), ncol = 1), matrix(0, 3, 1))
  predict_one <- function(compiled, threads) {
    fastesm:::predict_biv_gbm_esm_cpp(vm, list(compiled), 0L, 1L, 1, 0.5,
                                    n_threads = threads)$predictions
  }
  expect_identical(predict_one(safe, 1L), predict_one(flat, 1L))
  expect_identical(predict_one(safe, 1L), predict_one(safe, 2L))
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    expect_identical(predict_one(safe, 1L), predict_one(safe, 8L))
  }
  expect_equal(as.numeric(predict_one(safe, 1L)), c(1, stats::plogis(1), stats::plogis(1)), tolerance = 1e-15)
})
