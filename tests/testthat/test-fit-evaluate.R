skip_on_cran()

test_that("esm_fit and esm_evaluate support ranger & randomForest, categoricals, all class_balance modes, and multi-replicate PA deduplication", {
  set.seed(501)
  n_p <- 25L
  n_a_union <- 150L
  # Strong niche along v1 and v2 + categorical preference
  v1 <- c(rnorm(n_p, 2.0, 0.7), rnorm(n_a_union, 0.0, 1.3))
  v2 <- c(rnorm(n_p, -1.5, 0.7), rnorm(n_a_union, 0.5, 1.3))
  v3 <- rnorm(n_p + n_a_union) # noise
  lulc <- factor(c(
    sample(c("forest", "shrub", "grass"), n_p, replace = TRUE, prob = c(0.7, 0.2, 0.1)),
    sample(c("forest", "shrub", "grass"), n_a_union, replace = TRUE, prob = c(0.2, 0.4, 0.4))
  ))
  env_df <- data.frame(v1 = v1, v2 = v2, v3 = v3, lulc = lulc)
  coords <- data.frame(x = runif(n_p + n_a_union, 0, 100), y = runif(n_p + n_a_union, 0, 100))
  y <- c(rep(1L, n_p), rep(0L, n_a_union))

  # 3 PA replicates sharing the 25 presences, with overlapping PA subsets (80 PAs each)
  pa_tab <- matrix(FALSE, nrow = n_p + n_a_union, ncol = 3L, dimnames = list(NULL, c("PA1", "PA2", "PA3")))
  pa_tab[1:n_p, ] <- TRUE
  pa_tab[(n_p + 1L):(n_p + 80L), 1L] <- TRUE
  pa_tab[(n_p + 41L):(n_p + 120L), 2L] <- TRUE
  pa_tab[(n_p + 71L):(n_p + 150L), 3L] <- TRUE

  ds <- structure(list(
    coords = coords, env_data = env_df, y = y, pa_table = pa_tab,
    n_pres = n_p, n_pa_per_rep = 80L, n_replicates = 3L,
    provenance = list(stage = "mock")
  ), class = "esm_dataset")

  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 5L, seed = 51L)

  # 1. Default ranger + downsampled + multi-replicate bundle
  fit_r <- esm_fit(ds, vars = c("v1", "v2", "v3", "lulc"), folds = folds,
                   backend = "ranger", class_balance = "downsampled",
                   num_trees = 120L, keep_raw_models = TRUE, seed = 51L)
  expect_s3_class(fit_r, "esm_fit")
  expect_s3_class(fit_r$bundle, "biv_esm_bundle")
  # Shape cal_env excludes categorical lulc and logs it
  expect_false("lulc" %in% colnames(fit_r$cal_env))
  expect_true("lulc" %in% fit_r$provenance$shape_excluded_categorical)
  expect_equal(nrow(fit_r$cal_env), n_p + n_a_union)
  expect_equal(round(sum(fit_r$var_contrib$importance_pct), 6), 100)

  # Evaluate: presences must NEVER be double-counted (n_pres == 25, NOT 75!)
  ev_r <- esm_evaluate(fit_r, threshold_source = "oof", threshold_method = "optimal_composite")
  expect_s3_class(ev_r, "esm_eval")
  expect_equal(ev_r$metrics$n_pres, n_p)
  expect_equal(ev_r$metrics$n_pa_unique, n_a_union)
  expect_gt(ev_r$metrics$AUC, 0.85)
  expect_gt(ev_r$metrics$MaxTSS, 0.55)
  expect_true(is.finite(ev_r$metrics$CBI))
  expect_true(is.finite(ev_r$metrics$SBI))
  expect_true(ev_r$metrics$Threshold >= 0 && ev_r$metrics$Threshold <= 1)

  # Filter pass/fail tagging
  ev_f <- esm_filter_models(ev_r, min_auc = 0.7, min_tss = 0.4, min_cbi = 0.3)
  expect_true(is.logical(ev_f$passed_filter))
  expect_true(ev_f$stage1_pass)

  # In-sample vs OOF threshold comparison works cleanly
  ev_ins <- esm_evaluate(fit_r, threshold_source = "insample", threshold_method = "msss")
  expect_equal(ev_ins$metrics$Threshold_Source, "insample")
  expect_equal(ev_ins$metrics$Threshold_Method, "msss")

  # 2. Equal-weight & none class_balance modes run cleanly on single replicate
  ds1 <- ds
  ds1$pa_table <- pa_tab[, 1L, drop = FALSE]
  ds1$n_replicates <- 1L
  ds1$env_data <- env_df[pa_tab[, 1L], , drop = FALSE]
  ds1$coords <- coords[pa_tab[, 1L], , drop = FALSE]
  ds1$y <- y[pa_tab[, 1L]]
  ds1$pa_table <- matrix(TRUE, nrow = nrow(ds1$env_data), ncol = 1L, dimnames = list(NULL, "PA1"))
  f1 <- esm_make_folds(ds1, method = "loo", seed = 52L)

  fit_eq <- esm_fit(ds1, vars = c("v1", "v2", "lulc"), folds = f1,
                    backend = "ranger", class_balance = "equal_weight",
                    num_trees = 80L, seed = 52L)
  ev_eq <- esm_evaluate(fit_eq)
  expect_true(all(is.finite(fit_eq$oof_ens))) # Stratified LOO yields 100% finite OOF!
  expect_gt(ev_eq$metrics$AUC, 0.80)

  fit_none <- esm_fit(ds1, vars = c("v1", "v2"), folds = f1,
                      backend = "ranger", class_balance = "none",
                      num_trees = 80L, seed = 53L)
  expect_s3_class(fit_none, "esm_fit")

  # 3. Optional randomForest backend
  skip_if_not_installed("randomForest")
  fit_rf <- esm_fit(ds1, vars = c("v1", "v2", "lulc"), folds = f1,
                    backend = "randomForest", class_balance = "downsampled",
                    num_trees = 80L, keep_raw_models = TRUE, seed = 54L)
  ev_rf <- esm_evaluate(fit_rf)
  expect_s3_class(fit_rf$bundle, "biv_esm_bundle")
  expect_gt(ev_rf$metrics$AUC, 0.80)
})
