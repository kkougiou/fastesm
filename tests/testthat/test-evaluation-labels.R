test_that("pROC scope is explicit and never inferred from scores", {
  bg <- seq(0, 1, length.out = 120)
  test <- bg[41:120]
  old <- esm_proc(bg, test, n_iter = 30, seed = 12)
  expect_identical(old$eval_scope, "unknown")
  for (scope in c("oof_cv", "in_sample_resubstitution", "independent_test", "unknown")) {
    new <- esm_proc(bg, test, n_iter = 30, seed = 12, eval_scope = scope)
    expect_identical(new$eval_scope, scope)
    new$eval_scope <- old$eval_scope
    if (!is.null(attr(new, "esmverse_meta")) && !is.null(attr(old, "esmverse_meta"))) {
      attr(new, "esmverse_meta")$timestamp_utc <- attr(old, "esmverse_meta")$timestamp_utc
    }
    expect_identical(old, new)
  }
  expect_error(esm_proc(bg, test, eval_scope = "oof"), "eval_scope")
  old$eval_scope <- NULL
  expect_output(print(old), "unknown")
})

test_that("strip labelling preserves prediction data, grid and predictor IDs", {
  skip_if_not_installed("ggplot2")
  set.seed(1212)
  env <- data.frame(phh2o = runif(80, 5, 8), wv0033 = runif(80, 0, 1))
  ds <- structure(list(env_data = env, y = rep(0:1, each = 40),
                       coords = data.frame(x = 1:80, y = 80:1), pa_table = matrix(TRUE, 80, 1),
                       provenance = list(is_lonlat = FALSE)), class = "esm_dataset")
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3)
  fit <- esm_fit(ds, folds = folds, algorithm = "glm", weighting = "equal")
  labels <- c(phh2o = "Soil pH", wv0033 = "Water content")
  original <- esm_eval_strip(fit)
  named <- esm_eval_strip(fit, var_labels = labels, legend_rows = 2L)
  expect_identical(original$data, named$data)
  expect_identical(original$grid, named$grid)
  expect_identical(original$grid_index, named$grid_index)
  expect_identical(named$provenance$focal_variables, names(labels))
  expect_identical(named$provenance$var_labels, labels)
  expect_identical(named$provenance$legend_rows, 2L)
  p <- esm_plot_eval_strip(original, var_labels = labels)
  expect_s3_class(p, "ggplot")
  expect_identical(p$data, original$data)
  expect_identical(ggplot2::layer_data(p), ggplot2::layer_data(named$plot))
  expect_error(esm_eval_strip(fit, var_labels = c(wrong = "Rain")), "var_labels")
  expect_error(esm_plot_eval_strip(original, var_labels = c(phh2o = "wv0033")), "unique")
  expect_error(esm_plot_eval_strip(original, legend_rows = 0), "legend_rows")
})
