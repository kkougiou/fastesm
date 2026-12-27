skip_on_cran()

test_that("esmverse_meta provenance envelope is present across all 10 core fastesm outputs", {
  set.seed(4031L)
  n_p <- 25L
  n_a <- 75L
  n <- n_p + n_a
  x1 <- c(rnorm(n_p, 1.0, 0.7), rnorm(n_a, -0.5, 1.0))
  x2 <- c(rnorm(n_p, -0.8, 0.7), rnorm(n_a, 0.4, 1.0))
  x3 <- rnorm(n)
  ds <- structure(list(
    y = c(rep(1L, n_p), rep(0L, n_a)),
    coords = data.frame(x = runif(n, 0, 5000), y = runif(n, 0, 5000)),
    env_data = data.frame(bio1 = x1, bio12 = x2, x3 = x3),
    pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = n_p,
    n_pa_per_rep = n_a,
    n_replicates = 1L,
    provenance = list(stage = "sample_pseudoabs", method = "random", n_pa_per_rep = n_a, n_replicates = 1L, seed = 4031L)
  ), class = "esm_dataset")

  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 4031L)
  fit_rf  <- esm_fit(ds, folds = folds, algorithm = "rf", num_trees = 25L, cv_num_trees = 15L, seed = 4031L)
  fit_glm <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 4031L)
  mfit    <- esm_fit_multi(ds, folds = folds, algorithms = c("rf", "glm"), num_trees = 20L, cv_num_trees = 12L, seed = 4031L)
  ens     <- esm_ensemble(mfit, method = "weighted_mean", weighting = "somers_d")
  ev      <- esm_evaluate(fit_rf)

  sc_df <- list(
    Cur = data.frame(bio1 = x1[1:20], bio12 = x2[1:20], x3 = x3[1:20]),
    Fut = data.frame(bio1 = x1[1:20] + 0.4, bio12 = x2[1:20] - 0.3, x3 = x3[1:20])
  )
  prj <- esm_project(fit_rf, eval = ev, scenarios = sc_df, baseline = "Cur", n_threads = 1L)

  bg_df <- ds$env_data[1:40, ]
  q_df  <- ds$env_data[1:10, ]
  q_fut <- transform(q_df, bio1 = bio1 + 0.5, bio12 = bio12 - 0.4)
  sh <- esm_shapley(fit_glm, background = bg_df, newdata = q_df, n_threads = 1L)
  al <- esm_ale(fit_glm, background = bg_df, order = 1L, n_bins = 4L, n_threads = 1L)
  sf <- esm_explain_shift(fit_glm, present_env = q_df, future_env = q_fut, background = bg_df, n_threads = 1L)
  nt <- esm_null_test(ds, folds = folds, obs_fit = fit_glm, method = "random", n_rep = 3L, seed = 4031L)

  vp_df <- data.frame(
    SRC_FullDisp = c(-10, -15, -22, -28, -8, -14, -20, -25),
    gcm = rep(c("G1", "G2"), each = 4L),
    ssp = rep(c("S1", "S2"), times = 4L)
  )
  vp <- esm_variance_partition(vp_df, response = "SRC_FullDisp", factors = c("gcm", "ssp"))

  req_keys <- c(
    "schema", "package", "pkg_version", "bivrfexact_version", "r_version",
    "platform", "algorithm", "engine_used", "n_threads", "seed",
    "weighting", "null_method", "partition_mode", "parity_ref"
  )
  check_meta <- function(obj, label) {
    m <- attr(obj, "esmverse_meta")
    expect_true(is.list(m), info = label)
    expect_true(all(req_keys %in% names(m)), info = label)
    expect_identical(m$schema, "esmverse_meta_v1")
    expect_identical(m$package, "fastesm")
    expect_identical(m$pkg_version, as.character(utils::packageVersion("fastesm")))
    expect_identical(m$bivrfexact_version, as.character(utils::packageVersion("bivrfexact")))
  }

  check_meta(fit_rf, "esm_fit(rf)")
  check_meta(fit_glm, "esm_fit(glm)")
  check_meta(mfit, "esm_fit_multi")
  check_meta(ens, "esm_ensemble")
  check_meta(prj, "esm_project")
  check_meta(ev, "esm_evaluate")
  check_meta(sh, "esm_shapley")
  check_meta(al, "esm_ale")
  check_meta(sf, "esm_explain_shift")
  check_meta(nt, "esm_null_test")
  check_meta(vp, "esm_variance_partition")

  # Export count is strictly 65 (60 baseline + 5 v2.4.0 additions after PP-06B internalised 4 helpers)
  additions <- c("esm_batch_run", "esm_cohort_bh", "esm_favourability",
                 "esm_null_models", "esm_plot_eval_strip")
  expect_identical(length(setdiff(getNamespaceExports("fastesm"), additions)), 60L)
})

test_that("esm_extract_odmap(..., format = 'rmm') produces a base-valid rangeModelMetadata object", {
  skip_if_not_installed("rangeModelMetadata")
  set.seed(4032L)
  n <- 60L
  ds <- structure(list(
    y = c(rep(1L, 18L), rep(0L, 42L)),
    coords = data.frame(x = runif(n, 0, 5000), y = runif(n, 0, 5000)),
    env_data = data.frame(bio1 = rnorm(n), bio12 = rnorm(n), custom_elev = rnorm(n)),
    pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = 18L,
    n_pa_per_rep = 42L,
    n_replicates = 1L,
    provenance = list(stage = "sample_pseudoabs", method = "random", n_pa_per_rep = 42L, n_replicates = 1L, seed = 4032L)
  ), class = "esm_dataset")
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 4032L)
  fit <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 4032L)
  ev  <- esm_evaluate(fit)

  rmm <- esm_extract_odmap(
    ev,
    study_meta = list("Study title" = "Test RMMS Export", "Author names" = "K. Kougioumoutzis", license = "CC BY"),
    format = "rmm"
  )
  expect_s3_class(rmm, "RMM")
  expect_identical(rmm$authorship$rmmName, "Test RMMS Export")
  expect_identical(rmm$authorship$license, "CC BY")
  expect_true("generalized linear model" %in% rmm$model$algorithms)

  # Validate strictly with rangeModelMetadata checks (0 errors, 0 bad names, 0 missing/empty obligate fields)
  cn <- suppressMessages(rangeModelMetadata::rmmCheckName(rmm, returnData = TRUE))
  cm <- suppressMessages(rangeModelMetadata::rmmCheckMissingNames(rmm, family = "base"))
  ce <- suppressMessages(rangeModelMetadata::rmmCheckEmpty(rmm, family = "base"))
  expect_equal(length(stats::na.omit(cn$not_matched)), 0L)
  expect_equal(length(stats::na.omit(cn$partial_match)), 0L)
  expect_equal(length(cm), 0L)
  expect_equal(sum(stats::na.omit(ce$Obligate)), 0)
  expect_no_error(suppressMessages(rangeModelMetadata::rmmCheckFinalize(rmm, family = "base")))

  # CSV export via format = "rmm" + file writes cleanly
  out_csv <- tempfile("rmm_export_", fileext = ".csv")
  on.exit(unlink(out_csv), add = TRUE)
  rmm2 <- esm_extract_odmap(ev, file = out_csv, format = "rmm")
  expect_s3_class(rmm2, "RMM")
  expect_true("license" %in% names(rmm2$authorship))
  expect_null(rmm2$authorship$license)
  missing <- suppressMessages(rangeModelMetadata::rmmCheckEmpty(rmm2, family = "base"))
  expect_identical(missing$Empty_field[missing$Obligate == 1], "$authorship$license")
  expect_false(any(grepl("CC BY", readLines(out_csv, warn = FALSE), fixed = TRUE)))
  expect_true(file.exists(out_csv) && file.info(out_csv)$size > 0)
})
