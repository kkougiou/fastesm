# Synthetic records with a known ordering and a single PA replicate.
.fold_fixture <- function() {
  set.seed(1010)
  y <- rep(1:0, c(24, 72))
  structure(list(
    coords = data.frame(x = runif(96, 0, 1000), y = runif(96, 0, 1000)),
    env_data = data.frame(a = rnorm(96) + y, b = runif(96) - y / 4, c = rnorm(96)),
    y = y, pa_table = matrix(TRUE, 96, 1, dimnames = list(NULL, "PA1")),
    n_pres = 24L, n_pa_per_rep = 72L, n_replicates = 1L,
    provenance = list(stage = "synthetic", is_lonlat = FALSE)
  ), class = "esm_dataset")
}

test_that("precomputed folds bind ordered records, membership, design and fold seed", {
  ds <- .fold_fixture()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3, seed = 10)
  reuse <- function(d, f) esm_fit(d, precomputed_folds = f, num_trees = 20, seed = 12)
  expect_error(esm_fit(ds, folds = folds, precomputed_folds = folds), "both")
  for (field in c("coords", "env_data", "pa_table", "y")) {
    changed <- ds
    if (field == "y") {
      changed$y <- rev(ds$y)
    } else {
      changed[[field]][1, 1] <- if (field == "pa_table") FALSE else 1001
    }
    expect_error(reuse(changed, folds), "records")
  }
  shuffled <- ds
  shuffled$coords <- ds$coords[96:1, ]
  expect_error(reuse(shuffled, folds), "records")
  for (field in c("seed", "k_requested", "method_requested", "buffer_m")) {
    bad <- folds
    bad$provenance[[field]] <- 998L
    expect_error(reuse(ds, bad), "design")
  }
  bad <- folds
  bad$state_list[[1]][1, 1] <- -1L
  expect_error(reuse(ds, bad), "membership")
  bad <- folds
  attr(bad$calib_list[[1]], "row_idx") <- 96:1
  expect_error(reuse(ds, bad), "membership")
  legacy <- folds
  legacy$validation <- NULL
  expect_error(reuse(ds, legacy), "validation")
})

test_that("validated kNNDM reuse preserves held-out scores and bypasses construction", {
  ds <- .fold_fixture()
  f <- esm_make_folds(ds, method = "knndm", k = 3L, pred_coords = ds$coords, seed = 10)
  expect_identical(f$method_used, "knndm")
  old <- esm_fit(ds, folds = f, num_trees = 20L, seed = 12L)
  testthat::local_mocked_bindings(esm_make_folds = function(...) stop("rebuilt"), .package = "fastesm")
  fit <- esm_fit(ds, precomputed_folds = f, num_trees = 20L, seed = 12L)
  expect_identical(fit$oof_ens, old$oof_ens)
  expect_identical(fit$pair_weights, old$pair_weights)
  expect_identical(fit$folds, old$folds)
})

test_that("null routing preserves empirical membership and checks refit builders", {
  ds <- .fold_fixture()
  builder <- function(d, seed) esm_make_folds(d, method = "stratified_kfold", k = 3, seed = seed)
  f <- builder(ds, 10L)
  args <- list(dataset = ds, n_rep = 3L, precomputed_folds = f, seed = 12L,
               fit_args = list(num_trees = 20L, weighting = "equal"))
  empirical <- do.call(esm_null_models, c(args, list(partition_mode = "empirical_folds")))
  direct <- args
  direct$precomputed_folds <- NULL
  direct$folds <- f
  old <- do.call(esm_null_test, c(direct, list(partition_mode = "empirical_folds")))
  expect_identical(empirical$null_dist, old$null_dist)
  expect_identical(empirical$provenance$fold_validation, f$validation)
  refit <- do.call(esm_null_models, c(args, list(fold_builder = builder)))
  expect_identical(refit$provenance$n_null_fold_builder_calls, 3L)
  expect_true(all(refit$null_dist$accepted))
  expect_warning(
    stale <- do.call(esm_null_models, c(args, list(fold_builder = function(d, seed) f))),
    "fold_builder_error"
  )
  expect_true(all(stale$null_dist$fail_reason == "fold_builder_error"))
  inputs <- list(alpha = list(dataset = ds, precomputed_folds = f))
  study <- esm_null_models(species_inputs = inputs, n_rep = 2L, fit_args = args$fit_args)
  expect_identical(study$species_results$alpha$provenance$fold_validation, f$validation)
  inputs$alpha$dataset$coords$x[1] <- 1001
  expect_error(esm_null_models(species_inputs = inputs), "records")
})
