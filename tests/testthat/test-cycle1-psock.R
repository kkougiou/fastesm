test_that("fit PSOCK workers receive caller library paths", {
  fixture <- cycle1_weight_fixture()
  original <- parallel::makeCluster
  testthat::local_mocked_bindings(makeCluster = function(...) {
    cluster <- original(...)
    reset_paths <- function() .libPaths(.Library, include.site = FALSE)
    environment(reset_paths) <- baseenv()
    parallel::clusterCall(cluster, reset_paths)
    cluster
  }, .package = "parallel")
  serial <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "glm", seed = 33L)
  for (granularity in c("pair", "pair_fold")) {
    parallel_fit <- esm_fit(fixture$dataset, folds = fixture$folds, algorithm = "glm",
      seed = 33L, n_workers = 2L, parallel_granularity = granularity)
    expect_identical(cycle1_fit_values(parallel_fit), cycle1_fit_values(serial))
  }
})

test_that("null PSOCK workers receive caller library paths", {
  fixture <- cycle1_weight_fixture()
  original <- parallel::makeCluster
  testthat::local_mocked_bindings(makeCluster = function(...) {
    cluster <- original(...)
    reset_paths <- function() .libPaths(.Library, include.site = FALSE)
    environment(reset_paths) <- baseenv()
    parallel::clusterCall(cluster, reset_paths)
    cluster
  }, .package = "parallel")
  null <- esm_null_test(fixture$dataset, folds = fixture$folds, method = "random",
    n_rep = 2L, n_workers = 2L, fit_args = list(algorithm = "glm", weighting = "equal"), seed = 41L)
  expect_s3_class(null, "esm_null_test")
  expect_true(all(null$null_dist$accepted))
})

