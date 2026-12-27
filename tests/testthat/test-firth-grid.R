test_that("native Firth covers all pairs and splits with exact scores and retained fits", {
  fixture <- cycle1_weight_fixture(n_pa = 60L)
  ds <- fixture$dataset
  ds$env_data$extra <- seq_len(nrow(ds$env_data)) %% 7L
  attr(ds, ".fesm_keep_split_preds") <- TRUE
  run <- function(mode, threads, weighting = "pooled_oof") {
    esm_fit(ds, folds = fixture$folds, vars = c("signal1", "signal2", "extra"),
            algorithm = "firth_glm", class_balance = "equal_weight",
            weight_aggregation = weighting, training_backend = mode, n_threads = threads)
  }
  for (aggregation in c("pooled_oof", "mean_fold")) {
    ref <- run("reference", 1L, aggregation)
    one <- run("native", 1L, aggregation)
    many <- run("native", 12L, aggregation)
    expect_gt(one$provenance$firth_batch$cv_tasks, 3L)
    for (field in c("oof_by_rep", "oof_ens", "insample_ens", "pair_weights",
                    "firth_stop_status", ".fesm_split_cache")) {
      expect_identical(ref[[field]], one[[field]])
      expect_identical(one[[field]], many[[field]])
    }
    expect_identical(one$provenance$training_tasks$seed, ref$provenance$training_tasks$seed)
  }
})

test_that("Firth nulls batch across draws and preserve the original fold metrics", {
  fixture <- cycle1_weight_fixture(n_pa = 45L)
  run <- function(mode) esm_null_test(fixture$dataset, folds = fixture$folds,
    vars = c("signal1", "signal2"), algorithm = "firth_glm", n_rep = 4L,
    fit_args = list(training_backend = mode, class_balance = "equal_weight"),
    seed = 41L, oof_only = TRUE)
  ref <- run("reference")
  native <- run("native")
  expect_gt(max(native$provenance$firth_batch$draws), 1L)
  expect_identical(ref$null_dist, native$null_dist)
  expect_identical(ref$summary, native$summary)
})

test_that("a rank-deficient pair stays excluded through batched equal-weight refits", {
  fixture <- cycle1_weight_fixture(60L)
  ds <- fixture$dataset
  ds$env_data$copy <- ds$env_data$signal1
  run <- function(mode) suppressWarnings(esm_fit(ds, vars = c("signal1", "signal2", "copy"),
    folds = fixture$folds, algorithm = "firth_glm", min_weight = 2,
    training_backend = mode, algo_args = list(maxit = 1L)))
  ref <- run("reference")
  native <- run("native")
  expect_identical(ref$firth_stop_status, native$firth_stop_status)
  expect_identical(ref$pair_weights, native$pair_weights)
  expect_identical(ref$oof_ens, native$oof_ens)
  expect_identical(ref$insample_ens, native$insample_ens)
  expect_identical(ref$provenance$training_tasks$seed, native$provenance$training_tasks$seed)
})

test_that("held-out splits and transfer caches keep disjoint memberships", {
  fixture <- cycle1_weight_fixture(50L)
  ds <- fixture$dataset
  attr(ds, ".fesm_keep_split_preds") <- TRUE
  attr(ds, ".fesm_eval_env_data") <- ds$env_data[rev(seq_len(nrow(ds$env_data))), ]
  run <- function(mode) esm_fit(ds, folds = fixture$folds, algorithm = "firth_glm",
    class_balance = "none", algo_args = list(poly = 1L, inter = FALSE),
    oof_only = TRUE, training_backend = mode)
  ref <- run("reference")
  native <- run("native")
  expect_identical(ref$.fesm_split_cache, native$.fesm_split_cache)
  expect_identical(ref$pair_weights, native$pair_weights)
  expect_identical(ref$oof_ens, native$oof_ens)
  expect_error(getFromNamespace("firth_grid_cpp", "fastesm")(list(), 2L, TRUE, 50L, 5, 1e-8, TRUE, FALSE, 1L),
               "Invalid Firth grid controls")
})
