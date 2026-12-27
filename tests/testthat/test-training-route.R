test_that("automatic training records effective trainers and matches the reference", {
  fixture <- cycle1_weight_fixture(n_pa = 60L)
  fit <- function(algorithm, args = list(), balance = "downsampled", mode = "auto") {
    esm_fit(fixture$dataset, folds = fixture$folds, vars = c("signal1", "signal2"),
            algorithm = algorithm, algo_args = args, class_balance = balance,
            weighting = "equal", num_trees = 31L, training_backend = mode)
  }
  expect_identical(eval(formals(esm_fit)$training_backend), c("auto", "reference", "native"))
  algorithms <- c("rf", "firth_glm")
  if (requireNamespace("maxnet", quietly = TRUE)) algorithms <- c(algorithms, "maxnet")
  for (algorithm in algorithms) {
    args <- if (algorithm == "maxnet") list(classes = "lqp") else list()
    candidate <- fit(algorithm, args)
    tasks <- candidate$provenance$training_tasks
    expect_true(all(tasks$native))
    expect_true(all(tasks$requested == "auto"))
    native <- fit(algorithm, args, mode = "native")
    expect_true(all(native$provenance$training_tasks$requested == "native"))
    expect_identical(candidate$oof_ens, native$oof_ens)
    expect_equal(nrow(tasks), 6L)
    ref <- fit(algorithm, args, mode = "reference")
    expect_false(any(ref$provenance$training_tasks$native))
    limit <- switch(algorithm, rf = 1e-14, firth_glm = 1e-12, maxnet = 1e-6)
    if (algorithm == "rf" && !seeded_reference_supported()) {
      expect_rf_distribution(candidate$oof_ens, ref$oof_ens)
    } else {
      expect_lte(max(abs(candidate$oof_ens - ref$oof_ens)), limit)
    }
  }
  fallbacks <- list(fit("rf", balance = "none"))
  if ("maxnet" %in% algorithms) fallbacks$maxnet <- fit("maxnet")
  if (requireNamespace("mgcv", quietly = TRUE)) fallbacks$gam <- fit("gam")
  for (result in fallbacks) {
    tasks <- result$provenance$training_tasks
    expect_false(any(tasks$native))
    expect_true(all(nzchar(tasks$reason)))
    expect_true(all(tasks$requested == "auto"))
    expect_true(all(tasks$actual %in% c("mgcv", "maxnet", "ranger")))
  }
})