test_that("a one-row minority at N = 49 supplies one draw per class", {
  plan <- .ranger_balanced_sample(48L, 1L)
  expect_identical(plan$mass, c(1, 1))
  expect_true(all(plan$fractions * 49 >= 1))
  y <- factor(c(rep(0, 48), 1))
  forest <- ranger::ranger(
    x = data.frame(a = 1:49, b = 49:1),
    y = y,
    sample.fraction = plan$fractions,
    keep.inbag = TRUE,
    probability = TRUE,
    num.trees = 11L,
    num.threads = 1L,
    seed = 120L
  )
  for (bag in forest$inbag.counts) {
    expect_equal(c(sum(bag[y == 0]), sum(bag[y == 1])), c(1, 1))
  }
})

test_that("omitting the backend preserves exact RF predictions and factor provenance", {
  fixture <- cycle1_weight_fixture(60L)
  fit <- function(data, vars, ...) {
    esm_fit(
      data,
      vars = vars,
      folds = fixture$folds,
      algorithm = "rf",
      num_trees = 31L,
      weighting = "equal",
      ...
    )
  }
  predictors <- c("signal1", "signal2")
  auto <- fit(fixture$dataset, predictors)
  ref <- fit(fixture$dataset, predictors, training_backend = "reference")
  if (seeded_reference_supported()) {
    expect_identical(auto$oof_ens, ref$oof_ens)
  } else {
    expect_rf_distribution(auto$oof_ens, ref$oof_ens)
  }
  expect_identical(esm_favourability(auto$oof_ens, auto), auto$oof_ens)
  expect_true(all(auto$provenance$training_tasks$native))
  mixed <- fixture$dataset
  mixed$env_data$category <- factor(rep(1:3, length.out = length(mixed$y)))
  fallback <- fit(mixed, c(predictors, "category"))
  tasks <- fallback$provenance$training_tasks
  expect_gt(nrow(tasks), 0)
  expect_true(all(tasks$requested == "auto" & tasks$actual == "ranger"))
  expect_true(all(!tasks$native & tasks$reason == "non-numeric predictors"))
})
