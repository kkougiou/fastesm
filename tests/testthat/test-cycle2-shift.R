skip_on_cran()

test_that("temporal identity retains zero changes", {
  fixture <- cycle2_explain_fixture("glm")
  shift <- esm_explain_shift(fixture$fit, fixture$query, fixture$query,
    background = fixture$background)
  expect_s3_class(shift, "esm_explain_shift")
  expect_true(all(shift$delta_pred == 0))
  expect_true(all(shift$delta_shapley == 0))
})

test_that("all nine temporal diagnostics match separate shared-background explanations", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_explain_fixture(algorithm)
    future <- transform(fixture$query, v1 = v1 + 0.4, v2 = v2 - 0.3)
    result <- esm_explain_shift(fixture$fit, fixture$query, future,
      background = fixture$background, return_interactions = TRUE)
    before <- esm_shapley(fixture$fit, fixture$background, fixture$query, return_interactions = TRUE)
    after <- esm_shapley(fixture$fit, fixture$background, future, return_interactions = TRUE)
    conditional <- esm_shapley(fixture$fit, fixture$background, future,
      type = "conditional", return_interactions = TRUE)
    expect_lte(max(abs(result$delta_shapley - (after$shapley - before$shapley))), 1e-12, label = algorithm)
    expect_lte(max(abs(result$delta_pred - (after$pred - before$pred))), 1e-12)
    expect_lte(max(abs(rowSums(result$delta_shapley) - result$delta_pred)), 1e-12)
    expect_lte(max(abs(result$d_ic - rowSums(abs(after$shapley - conditional$shapley)) / 2)), 1e-12)
    expect_lte(max(abs(result$ess_min - apply(conditional$ess, 1L, min))), 1e-12)
    expect_identical(result$driver_flip, max.col(abs(after$shapley), ties.method = "first") !=
      max.col(abs(conditional$shapley), ties.method = "first"))
    expect_lte(max(abs(result$delta_interactions - (after$interactions - before$interactions))), 1e-12)
    expect_identical(result$metadata$novelty$reference, "shared_background")
    expect_identical(result$metadata$novelty$aoa$calibration, "leave_one_out")
  }
})

test_that("novelty diagnostics use the supplied background and explicit zone mapping", {
  fixture <- cycle2_explain_fixture("glm")
  background <- fixture$background
  future <- fixture$query
  future$v1[1L] <- max(background$v1) + 10
  result <- esm_explain_shift(fixture$fit, fixture$query, future, background = background)
  exdet <- esm_calc_exdet(background, future)
  shape <- esm_calc_shape(background, future)
  aoa <- esm_aoa(background, future, weights = rep(1, ncol(background)), folds = NULL)
  expect_identical(result$novelty$ExDet$class, exdet$class)
  expect_equal(result$novelty$ExDet$nt1, exdet$nt1, tolerance = 0)
  expect_equal(result$novelty$ExDet$nt2, exdet$nt2, tolerance = 0)
  expect_equal(result$novelty$Shape, shape, tolerance = 0)
  expect_equal(result$novelty$AOA$DI, aoa$DI, tolerance = 0)
  expect_equal(result$novelty$AOA$AOA, aoa$AOA, tolerance = 0)
  expect_identical(as.character(result$zone)[1L], "Type1_Univariate")
  expect_identical(sum(result$zone_summary$n), nrow(future))
  no_zone <- esm_explain_shift(fixture$fit, fixture$query, future,
    background = background, novelty_metrics = "shape")
  expect_true(all(is.na(no_zone$zone)))
  expect_true(all(no_zone$zone_summary$n == 0L))
  expect_named(no_zone$novelty, "Shape")
  none <- esm_explain_shift(fixture$fit, fixture$query, future,
    background = background, novelty_metrics = character())
  expect_length(none$novelty, 0L)
  expect_identical(result$delta_shapley, none$delta_shapley)
})

test_that("shift masks either-date gaps and preserves raster alignment", {
  skip_if_not_installed("terra")
  fixture <- cycle2_explain_fixture("glm")
  present <- fixture$background[1:6, ]
  future <- transform(present, v1 = v1 + 0.1, v2 = v2 - 0.2)
  present[1:2, ] <- NA_real_
  future$v3[5L] <- NA_real_
  table <- esm_explain_shift(fixture$fit, present, future, background = fixture$background)
  before <- terra::rast(nrows = 3L, ncols = 2L, nlyrs = 3L, xmin = 0, xmax = 2, ymin = 0, ymax = 3)
  names(before) <- names(present)
  after <- before
  terra::values(before) <- as.matrix(present)
  terra::values(after) <- as.matrix(future)
  raster <- esm_explain_shift(fixture$fit, before, after, background = fixture$background, chunk_rows = 1L)
  for (field in c("delta_pred", "delta_shapley", "d_ic", "driver_flip", "ess_min")) {
    expect_equal(as.numeric(terra::values(raster[[field]])), as.numeric(table[[field]]), tolerance = 0)
    expect_true(terra::compareGeom(raster[[field]][[1L]], before[[1L]], stopOnError = FALSE))
  }
  expect_equal(as.numeric(terra::values(raster$novelty$AOA$DI)), table$novelty$AOA$DI, tolerance = 0)
  expect_equal(as.numeric(terra::values(raster$novelty$ExDet$nt2)), table$novelty$ExDet$nt2, tolerance = 0)
  expect_identical(as.integer(terra::values(raster$zone)), as.integer(table$zone))
  expect_equal(raster$zone_summary, table$zone_summary, tolerance = 1e-14)
  expect_true(all(is.na(table$delta_pred[c(1L, 2L, 5L)])))
  expect_error(esm_explain_shift(fixture$fit, before, terra::shift(after, dx = 0.0001),
    background = fixture$background), "geometry")
  expect_error(esm_explain_shift(fixture$fit, present, future[-1L, ], background = fixture$background), "aligned rows")
  expect_error(esm_explain_shift(fixture$fit, present, after, background = fixture$background), "same input type")
})

test_that("linear consensus, factors and empty shifts retain their contracts", {
  glm <- cycle2_explain_fixture("glm", factor_pair = TRUE)
  forest <- cycle2_explain_fixture("rf", factor_pair = TRUE)
  fit <- esm_ensemble(list(glm = glm$fit, rf = forest$fit), method = "mean", weighting = "equal")
  future <- transform(glm$query, v1 = v1 + 0.5)
  result <- esm_explain_shift(fit, glm$query, future, background = glm$background)
  expect_lte(max(abs(rowSums(result$delta_shapley) - result$delta_pred)), 1e-12)
  expect_identical(result$metadata$novelty$omitted_categorical_vars, "v3")
  expect_identical(result$metadata$novelty$vars, c("v1", "v2"))
  empty <- esm_explain_shift(glm$fit, glm$query[FALSE, ], future[FALSE, ], background = glm$background)
  expect_length(empty$delta_pred, 0L)
  expect_identical(dim(empty$delta_shapley), c(0L, 3L))
  expect_identical(empty$metadata$n_valid, 0L)
  expect_output(print(result), "esm_explain_shift")
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(plot(result), "ggplot")
})

test_that("temporal diagnostics retain exact one-versus-eight-thread output", {
  skip_on_cran()
  for (package in c("mgcv", "nnet", "gbm", "maxnet", "earth", "kernlab")) skip_if_not_installed(package)
  strip_meta <- function(x) { attr(x, "esmverse_meta") <- NULL; x }
  for (algorithm in c("rf", "glm", "gam", "ann", "gbm", "maxnet", "mars", "svm", "sre")) {
    fixture <- cycle2_explain_fixture(algorithm)
    future <- transform(fixture$query, v1 = v1 + 0.5, v2 = v2 - 0.4)
    one <- esm_explain_shift(fixture$fit, fixture$query, future,
      background = fixture$background, return_interactions = TRUE, n_threads = 1L)
    eight <- esm_explain_shift(fixture$fit, fixture$query, future,
      background = fixture$background, return_interactions = TRUE, n_threads = 8L)
    expect_identical(strip_meta(one), strip_meta(eight), info = algorithm)
    expect_identical(attr(one, "esmverse_meta")$n_threads, 1L)
    expect_identical(attr(eight, "esmverse_meta")$n_threads, fastesm:::.fesm_resolve_threads(8L))
  }
})
test_that("a planted correlated reference reveals combinatorial attribution divergence", {
  # Analytic synthetic model, not an empirical ecological analysis.
  model <- list(engine_used = "cpp_exact", vars = c("v1", "v2"),
    compiled = list(beta = c(0, 1, 1), poly = 1L, inter = FALSE))
  bundle <- fastesm:::.fesm_compile_biv_bundle(list(model), 1, c("v1", "v2"), "glm")
  fit <- structure(list(algorithm = "glm", bundle = bundle, vars = c("v1", "v2"),
    factor_levels = list()), class = "esm_fit")
  reference <- data.frame(v1 = seq(-2, 2, length.out = 81L))
  reference$v2 <- reference$v1 + 0.03 * sin(seq_len(nrow(reference)))
  present <- data.frame(v1 = rep(seq(0.5, 1.5, length.out = 7L), 2L))
  present$v2 <- present$v1
  future <- present
  future$v2[8:14] <- -future$v1[8:14]
  result <- esm_explain_shift(fit, present, future, background = reference, scale = "link")
  expect_true(all(as.character(result$zone)[1:7] == "Analogue"))
  expect_true(all(as.character(result$zone)[8:14] == "Type2_Combinatorial"))
  expect_gt(mean(result$d_ic[8:14]), 10 * mean(result$d_ic[1:7]))
  expect_lte(max(abs(rowSums(result$delta_shapley) - result$delta_pred)), 1e-12)
  conditional <- esm_shapley(fit, reference, present, scale = "link", type = "conditional", return_interactions = TRUE)
  expect_gt(max(abs(conditional$interactions)), 0.1)
})