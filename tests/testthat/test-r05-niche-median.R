test_that("opposite radial vectors have an angular residual at constant radius", {
  baseline <- cbind(x = c(1, -1, 0, 0), y = c(0, 0, 1, -1))
  future <- baseline
  future[1L, "x"] <- -1
  future[3L, "y"] <- -1
  exposure <- esm_niche_exposure(
    baseline, future, rep(1, nrow(baseline)), metric = "euclidean",
    scale = FALSE, var_contrib = FALSE
  )

  expect_equal(unname(exposure$centroid), c(0, 0))
  expect_identical(exposure$values$displacement[1L], 2)
  expect_identical(exposure$values$niche_shift[1L], 0)
  expect_identical(exposure$values$reconfiguration[1L], 2)
  expect_identical(exposure$metadata$component_labels, c(
    niche_shift = "signed radial change", reconfiguration = "angular residual"
  ))
})

test_that("the mixed-predictor median keeps its midpoint after masking", {
  med <- fastesm:::.fesm_weighted_median
  expect_identical(med(c(0.2, 0.8), c(1, 1)), 0.5)
  expect_identical(med(c(0.2, 0.8, NA_real_), c(1, 1, 1)), 0.5)
  expect_identical(med(c(0.2, 0.3, Inf, 0.8), c(1, 0, 1, 1)), 0.5)
  expect_identical(med(c(0.2, 0.8), c(1 - 1e-15, 1)), 0.5)
  expect_identical(med(c(NA_real_, 0.8), c(1, 0)), NA_real_)

  constant_glm <- function(probability) {
    list(algorithm = "glm", vars = c("a", "b"), engine_used = "cpp_exact",
         compiled = list(beta = c(stats::qlogis(probability), 0, 0), poly = 1L, inter = FALSE))
  }
  train <- data.frame(a = c(0, 1, 0, 1), group = factor(c("A", "A", "B", "B")))
  native <- fastesm:::.fesm_fit_biv_nonrf("glm", train, c(0, 1, 1, 0),
                                          algo_args = list(poly = 1L, inter = FALSE))
  models <- list(constant_glm(0.2), constant_glm(0.8), native)
  bundle <- fastesm:::.fesm_compile_biv_bundle(models, c(1, 1, 1), c("a", "b", "group"), "glm",
                                               factor_levels = list(group = c("A", "B", "C")))
  query <- data.frame(a = c(0, 0), b = c(0, 0), group = c("A", "C"))
  expect_equal(fastesm:::.fesm_predict_biv_bundle(bundle, query, agg = "median"), c(0.5, 0.5))
})
