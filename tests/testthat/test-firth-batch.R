test_that("a Firth batch retains status, terms and isolated failures", {
  set.seed(240)
  x <- matrix(rnorm(80), 40, 2)
  y <- as.numeric(x[, 1] > 0)
  w <- rep(c(0.5, 1.5), 20)
  task <- list(x = x, y = y, w = w)
  singular <- list(x = cbind(x[, 1], x[, 1]), y = y, w = w)
  invalid <- list(x = x, y = y, w = -w)
  for (inter in c(FALSE, TRUE)) {
    batch <- function(t) firth_biv_fit_batch_cpp(list(task, invalid, singular, task),
      2L, inter, 50L, 5, 1e-8, t)$fits
    fits <- batch(1L)
    expect_identical(fits, batch(12L))
    expect_identical(fits[[1]], fit_biv_firth_cpp(x, y, w, 2L, inter, 50L, 5, 1e-8))
    expect_identical(fits[[1]], fits[[4]])
    expect_identical(fits[[2]]$status, "invalid")
    expect_identical(fits[[3]]$status, "rank_deficient")
    expect_true(fits[[3]]$fallback)
  }
})