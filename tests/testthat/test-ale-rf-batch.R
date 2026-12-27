test_that("batched RF ALE equals the original target-wise public delegation", {
  skip_if_not_installed("ranger")
  fixture <- cycle2_explain_fixture("rf")
  d <- fixture$background
  d$v1 <- round(d$v1, 1)
  d$v2[2L] <- NA_real_
  w <- rep(c(0, 1, 3, 5), length.out = nrow(d))
  # Override delegation only inside local function copies, never the namespace.
  runner <- function(delegate) {
    f <- esm_ale
    environment(f) <- list2env(list(.fesm_ale_rf_batch = delegate), parent = environment(f))
    f
  }
  direct <- runner(function(...) NULL)
  hits <- 0L
  batched <- runner(function(...) {
    out <- .fesm_ale_rf_batch(...)
    if (!is.null(out)) hits <<- hits + 1L
    out
  })
  compare <- function(obj, data, order, vars, expected) {
    before <- hits
    a <- batched(obj, data, order = order, vars = vars, n_bins = 4L, background_weights = w)
    b <- direct(obj, data, order = order, vars = vars, n_bins = 4L, background_weights = w)
    expect_identical(hits - before, expected)
    expect_identical(a$effects, b$effects)
    expect_identical(a$metadata, b$metadata)
  }
  vars <- rev(names(d))
  compare(fixture$fit, d, 1L, vars[1:2], 1L)
  compare(fixture$fit, d, 2L, vars, 1L)
  compare(fixture$fit, d, 2L, vars[1:2], 0L)
  compare(fixture$fit, transform(d, v3 = 1), 2L, vars, 0L)
  mix <- esm_ensemble(list(first = fixture$fit, second = fixture$fit),
                      method = "weighted_mean", weighting = "equal")
  mix$weights <- c(0.23, 0.77)
  mix$fits[[2L]]$bundle$vars <- rev(mix$fits[[2L]]$bundle$vars)
  compare(mix, d, 2L, vars, 2L)
})
