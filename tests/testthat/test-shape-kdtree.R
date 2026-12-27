test_that("esm_calc_shape KD-tree matches FNN::get.knnx exactly and is OpenMP-deterministic", {
  skip_if_not_installed("FNN")
  set.seed(101)
  n_cal <- 400
  n_q   <- 3000
  p     <- 6
  cal_m <- matrix(rnorm(n_cal * p, mean = rep(1:p, each = n_cal), sd = rep(c(1, 5, 0.2, 10, 2, 0.5), each = n_cal)),
                  nrow = n_cal, ncol = p, dimnames = list(NULL, paste0("v", 1:p)))
  # Also test Review Focus #1: zero-SD constant predictor column!
  cal_m[, 4] <- 42.0

  proj_m <- matrix(rnorm(n_q * p, mean = rep(1:p, each = n_q) + 0.5, sd = rep(c(1, 5, 0.2, 10, 2, 0.5), each = n_q)),
                   nrow = n_q, ncol = p, dimnames = list(NULL, paste0("v", 1:p)))
  proj_m[, 4] <- 42.0 # match constant calibration axis for in-domain rows (REQ-013)
  proj_m[20, 4] <- 1e6 # departure on constant calibration axis must yield Inf
  proj_m[c(1, 50), 2] <- NA_real_
  proj_m[10, 4] <- NA_real_ # NA in zero-SD column must still yield NA

  # Reference FNN implementation
  mu <- colMeans(cal_m); sdv <- apply(cal_m, 2, sd)
  cz <- matrix(0, n_cal, p); pz <- matrix(0, n_q, p)
  for (j in 1:p) {
    if (sdv[j] > 0) {
      cz[, j] <- (cal_m[, j] - mu[j]) / sdv[j]
      pz[, j] <- (proj_m[, j] - mu[j]) / sdv[j]
    } else {
      pz[!is.finite(proj_m[, j]), j] <- NA_real_
    }
  }
  bstand <- mean(sqrt(rowSums(cz^2)))
  ok <- complete.cases(pz)
  ref <- rep(NA_real_, n_q)
  ref[ok] <- (FNN::get.knnx(cz, pz[ok, , drop = FALSE], k = 1)$nn.dist[, 1] / bstand) * 100
  ref[20] <- Inf

  got1 <- esm_calc_shape(cal_m, proj_m, n_threads = 1L)
  got2 <- esm_calc_shape(cal_m, proj_m, n_threads = 2L)

  expect_identical(got1, got2)
  expect_true(all(is.na(got1[c(1, 10, 50)])))
  expect_true(is.infinite(got1[20]) && got1[20] > 0)
  ok_fin <- ok & is.finite(ref)
  expect_equal(got1[ok_fin], ref[ok_fin], tolerance = 1e-12)

  # Multi-scenario list with duplicate scenario caching matches single-scenario call identically
  proj_list <- lapply(1:p, function(j) {
    delta <- if (j == 4L) 0.0 else 0.3
    cbind(sc1 = proj_m[, j], sc2 = proj_m[, j], sc3 = proj_m[, j] + delta)
  })
  names(proj_list) <- paste0("v", 1:p)
  got_multi <- esm_calc_shape(cal_m, proj_list, n_threads = 2L)
  expect_identical(unname(got_multi[, 1]), unname(got1))
  expect_identical(unname(got_multi[, 2]), unname(got1))
  expect_false(identical(got_multi[, 3], got1))
})

test_that("esm_calc_shape 4-thread determinism matches 1-thread (maintainer/CI)", {
  skip_on_cran()
  set.seed(101)
  cal_m  <- matrix(rnorm(400 * 6), nrow = 400, ncol = 6, dimnames = list(NULL, paste0("v", 1:6)))
  proj_m <- matrix(rnorm(3000 * 6), nrow = 3000, ncol = 6, dimnames = list(NULL, paste0("v", 1:6)))
  got1 <- esm_calc_shape(cal_m, proj_m, n_threads = 1L)
  got4 <- esm_calc_shape(cal_m, proj_m, n_threads = 4L)
  expect_identical(got1, got4)
})
