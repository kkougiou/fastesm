test_that("esm_calc_exdet Type-2 MoD matches exact leave-one-variable-out Mahalanobis reduction", {
  set.seed(20261202L)
  n_cal <- 200L
  a <- rnorm(n_cal)
  b <- 0.85 * a + 0.35 * rnorm(n_cal)
  c_var <- -0.7 * a + 0.55 * b + 0.4 * rnorm(n_cal)
  cal <- cbind(a = a, b = b, c = c_var)

  # Generate queries inside univariate bounds but with broken correlation structure
  rng <- apply(cal, 2L, range)
  n_q <- 400L
  proj <- cbind(
    a = runif(n_q, rng[1L, 1L] * 0.95, rng[2L, 1L] * 0.95),
    b = runif(n_q, rng[1L, 2L] * 0.95, rng[2L, 2L] * 0.95),
    c = runif(n_q, rng[1L, 3L] * 0.95, rng[2L, 3L] * 0.95)
  )
  # Include explicit correlation-breaking probe
  proj[1L, ] <- c(0.4587901, -0.7274486, -0.8730073)

  ridge <- 1e-8
  ex1 <- esm_calc_exdet(cal, proj, ridge = ridge, n_threads = 1L)
  ex2 <- esm_calc_exdet(cal, proj, ridge = ridge, n_threads = 2L)

  expect_identical(ex1$mod_idx, ex2$mod_idx)
  expect_identical(ex1$mod, ex2$mod)
  expect_identical(ex1$nt2, ex2$nt2)

  # Direct brute-force Mesgaran et al. (2014) leave-one-variable-out Mahalanobis oracle
  mu <- colMeans(cal)
  S  <- stats::cov(cal)
  tr_scale <- max(1.0, mean(diag(S)))
  S_reg <- S + diag(ridge * tr_scale, nrow = 3L, ncol = 3L)
  d2_full <- stats::mahalanobis(proj, center = mu, cov = S_reg)

  d2_red <- matrix(NA_real_, nrow = n_q, ncol = 3L)
  for (j in 1:3) {
    keep <- setdiff(1:3, j)
    d2_minus <- stats::mahalanobis(proj[, keep, drop = FALSE],
                                   center = mu[keep],
                                   cov = S_reg[keep, keep, drop = FALSE])
    d2_red[, j] <- (d2_full - d2_minus) / d2_full
  }
  oracle_idx <- max.col(d2_red, ties.method = "first")

  t2 <- which(ex1$class == "Type2_Correlation")
  expect_true(length(t2) >= 50L)
  expect_identical(ex1$mod_idx[t2], as.integer(oracle_idx[t2]))
  expect_identical(ex1$mod[t2], colnames(cal)[oracle_idx[t2]])

  # Analogous cells must remain NA for MoD; Type-1 cells must pick most negative univariate excursion
  ana <- which(ex1$class == "Analogous")
  expect_true(length(ana) >= 10L)
  expect_true(all(is.na(ex1$mod_idx[ana])))

  # SpatRaster path parity
  r_proj <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20, ymin = 0, ymax = 20, nlyrs = 3L)
  names(r_proj) <- c("a", "b", "c")
  terra::values(r_proj) <- proj
  r_ex <- esm_calc_exdet(cal, r_proj, ridge = ridge, n_threads = 2L)
  expect_identical(as.integer(terra::values(r_ex[["MoD"]], mat = FALSE)), ex1$mod_idx)
})

test_that("esm_calc_exdet handles D = 1 and D = 2 cleanly for MoD", {
  set.seed(42L)
  cal2 <- cbind(x1 = rnorm(80), x2 = rnorm(80))
  cal2[, 2L] <- 0.9 * cal2[, 1L] + 0.2 * cal2[, 2L]
  proj2 <- rbind(c(0, 0), c(1.2, -1.2), c(-1.2, 1.2))
  ex2 <- esm_calc_exdet(cal2, proj2, ridge = 1e-8, n_threads = 1L)
  mu2 <- colMeans(cal2)
  S2 <- stats::cov(cal2)
  S2_reg <- S2 + diag(1e-8 * max(1.0, mean(diag(S2))), 2L)
  d2_full <- stats::mahalanobis(proj2, mu2, S2_reg)
  red1 <- d2_full - ((proj2[, 2L] - mu2[2L])^2 / S2_reg[2L, 2L])
  red2 <- d2_full - ((proj2[, 1L] - mu2[1L])^2 / S2_reg[1L, 1L])
  t2 <- which(ex2$class == "Type2_Correlation")
  expect_true(length(t2) >= 1L)
  expect_identical(ex2$mod_idx[t2], ifelse(red1[t2] >= red2[t2], 1L, 2L))

  cal1 <- matrix(seq(-1, 1, length.out = 50L), ncol = 1L, dimnames = list(NULL, "x1"))
  proj1 <- matrix(c(0, 2.5, -2.0), ncol = 1L, dimnames = list(NULL, "x1"))
  ex1 <- esm_calc_exdet(cal1, proj1, ridge = 1e-8, n_threads = 1L)
  expect_identical(ex1$mod_idx, c(NA_integer_, 1L, 1L))
})
