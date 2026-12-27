skip_on_cran()

test_that("shards, fits, distances and extrapolation respect input boundaries", {
  # Shard bounds guards reject negative offsets and non-8-byte buffers
  expect_error(esm_shard_alloc(-1), "non-negative integer")
  expect_error(esm_shard_fill_chunk(raw(8), c(1L, 0L), -1), "non-negative integer")
  expect_error(esm_shard_fill_chunk(raw(7), c(1L), 0), "divisible by 8")
  expect_error(fastesm:::cube_fill_shard_chunk_cpp(raw(8), c(1L, 0L), -1), "non-negative integer")

  # Damped IRLS GLM converges identically to stats::glm on heavy-tailed predictors
  set.seed(33L)
  X <- matrix(stats::rt(60L, df = 2), 30L, 2L)
  y <- stats::rbinom(30L, 1L, 0.1)
  b <- fastesm:::fit_biv_glm_batch_cpp(X, y, rep(1, 30L), 0L, 1L, poly = 1L, inter = FALSE)
  ref <- stats::glm(y ~ X, family = stats::binomial(), control = stats::glm.control(maxit = 100L))
  expect_true(ref$converged)
  expect_lt(max(abs(stats::plogis(cbind(1, X) %*% as.numeric(b)) - stats::fitted(ref))), 1e-10)

  # GAM exterior linear tails avoid far-tail cubic residue blowup across cr/tp/bs/ps
  if (requireNamespace("mgcv", quietly = TRUE)) {
    set.seed(42L)
    d <- data.frame(x = stats::runif(100L), z = stats::runif(100L))
    yg <- stats::rbinom(100L, 1L, 0.5)
    q <- data.frame(x = c(-1e7, 1e7), z = 0.5)
    for (bs in c("cr", "tp", "bs", "ps")) {
      m <- fastesm:::.fesm_fit_biv_nonrf("gam", d, yg, class_balance = "none", algo_args = list(bs = bs, k = 7L))
      p_comp <- fastesm:::.fesm_pred_biv_nonrf(m, q)
      p_ref  <- as.numeric(stats::predict(m$raw_model, q, type = "response"))
      expect_lt(max(abs(p_comp - p_ref)), 1e-10)
    }
  }

  # Empty corrected densities return NA rather than spurious D=I=1
  bg <- expand.grid(x = c(-1, 0, 1), y = c(-1, 0, 1))
  a <- data.frame(x = c(99, 100, 101), y = c(99, 101, 100))
  b2 <- a + 100
  ov <- esm_niche_overlap(a, b2, bg1 = bg, bg2 = bg, bw = 0.01, grid_res = 20L, n_perm = 0L, analogous_only = "all")
  expect_true(is.na(ov$D) && is.na(ov$I))
  nm <- esm_niche_matrix(list(a = a, b = b2), bg = bg, bw = 0.01, grid_res = 20L)
  expect_true(all(is.na(nm$D)) && all(is.na(nm$I)))

  # Geographic KDE finds neighbours across the antimeridian & poleward latitudes without prefilter drops
  hav_m <- function(lon1, lat1, lon2, lat2) {
    r <- 6371008.8; d2r <- pi / 180
    dl <- (lon2 - lon1) * d2r; dp <- (lat2 - lat1) * d2r
    a <- sin(dp / 2)^2 + cos(lat1 * d2r) * cos(lat2 * d2r) * sin(dl / 2)^2
    2 * r * asin(pmin(1, sqrt(a)))
  }
  d_m <- hav_m(-179.9, 0, 179.9, 0)
  oracle <- exp(-0.5 * (d_m / 10000)^2)
  k1 <- fastesm:::kde_bias_cpp(-179.9, 0, 179.9, 0, 10000, TRUE)
  k2 <- fastesm:::kde_bias_bucket_exact_cpp(-179.9, 0, 179.9, 0, 10000, TRUE)
  expect_equal(k1, oracle, tolerance = 1e-10)
  expect_equal(k2, oracle, tolerance = 1e-10)

  # Poleward neighbour within 4*bw_m at high latitude and near-boundary meridian distance
  d_pole <- hav_m(0, 65, 44, 72)
  or_pole <- exp(-0.5 * (d_pole / 500000)^2)
  expect_equal(fastesm:::kde_bias_cpp(0, 65, 44, 72, 500000, TRUE), or_pole, tolerance = 1e-10)
  expect_equal(fastesm:::kde_bias_bucket_exact_cpp(0, 65, 44, 72, 500000, TRUE), or_pole, tolerance = 1e-10)

  d_hi <- hav_m(0, 78, 17.35, 79)
  or_hi <- exp(-0.5 * (d_hi / 100000)^2)
  expect_equal(fastesm:::kde_bias_cpp(0, 78, 17.35, 79, 100000, TRUE), or_hi, tolerance = 1e-10)
  expect_equal(fastesm:::kde_bias_bucket_exact_cpp(0, 78, 17.35, 79, 100000, TRUE), or_hi, tolerance = 1e-10)

  lat_edge <- 400000 * 0.9995 / (6371008.8 * pi / 180)
  d_mer <- hav_m(0, 0, 0, lat_edge)
  or_mer <- exp(-0.5 * (d_mer / 100000)^2)
  expect_equal(fastesm:::kde_bias_cpp(0, 0, 0, lat_edge, 100000, TRUE), or_mer, tolerance = 1e-10)
  expect_equal(fastesm:::kde_bias_bucket_exact_cpp(0, 0, 0, lat_edge, 100000, TRUE), or_mer, tolerance = 1e-10)

  # Elastic-net weight scaling invariance at 1e308
  Xe <- matrix(c(-1, 0, 1), 3L, 1L)
  ye <- c(0, 0, 1)
  e1 <- fastesm:::elastic_net_binomial_cpp(Xe, ye, rep(1, 3L), lambda_seq = 0.1)
  e2 <- fastesm:::elastic_net_binomial_cpp(Xe, ye, rep(1e308, 3L), lambda_seq = 0.1)
  expect_equal(as.numeric(e2$beta), as.numeric(e1$beta), tolerance = 1e-12)
  expect_equal(e2$intercept, e1$intercept, tolerance = 1e-12)

  # P2-03: PERMANOVA scale invariance at 1e-10
  Zp <- matrix(c(-2, -1, 1, 2), 4L, 1L)
  p_a <- fastesm:::mahalanobis_permanova_cpp(Zp, c(0L, 0L, 1L, 1L), 9L, 1L, 1L)
  p_b <- fastesm:::mahalanobis_permanova_cpp(Zp * 1e-10, c(0L, 0L, 1L, 1L), 9L, 1L, 1L)
  expect_equal(p_b$F, p_a$F, tolerance = 1e-10)
  expect_equal(p_b$p_value, p_a$p_value)

  # Shape Mahalanobis stops on singular calibration covariance by default,
  # and explicit singular = "pseudoinverse" warns and penalises off-manifold points with Inf
  set.seed(3L)
  cal_s <- data.frame(a = stats::rnorm(300L), b = stats::rnorm(300L))
  cal_s$c <- cal_s$a + cal_s$b + 1e-8 * stats::rnorm(300L)
  proj_off <- data.frame(a = stats::rnorm(20L, 1), b = stats::rnorm(20L, -1))
  proj_off$c <- proj_off$a + proj_off$b + 0.5
  proj_in <- data.frame(a = c(0, 0.5), b = c(0, -0.5), c = c(0, 0))
  expect_error(
    esm_calc_shape(cal_s, proj_off, metric = "mahalanobis"),
    "singular"
  )
  sh_off <- NULL
  expect_warning(
    sh_off <- esm_calc_shape(cal_s, proj_off, metric = "mahalanobis", singular = "pseudoinverse"),
    "singular"
  )
  expect_true(all(is.infinite(sh_off) & sh_off > 0))
  sh_in <- suppressWarnings(
    esm_calc_shape(cal_s, proj_in, metric = "mahalanobis", singular = "pseudoinverse")
  )
  expect_true(all(is.finite(sh_in)))
})
