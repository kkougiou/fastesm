test_that("esm_rangebreak_test (linear, blob, 4-contrast ribbon, two_flank_gap, esm_geo, 1T==2T)", {
  expect_true(utils::packageVersion("fastesm") >= "1.2.0")

  # Sharp environmental barrier at x = 10000 (west cold/wet, east hot/dry)
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(10)
  v1 <- ifelse(xy[, 1] < 10000, 0.0, 5.0) + stats::rnorm(nrow(xy), 0, 0.25)
  v2 <- ifelse(xy[, 1] < 10000, 5.0, 0.0) + 1.5 * (xy[, 2] / 20000) + stats::rnorm(nrow(xy), 0, 0.25)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2))
  names(stk) <- c("tmean", "prec")

  # Unequal abundance n1 = 20 != n2 = 14 packed right against the sharp x = 10000 barrier
  occ1 <- data.frame(x = stats::runif(20, 1000, 9800),  y = stats::runif(20, 1000, 19000))
  occ2 <- data.frame(x = stats::runif(14, 10200, 19000), y = stats::runif(14, 1000, 19000))
  occr <- data.frame(x = stats::runif(10, 9300, 10700),  y = stats::runif(10, 1000, 19000))

  # 1. linear with random side reversal + 1T == 2T + barrier detection
  rb1 <- esm_rangebreak_test(occ1, occ2, stk, type = "linear", n_rep = 59L, seed = 42L, n_threads = 1L)
  rb2 <- esm_rangebreak_test(occ1, occ2, stk, type = "linear", n_rep = 59L, seed = 42L, n_threads = 2L)
  expect_s3_class(rb1, "esm_rangebreak")
  expect_identical(rb1$null_dist, rb2$null_dist)
  expect_lt(rb1$summary$obs_D[1L], 0.15)
  expect_lt(rb1$summary$obs_D[1L], rb1$summary$null_D_mean[1L])
  expect_lt(rb1$summary$p_D_lower[1L], 0.15)
  # Random side labeling flips roughly half the replicates (strictly >0 and <1)
  expect_gt(rb1$retention$side_flip_prop, 0.1)
  expect_lt(rb1$retention$side_flip_prop, 0.9)

  # 2. blob with observed seed & random asc/desc
  rbb <- esm_rangebreak_test(occ1, occ2, stk, type = "blob", n_rep = 19L, seed = 43L)
  expect_equal(nrow(rbb$summary), 1L)
  expect_equal(rbb$retention$n_accepted, 19L)

  # 3. ribbon requires occ_ribbon and produces all 4 ENMTools contrasts!
  expect_error(esm_rangebreak_test(occ1, occ2, stk, type = "ribbon"), "occ_ribbon")
  rbr <- esm_rangebreak_test(occ1, occ2, stk, type = "ribbon", occ_ribbon = occr,
                             ribbon_width = 0.25, n_rep = 15L, seed = 44L)
  expect_identical(rbr$summary$contrast, c("sp1_sp2", "sp1_ribbon", "sp2_ribbon", "outside_ribbon"))

  # 4. two_flank_gap works without occ_ribbon
  rbg <- esm_rangebreak_test(occ1, occ2, stk, type = "two_flank_gap",
                             ribbon_width = 0.20, n_rep = 10L, seed = 45L)
  expect_equal(nrow(rbg$summary), 1L)

  # 5. esm_geo space smoke test
  rbe <- esm_rangebreak_test(occ1, occ2, stk, type = "linear", space = "esm_geo",
                             n_rep = 5L, seed = 46L)
  expect_true(is.finite(rbe$summary$obs_D[1L]))
})

test_that("MVE outlier-masking witness, 8D ellipsoid QMC <= 0.01, and 1T==2T", {
  # 1D outlier-masking witness: (0, 1, 2, 9, 20) with h = 3 (level = 0.60)!
  # Empirical-Mahalanobis trimming FAILS (keeps {1,2,9}, center 4.0);
  # TRUE h-subset MVE finds {0,1,2} with EXACT center = 1.0!
  x_witness <- matrix(c(0, 1, 2, 9, 20), ncol = 1L)
  x_clean   <- matrix(c(0, 1, 2, 1.5, 0.5), ncol = 1L)
  eo_w <- esm_ellipsoid_overlap(x_witness, x_clean, method = "mve", level = 0.60, n_qmc = 4096L, seed = 1L)
  expect_equal(eo_w$ellipsoid1$center_orig, 1.0, tolerance = 1e-10)
  expect_identical(sort(eo_w$ellipsoid1$h_subset), c(1L, 2L, 3L))

  # 3D outlier-masking witness (20 clean cluster + 5 extreme masked outliers)
  set.seed(101)
  c1 <- cbind(stats::rnorm(20, 0, 0.5), stats::rnorm(20, 0, 0.5), stats::rnorm(20, 0, 0.5))
  c1_out <- rbind(c1, cbind(c(8, 12, 16, 20, 25), c(8, 12, 16, 20, 25), c(8, 12, 16, 20, 25)))
  c2 <- cbind(stats::rnorm(20, 0.2, 0.5), stats::rnorm(20, 0.2, 0.5), stats::rnorm(20, 0.2, 0.5))
  eo_mve <- esm_ellipsoid_overlap(c1_out, c2, method = "mve", level = 0.75, n_qmc = 4096L, seed = 2L)
  eo_mcd <- esm_ellipsoid_overlap(c1_out, c2, method = "mcd", level = 0.75, n_qmc = 4096L, seed = 2L)
  # Both robust MVE and MCD centers remain near (0,0,0), completely uncorrupted by outliers!
  expect_lt(max(abs(eo_mve$ellipsoid1$center_orig)), 0.8)
  expect_lt(max(abs(eo_mcd$ellipsoid1$center_orig)), 0.8)

  # Exact analytical 8D nested sphere overlap via inside-smaller-ellipsoid scrambled QMC!
  # E1 = ball of radius R1 = 1 centered at 0; E2 = ball of radius R2 = 1.2 centered at 0 (E1 strictly inside E2!)
  # Analytical: vol_intersect = V1, contain_1_in_2 = 1.0, Jaccard = (1 / 1.2)^8!
  d8 <- 8L
  mu0 <- rep(0.0, d8)
  q8 <- stats::qchisq(0.95, df = d8)
  S1 <- diag(d8) / q8          # so q8 * S1 = I_8 -> radius 1.0
  S2 <- (1.2^2) * diag(d8) / q8 # radius 1.2
  qmc1 <- fastesm:::ellipsoid_overlap_qmc_cpp(mu0, S1, mu0, S2, q_chi2 = q8,
                                              n_qmc = 16384L, r_scr = 8L, seed = 7L, n_threads = 1L)
  qmc2 <- fastesm:::ellipsoid_overlap_qmc_cpp(mu0, S1, mu0, S2, q_chi2 = q8,
                                              n_qmc = 16384L, r_scr = 8L, seed = 7L, n_threads = 2L)
  expect_identical(qmc1, qmc2)
  expect_equal(qmc1$contain_1_in_2, 1.0, tolerance = 1e-12)
  expect_equal(qmc1$jaccard, (1.0 / 1.2)^8, tolerance = 1e-10)

  # Analytical 8D half-shifted identical spheres (unit radius balls shifted by delta = 0.6 along axis 1):
  # Exact spherical cap overlap fraction = I_{1 - (delta/2)^2}((d+1)/2, 1/2) = pbeta(1 - 0.3^2, 4.5, 0.5)
  mu_shift <- c(0.6, rep(0.0, d8 - 1L))
  exact_p <- stats::pbeta(1.0 - 0.3^2, (d8 + 1) / 2, 0.5)
  exact_jaccard <- exact_p / (2.0 - exact_p)
  qmc_sh <- fastesm:::ellipsoid_overlap_qmc_cpp(mu0, S1, mu_shift, S1, q_chi2 = q8,
                                                n_qmc = 32768L, r_scr = 8L, seed = 8L, n_threads = 1L)
  expect_lt(abs(qmc_sh$jaccard - exact_jaccard), 0.01)
  expect_true(is.finite(qmc_sh$integration_se) && qmc_sh$integration_se > 0)

  # Background ecological null test separated cleanly from QMC integration_se
  bg_mat <- cbind(stats::rnorm(150, 0, 2), stats::rnorm(150, 0, 2), stats::rnorm(150, 0, 2))
  eo_bg <- esm_ellipsoid_overlap(c1, c2, bg1 = bg_mat, method = "cov", level = 0.95,
                                 n_qmc = 4096L, n_rep = 9L, seed = 5L)
  expect_true(!is.null(eo_bg$null_test))
  expect_equal(eo_bg$null_test$n_valid, 9L)
  expect_true(is.finite(eo_bg$null_test$p_conservatism))
  expect_true(!is.null(attr(eo_bg, "esmverse_meta")))
})

test_that("esm_niche_signal exported, rejects vars='y' and Inf, and 1T==2T", {
  expect_true("esm_niche_signal" %in% getNamespaceExports("fastesm"))

  set.seed(55)
  df <- data.frame(
    y    = c(rep(1L, 15), rep(0L, 60)),
    x    = stats::runif(75),
    bio1 = c(stats::rnorm(15, 3, 0.5), stats::rnorm(60, 0, 1)),
    bio2 = stats::rnorm(75, 0, 1)
  )
  # explicit response, coordinate, or metadata columns (case-insensitive) MUST error loudly!
  expect_error(esm_niche_signal(df, vars = c("y", "bio1")), "response, coordinate, or metadata")
  expect_error(esm_niche_signal(df, vars = c("x", "bio1")), "response, coordinate, or metadata")
  df_meta <- df; df_meta$Lon <- df$x; df_meta$fold <- 1L
  expect_error(esm_niche_signal(df_meta, vars = c("Lon", "bio1")), "response, coordinate, or metadata")
  expect_error(esm_niche_signal(df_meta, vars = c("fold", "bio1")), "response, coordinate, or metadata")

  # Inf values MUST be rejected!
  df_inf <- df; df_inf$bio1[1L] <- Inf
  expect_error(esm_niche_signal(df_inf, vars = c("bio1", "bio2")), "infinite")

  # Clean execution + joint BH columns (M11) + esmverse_meta + 1T == 2T
  ns1 <- esm_niche_signal(df, vars = c("bio1", "bio2"), n_perm = 99L, seed = 9L, n_threads = 1L)
  ns2 <- esm_niche_signal(df, vars = c("bio1", "bio2"), n_perm = 99L, seed = 9L, n_threads = 2L)
  expect_s3_class(ns1, "esm_niche_signal")
  expect_identical(ns1$univariate, ns2$univariate)
  expect_identical(ns1$permanova, ns2$permanova)
  expect_true(all(c("p_mean_bh", "p_sd_bh") %in% names(ns1$univariate)))
  expect_true(is.finite(ns1$permanova$p_value_bh))
  expect_true(ns1$has_signal)
  expect_true(ns1$has_signal_bh)
  expect_true(!is.null(attr(ns1, "esmverse_meta")))

  # small-n MVE uses smooth floor(h_prop*n) capped at n-1 without silent 95%->58% cliff;
  # explicit h_prop = 0.6 still gives strong outlier breakdown resistance, validates h_prop, and reports rank bounds.
  set.seed(123)
  sm1 <- rbind(cbind(stats::rnorm(10, 0, 0.3), stats::rnorm(10, 0, 0.3)), c(12, 12), c(-12, 12)) # n=12, d=2
  sm2 <- cbind(stats::rnorm(12, 0.2, 0.3), stats::rnorm(12, 0.2, 0.3))
  bg_s <- cbind(stats::rnorm(80, 0, 2), stats::rnorm(80, 0, 2))
  eo_sm <- esm_ellipsoid_overlap(sm1, sm2, bg1 = bg_s, method = "mve", level = 0.95,
                                 n_qmc = 2048L, n_rep = 5L, seed = 7L)
  expect_equal(eo_sm$ellipsoid1$h_used, 11L) # smooth min(n-1, floor(0.95*12)) = 11 < 12!
  expect_identical(eo_sm$ellipsoid1$estimator_effective, "mve")
  eo_rob <- esm_ellipsoid_overlap(sm1, sm2, bg1 = bg_s, method = "mve", level = 0.95,
                                  h_prop = 0.6, n_qmc = 2048L, n_rep = 0L, seed = 7L)
  expect_equal(eo_rob$ellipsoid1$h_used, 8L)
  expect_lt(max(abs(eo_rob$ellipsoid1$center_orig)), 0.8) # Uncorrupted by extreme outliers under explicit h_prop!
  expect_true(all(c("n_failed", "p_divergence_low", "p_divergence_high",
                    "p_conservatism_low", "p_conservatism_high") %in% names(eo_sm$null_test)))
  expect_error(esm_ellipsoid_overlap(sm1, sm2, method = "mve", h_prop = 0.2), "0.5, 1")
})
