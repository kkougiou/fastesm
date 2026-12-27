skip_on_cran()

test_that("REQ-011: torus shift sampler is uniform over non-identity shifts and handles 1-row grids", {
  # Verify 1-row strip (nr = 1, nc = 12) succeeds without wrapping (0,0) back to identity
  r1 <- terra::rast(nrows = 1L, ncols = 12L, xmin = 0, xmax = 12, ymin = 0, ymax = 1, crs = "EPSG:4326")
  set.seed(6110L)
  env1 <- c(
    terra::setValues(r1, seq(-2, 2, length.out = 12L)),
    terra::setValues(r1, stats::rnorm(12L))
  )
  names(env1) <- c("x1", "x2")
  xy1 <- terra::xyFromCell(r1, seq_len(12L))
  occ1 <- c(1L, 1L, 1L, 1L, rep(0L, 8L))
  ds1 <- structure(
    list(
      coords = data.frame(x = xy1[, 1L], y = xy1[, 2L]),
      env_data = as.data.frame(terra::values(env1)),
      y = occ1,
      pa_table = matrix(TRUE, nrow = 12L, ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = 4L, n_replicates = 1L, accessible_area = NULL,
      provenance = list(is_lonlat = TRUE)
    ),
    class = "esm_dataset"
  )
  folds1 <- esm_make_folds(ds1, method = "stratified_kfold", k = 2L, seed = 6110L)
  fit1 <- suppressWarnings(esm_fit(ds1, vars = c("x1", "x2"), folds = folds1, algorithm = "glm",
                                   n_threads = 1L, seed = 6110L))
  nt1 <- suppressWarnings(esm_null_test(
    ds1, obs_fit = fit1, n_rep = 8L, method = "torus", env_raster = env1,
    partition_mode = "empirical_folds", n_workers = 1L, seed = 6111L
  ))
  expect_s3_class(nt1, "esm_null_test")
  expect_true(all(nt1$null_dist$accepted))

  # Source-level chi-square uniformity check on the exact non-identity shift draw formula
  set.seed(6112L)
  nr <- 4L; nc <- 4L; n_draws <- 150000L
  k_s <- sample.int(nr * nc - 1L, n_draws, replace = TRUE)
  dr <- k_s %/% nc
  dc <- k_s %% nc
  expect_false(any(dr == 0L & dc == 0L))
  tab <- table(paste(dr, dc, sep = ","))
  expect_identical(length(tab), nr * nc - 1L)
  expect_lt(max(abs(as.numeric(tab) / n_draws - 1 / (nr * nc - 1))), 0.004)

  # 1x1 degenerate grid errors cleanly (cannot draw non-identity torus shift or null pool)
  r_deg <- terra::rast(nrows = 1L, ncols = 1L, xmin = 0, xmax = 1, ymin = 0, ymax = 1, crs = "EPSG:4326")
  env_deg <- c(terra::setValues(r_deg, 1), terra::setValues(r_deg, 2))
  names(env_deg) <- c("x1", "x2")
  expect_error(
    esm_null_test(
      ds1, obs_fit = fit1, n_rep = 2L, method = "torus", env_raster = env_deg,
      partition_mode = "empirical_folds", n_workers = 1L, seed = 6113L
    ),
    "too few"
  )
})

test_that("REQ-012: esm_shapley and esm_explain_shift expose bandwidth_ratio and log_density that detect extrapolation", {
  set.seed(6120L)
  n <- 160L
  x1 <- stats::rnorm(n)
  x2 <- 0.85 * x1 + sqrt(1 - 0.85^2) * stats::rnorm(n)
  x3 <- stats::rnorm(n)
  occ <- as.integer(stats::runif(n) < stats::plogis(1.2 * x1 - 0.8 * x2 + 0.6 * x1 * x2 + 0.3 * x3))
  if (sum(occ) < 30L) occ[order(x1 - x2, decreasing = TRUE)[1:35]] <- 1L
  ds <- structure(
    list(
      coords = data.frame(x = stats::runif(n, 20, 24), y = stats::runif(n, 36.5, 40)),
      env_data = data.frame(x1 = x1, x2 = x2, x3 = x3),
      y = occ,
      pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = sum(occ == 1L), n_replicates = 1L, accessible_area = NULL,
      provenance = list(is_lonlat = TRUE)
    ),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 6120L)
  fit_glm <- esm_fit(ds, vars = c("x1", "x2", "x3"), folds = folds, algorithm = "glm",
                     n_threads = 1L, seed = 6120L)
  bg <- ds$env_data
  qs <- data.frame(x1 = c(0, 5, 50, 1e6), x2 = c(0, 0, 0, 0), x3 = c(0, 0, 0, 0))

  sh <- esm_shapley(fit_glm, bg, newdata = qs, type = "conditional",
                    cond_method = "kde", n_threads = 1L)
  expect_true(all(c("ess", "cond_bandwidth_ratio", "cond_log_density") %in% names(sh)))
  expect_gt(sh$ess[4L, "x1"], 159.0)
  expect_true(all(diff(sh$cond_bandwidth_ratio[, "x1"]) > 0))
  expect_true(all(diff(sh$cond_log_density[, "x1"]) < 0))
  expect_gt(sh$cond_bandwidth_ratio[4L, "x1"], 1e5)
  expect_lt(sh$cond_log_density[4L, "x1"], -1e9)

  # esm_explain_shift paired diagnostics + raster parity
  pres <- data.frame(x1 = c(0, 0, 0, 0), x2 = c(0, 0, 0, 0), x3 = c(0, 0, 0, 0))
  sh_shift <- esm_explain_shift(fit_glm, present_env = pres, future_env = qs,
                                background = bg, cond_method = "kde", n_threads = 1L)
  expect_true(all(c("ess_min", "cond_bandwidth_ratio_max", "cond_log_density_min") %in% names(sh_shift)))
  expect_equal(sh_shift$cond_bandwidth_ratio_max,
               apply(sh$cond_bandwidth_ratio, 1L, max, na.rm = TRUE), tolerance = 1e-12)
  expect_equal(sh_shift$cond_log_density_min,
               apply(sh$cond_log_density, 1L, min, na.rm = TRUE), tolerance = 1e-12)
  expect_gt(sh_shift$cond_bandwidth_ratio_max[4L], 1e5)
  expect_lt(sh_shift$cond_log_density_min[4L], -1e9)

  # SpatRaster parity for esm_explain_shift
  r0 <- terra::rast(nrows = 2L, ncols = 2L, xmin = 0, xmax = 2, ymin = 0, ymax = 2, crs = "EPSG:4326")
  mk_r <- function(d) {
    s <- c(terra::setValues(r0, d$x1), terra::setValues(r0, d$x2), terra::setValues(r0, d$x3))
    names(s) <- c("x1", "x2", "x3")
    s
  }
  sh_shift_r <- esm_explain_shift(fit_glm, present_env = mk_r(pres), future_env = mk_r(qs),
                                  background = bg, cond_method = "kde", n_threads = 1L)
  expect_equal(as.numeric(terra::values(sh_shift_r$cond_bandwidth_ratio_max)),
               as.numeric(sh_shift$cond_bandwidth_ratio_max), tolerance = 1e-12)
  expect_equal(as.numeric(terra::values(sh_shift_r$cond_log_density_min)),
               as.numeric(sh_shift$cond_log_density_min), tolerance = 1e-12)
})

test_that("REQ-013: esm_calc_shape flags departures on constant calibration axes as Inf", {
  cal <- cbind(a = seq(-1, 1, length.out = 40L), b = sin(seq_len(40L)), constant = 0.0)
  proj <- rbind(cal[1L, ], cal[1L, ])
  proj[2L, "constant"] <- 1e6

  sh_euc <- esm_calc_shape(cal, proj, metric = "euclidean", n_threads = 1L)
  expect_equal(sh_euc[1L], 0.0, tolerance = 1e-12)
  expect_true(is.infinite(sh_euc[2L]) && sh_euc[2L] > 0)

  sh_mah <- esm_calc_shape(cal, proj, metric = "mahalanobis", n_threads = 1L)
  expect_equal(sh_mah[1L], 0.0, tolerance = 1e-12)
  expect_true(is.infinite(sh_mah[2L]) && sh_mah[2L] > 0)
})

test_that("REQ-015 & REQ-016: dispersal limits, suitability Inf, KDE bandwidth, and native bounds are validated", {
  # Dispersal constrain rejects NA, NaN, negative limits; allows explicit Inf
  s_mat <- matrix(c(1L, 0L, 0L, 0L, 1L, 0L, 0L, 1L), nrow = 4L, ncol = 2L)
  slices_ok <- list(slices_mat = s_mat, nrow = 2L, ncol = 2L, dx_row_m = c(100, 100), dy_m = 100)

  expect_error(esm_dispersal_constrain(slices_ok, max_dist_m = NA_real_), "max_dist_m")
  expect_error(esm_dispersal_constrain(slices_ok, max_dist_m = NaN), "max_dist_m")
  expect_error(esm_dispersal_constrain(slices_ok, max_dist_m = -1), "max_dist_m")
  expect_error(esm_dispersal_constrain(slices_ok, max_dist_m = -Inf), "max_dist_m")
  res_inf <- esm_dispersal_constrain(slices_ok, max_dist_m = Inf, n_threads = 1L)
  expect_identical(as.integer(res_inf$slices_mat[, 2L]), c(1L, 0L, 0L, 1L))

  # Short dx_row_m and invalid dimensions rejected
  slices_bad_dx <- list(slices_mat = s_mat, nrow = 2L, ncol = 2L, dx_row_m = c(100, -5), dy_m = 100)
  expect_error(esm_dispersal_constrain(slices_bad_dx, max_dist_m = 50), "dx_row_m")
  expect_error(
    dispersal_step_edt_cpp(s_mat, 2L, 2L, c(100), 100, 50),
    "dx_row_m"
  )
  expect_error(
    dispersal_step_edt_cpp(s_mat, 2L, 2L, c(100, 100), 100, -1),
    "max_dist_m_steps"
  )

  # Inf suitability rejected in esm_simulate_dispersal
  r_init <- terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 300, ymin = 0, ymax = 300, crs = "EPSG:32634")
  terra::values(r_init) <- c(1, rep(0, 8L))
  r_suit <- terra::rast(r_init)
  terra::values(r_suit) <- c(0.8, Inf, rep(0.5, 7L))
  expect_error(
    esm_simulate_dispersal(r_init, r_suit, engine = "radial_maturity", steps_per_period = 2L, n_reps = 2L),
    "infinite"
  )

  # Non-finite / non-positive bandwidth rejected in esm_kde_bias and native KDE entry points
  bg_xy <- data.frame(x = c(50, 150, 250), y = c(50, 150, 250))
  expect_error(esm_kde_bias(bg_xy, r_init, bandwidth_m = Inf), "bandwidth_m")
  expect_error(esm_kde_bias(bg_xy, r_init, bandwidth_m = -10), "bandwidth_m")
  expect_error(esm_kde_bias(bg_xy, r_init, bandwidth_m = NA_real_), "bandwidth_m")
  expect_error(
    kde_bias_grid_fast_cpp(c(1, 2), c(1, 2), 2L, 2L, 0, 2, 0, 2, c(100), 100, 50, rep(TRUE, 4L)),
    "dx_row_m"
  )
  expect_error(
    kde_bias_bucket_exact_cpp(c(1, 2), c(1), c(1, 2), c(1, 2), 50, FALSE),
    "identical lengths"
  )

  # kNNDM and cube native bounds
  expect_error(
    knndm_score_candidates_cpp(c(1, 2), c(1), c(1, 2), c(1, 2), matrix(1L, 2L, 1L), FALSE),
    "tr_y"
  )
  expect_error(cube_read_species_cpp("nonexistent.bin", -5, 2L, 1L), "n_valid_cells")
  expect_error(cube_richness_cpp("nonexistent.bin", Inf, 2L), "n_valid_cells")
})
