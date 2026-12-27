test_that("esm_preflight catches sign inversions, zero-variance layers, and unit/scale mismatches", {
  set.seed(810)
  r_cur <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                       crs = "EPSG:3035", nlyrs = 3)
  names(r_cur) <- c("bio2", "slope", "const_var")
  terra::values(r_cur) <- cbind(rnorm(400, -2, 1), runif(400, 0.05, 0.4), rep(7.0, 400))

  # Transfer raster with degrees instead of radians (x57 unit mismatch!)
  r_fut <- terra::rast(r_cur)
  terra::values(r_fut) <- cbind(rnorm(400, 5, 1), runif(400, 3, 25), rep(7.0, 400))

  pf <- esm_preflight(r_cur, scenarios = list(Future = r_fut))
  expect_s3_class(pf, "esm_preflight")
  expect_true("negative_positive_only_var" %in% pf$issues$check)
  expect_true("zero_variance" %in% pf$issues$check)
  expect_true("unit_scale_mismatch" %in% pf$issues$check)
})

test_that("esm_kde_bias, geo_env_km_const PAs, C++17 kNNDM, and spatial_autocor CV work cleanly", {
  set.seed(811)
  r <- terra::rast(nrows = 25, ncols = 25, xmin = 0, xmax = 25000, ymin = 0, ymax = 25000,
                   crs = "EPSG:3035", nlyrs = 2)
  names(r) <- c("bio1", "bio12")
  xs <- rep(seq(500, 24500, by = 1000), times = 25)
  ys <- rep(seq(24500, 500, by = -1000), each = 25)
  terra::values(r) <- cbind(xs / 5000 + rnorm(625, 0, 0.2), ys / 5000 + rnorm(625, 0, 0.2))

  # 1. C++17 KDE target-group bias raster (1T == 2T bit-identical)
  bg_pts <- data.frame(x = rnorm(120, 12000, 4000), y = rnorm(120, 12000, 4000))
  kb1 <- esm_kde_bias(bg_pts, r, bandwidth_m = 4000, n_threads = 1L)
  kb2 <- esm_kde_bias(bg_pts, r, bandwidth_m = 4000, n_threads = 2L)
  expect_s4_class(kb1, "SpatRaster")
  expect_lt(max(abs(terra::values(kb1) - terra::values(kb2)), na.rm = TRUE), 1e-14)
  expect_true(all(terra::values(kb1) > 0, na.rm = TRUE))

  # 2. geo_env_km_const stratified PA sampling
  pres <- data.frame(x = runif(25, 3000, 15000), y = runif(25, 3000, 15000))
  ds_km <- esm_sample_pseudoabs(pres, r, method = "geo_sre_joint_kmeans",
                                min_dist_m = 1000, n_pa = 60L, n_replicates = 2L, seed = 21L)
  expect_s3_class(ds_km, "esm_dataset")
  expect_equal(ds_km$n_pa_per_rep, 60L)

  # 3. C++17 kNNDM CV & spatial_autocor CV
  f_k <- esm_make_folds(ds_km, method = "knndm", k = 5L, n_threads = 2L, seed = 22L)
  expect_s3_class(f_k, "esm_folds")
  expect_true(all(rowSums(!f_k$calib_list[[1L]]) == 1L))

  expect_warning(
    f_sa <- esm_make_folds(ds_km, method = "spatial_autocor", k = 5L, seed = 23L),
    "spatial_autocor fell back to spatial_block"
  )
  expect_s3_class(f_sa, "esm_folds")
  expect_true(all(rowSums(!f_sa$calib_list[[1L]]) == 1L))
})
