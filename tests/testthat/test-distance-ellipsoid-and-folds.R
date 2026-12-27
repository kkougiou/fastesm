test_that("planar hypot avoids overflow at 1e160", {
  gd <- fastesm:::geo_dist_predict_cpp(0, 0, 1e160, 0, scale = 1000, is_lonlat = FALSE,
                                       earth_radius_m = 6378137.0, n_threads = 1L)
  expect_true(is.finite(gd$min_dist[1L]))
  expect_equal(gd$min_dist[1L], 1e160)
})

test_that("ellipsoid named axis alignment, MVE full coverage, and QMC provenance", {
  e <- cbind(a = c(-2, -1, 0, 1, 2, 3), b = c(100, 105, 98, 93, 103, 106))
  ov_same <- esm_ellipsoid_overlap(e, e, method = "cov", seed = 1L)
  ov_rev  <- esm_ellipsoid_overlap(e, e[, 2:1], method = "cov", seed = 1L)
  expect_equal(ov_same$overlap$jaccard, 1.0, tolerance = 1e-12)
  expect_equal(ov_rev$overlap$jaccard, 1.0, tolerance = 1e-12)
  expect_error(esm_ellipsoid_overlap(e, cbind(a = e[, 1], c = e[, 2]), method = "cov"), "do not match")

  bg <- cbind(a = seq(-5, 5, length.out = 40), b = seq(85, 115, length.out = 40))
  ov_bg1 <- esm_ellipsoid_overlap(e, e, bg1 = bg, method = "cov", seed = 1L)
  ov_bg2 <- esm_ellipsoid_overlap(e, e[, 2:1], bg1 = bg[, 2:1], method = "cov", seed = 1L)
  expect_equal(ov_bg1$overlap$jaccard, ov_bg2$overlap$jaccard, tolerance = 1e-12)

  x1 <- matrix(c(0, 1, 2, 10))
  v1 <- esm_ellipsoid_overlap(x1, x1, method = "mve", h_prop = 1, seed = 1L)
  expect_equal(v1$ellipsoid1$center_orig[1L], 5.0, tolerance = 1e-12)
  expect_identical(unname(v1$provenance$estimator_effective[1L]), "mve_exact_1d_interval")

  expect_error(esm_ellipsoid_overlap(e, e, method = "mve", h_prop = 1), "Full-coverage|full coverage")
  suppressWarnings(expect_warning(
    vmcd <- esm_ellipsoid_overlap(e, e, method = "mcd", h_prop = 1, seed = 1L),
    "full-sample MCD"
  ))
  expect_identical(unname(vmcd$provenance$estimator_effective[1L]), "mcd_full_sample_cov")

  vq <- esm_ellipsoid_overlap(e, e, method = "cov", n_qmc = 32L, r_scr = 1L, seed = 1L)
  expect_identical(vq$provenance$r_scr, 2L)
  expect_identical(vq$provenance$r_scr_requested, 1L)
  expect_equal(vq$provenance$n_qmc, 128)
  expect_identical(vq$provenance$n_qmc_requested, 32L)
})

test_that("esm_geo_null rejects mismatched observed and geographic CV folds", {
  r <- terra::rast(nrows = 16, ncols = 16, xmin = 0, xmax = 16000, ymin = 0, ymax = 16000, crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  r1 <- terra::setValues(r, xy[, 1] / 16000)
  r2 <- terra::setValues(r, xy[, 2] / 16000)
  env_stack <- c(r1, r2); names(env_stack) <- c("bio1", "bio2")
  set.seed(11)
  pres <- sample(which(xy[, 1] > 8000), 18L)
  occ <- data.frame(x = xy[pres, 1], y = xy[pres, 2])
  ds <- esm_sample_pseudoabs(occ, env_stack, method = "random", n_pa = 50L, n_replicates = 1L, seed = 11L)
  f3 <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  f4 <- esm_make_folds(ds, method = "stratified_kfold", k = 4L, seed = 2L)
  fit3 <- esm_fit(ds, folds = f3, algorithm = "glm", seed = 1L)
  ev3  <- esm_evaluate(fit3)

  g_ok1 <- esm_geo_null(ds, obs_fit = fit3, folds = f3, method = "geo_dist")
  g_ok2 <- esm_geo_null(ds, obs_eval = ev3, folds = f3, method = "geo_dist")
  expect_equal(g_ok1$summary$cAUC, g_ok2$summary$cAUC, tolerance = 1e-12)

  expect_error(esm_geo_null(ds, obs_fit = fit3, folds = f4, method = "geo_dist"), "mismatch")
  expect_error(esm_geo_null(ds, obs_eval = ev3, folds = f4, method = "geo_dist"), "mismatch")
  ev_stripped <- ev3
  ev_stripped$provenance$fold_provenance <- NULL
  expect_error(esm_geo_null(ds, obs_eval = ev_stripped, folds = f3, method = "geo_dist"), "fold provenance")
})

test_that("geo_dist_predict_cpp guard and method alias guard", {
  expect_error(fastesm:::geo_dist_predict_cpp(c(0, 1), c(0), c(0), c(0), 1000, FALSE, 6378137, 1L), "equal length")

  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4, crs = "EPSG:32634")
  terra::values(r) <- seq_len(16L)
  xy4 <- terra::xyFromCell(r, seq_len(16L))
  env_s <- c(terra::setValues(r, xy4[, 1]), terra::setValues(r, xy4[, 2])); names(env_s) <- c("v1", "v2")
  occ4 <- data.frame(x = xy4[1:6, 1], y = xy4[1:6, 2])
  ds4 <- esm_sample_pseudoabs(occ4, env_s, method = "random", n_pa = 8L, n_replicates = 1L, seed = 1L)
  expect_error(esm_null_test(ds4, method = "tangerine", n_rep = 2L, env_raster = env_s), "should be one of")
})
