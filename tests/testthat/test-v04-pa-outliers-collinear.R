skip_on_cran()

make_v04_raster <- function(nr = 30L, nc = 30L, seed = 42L) {
  set.seed(seed)
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 30000, ymin = 0, ymax = 30000,
                   crs = "EPSG:32634")
  xy <- terra::crds(r, na.rm = FALSE)
  v1 <- (xy[, 1] - 15000) / 10000 + stats::rnorm(nrow(xy), 0, 0.15)
  v2 <- (xy[, 2] - 15000) / 10000 + stats::rnorm(nrow(xy), 0, 0.15)
  v3 <- 0.92 * v1 + stats::rnorm(nrow(xy), 0, 0.15)
  v4 <- stats::rnorm(nrow(xy))
  stk <- c(
    terra::setValues(terra::rast(r), v1),
    terra::setValues(terra::rast(r), v2),
    terra::setValues(terra::rast(r), v3),
    terra::setValues(terra::rast(r), v4)
  )
  names(stk) <- c("bio1", "bio12", "bio1_twin", "noise")
  stk
}

test_that("all v0.4 pseudo-absence strategies & spatial_band folds work deterministically", {
  stk <- make_v04_raster(30L, 30L, seed = 10L)
  set.seed(11L)
  occ <- data.frame(x = stats::runif(18L, 10000, 20000), y = stats::runif(18L, 10000, 20000))

  methods <- c("disk_annulus", "env_kmeans", "sre_env_kmeans",
               "geo_excl_kmeans", "sre_env_grid", "geo_mahal_kmeans", "env_grid_balanced")
  for (m in methods) {
    ds1 <- esm_sample_pseudoabs(
      coords = occ, env_raster = stk, n_pa = 60L, n_replicates = 2L,
      method = m, min_dist_m = 2000, max_dist_m = 12000, seed = 7L
    )
    ds2 <- esm_sample_pseudoabs(
      coords = occ, env_raster = stk, n_pa = 60L, n_replicates = 2L,
      method = m, min_dist_m = 2000, max_dist_m = 12000, seed = 7L
    )
    expect_s3_class(ds1, "esm_dataset")
    expect_identical(ds1$coords$cell, ds2$coords$cell)
    expect_true(all(stats::complete.cases(ds1$env_data)))
    expect_true(ds1$n_pa_per_rep >= 10L)

    if (m == "disk_annulus") {
      p_xy <- as.matrix(ds1$coords[ds1$y == 1L, c("x", "y")])
      a_xy <- as.matrix(ds1$coords[ds1$y == 0L, c("x", "y")])
      min_d <- vapply(seq_len(nrow(a_xy)), function(i) {
        min(sqrt((p_xy[, 1] - a_xy[i, 1])^2 + (p_xy[, 2] - a_xy[i, 2])^2))
      }, numeric(1))
      expect_true(all(min_d >= 2000 - 1e-6))
      expect_true(all(min_d <= 12000 + 1e-6))
    }
  }

  # spatial_band CV folds (lon & lat)
  ds_base <- esm_sample_pseudoabs(coords = occ, env_raster = stk, n_pa = 80L, n_replicates = 1L,
                                  method = "random", seed = 3L)
  fb_lon <- esm_make_folds(ds_base, method = "spatial_band", k = 4L, band_axis = "lon", seed = 1L)
  fb_lat <- esm_make_folds(ds_base, method = "spatial_band", k = 4L, band_axis = "lat", seed = 1L)
  expect_s3_class(fb_lon, "esm_folds")
  expect_s3_class(fb_lat, "esm_folds")
  expect_equal(fb_lon$n_splits, 4L)
  expect_true(all(rowSums(!fb_lon$calib_list[[1L]]) == 1L))
})

test_that("flexsdm-inspired pre- and post-hoc tools work accurately and match 1T==2T", {
  stk <- make_v04_raster(25L, 25L, seed = 21L)
  set.seed(22L)
  df <- data.frame(
    x = c(stats::runif(40L, 5000, 20000), 12000),
    y = c(stats::runif(40L, 5000, 20000), 12000),
    bio1 = c(stats::rnorm(40L, 0, 1), 15.0),
    bio2 = c(stats::rnorm(40L, 0, 1), -12.0)
  )
  cl_out <- esm_clean_env_outliers(df, vars = c("bio1", "bio2"), min_methods = 2L)
  expect_s3_class(cl_out, "esm_env_outliers")
  expect_equal(cl_out$outlier_indices, 41L)
  expect_equal(length(cl_out$clean_indices), 40L)

  # Varela E-space thinning collapses dense duplicate cloud cleanly
  dense_xy <- data.frame(
    x = c(rep(15000, 20L), seq(2000, 28000, length.out = 10L)),
    y = c(rep(15000, 20L), seq(2000, 28000, length.out = 10L))
  )
  th <- esm_thin_env(coords = dense_xy, env_raster = stk[[c("bio1", "bio12")]], nbins = 8L)
  expect_lt(th$n_after, th$n_before)
  expect_gte(th$n_after, 5L)

  # A priori MSDM layers (xy, min, cml, ker) + 1T==2T
  occ <- data.frame(x = c(5000, 15000, 25000), y = c(5000, 15000, 25000))
  m_xy  <- fastesm:::esm_msdm_priori(occ, stk[[1L]], method = "xy",  n_threads = 1L)
  m_min1 <- fastesm:::esm_msdm_priori(occ, stk[[1L]], method = "min", n_threads = 1L)
  m_min2 <- fastesm:::esm_msdm_priori(occ, stk[[1L]], method = "min", n_threads = 2L)
  m_cml <- fastesm:::esm_msdm_priori(occ, stk[[1L]], method = "cml", n_threads = 1L)
  m_ker <- fastesm:::esm_msdm_priori(occ, stk[[1L]], method = "ker", n_threads = 1L)
  expect_equal(terra::nlyr(m_xy), 2L)
  expect_equal(max(abs(terra::values(m_min1) - terra::values(m_min2)), na.rm = TRUE), 0.0)
  expect_true(all(terra::values(m_cml, mat = FALSE) >= 0 & terra::values(m_cml, mat = FALSE) <= 1, na.rm = TRUE))
  expect_true(all(terra::values(m_ker, mat = FALSE) >= 0 & terra::values(m_ker, mat = FALSE) <= 1, na.rm = TRUE))

  # Extrapolation truncation (0 and NA)
  r_suit  <- terra::setValues(terra::rast(stk[[1L]]), stats::runif(terra::ncell(stk)))
  r_shape <- terra::setValues(terra::rast(stk[[1L]]), seq(0, 200, length.out = terra::ncell(stk)))
  tr_z <- esm_truncate_extrapolation(r_suit, r_shape, threshold = 100, direction = "above", trunc_value = 0)
  tr_n <- esm_truncate_extrapolation(r_suit, r_shape, threshold = 100, direction = "above", trunc_value = NA_real_)
  hi <- terra::values(r_shape, mat = FALSE) > 100
  expect_true(all(terra::values(tr_z, mat = FALSE)[hi] == 0.0))
  expect_true(all(is.na(terra::values(tr_n, mat = FALSE)[hi])))
})

test_that("esm_target_encode, mixed collinear preference_order, and C++17 covsel recover true signal", {
  set.seed(101L)
  n <- 300L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  x1_col <- 0.96 * x1 + stats::rnorm(n, 0, 0.15)
  x3 <- stats::rnorm(n)
  x4 <- stats::rnorm(n)
  cat_twin <- factor(ifelse(x1 > 0.5, "H", ifelse(x1 < -0.5, "L", "M")))
  lin <- 2.2 * x1 - 1.8 * x2
  y <- as.integer(stats::runif(n) < stats::plogis(lin))

  df <- data.frame(x1 = x1, x1_col = x1_col, x2 = x2, x3 = x3, x4 = x4, cat_twin = cat_twin)

  # Strict LOO target encoding zero-leakage check (even prior p0 is LOO!)
  te1 <- fastesm:::esm_target_encode(df, y, cols = "cat_twin", smoothing = 5.0, loo = TRUE)
  y_flip <- y; y_flip[1L] <- 1L - y_flip[1L]
  te2 <- fastesm:::esm_target_encode(df, y_flip, cols = "cat_twin", smoothing = 5.0, loo = TRUE)
  expect_equal(te1$data$cat_twin[1L], te2$data$cat_twin[1L], tolerance = 1e-12)

  # Mixed-type pruning with explicit preference_order retains preferred x1 over x1_col & cat_twin
  vs_exp <- esm_select_predictors(
    df, method = "vif_only", cor_max = 0.7, cor_mixed = TRUE,
    preference_order = c("x1", "x2", "x3", "x4", "x1_col", "cat_twin")
  )
  expect_true("x1" %in% vs_exp$selected_vars)
  expect_false("x1_col" %in% vs_exp$selected_vars)
  expect_false("cat_twin" %in% vs_exp$selected_vars)

  # Build synthetic esm_dataset to test preference_order = "auto_cv" and method = "enet_rf_consensus"
  pa_tab <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = stats::runif(n), y = stats::runif(n), cell = seq_len(n)),
    env_data = df[, c("x1", "x1_col", "x2", "x3", "x4")],
    y = y, pa_table = pa_tab, n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L),
    n_replicates = 1L, accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")

  vs_auto <- esm_select_predictors(ds, method = "vif_only", cor_max = 0.7,
                                   preference_order = "auto_cv", seed = 5L)
  expect_true(!is.null(vs_auto$preference_scores))
  expect_true(vs_auto$preference_scores[["x1"]] > vs_auto$preference_scores[["x3"]])

  # Two-stage covsel (C++17 elastic-net + ranger consensus) cleanly prioritizes x1 & x2 over x3 & x4
  vs_cov1 <- esm_select_predictors(ds, method = "enet_rf_consensus", cor_max = 0.7,
                                   preference_order = "auto_cv", consensus_max_vars = 2L,
                                   num_trees = 150L, seed = 9L)
  vs_cov2 <- esm_select_predictors(ds, method = "enet_rf_consensus", cor_max = 0.7,
                                   preference_order = "auto_cv", consensus_max_vars = 2L,
                                   num_trees = 150L, seed = 9L)
  expect_identical(vs_cov1$selected_vars, vs_cov2$selected_vars)
  expect_true(all(c("x1", "x2") %in% vs_cov1$selected_vars) ||
              all(c("x1_col", "x2") %in% vs_cov1$selected_vars))
  expect_s3_class(vs_cov1$consensus_scores, "data.frame")
})
