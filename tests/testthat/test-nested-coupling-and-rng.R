skip_on_cran()

test_that("N-SDM bilinear & nearest covariate coupling match between training and projection", {
  skip_if_not_installed("ranger")

  # Construct coarse 2x2 global grid (res = 2000 m) with sharp threshold step:
  # Left column (x = 1000): x1 = 0 (suit = 0); Right column (x = 3000): x1 = 10 (suit = 1)
  r_glob <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000,
                        crs = "EPSG:3035", nlyrs = 2)
  names(r_glob) <- c("g1", "g2")
  terra::values(r_glob[[1]]) <- c(0, 10, 0, 10)
  terra::values(r_glob[[2]]) <- c(1, 1, 2, 2)

  # Fine 4x4 regional grid (res = 1000 m, cell centres at x = 500, 1500, 2500, 3500 -> offset between coarse centres!)
  r_reg <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000,
                       crs = "EPSG:3035", nlyrs = 2)
  names(r_reg) <- c("r1", "r2")
  terra::values(r_reg[[1]]) <- seq_len(16L)
  terra::values(r_reg[[2]]) <- rev(seq_len(16L))

  # Global calibration dataset on far-away coordinates (zero cell overlap with regional coords
  # so we test pure interpolation-order invariance without OOF cell substitution!)
  set.seed(11L)
  g_xy <- data.frame(x = rep(-50000, 40L) + seq_len(40L) * 10, y = rep(-50000, 40L))
  g_y  <- c(rep(0L, 20L), rep(1L, 20L))
  g_env <- data.frame(
    g1 = c(stats::runif(20L, 0, 2.5), stats::runif(20L, 7.5, 10)),
    g2 = stats::runif(40L, 0.5, 2.5)
  )
  ds_g <- structure(list(
    y = g_y, coords = g_xy, env_data = g_env,
    pa_table = matrix(TRUE, nrow = 40L, ncol = 1L, dimnames = list(NULL, "PA1")),
    provenance = list(crs = "EPSG:3035", is_lonlat = FALSE, linear_unit_m = 1.0)
  ), class = "esm_dataset")

  # Regional calibration points directly at the 16 fine-grid cell centres
  reg_xy <- as.data.frame(terra::xyFromCell(r_reg, seq_len(16L)))
  ds_r <- structure(list(
    y = rep(c(0L, 1L), 8L),
    coords = reg_xy,
    env_data = as.data.frame(terra::values(r_reg)),
    pa_table = matrix(TRUE, nrow = 16L, ncol = 1L, dimnames = list(NULL, "PA1")),
    provenance = list(crs = "EPSG:3035", is_lonlat = FALSE, linear_unit_m = 1.0)
  ), class = "esm_dataset")

  fg <- esm_make_folds(ds_g, method = "stratified_kfold", k = 4L, seed = 1L)
  fr <- esm_make_folds(ds_r, method = "stratified_kfold", k = 4L, seed = 2L)

  for (rmeth in c("bilinear", "near")) {
    nf <- esm_fit_nested(
      global_dataset = ds_g, regional_dataset = ds_r,
      global_vars = c("g1", "g2"), regional_vars = c("r1", "r2"),
      global_env_raster = r_glob,
      global_folds = fg, regional_folds = fr,
      coupling = "covariate", resample_method = rmeth,
      fit_args = list(num_trees = 50L, min_node_size = 2L,
                      shape_vars = "all_selected", weighting = "equal"),
      n_threads = 1L, seed = 42L
    )
    expect_true("oof_coverage_complete" %in% names(nf$provenance))
    expect_true(isTRUE(nf$provenance$oof_coverage_complete))
    expect_false("oof_leak_free" %in% names(nf$provenance))

    # Extract training-side nsdm_global_suit injected into regional_fit
    expect_true("nsdm_global_suit" %in% colnames(nf$regional_fit$cal_env))
    train_cov <- as.numeric(nf$regional_fit$cal_env[, "nsdm_global_suit"])
    expect_length(train_cov, 16L)
    expect_true(all(is.finite(train_cov)))

    # Compute projection-side global_pred exactly as esm_project_nested() does
    proj_n <- esm_project_nested(nf, global_env = r_glob, regional_env = r_reg, n_threads = 1L)
    proj_cov <- as.numeric(terra::values(proj_n$global_pred, mat = FALSE))
    expect_length(proj_cov, 16L)
    expect_true(all(is.finite(proj_cov)))

    # Training-side and projection-side covariates MUST agree across all 16 fine-grid centres!
    expect_lt(max(abs(train_cov - proj_cov)), 1e-6)
  }
})

test_that("held-out fold label mutation leaves fold OOF predictions strictly invariant", {
  skip_if_not_installed("ranger")

  set.seed(303L)
  n <- 60L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  x3 <- stats::rnorm(n)
  # Strong deterministic signal with balanced classes so all bivariate pairs have positive Somers' D
  y0 <- as.integer((1.8 * x1 - 1.2 * x2 + 0.3 * x3) > 0)
  if (sum(y0 == 1L) < 20L || sum(y0 == 0L) < 20L) {
    y0 <- as.integer(rank(1.8 * x1 - 1.2 * x2) > (n / 2L))
  }

  xy <- data.frame(x = seq_len(n) * 100, y = seq_len(n) * 50)
  env <- data.frame(x1 = x1, x2 = x2, x3 = x3)
  pa  <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))

  ds0 <- structure(list(
    y = y0, coords = xy, env_data = env, pa_table = pa,
    provenance = list(crs = "EPSG:3035", is_lonlat = FALSE, linear_unit_m = 1.0)
  ), class = "esm_dataset")
  folds <- esm_make_folds(ds0, method = "stratified_kfold", k = 4L, seed = 9L)

  # Identify rows held out in fold 1
  st <- folds$calib_list[[1L]]
  te_f1 <- which(!st[, 1L])
  expect_gt(length(te_f1), 4L)

  # Flip labels STRICTLY inside held-out fold 1
  y1 <- y0
  y1[te_f1] <- 1L - y1[te_f1]
  ds1 <- ds0
  ds1$y <- y1

  # With equal weights, both base-model OOF matrix and combined oof_ens on fold 1 must be bit-identical
  f0_eq <- esm_fit(ds0, vars = c("x1", "x2", "x3"), folds = folds,
                   weighting = "equal", num_trees = 40L, min_node_size = 3L,
                   n_threads = 1L, seed = 55L)
  f1_eq <- esm_fit(ds1, vars = c("x1", "x2", "x3"), folds = folds,
                   weighting = "equal", num_trees = 40L, min_node_size = 3L,
                   n_threads = 1L, seed = 55L)
  expect_identical(f0_eq$oof_by_rep[[1L]]$oof_mat[te_f1, , drop = FALSE],
                   f1_eq$oof_by_rep[[1L]]$oof_mat[te_f1, , drop = FALSE])
  expect_identical(f0_eq$oof_ens[te_f1], f1_eq$oof_ens[te_f1])

  # Even with Somers' D weighting (pooled OOF weights), base-model OOF predictions on fold 1 stay invariant
  f0_sd <- esm_fit(ds0, vars = c("x1", "x2", "x3"), folds = folds,
                   weighting = "somers_d", num_trees = 40L, min_node_size = 3L,
                   n_threads = 1L, seed = 55L)
  f1_sd <- esm_fit(ds1, vars = c("x1", "x2", "x3"), folds = folds,
                   weighting = "somers_d", num_trees = 40L, min_node_size = 3L,
                   n_threads = 1L, seed = 55L)
  expect_identical(f0_sd$oof_by_rep[[1L]]$oof_mat[te_f1, , drop = FALSE],
                   f1_sd$oof_by_rep[[1L]]$oof_mat[te_f1, , drop = FALSE])
})

test_that("deterministic fastesm C++ exports never create or mutate .Random.seed", {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  invisible(fastesm_has_openmp())
  invisible(fastesm_simd_info())

  cal <- matrix(seq(0, 1, length.out = 40), nrow = 20L, ncol = 2L)
  prj <- matrix(seq(0.1, 1.2, length.out = 30), nrow = 15L, ncol = 2L)
  sh <- esm_calc_shape(cal, prj, n_threads = 1L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  expect_equal(length(sh), 15L)

  set.seed(777L)
  snap <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  invisible(esm_calc_shape(cal, prj, n_threads = 1L))
  invisible(esm_proc(bg_pred = seq(0, 1, length.out = 200), test_pred = seq(0.6, 0.99, length.out = 20),
                     n_iter = 49L, seed = 42L, n_threads = 1L))
  expect_identical(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE), snap)
})

test_that("cube species index rejects > .Machine$integer.max cleanly", {
  td <- tempfile("cube_idx_")
  shard_dir <- file.path(td, "shards")
  cube_dir  <- file.path(td, "cube")
  dir.create(shard_dir, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)

  sh <- esm_shard_alloc(16L)
  sh <- esm_shard_fill_chunk(sh, rep(c(1L, 0L), 8L), cell_offset_0 = 0)
  shard_path <- file.path(shard_dir, "sp1.bin")
  esm_shard_write(sh, shard_path)

  st <- data.frame(species = "sp1", regime = "R1", scenario = "S1",
                   shard_path = shard_path, stringsAsFactors = FALSE)
  gmeta <- list(nrow = 4L, ncol = 4L, ext = c(0, 400, 0, 400), crs = "EPSG:3035",
                valid_cells = seq_len(16L), cell_area_km2 = rep(1.0, 16L))
  cb <- esm_cube_merge(cube_dir, st, gmeta, data.frame(species = "sp1", stringsAsFactors = FALSE))

  for (bv in list(NA_real_, Inf, -Inf, 1.5, 0, -1, 3e9, .Machine$integer.max + 10)) {
    expect_no_warning(expect_error(esm_cube_slice(cb, "R1", "S1", species = bv)))
    expect_no_warning(expect_error(esm_cube_richness(cb, "R1", "S1", species = bv)))
  }
})

test_that("v0.5.2 M4 regression: parallel esm_fit(n_workers = 2L) respects 3-state buffered CV identically to serial", {
  skip_on_cran()
  skip_on_cran()
  skip_if_not_installed("ranger")

  set.seed(404L)
  n <- 80L
  xy <- data.frame(x = stats::runif(n, 0, 10000), y = stats::runif(n, 0, 10000))
  env <- data.frame(
    x1 = xy$x / 5000 + stats::rnorm(n, 0, 0.3),
    x2 = xy$y / 5000 + stats::rnorm(n, 0, 0.3),
    x3 = stats::rnorm(n)
  )
  y <- as.integer((env$x1 - 0.8 * env$x2) > 0)
  ds <- structure(list(
    y = y, coords = xy, env_data = env,
    pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
    provenance = list(crs = "EPSG:3035", is_lonlat = FALSE, linear_unit_m = 1.0)
  ), class = "esm_dataset")

  folds_buf <- esm_make_folds(ds, method = "spatial_block", k = 4L, buffer_m = 1500, seed = 7L)
  # Ensure buffer actually excluded at least some rows (-1L state)
  st <- folds_buf$state_list[[1L]]
  expect_true(any(st == -1L))

  f_ser <- esm_fit(ds, vars = c("x1", "x2", "x3"), folds = folds_buf,
                   weighting = "somers_d", num_trees = 40L, min_node_size = 3L,
                   n_workers = 1L, n_threads = 1L, seed = 88L)
  f_par <- esm_fit(ds, vars = c("x1", "x2", "x3"), folds = folds_buf,
                   weighting = "somers_d", num_trees = 40L, min_node_size = 3L,
                   n_workers = 2L, n_threads = 1L, seed = 88L)

  expect_identical(f_ser$oof_ens, f_par$oof_ens)
  expect_identical(f_ser$pair_weights$weight, f_par$pair_weights$weight)
})
