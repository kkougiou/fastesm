test_that("fastesm_simd_info reports runtime CPUID flags", {
  si <- fastesm_simd_info()
  expect_true(is.logical(si))
  expect_true(all(c("openmp", "avx2", "fma", "popcnt", "bmi2", "simd_dispatch") %in% names(si)))
})

test_that("esm_kde_bias exact spatial-bucket matches brute-force <= 1e-12 and grid_fast correlates r > 0.99", {
  set.seed(401)
  r <- terra::rast(nrows = 60, ncols = 80, xmin = 0, xmax = 80000, ymin = 0, ymax = 60000, crs = "EPSG:32634")
  vals <- rep(1.0, terra::ncell(r))
  vals[sample.int(terra::ncell(r), 300)] <- NA_real_
  terra::values(r) <- vals

  bg <- data.frame(
    x = c(rnorm(300, 25000, 7000), rnorm(200, 58000, 8000)),
    y = c(rnorm(300, 22000, 7000), rnorm(200, 42000, 6000))
  )
  bg <- bg[bg$x > 0 & bg$x < 80000 & bg$y > 0 & bg$y < 60000, ]

  # Compare exact spatial-bucket against v0.2 brute-force C++ kernel directly
  vc <- which(!is.na(vals))
  qxy <- terra::xyFromCell(r, vc)
  d_brute <- fastesm:::kde_bias_cpp(qxy[, 1], qxy[, 2], bg$x, bg$y, 5000, FALSE, 2L)
  d_buck1 <- fastesm:::kde_bias_bucket_exact_cpp(qxy[, 1], qxy[, 2], bg$x, bg$y, 5000, FALSE, 1L)
  d_buck2 <- fastesm:::kde_bias_bucket_exact_cpp(qxy[, 1], qxy[, 2], bg$x, bg$y, 5000, FALSE, 2L)
  expect_equal(d_buck1, d_brute, tolerance = 1e-12)
  expect_equal(d_buck1, d_buck2, tolerance = 1e-14)

  # High-level esm_kde_bias: grid_fast vs exact
  r_fast  <- esm_kde_bias(bg, r, bandwidth_m = 5000, method = "grid_fast", n_threads = 2L)
  r_exact <- esm_kde_bias(bg, r, bandwidth_m = 5000, method = "exact",     n_threads = 2L)
  vf <- terra::values(r_fast,  mat = FALSE)[vc]
  ve <- terra::values(r_exact, mat = FALSE)[vc]
  expect_true(all(is.na(terra::values(r_fast, mat = FALSE)[-vc])))
  expect_gt(stats::cor(vf, ve), 0.99)
})

test_that("esm_calc_shape lazy XPtr self-heals across saveRDS and matches v0.2 KD-tree to <= 1e-12", {
  set.seed(402)
  cal <- matrix(rnorm(300 * 4), 300, 4)
  colnames(cal) <- paste0("b", 1:4)
  cal[, 4] <- 5.0 # zero-SD column edge case!

  nr <- 500L; nc <- 5L
  p_list <- lapply(1:4, function(j) {
    m <- matrix(rnorm(nr * nc), nr, nc)
    m[, 2] <- m[, 1] # identical duplicate scenario!
    colnames(m) <- paste0("S", 1:nc)
    m
  })
  names(p_list) <- colnames(cal)
  p_list$b4[] <- 5.0 # match constant calibration column (REQ-013)
  p_list$b4[7, 3] <- NA_real_ # NA in zero-SD variable must propagate!
  p_list$b4[12, 3] <- 99.0 # departure on constant calibration column must yield Inf

  ce <- new.env(parent = emptyenv())
  s1 <- esm_calc_shape(cal, p_list, n_threads = 1L, cache_env = ce)
  s2 <- esm_calc_shape(cal, p_list, n_threads = 2L, cache_env = ce)
  expect_true(fastesm:::shape_xptr_valid_cpp(ce$xptr))
  expect_equal(s1, s2, tolerance = 1e-14)
  expect_true(is.na(s1[7, 3]))
  expect_true(is.infinite(s1[12, 3]) && s1[12, 3] > 0)
  expect_equal(s1[, 1], s1[, 2], tolerance = 1e-15)

  # Serialize & deserialize cache_env -> XPtr becomes NULL and must self-heal transparently!
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(ce, tmp)
  ce2 <- readRDS(tmp)
  expect_false(fastesm:::shape_xptr_valid_cpp(ce2$xptr))
  s3 <- esm_calc_shape(cal, p_list, n_threads = 2L, cache_env = ce2)
  expect_true(fastesm:::shape_xptr_valid_cpp(ce2$xptr))
  expect_equal(s1, s3, tolerance = 1e-14)

  # Exact parity with legacy shape_kdtree_cpp on scenario 1
  sc1 <- cbind(p_list$b1[, 1], p_list$b2[, 1], p_list$b3[, 1], p_list$b4[, 1])
  mu <- colMeans(cal); sds <- apply(cal, 2, stats::sd)
  cal_z <- sweep(cal, 2, mu, "-"); cal_z[, 1:3] <- sweep(cal_z[, 1:3], 2, sds[1:3], "/"); cal_z[, 4] <- 0
  pz <- sweep(sc1, 2, mu, "-"); pz[, 1:3] <- sweep(pz[, 1:3], 2, sds[1:3], "/"); pz[, 4] <- 0
  bs <- mean(sqrt(rowSums(cal_z^2)))
  ref1 <- fastesm:::shape_kdtree_cpp(cal_z, pz, bs, 1L)
  expect_equal(as.numeric(s1[, 1]), ref1, tolerance = 1e-12)
})

test_that("esm_fit and esm_select_predictors(ffs) n_workers = 2L is bit-identical to n_workers = 1L", {
  skip_on_cran()
  set.seed(403)
  n <- 90L
  df <- data.frame(v1 = rnorm(n), v2 = rnorm(n), v3 = rnorm(n), v4 = rnorm(n))
  y  <- as.integer(df$v1 + 0.8 * df$v2 + rnorm(n, 0, 0.5) > 0)
  ds <- structure(list(
    coords = data.frame(x = runif(n), y = runif(n), cell = seq_len(n)),
    env_data = df, y = y,
    pa_table = matrix(TRUE, n, 1L, dimnames = list(NULL, "PA1")),
    n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L), n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 4L, seed = 11L)

  f1 <- esm_fit(ds, folds = fl, num_trees = 60L, cv_num_trees = 40L, n_workers = 1L, seed = 7L)
  f2 <- esm_fit(ds, folds = fl, num_trees = 60L, cv_num_trees = 40L, n_workers = 2L, seed = 7L)
  expect_identical(f1$oof_ens, f2$oof_ens)
  expect_identical(f1$pair_weights, f2$pair_weights)
  expect_true(is.environment(f1$shape_cache_env))

  vs1 <- esm_select_predictors(ds, method = "ffs", folds = fl, num_trees = 50L, n_workers = 1L, seed = 5L)
  vs2 <- esm_select_predictors(ds, method = "ffs", folds = fl, num_trees = 50L, n_workers = 2L, seed = 5L)
  expect_identical(vs1$selected_vars, vs2$selected_vars)
  expect_identical(vs1$ffs_trace, vs2$ffs_trace)
})
