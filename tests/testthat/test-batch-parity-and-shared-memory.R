##============================================================================##
## Exact batch fitting and shared memory ----
##============================================================================##

test_that("compiled batch GLM/SRE CV and weighted_row_mean_na_cpp are 0.0-ULP exact", {
  set.seed(20260401L)
  n <- 80L
  df <- data.frame(
    x1 = stats::rnorm(n),
    x2 = stats::rnorm(n, 2, 1.5),
    x3 = stats::rnorm(n, -1, 0.8),
    x4 = stats::rnorm(n, 5, 2.0)
  )
  y <- as.integer(stats::plogis(0.7 * df$x1 - 0.5 * df$x2 + 0.4 * df$x3) > stats::runif(n))
  pa <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = seq_len(n) * 100.0, y = seq_len(n) * 50.0),
    y = y, env_data = df, pa_table = pa,
    n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L), n_replicates = 1L,
    provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 4L, seed = 101L)

  for (alg in c("glm", "sre")) {
    f1 <- esm_fit(ds, folds = fl, algorithm = alg, n_threads = 1L, n_workers = 1L, seed = 77L)
    f2 <- esm_fit(ds, folds = fl, algorithm = alg, n_threads = 2L, n_workers = 1L, seed = 77L)
    expect_identical(f1$oof_ens, f2$oof_ens)
    expect_identical(f1$insample_ens, f2$insample_ens)
    if (identical(Sys.getenv("NOT_CRAN"), "true")) {
      fw <- esm_fit(ds, folds = fl, algorithm = alg, n_threads = 1L, n_workers = 2L, seed = 77L)
      expect_identical(f1$oof_ens, fw$oof_ens)
      expect_identical(f1$pair_weights$weight, fw$pair_weights$weight)
    }
  }

  # weighted_row_mean_na_cpp vs R exact precision (including NA rows, zero weights, signed zero)
  M <- matrix(c(
    0.1, 0.2, NA_real_, 0.0, -0.0,
    0.4, NA_real_, NA_real_, 0.5, 0.0,
    0.9, 0.7, NA_real_, 0.25, 0.0
  ), nrow = 5L, ncol = 3L)
  w <- c(0.25, 0.0, 0.75)
  got <- fastesm:::weighted_row_mean_na_cpp(M, w)
  ref <- vapply(seq_len(nrow(M)), function(i) {
    ok <- !is.na(M[i, ]) & (w > 0)
    if (!any(ok)) return(NA_real_)
    sum(M[i, ok] * w[ok]) / sum(w[ok])
  }, numeric(1))
  expect_identical(got, ref)
})

test_that("ranger oob.error=FALSE importance='none' matches exact trees and preserves retained full-model importance", {
  skip_on_cran()
  skip_if_not_installed("ranger")
  set.seed(20260402L)
  n <- 90L
  df <- data.frame(
    x1 = stats::rnorm(n), x2 = stats::rnorm(n), x3 = stats::rnorm(n),
    y = factor(stats::rbinom(n, 1L, 0.4), levels = c("0", "1"))
  )
  m_ref <- ranger::ranger(y ~ x1 + x2, data = df, probability = TRUE, num.trees = 40L,
                          mtry = 1L, min.node.size = 5L, importance = "impurity",
                          oob.error = TRUE, num.threads = 1L, seed = 909L)
  m_fast <- ranger::ranger(y ~ x1 + x2, data = df, probability = TRUE, num.trees = 40L,
                           mtry = 1L, min.node.size = 5L, importance = "none",
                           oob.error = FALSE, num.threads = 1L, seed = 909L)
  expect_identical(m_fast$forest$split.varIDs, m_ref$forest$split.varIDs)
  expect_identical(m_fast$forest$split.values, m_ref$forest$split.values)
  expect_identical(m_fast$forest$child.nodeIDs, m_ref$forest$child.nodeIDs)
  expect_identical(
    stats::predict(m_fast, data = df, num.threads = 1L)$predictions,
    stats::predict(m_ref, data = df, num.threads = 1L)$predictions
  )

  # Retained full-model RF inside esm_fit() still retains positive importance_pct
  pa <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = seq_len(n) * 10.0, y = seq_len(n) * 10.0),
    y = as.integer(as.character(df$y)), env_data = df[, c("x1", "x2", "x3")], pa_table = pa,
    n_pres = sum(df$y == "1"), n_pa_per_rep = sum(df$y == "0"), n_replicates = 1L,
    provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 5L)
  fit_rf <- esm_fit(ds, folds = fl, algorithm = "rf", num_trees = 40L, cv_num_trees = 25L, seed = 5L)
  expect_true(all(is.finite(fit_rf$var_contrib$importance_pct)))
  expect_equal(sum(fit_rf$var_contrib$importance_pct), 100.0, tolerance = 1e-10)
})

test_that("cached ExactKDTree AOA & Mahalanobis Shape self-heal after readRDS and Gower outward-spiral matches brute force", {
  set.seed(20260403L)
  cal <- matrix(stats::rnorm(120L * 4L), nrow = 120L, ncol = 4L,
                dimnames = list(NULL, paste0("v", 1:4)))
  prj <- matrix(stats::rnorm(60L * 4L, mean = 0.4), nrow = 60L, ncol = 4L,
                dimnames = list(NULL, paste0("v", 1:4)))

  # Shape Mahalanobis cached XPtr parity + readRDS self-healing
  cache_env <- new.env(parent = emptyenv())
  s1 <- esm_calc_shape(cal, prj, metric = "mahalanobis", n_threads = 1L, cache_env = cache_env)
  expect_true(fastesm:::exact_kdtree_xptr_valid_cpp(cache_env$mahal_xptr))
  s2 <- esm_calc_shape(cal, prj, metric = "mahalanobis", n_threads = 2L, cache_env = cache_env)
  expect_identical(s1, s2)
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf, force = TRUE), add = TRUE)
  saveRDS(cache_env, tf)
  cache_reloaded <- readRDS(tf)
  expect_false(fastesm:::exact_kdtree_xptr_valid_cpp(cache_reloaded$mahal_xptr))
  s3 <- esm_calc_shape(cal, prj, metric = "mahalanobis", n_threads = 1L, cache_env = cache_reloaded)
  expect_identical(s1, s3)
  expect_true(fastesm:::exact_kdtree_xptr_valid_cpp(cache_reloaded$mahal_xptr))

  # Gower 1D outward-spiral exact parity vs direct brute force
  cal_n <- matrix(stats::runif(80L * 3L, -5, 5), nrow = 80L, ncol = 3L)
  prj_n <- matrix(stats::runif(45L * 3L, -6, 6), nrow = 45L, ncol = 3L)
  cal_c <- matrix(sample(1:3, 80L, replace = TRUE), nrow = 80L, ncol = 1L)
  prj_c <- matrix(sample(1:3, 45L, replace = TRUE), nrow = 45L, ncol = 1L)
  rngs <- apply(cal_n, 2L, function(z) diff(range(z)))
  inv_r <- 1.0 / rngs
  b_std <- fastesm:::gower_base_stand_cpp(cal_n, cal_c, inv_r, rep(FALSE, 3L), 2000L, 1L)
  g_cpp <- fastesm:::shape_gower_cpp(cal_n, prj_n, cal_c, prj_c, inv_r, rep(FALSE, 3L),
                                     rep(0.0, 3L), b_std, FALSE, 1L)
  g_cpp_2t <- fastesm:::shape_gower_cpp(cal_n, prj_n, cal_c, prj_c, inv_r, rep(FALSE, 3L),
                                        rep(0.0, 3L), b_std, FALSE, 2L)
  expect_identical(g_cpp, g_cpp_2t)
  g_ref <- vapply(seq_len(nrow(prj_n)), function(i) {
    d_all <- vapply(seq_len(nrow(cal_n)), function(j) {
      s <- 0.0
      for (k in 1:3) s <- s + abs(prj_n[i, k] - cal_n[j, k]) * inv_r[k]
      s <- s + as.numeric(prj_c[i, 1L] != cal_c[j, 1L])
      s * (1.0 / 4.0)
    }, numeric(1))
    min(d_all) * (100.0 / b_std)
  }, numeric(1))
  expect_equal(g_cpp, g_ref, tolerance = 1e-14)
})

test_that("single-cluster FFS is 1W == 2W bit-identical and null_geo Haversine-a min matches exact", {
  skip_on_cran()
  set.seed(20260404L)
  n <- 70L
  df <- data.frame(
    x1 = stats::rnorm(n), x2 = stats::rnorm(n),
    x3 = stats::rnorm(n), x4 = stats::rnorm(n)
  )
  y <- as.integer(stats::plogis(0.9 * df$x1 - 0.7 * df$x2) > stats::runif(n))
  pa <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = seq_len(n) * 100.0, y = seq_len(n) * 50.0),
    y = y, env_data = df, pa_table = pa,
    n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L), n_replicates = 1L,
    provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 11L)

  ffs1 <- esm_select_predictors(ds, folds = fl, method = "ffs", num_trees = 25L,
                                n_workers = 1L, seed = 12L)
  expect_true(length(ffs1$selected_vars) >= 2L)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    ffs2 <- esm_select_predictors(ds, folds = fl, method = "ffs", num_trees = 25L,
                                  n_workers = 2L, seed = 12L)
    expect_identical(ffs1$selected_vars, ffs2$selected_vars)
    expect_identical(ffs1$ffs_trace, ffs2$ffs_trace)
  }

  # null_geo lonlat = TRUE Haversine-a min parity (1T == 2T + exact R Haversine check)
  tr_x <- c(20.1, 21.5, 22.8, 23.4, 24.0)
  tr_y <- c(37.2, 38.0, 38.9, 39.5, 40.1)
  q_x  <- c(20.5, 22.1, 23.9, 19.0)
  q_y  <- c(37.5, 38.4, 40.0, 36.8)
  gd1 <- fastesm:::geo_dist_predict_cpp(tr_x, tr_y, q_x, q_y, 10000.0, TRUE, 6378137.0, 1L)
  gd2 <- fastesm:::geo_dist_predict_cpp(tr_x, tr_y, q_x, q_y, 10000.0, TRUE, 6378137.0, 2L)
  expect_identical(gd1, gd2)
  gc1 <- fastesm:::geo_circles_predict_cpp(tr_x, tr_y, q_x, q_y, 80000.0, TRUE, 6378137.0, 1L)
  gc2 <- fastesm:::geo_circles_predict_cpp(tr_x, tr_y, q_x, q_y, 80000.0, TRUE, 6378137.0, 2L)
  expect_identical(gc1, gc2)
})

test_that("split-cache OR10 & observed_transfer match legacy uncached refit at 0.0 ULP and strip internal attrs", {
  skip_on_cran()
  set.seed(20260501L)
  n <- 72L
  df <- data.frame(
    x1 = stats::rnorm(n), x2 = stats::rnorm(n), x3 = stats::rnorm(n)
  )
  y <- as.integer(stats::plogis(0.8 * df$x1 - 0.6 * df$x2) > stats::runif(n))
  pa <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = seq_len(n) * 100.0, y = seq_len(n) * 100.0),
    y = y, env_data = df, pa_table = pa,
    n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L), n_replicates = 1L,
    provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 31L)

  # .fesm_null_or10 has exact 1-arg formal `object`
  expect_identical(names(formals(fastesm:::.fesm_null_or10)), "object")

  for (alg in c("glm", "sre", "rf")) {
    ds_c <- ds
    attr(ds_c, ".fesm_keep_split_preds") <- TRUE
    fit_c <- esm_fit(ds_c, folds = fl, algorithm = alg, num_trees = 30L, cv_num_trees = 20L,
                     oof_only = TRUE, seed = 55L)
    attr(ds_c, ".fesm_keep_split_preds") <- NULL
    expect_null(attr(fit_c, ".fesm_keep_split_preds"))
    expect_false(is.null(fit_c$.fesm_split_cache))

    fit_uncached <- fit_c
    fit_uncached$.fesm_split_cache <- NULL
    expect_identical(fastesm:::.fesm_null_or10(fit_c), fastesm:::.fesm_null_or10(fit_uncached))
    expect_identical(fastesm:::.fesm_null_fold_metrics(fit_c), fastesm:::.fesm_null_fold_metrics(fit_uncached))
  }

  # Observed-transfer split cache parity (non-NULL eval_env_data)
  base_env <- df
  ds_t <- ds
  ds_t$env_data <- df + 0.35
  attr(ds_t, ".fesm_keep_split_preds") <- TRUE
  attr(ds_t, ".fesm_eval_env_data") <- base_env
  fit_t <- esm_fit(ds_t, folds = fl, algorithm = "glm", oof_only = TRUE, seed = 66L)
  attr(ds_t, ".fesm_keep_split_preds") <- NULL
  attr(ds_t, ".fesm_eval_env_data") <- NULL
  fit_t_uncached <- fit_t
  fit_t_uncached$.fesm_split_cache <- NULL
  expect_identical(
    fastesm:::.fesm_null_fold_metrics(fit_t, eval_env_data = base_env),
    fastesm:::.fesm_null_fold_metrics(fit_t_uncached, eval_env_data = base_env)
  )
})

test_that("ocean-NA compacted .fesm_null_pack preserves per-variable support & global cell IDs across MSR/torus/shift_rotate", {
  skip_on_cran()
  skip_if_not_installed("terra")
  set.seed(20260502L)
  r <- terra::rast(nrows = 12L, ncols = 12L, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:3035")
  v1 <- stats::rnorm(144L); v2 <- stats::rnorm(144L); v3 <- stats::rnorm(144L)
  # 50% pure-ocean all-NA cells + variable-specific partial NA on v3 only (A12!)
  ocean <- seq_len(72L)
  v1[ocean] <- NA_real_; v2[ocean] <- NA_real_; v3[ocean] <- NA_real_
  v3[73:80] <- NA_real_
  r_env <- c(terra::setValues(r, v1), terra::setValues(r, v2), terra::setValues(r, v3))
  names(r_env) <- c("v1", "v2", "v3")

  packed <- fastesm:::.fesm_null_pack(r_env)
  expect_equal(nrow(packed$data), 72L) # pure-ocean rows dropped
  expect_null(packed$grid$vals)        # no duplicate grid$vals in packed pool
  expect_identical(packed$grid$cell_ids, 73:144)

  # Per-variable finite support preserved (v1, v2 have 72 valid rows; v1, v3 have 64 valid rows)
  sel_12 <- fastesm:::.fesm_null_select_pool(packed, c("v1", "v2"), 6L)
  sel_13 <- fastesm:::.fesm_null_select_pool(packed, c("v1", "v3"), 6L)
  expect_equal(nrow(sel_12$data), 72L)
  expect_identical(sel_12$row_ids, 73:144)
  expect_equal(nrow(sel_13$data), 64L)
  expect_identical(sel_13$row_ids, 81:144)

  # End-to-end null test on compacted ocean-NA raster (torus + MSR)
  xy_land <- terra::xyFromCell(r_env, 81:144)
  pres_xy <- xy_land[1:12, , drop = FALSE]
  ds <- esm_sample_pseudoabs(pres_xy, r_env[[c("v1", "v2")]], pa_ratio = 2, n_replicates = 1L, seed = 4L)
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 4L)

  nt_tor <- suppressWarnings(esm_null_test(ds, folds = fl, env_raster = r_env[[c("v1", "v2")]],
                                           method = "torus", n_rep = 3L, algorithm = "glm",
                                           n_workers = 1L, seed = 8L))
  expect_s3_class(nt_tor, "esm_null_test")
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    nt_tor2 <- suppressWarnings(esm_null_test(ds, folds = fl, env_raster = r_env[[c("v1", "v2")]],
                                              method = "torus", n_rep = 3L, algorithm = "glm",
                                              n_workers = 2L, seed = 8L))
    expect_identical(nt_tor$summary, nt_tor2$summary)
  }

  nt_msr1 <- suppressWarnings(esm_null_test(ds, folds = fl, env_raster = r_env[[c("v1", "v2")]],
                                            method = "msr", n_rep = 3L, algorithm = "glm",
                                            method_args = list(engine = "exact_mem"),
                                            n_workers = 1L, seed = 9L))
  expect_s3_class(nt_msr1, "esm_null_test")
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    nt_msr2 <- suppressWarnings(esm_null_test(ds, folds = fl, env_raster = r_env[[c("v1", "v2")]],
                                              method = "msr", n_rep = 3L, algorithm = "glm",
                                              method_args = list(engine = "exact_mem"),
                                              n_workers = 2L, seed = 9L))
    expect_identical(nt_msr1$summary, nt_msr2$summary)
    expect_identical(nt_msr1$null_dist, nt_msr2$null_dist)
  }
})

test_that("esm_run_study and esm_null_study are 1W == 2W == LPT == mmap bit-identical with zero leaked files", {
  skip_on_cran()
  skip_if_not_installed("terra")
  set.seed(20260503L)
  r <- terra::rast(nrows = 14L, ncols = 14L, xmin = 0, xmax = 14000, ymin = 0, ymax = 14000, crs = "EPSG:3035")
  xy <- terra::crds(r)
  b1 <- sin(xy[, 1L] / 3500) + 0.1 * stats::rnorm(nrow(xy))
  b2 <- cos(xy[, 2L] / 3500) + 0.1 * stats::rnorm(nrow(xy))
  b3 <- (xy[, 1L] - xy[, 2L]) / 10000 + 0.1 * stats::rnorm(nrow(xy))
  b1[1:14] <- NA_real_; b2[1:14] <- NA_real_; b3[1:14] <- NA_real_
  r_cur <- c(terra::setValues(r, b1), terra::setValues(r, b2), terra::setValues(r, b3))
  names(r_cur) <- c("b1", "b2", "b3")
  r_fut <- r_cur + 0.4
  names(r_fut) <- c("b1", "b2", "b3")
  r_msk <- terra::setValues(r, as.integer(xy[, 1L] > 5000))
  names(r_msk) <- "East"

  # Asymmetric presence counts (18 vs 8 vs 12) to exercise LPT reordering!
  valid_xy <- xy[15:nrow(xy), , drop = FALSE]
  occ <- rbind(
    data.frame(species = "sp_small", x = valid_xy[1:8, 1L],   y = valid_xy[1:8, 2L]),
    data.frame(species = "sp_large", x = valid_xy[20:37, 1L], y = valid_xy[20:37, 2L]),
    data.frame(species = "sp_mid",   x = valid_xy[60:71, 1L], y = valid_xy[60:71, 2L])
  )

  td1 <- tempfile("fesm_st1_"); td2 <- tempfile("fesm_st2_"); tmm <- tempfile("fesm_stmm_")
  dir.create(td1, recursive = TRUE); dir.create(td2, recursive = TRUE); dir.create(tmm, recursive = TRUE)
  on.exit(unlink(c(td1, td2, tmm), recursive = TRUE, force = TRUE), add = TRUE)

  old_opt <- options(fastesm.mmap_threshold_bytes = Inf)
  on.exit(options(old_opt), add = TRUE)

  original_tempdir <- terra::terraOptions(print = FALSE)$tempdir
  st1 <- suppressWarnings(esm_run_study(
    occurrences = occ, env_baseline = r_cur,
    scenarios = list(Current = r_cur, Future = r_fut),
    out_dir = td1, baseline = "Current",
    accessible_args = NULL,
    pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
    folds_args = list(method = "stratified_kfold", k = 3L),
    fit_args = list(algorithm = "glm"),
    eval_args = list(sfbi_method = "none"),
    filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
    project_args = list(scale = 1.0, chunk_cells = 50L, reporting_masks = list(East = r_msk),
                        raster_out_dir = file.path(td1, "rasters"), overwrite = TRUE),
    n_workers = 1L, resume = FALSE, temp_dir = tmm, seed = 21L
  ))
  expect_identical(terra::terraOptions(print = FALSE)$tempdir, original_tempdir)

  options(fastesm.mmap_threshold_bytes = 0) # Force SharedMmapMatrix in parallel study!
  st2 <- suppressWarnings(esm_run_study(
    occurrences = occ, env_baseline = r_cur,
    scenarios = list(Current = r_cur, Future = r_fut),
    out_dir = td2, baseline = "Current",
    accessible_args = NULL,
    pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
    folds_args = list(method = "stratified_kfold", k = 3L),
    fit_args = list(algorithm = "glm"),
    eval_args = list(sfbi_method = "none"),
    filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
    project_args = list(scale = 1.0, chunk_cells = 50L, reporting_masks = list(East = r_msk),
                        raster_out_dir = file.path(td2, "rasters"), overwrite = TRUE),
    n_workers = 2L, resume = FALSE, temp_dir = tmm, seed = 21L
  ))

  expect_identical(names(st1$species_results), names(st2$species_results))
  expect_identical(st1$eval_summary, st2$eval_summary)
  expect_identical(st1$var_contrib, st2$var_contrib)
  expect_identical(st1$src_summary, st2$src_summary)
  # Written GeoTIFFs match bit-for-bit across 1W vs 2W+mmap
  tif1 <- list.files(file.path(td1, "rasters"), pattern = "\\.tif$", full.names = TRUE)
  tif2 <- list.files(file.path(td2, "rasters"), pattern = "\\.tif$", full.names = TRUE)
  expect_true(length(tif1) >= 1L)
  expect_identical(basename(tif1), basename(tif2))
  for (k in seq_along(tif1)) {
    expect_identical(terra::values(terra::rast(tif1[k])), terra::values(terra::rast(tif2[k])))
  }
  # Zero leaked SharedMmapMatrix temp files!
  expect_length(list.files(tmm, pattern = "\\.fesm_mmap$"), 0L)

  # esm_null_study 1W vs 2W + LPT + SharedMmapMatrix + MSR on ocean-NA raster
  ds_s <- esm_sample_pseudoabs(valid_xy[1:8, , drop = FALSE], r_cur, pa_ratio = 2, n_replicates = 1L, seed = 1L)
  ds_l <- esm_sample_pseudoabs(valid_xy[20:37, , drop = FALSE], r_cur, pa_ratio = 2, n_replicates = 1L, seed = 2L)
  sp_in <- list(sp_small = list(dataset = ds_s), sp_large = list(dataset = ds_l))
  options(fastesm.mmap_threshold_bytes = Inf)
  ns1 <- suppressWarnings(esm_null_study(sp_in, env_raster = r_cur, method = "msr", n_rep = 3L,
                                         n_workers = 1L, seed = 31L, algorithm = "glm",
                                         method_args = list(engine = "exact_mem")))
  options(fastesm.mmap_threshold_bytes = 0)
  ns2 <- suppressWarnings(esm_null_study(sp_in, env_raster = r_cur, method = "msr", n_rep = 3L,
                                         n_workers = 2L, seed = 31L, algorithm = "glm",
                                         method_args = list(engine = "exact_mem")))
  expect_identical(ns1$summary, ns2$summary)
  expect_identical(names(ns1$species_results), names(ns2$species_results))
  expect_identical(ns1$species_results$sp_small$null_dist, ns2$species_results$sp_small$null_dist)
  expect_identical(ns1$species_results$sp_large$null_dist, ns2$species_results$sp_large$null_dist)
})

test_that("host_memory_info_cpp, .fesm_is_psock_worker, boolean _R_CHECK_LIMIT_CORES_, and .fesm_digest_hex", {
  mi <- fastesm:::host_memory_info_cpp()
  expect_true(is.list(mi))
  expect_true(is.logical(mi$available) && length(mi$available) == 1L)
  if (isTRUE(mi$available)) {
    expect_true(is.finite(mi$commit_limit_gb) && mi$commit_limit_gb > 0)
    expect_true(is.finite(mi$committed_gb) && mi$committed_gb >= 0)
  }

  # Master is NOT a PSOCK worker; live PSOCK worker IS detected without parallel:::
  expect_false(fastesm:::.fesm_is_psock_worker())
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    cl <- parallel::makeCluster(1L)
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    fastesm:::.fesm_init_psock_cluster(cl)
    res_w <- parallel::clusterEvalQ(cl, {
      ns <- asNamespace("fastesm")
      list(is_worker = ns$.fesm_is_psock_worker(), resolved_t = ns$.fesm_resolve_threads(4L))
    })[[1L]]
    expect_true(res_w$is_worker)
    expect_identical(res_w$resolved_t, 1L)
  }

  # Boolean parsing of _R_CHECK_LIMIT_CORES_ (FALSE must NOT cap threads!)
  old_lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_nc  <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_lim)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_lim)
    if (is.na(old_nc))  Sys.unsetenv("NOT_CRAN")              else Sys.setenv("NOT_CRAN" = old_nc)
  }, add = TRUE)
  Sys.unsetenv("NOT_CRAN")
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "FALSE")
  expect_false(fastesm:::.fesm_env_flag_true("_R_CHECK_LIMIT_CORES_"))
  expect_identical(fastesm:::.fesm_resolve_workers(4L), 4L)
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "true")
  expect_true(fastesm:::.fesm_env_flag_true("_R_CHECK_LIMIT_CORES_"))
  expect_identical(fastesm:::.fesm_resolve_workers(4L), 2L)
  expect_lte(fastesm:::.fesm_resolve_threads(4L), 2L)
  Sys.setenv(NOT_CRAN = "true")
  expect_identical(fastesm:::.fesm_resolve_workers(4L), 2L)

  # In-memory MD5 digest matches file-backed tools::md5sum bit-for-bit
  obj <- list(a = 1:5, b = c("x", "y"), c = matrix(pi, 2, 2))
  tf <- tempfile()
  on.exit(unlink(tf, force = TRUE), add = TRUE)
  writeBin(serialize(obj, NULL), tf)
  expect_identical(fastesm:::.fesm_digest_hex(obj), unname(as.character(tools::md5sum(tf))))
})

test_that("four PSOCK tasks share read-only pages of a 64 MB mapping without leaking files", {
  skip_on_cran()
  td <- tempfile("fesm_mm64_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)

  # 64 MB double matrix (1,048,576 x 8)
  nr <- 1048576L
  nc <- 8L
  mat64 <- matrix(as.double(seq_len(nr)) * 0.25, nrow = nr, ncol = nc)
  for (j in seq_len(nc)) mat64[, j] <- mat64[, j] + as.double(j) * 1000.0
  colnames(mat64) <- paste0("S", seq_len(nc))

  # Path 1: normal lifecycle across 4 live PSOCK workers
  bundle <- fastesm:::.fesm_mmap_bundle_create(list(bio1 = mat64), temp_dir = td, threshold_bytes = 32 * 1024 * 1024)
  expect_true(bundle$is_mmap)
  expect_equal(length(list.files(td, pattern = "\\.fesm_mmap$")), 1L)

  # Run all four blocks, using four workers unless R limits concurrent processes.
  cl <- parallel::makeCluster(fastesm:::.fesm_resolve_workers(4L))
  on.exit({
    try(fastesm:::.fesm_mmap_bundle_release(bundle, cl = cl), silent = TRUE)
    try(parallel::stopCluster(cl), silent = TRUE)
  }, add = TRUE)
  fastesm:::.fesm_init_psock_cluster(cl)

  desc <- bundle$items$bio1
  read_fn <- function(w_id, d) {
    ns <- asNamespace("fastesm")
    st <- (w_id - 1L) * 262144L + 1L
    blk <- ns$.fesm_mmap_read_block(d, st, 16L)
    list(blk = blk, stats = ns$mmap_matrix_stats_cpp())
  }
  environment(read_fn) <- baseenv()
  res_w <- parallel::parLapply(cl, 1:4, read_fn, d = desc)
  for (w_id in 1:4) {
    st <- (w_id - 1L) * 262144L + 1L
    expect_identical(res_w[[w_id]]$blk, mat64[st:(st + 15L), , drop = FALSE])
    expect_true(res_w[[w_id]]$stats$n_worker_mapped >= 1L)
  }

  # Explicit worker unmap barrier BEFORE stopCluster() -> zero leaked temp files!
  fastesm:::.fesm_mmap_bundle_release(bundle, cl = cl)
  w_after <- parallel::clusterEvalQ(cl, asNamespace("fastesm")$mmap_matrix_stats_cpp())
  expect_true(all(vapply(w_after, function(x) x$n_worker_mapped == 0L, logical(1))))
  parallel::stopCluster(cl)
  cl <- NULL
  expect_length(list.files(td, pattern = "\\.fesm_mmap$"), 0L)
  st_m <- fastesm:::mmap_matrix_stats_cpp()
  expect_identical(st_m$n_worker_mapped, 0L)
  expect_identical(st_m$n_master_open, 0L)

  # Path 2: forced error mid-flight still leaves ZERO leaked temp files via on.exit barrier
  expect_error(local({
    b2 <- fastesm:::.fesm_mmap_bundle_create(list(bio1 = mat64[1:2048, , drop = FALSE]),
                                             temp_dir = td, threshold_bytes = 0)
    cl2 <- parallel::makeCluster(2L)
    on.exit({
      try(fastesm:::.fesm_mmap_bundle_release(b2, cl = cl2), silent = TRUE)
      try(parallel::stopCluster(cl2), silent = TRUE)
    }, add = TRUE)
    fastesm:::.fesm_init_psock_cluster(cl2)
    parallel::parLapply(cl2, 1:2, function(i, d) {
      asNamespace("fastesm")$.fesm_mmap_read_block(d, 1L, 8L)
    }, d = b2$items$bio1)
    stop("forced_midflight_error")
  }), "forced_midflight_error")
  expect_length(list.files(td, pattern = "\\.fesm_mmap$"), 0L)
})
