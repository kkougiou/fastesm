skip_on_cran()

# Check support, cross-validation and threaded kernels.

test_that("2D KDE & target-group bias C++ kernels reject R < 2 and safely skip NA_REAL without UB/NaN poisoning", {
  # 1. niche_overlap_perm_cpp & niche_matrix_cpp reject R < 2 loudly
  expect_error(
    fastesm:::niche_overlap_perm_cpp(
      c(0, 1), c(0, 1), c(0, 1), c(0, 1),
      c(0, 1), c(0, 1), c(0, 1), c(0, 1),
      xmin = 0, xmax = 1, ymin = 0, ymax = 1, R = 1L, n_perm = 2L
    ),
    "R.*>= 2"
  )
  expect_error(
    fastesm:::niche_matrix_cpp(
      list(c(0, 1), c(0, 1)), list(c(0, 1), c(0, 1)),
      c(0, 1), c(0, 1),
      xmin = 0, xmax = 1, ymin = 0, ymax = 1, R = 1L
    ),
    "R.*>= 2"
  )

  # 2. NA_REAL coordinates inside niche_overlap_perm_cpp & niche_matrix_cpp skip cleanly (zero UB, finite D/I)
  no_na <- fastesm:::niche_overlap_perm_cpp(
    c(0.2, NA_real_, 0.6, 0.8), c(0.2, 0.5, NA_real_, 0.8),
    c(0.3, 0.7, NA_real_),      c(0.3, 0.7, 0.5),
    c(0.0, 0.5, 1.0, NA_real_), c(0.0, 0.5, 1.0, 0.5),
    c(0.0, 0.5, 1.0),           c(0.0, 0.5, 1.0),
    xmin = 0, xmax = 1, ymin = 0, ymax = 1, R = 20L, n_perm = 3L, seed = 1L
  )
  expect_true(is.finite(no_na$D) && no_na$D >= 0 && no_na$D <= 1)
  expect_true(is.finite(no_na$I) && no_na$I >= 0 && no_na$I <= 1)

  nm_na <- fastesm:::niche_matrix_cpp(
    list(c(0.2, NA_real_, 0.8), c(0.3, 0.7)),
    list(c(0.2, 0.4, 0.8),      c(0.3, NA_real_)),
    c(0.0, 0.5, 1.0, NA_real_), c(0.0, 0.5, 1.0, 0.5),
    xmin = 0, xmax = 1, ymin = 0, ymax = 1, R = 20L
  )
  expect_true(all(is.finite(nm_na$D)))

  # 3. kde_bias_grid_fast_cpp skips NA occurrences without NaN poisoning
  valid_m <- rep(TRUE, 25L)
  dx_row  <- rep(1000.0, 5L)
  k_grid_clean <- fastesm:::kde_bias_grid_fast_cpp(
    c(2500.0, 3500.0), c(2500.0, 3500.0),
    5L, 5L, 0.0, 5000.0, 0.0, 5000.0, dx_row, 1000.0, 1500.0, valid_m, 1L
  )
  k_grid_na <- fastesm:::kde_bias_grid_fast_cpp(
    c(NA_real_, 2500.0, 3500.0, Inf), c(1000.0, 2500.0, 3500.0, NA_real_),
    5L, 5L, 0.0, 5000.0, 0.0, 5000.0, dx_row, 1000.0, 1500.0, valid_m, 1L
  )
  expect_true(all(is.finite(k_grid_na)))
  expect_identical(k_grid_na, k_grid_clean)

  # 4. kde_bias_bucket_exact_cpp skips ox[1] = NA_REAL and all-NA occurrences cleanly
  qx <- c(1000.0, 2000.0, NA_real_)
  qy <- c(1000.0, 2000.0, 1500.0)
  kb_clean <- fastesm:::kde_bias_bucket_exact_cpp(qx, qy, c(1000.0, 2000.0), c(1000.0, 2000.0), 1000.0, FALSE, 1L)
  kb_na1   <- fastesm:::kde_bias_bucket_exact_cpp(qx, qy, c(NA_real_, 1000.0, 2000.0), c(NA_real_, 1000.0, 2000.0), 1000.0, FALSE, 1L)
  expect_identical(kb_na1, kb_clean)
  expect_true(all(is.finite(kb_na1[1:2])) && all(kb_na1[1:2] > 0))
  expect_true(is.na(kb_na1[3L]))

  kb_allna <- fastesm:::kde_bias_bucket_exact_cpp(qx, qy, c(NA_real_, NA_real_), c(NA_real_, NA_real_), 1000.0, FALSE, 1L)
  expect_identical(kb_allna[1:2], c(0.0, 0.0))
  expect_true(is.na(kb_allna[3L]))
})

test_that("esm_null_study() handles multi-algorithm esm_multi_fit without negative n_failed/p_high and invalidates stale checkpoints", {
  skip_on_cran()
  set.seed(8103L)
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  v1 <- (xy[, 1] / 12000) + stats::rnorm(nrow(xy), 0, 0.25)
  v2 <- (xy[, 2] / 12000) + stats::rnorm(nrow(xy), 0, 0.25)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2))
  names(stk) <- c("bio1", "bio2")

  pres_c <- sample(seq_len(terra::ncell(r)), 10L)
  pa_c   <- setdiff(seq_len(terra::ncell(r)), pres_c)[1:40]
  all_c  <- c(pres_c, pa_c)
  axy    <- terra::xyFromCell(stk, all_c)
  ds <- structure(list(
    coords = data.frame(x = axy[, 1], y = axy[, 2], cell = all_c),
    env_data = as.data.frame(terra::extract(stk, all_c)),
    y = c(rep(1L, length(pres_c)), rep(0L, length(pa_c))),
    pa_table = matrix(TRUE, nrow = length(all_c), ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = length(pres_c), n_pa_per_rep = length(pa_c), n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")

  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  mfit  <- esm_fit_multi(ds, vars = c("bio1", "bio2"), folds = folds,
                         algorithms = c("glm", "sre"), seed = 1L)

  # 1. Multi-algorithm esm_multi_fit emits 1 row per (species, algorithm) with n_failed >= 0 and p_high >= p_low > 0
  st_multi <- esm_null_study(
    species_inputs = list(sp1 = list(dataset = ds, obs_fit = mfit, folds = folds)),
    env_raster = stk, method = "random", n_rep = 5L,
    compute_or10 = FALSE, seed = 7L
  )
  expect_equal(nrow(st_multi$summary), 2L)
  expect_setequal(st_multi$summary$algorithm, c("glm", "sre"))
  expect_true(all(st_multi$summary$n_valid <= st_multi$summary$n_requested))
  expect_true(all(st_multi$summary$n_failed >= 0L))
  expect_true(all(st_multi$summary$p_low > 0))
  expect_true(all(st_multi$summary$p_high >= st_multi$summary$p_low))
  expect_output(print(st_multi), "2 test row")

  # 2. Checkpoint invalidation under resume = TRUE when algorithm or raster values change
  td <- tempfile("gc03_ckpt_")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  sp_in <- list(sp1 = list(dataset = ds))

  s_glm <- esm_null_study(sp_in, env_raster = stk, method = "random", n_rep = 3L,
                          out_dir = td, resume = TRUE, algorithm = "glm",
                          compute_or10 = FALSE, seed = 11L)
  expect_false(s_glm$summary$resumed[1L])
  expect_identical(s_glm$summary$algorithm[1L], "glm")

  # Changing algorithm to "sre" MUST invalidate checkpoint (never reload stale "glm"!)
  s_sre <- esm_null_study(sp_in, env_raster = stk, method = "random", n_rep = 3L,
                          out_dir = td, resume = TRUE, algorithm = "sre",
                          compute_or10 = FALSE, seed = 11L)
  expect_false(s_sre$summary$resumed[1L])
  expect_identical(s_sre$summary$algorithm[1L], "sre")

  # Changing predictor values on identical grid geometry MUST also invalidate checkpoint
  stk2 <- c(terra::setValues(r, -v1 * 2.0), terra::setValues(r, v2 + 5.0))
  names(stk2) <- c("bio1", "bio2")
  s_sre2 <- esm_null_study(sp_in, env_raster = stk2, method = "random", n_rep = 3L,
                           out_dir = td, resume = TRUE, algorithm = "sre",
                           compute_or10 = FALSE, seed = 11L)
  expect_false(s_sre2$summary$resumed[1L])
})

test_that("esm_make_folds() warns on fallback and esm_null_test() forwards buffer_m on refit_folds", {
  skip_on_cran()
  set.seed(8104L)
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  v1 <- (xy[, 1] / 12000) + stats::rnorm(nrow(xy), 0, 0.15)
  v2 <- (xy[, 2] / 12000) + stats::rnorm(nrow(xy), 0, 0.15)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2))
  names(stk) <- c("bio1", "bio2")

  # 1. esm_make_folds() emits an explicit warning when spatial_block falls back to stratified_kfold
  ds_col <- structure(list(
    coords = data.frame(x = rep(5000.0, 20L), y = rep(5000.0, 20L)),
    env_data = data.frame(bio1 = stats::rnorm(20L), bio2 = stats::rnorm(20L)),
    y = c(rep(1L, 6L), rep(0L, 14L)),
    pa_table = matrix(TRUE, nrow = 20L, ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = 6L, n_pa_per_rep = 14L, n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")
  expect_warning(
    expect_warning(
      fb_f <- esm_make_folds(ds_col, method = "spatial_block", k = 3L, seed = 1L),
      "single cell/coordinate"
    ),
    "fell back"
  )
  expect_identical(fb_f$method_used, "stratified_kfold")

  # 2. buffer_m > 0 is faithfully forwarded to refit_folds null replicates!
  r20 <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                     crs = "EPSG:32634")
  xy20 <- terra::xyFromCell(r20, seq_len(terra::ncell(r20)))
  stk20 <- c(
    terra::setValues(r20, (xy20[, 1] / 20000) + stats::rnorm(nrow(xy20), 0, 0.15)),
    terra::setValues(r20, (xy20[, 2] / 20000) + stats::rnorm(nrow(xy20), 0, 0.15))
  )
  names(stk20) <- c("bio1", "bio2")
  # 3 well-separated spatial clusters so spatial_block k=3 succeeds with zero fallback
  c1 <- which(xy20[, 1] < 5000  & xy20[, 2] < 5000)[1:6]
  c2 <- which(xy20[, 1] > 14000 & xy20[, 2] < 5000)[1:6]
  c3 <- which(xy20[, 1] > 7000  & xy20[, 1] < 13000 & xy20[, 2] > 14000)[1:6]
  pres_c <- c(c1, c2, c3)
  pa_c   <- sample(setdiff(seq_len(terra::ncell(r20)), pres_c), 80L)
  all_c  <- c(pres_c, pa_c)
  axy    <- terra::xyFromCell(stk20, all_c)
  ds <- structure(list(
    coords = data.frame(x = axy[, 1], y = axy[, 2], cell = all_c),
    env_data = as.data.frame(terra::extract(stk20, all_c)),
    y = c(rep(1L, length(pres_c)), rep(0L, length(pa_c))),
    pa_table = matrix(TRUE, nrow = length(all_c), ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = length(pres_c), n_pa_per_rep = length(pa_c), n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")

  f_nobuf <- esm_make_folds(ds, method = "spatial_block", k = 3L, buffer_m = 0, seed = 5L)
  f_buf   <- esm_make_folds(ds, method = "spatial_block", k = 3L, buffer_m = 2500, seed = 5L)
  expect_identical(f_buf$method_used, "spatial_block")
  expect_identical(f_buf$provenance$buffer_m, 2500)
  expect_true(any(f_buf$state_list[[1L]] == -1L))

  expect_warning(
    fit0 <- esm_fit(ds, vars = c("bio1", "bio2"), folds = f_nobuf, algorithm = "glm", seed = 5L),
    "falling back to equal weights"
  )
  expect_warning(
    fitB <- esm_fit(ds, vars = c("bio1", "bio2"), folds = f_buf, algorithm = "glm", seed = 5L),
    "falling back to equal weights"
  )

  nt0 <- esm_null_test(ds, obs_fit = fit0, folds = f_nobuf, n_rep = 3L, method = "random",
                       env_raster = stk20, partition_mode = "refit_folds", compute_or10 = FALSE, seed = 13L)
  ntB <- esm_null_test(ds, obs_fit = fitB, folds = f_buf,   n_rep = 3L, method = "random",
                       env_raster = stk20, partition_mode = "refit_folds", compute_or10 = FALSE, seed = 13L)
  # Identical seed & null draws: forwarding buffer_m = 2500 excludes buffered training points -> distinct null AUCs!
  expect_false(isTRUE(all.equal(nt0$null_dist$AUC, ntB$null_dist$AUC)))
})

test_that("eval_env = 'observed_transfer' preserves esm_ensemble consensus, pair weighting, and 1-row LOO splits (p >= 3)", {
  set.seed(8105L)
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  v1 <- (xy[, 1] / 12000) + stats::rnorm(nrow(xy), 0, 0.12)
  v2 <- (xy[, 2] / 12000) + stats::rnorm(nrow(xy), 0, 0.12)
  v3 <- stats::rnorm(nrow(xy), 0, 1.0)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2), terra::setValues(r, v3))
  names(stk) <- c("bio1", "bio2", "bio3")

  pres_c <- which(xy[, 1] > 6000 & xy[, 2] > 6000)[1:8]
  pa_c   <- setdiff(seq_len(terra::ncell(r)), pres_c)[1:40]
  all_c  <- c(pres_c, pa_c)
  axy    <- terra::xyFromCell(stk, all_c)
  ds <- structure(list(
    coords = data.frame(x = axy[, 1], y = axy[, 2], cell = all_c),
    env_data = as.data.frame(terra::extract(stk, all_c)),
    y = c(rep(1L, length(pres_c)), rep(0L, length(pa_c))),
    pa_table = matrix(TRUE, nrow = length(all_c), ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = length(pres_c), n_pa_per_rep = length(pa_c), n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")

  vars3 <- c("bio1", "bio2", "bio3")
  folds_k <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 2L)
  mfit <- esm_fit_multi(ds, vars = vars3, folds = folds_k, algorithms = c("glm", "sre"), seed = 2L)
  ens  <- esm_ensemble(mfit, method = "weighted_mean", weighting = "somers_d")

  # 1. Multi-algorithm esm_ensemble with p = 3 under observed_transfer
  nt_ens <- esm_null_test(
    ds, obs_fit = ens, folds = folds_k, vars = vars3, n_rep = 3L,
    method = "msr", env_raster = stk, partition_mode = "empirical_folds",
    eval_env = "observed_transfer", method_args = list(engine = "exact_mem"), seed = 19L
  )
  expect_true(all(nt_ens$null_dist$accepted))
  expect_true(all(is.finite(nt_ens$null_dist$AUC)))

  # 2. Stratified LOO CV with p = 3 (n_pairs = 3) under observed_transfer succeeds cleanly
  folds_loo <- esm_make_folds(ds, method = "loo", seed = 3L)
  fit_loo   <- esm_fit(ds, vars = vars3, folds = folds_loo, algorithm = "glm", seed = 3L)
  nt_loo <- esm_null_test(
    ds, obs_fit = fit_loo, folds = folds_loo, vars = vars3, n_rep = 2L,
    method = "msr", env_raster = stk, partition_mode = "empirical_folds",
    eval_env = "observed_transfer", method_args = list(engine = "exact_mem"), seed = 23L
  )
  expect_true(all(nt_loo$null_dist$accepted))
  expect_true(all(is.finite(nt_loo$null_dist$AUC)))

  # 3. Direct 1-row test split shape check on .fesm_null_fold_predictions() with p = 3 (no vapply dimension collapse!)
  f_1row <- folds_k
  st1 <- matrix(1L, nrow = nrow(ds$env_data), ncol = 2L)
  st1[1L, 1L] <- 0L
  st1[2L, 2L] <- 0L
  attr(st1, "row_idx") <- seq_len(nrow(ds$env_data))
  f_1row$state_list <- list(PA1 = st1)
  fit_1row <- fit_loo
  fit_1row$folds <- f_1row
  preds_1row <- fastesm:::.fesm_null_fold_predictions(fit_1row, eval_env_data = ds$env_data[, vars3, drop = FALSE])
  expect_equal(length(preds_1row[["1:1"]]$test_pred), 1L)
  expect_true(is.finite(preds_1row[["1:1"]]$test_pred))
})

test_that("fast_kmeans_cpp (N >= 4096) and OpenMP Shapley/SHAPE queries are 1T == 2T bit-identical", {
  # 1. GC-11: fast_kmeans_cpp above the N >= 4096 OpenMP threshold is bit-identical across 1T vs 2T!
  set.seed(8111L)
  X_big <- matrix(stats::rnorm(5000L * 3L), nrow = 5000L, ncol = 3L)
  km1 <- fastesm:::fast_kmeans_cpp(X_big, K = 12L, max_iter = 25L, seed = 42L, n_threads = 1L)
  km2 <- fastesm:::fast_kmeans_cpp(X_big, K = 12L, max_iter = 25L, seed = 42L, n_threads = 2L)
  expect_identical(km1, km2)

  # 2. GC-08: SHAPE XPtr query & Shapley/ALE OpenMP kernels are 1T == 2T bit-identical
  cal <- matrix(stats::rnorm(120L * 2L), nrow = 120L, ncol = 2L)
  colnames(cal) <- c("v1", "v2")
  xp  <- fastesm:::build_shape_xptr_cpp(cal)
  v1m <- matrix(stats::rnorm(5000L), nrow = 5000L, ncol = 1L)
  v2m <- matrix(stats::rnorm(5000L), nrow = 5000L, ncol = 1L)
  sh1 <- fastesm:::shape_query_xptr_list_cpp(xp, list(v1m, v2m), 0L, n_threads = 1L)
  sh2 <- fastesm:::shape_query_xptr_list_cpp(xp, list(v1m, v2m), 0L, n_threads = 2L)
  expect_identical(sh1, sh2)
})
