test_that("esm_null_test fauxcurrence, visited_sites/target_group, legacy 't', multi-fit", {
  skip_on_cran()
  # Build clean 20x20 synthetic landscape + dataset
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  r1 <- r; terra::values(r1) <- (xy[, 1] / 20000) + 0.1 * sin(xy[, 2] / 3000)
  r2 <- r; terra::values(r2) <- (xy[, 2] / 20000) - 0.15 * cos(xy[, 1] / 3000)
  env_stack <- c(r1, r2)
  names(env_stack) <- c("bio1", "bio2")

  # Presences clustered in NE corner
  pres_cells <- which(xy[, 1] > 12000 & xy[, 2] > 12000)[seq(1L, 36L, by = 3L)]
  pa_cells <- setdiff(seq_len(terra::ncell(r)), pres_cells)
  set.seed(123)
  pa_sel <- sample(pa_cells, 80L)
  all_cells <- c(pres_cells, pa_sel)
  all_xy <- terra::xyFromCell(env_stack, all_cells)
  all_env <- as.data.frame(terra::extract(env_stack, all_cells))
  ds <- structure(
    list(
      coords          = data.frame(x = all_xy[, 1], y = all_xy[, 2], cell = all_cells),
      env_data        = all_env,
      y               = c(rep(1L, length(pres_cells)), rep(0L, length(pa_sel))),
      pa_table        = matrix(TRUE, nrow = length(all_cells), ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres          = length(pres_cells),
      n_pa_per_rep    = length(pa_sel),
      n_replicates    = 1L,
      accessible_area = NULL,
      provenance      = list(stage = "test")
    ),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  fit_glm <- esm_fit(ds, vars = c("bio1", "bio2"), folds = folds, algorithm = "glm", seed = 1L)

  # 1. Legacy method = "t" MUST still resolve uniquely to "torus"
  nt_t <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 2L,
                        method = "t", env_raster = env_stack, compute_or10 = FALSE, seed = 1L)
  expect_identical(nt_t$provenance$method, "torus")
  expect_false("kl_final" %in% names(nt_t$null_dist))

  # 2. visited_sites + alias "target_group" in refit_folds
  # Visited target-group cells = 40 cells (with repeat visits on first 10 cells)
  tg_cells <- c(pa_sel[1:40], rep(pa_sel[1:5], each = 5L))
  tg_xy <- as.data.frame(terra::xyFromCell(env_stack, tg_cells))
  nt_tg1 <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 3L,
                          method = "target_group", target_group = tg_xy,
                          tg_weight = "unique_sites", env_raster = env_stack,
                          compute_or10 = FALSE, seed = 5L)
  nt_tg2 <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 3L,
                          method = "visited_sites", target_group = tg_xy,
                          tg_weight = "unique_sites", env_raster = env_stack,
                          compute_or10 = FALSE, seed = 5L)
  expect_identical(nt_tg1$provenance$method, "visited_sites")
  expect_identical(nt_tg1$null_dist, nt_tg2$null_dist)
  expect_false("kl_final" %in% names(nt_tg1$null_dist))

  nt_vf <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 3L,
                         method = "visited_sites", target_group = tg_xy,
                         tg_weight = "visit_frequency", env_raster = env_stack,
                         compute_or10 = FALSE, seed = 5L)
  expect_equal(nrow(nt_vf$null_dist), 3L)

  # 3. visited_sites in empirical_folds: succeeds when all strata covered, errors loudly when deficient!
  tg_all_bg <- ds$coords[ds$y == 0L, c("x", "y")]
  nt_emp_tg <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 2L,
                             method = "visited_sites", target_group = tg_all_bg,
                             partition_mode = "empirical_folds", env_raster = env_stack,
                             compute_or10 = FALSE, seed = 7L)
  expect_true(all(nt_emp_tg$null_dist$accepted))

  # Deficient stratum: only 5 visited background records (cannot cover 12 presences across strata)
  tg_sparse <- ds$coords[which(ds$y == 0L)[1:5], c("x", "y")]
  expect_error(
    esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 2L,
                  method = "visited_sites", target_group = tg_sparse,
                  partition_mode = "empirical_folds", env_raster = env_stack,
                  compute_or10 = FALSE, seed = 7L),
    "fold-role stratum"
  )

  # 4. fauxcurrence in refit_folds & empirical_folds (appends kl_final, schema-clean)
  nt_fx_ref <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 2L,
                             method = "distance_matched", env_raster = env_stack,
                             method_args = list(max_iter = 2000L, patience = 800L),
                             compute_or10 = FALSE, seed = 9L)
  expect_true("kl_final" %in% names(nt_fx_ref$null_dist))
  expect_true(all(is.finite(nt_fx_ref$null_dist$kl_final)))
  expect_identical(nt_fx_ref$null_dist$binned_divergence, nt_fx_ref$null_dist$kl_final)
  expect_true(all(nt_fx_ref$null_dist$faux_stopped_by %in% c("max_iter", "patience", "kl_tol", "zero_init")))

  nt_fx_emp <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 2L,
                             method = "distance_matched", partition_mode = "empirical_folds",
                             method_args = list(max_iter = 2000L, patience = 800L),
                             compute_or10 = FALSE, seed = 9L)
  expect_true("kl_final" %in% names(nt_fx_emp$null_dist))
  expect_true(all(nt_fx_emp$null_dist$accepted))
  expect_identical(nt_fx_emp$null_dist$binned_divergence, nt_fx_emp$null_dist$kl_final)
  expect_true(all(nt_fx_emp$null_dist$faux_stopped_by %in% c("max_iter", "patience", "kl_tol", "zero_init")))

  # 5. esm_multi_fit forwards target_group, tg_weight, method_args cleanly
  mfit <- esm_fit_multi(ds, vars = c("bio1", "bio2"), folds = folds,
                        algorithms = c("glm", "gam"), seed = 1L)
  nt_m <- esm_null_test(ds, obs_fit = mfit, folds = folds, n_rep = 2L,
                        method = "target_group", target_group = tg_xy,
                        tg_weight = "unique_sites", env_raster = env_stack,
                        compute_or10 = FALSE, seed = 11L)
  expect_true(!is.null(nt_m$by_algorithm))
  expect_identical(sort(names(nt_m$by_algorithm)), c("gam", "glm"))
  expect_identical(nt_m$provenance$method, "visited_sites")
})
