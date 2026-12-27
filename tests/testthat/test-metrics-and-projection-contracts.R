skip_on_cran()

test_that("v0.4.2 SFBI + pooled metrics: esm_sfbi matches 5-basis GAM & handles sparse/tied inputs cleanly", {
  skip_if_not_installed("mgcv")
  set.seed(42)
  p1 <- stats::rbeta(60, 5, 2)
  p0 <- stats::rbeta(240, 2, 5)
  s_gam <- esm_sfbi(p1, p0, ktry = 10L, method = "gam")
  expect_identical(names(s_gam), c("SBI_tp", "SBI_cr", "SBI_bs", "SBI_ps", "SBI_ad", "SBI_m"))
  expect_true(all(is.finite(s_gam)))
  expect_gt(s_gam[["SBI_m"]], 0.90)

  # KDE proxy option works cleanly too
  s_kde <- esm_sfbi(p1, p0, method = "kde")
  expect_true(is.finite(s_kde[["SBI_m"]]))
  expect_true(all(is.na(s_kde[1:5])))

  # Sparse/tied small-sample predictions (e.g., 3 unique values -> bs/ad skipped gracefully, tp/cr/ps succeed!)
  p1_tie <- c(0.8, 0.8, 0.8, 0.5, 0.5)
  p0_tie <- c(0.1, 0.1, 0.1, 0.1, 0.5, 0.5, 0.8)
  s_tie <- esm_sfbi(p1_tie, p0_tie, ktry = 10L, method = "gam")
  expect_true(is.na(s_tie[["SBI_ad"]]) && is.na(s_tie[["SBI_bs"]]))
  expect_true(is.finite(s_tie[["SBI_m"]]))

  # Constant / empty edge cases return NA cleanly without crashing
  s_const <- esm_sfbi(c(0.5, 0.5), c(0.5, 0.5, 0.5))
  expect_true(all(is.na(s_const)))
})

test_that("v0.4.2 B6 + D1 + D3: honest evaluation provenance and independent outer threshold in esm_fit_nested_ffs", {
  skip_on_cran()
  set.seed(202)
  n_p <- 28L; n_a <- 84L
  x1 <- c(rnorm(n_p, 1.3, 0.8), rnorm(n_a, -0.7, 0.9))
  x2 <- c(rnorm(n_p, -1.0, 0.9), rnorm(n_a, 0.6, 0.9))
  x3 <- rnorm(n_p + n_a)
  coords <- data.frame(x = c(runif(n_p, 0, 10), runif(n_a, 0, 10)),
                       y = c(runif(n_p, 0, 10), runif(n_a, 0, 10)))
  env_df <- data.frame(x1 = x1, x2 = x2, x3 = x3)
  y <- c(rep(1L, n_p), rep(0L, n_a))

  # Two PA replicates so presences appear twice -> verifies unit total weight per observation!
  pa_tab <- cbind(
    PA1 = c(rep(TRUE, n_p), rep(c(TRUE, FALSE), length.out = n_a)),
    PA2 = c(rep(TRUE, n_p), rep(c(FALSE, TRUE), length.out = n_a))
  )
  ds <- structure(
    list(
      coords = coords, env_data = env_df, y = y, pa_table = pa_tab,
      n_pres = n_p, n_pa_per_rep = n_a / 2L, n_replicates = 2L,
      accessible_area = NULL, provenance = list(stage = "synthetic")
    ),
    class = "esm_dataset"
  )
  flds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 7L)

  # Ordinary esm_fit + esm_evaluate records separate prediction/weight/threshold provenance + SFBI/MaxKappa/RMSE/Bias
  fit <- esm_fit(ds, folds = flds, num_trees = 60L, cv_num_trees = 40L, n_threads = 1L, seed = 7L)
  ev  <- esm_evaluate(fit, threshold_source = "oof", threshold_method = "msss", sfbi_method = "gam")
  expect_true(all(c("SFBI", "SBI", "MaxKappa", "RMSE", "Bias") %in% names(ev$metrics)))
  expect_identical(ev$metrics$SFBI, ev$metrics$SBI)
  expect_true(is.finite(ev$metrics$MaxKappa))
  expect_equal(ev$metrics$RMSE, sqrt(ev$metrics$Brier), tolerance = 1e-12)
  expect_identical(ev$provenance$prediction_provenance, "pooled_oof_with_pooled_weights")
  expect_identical(ev$provenance$weight_provenance, "pooled_oof_performance_weighted")
  expect_identical(ev$provenance$threshold_provenance, "pooled_oof_optimization_summary")
  expect_identical(ev$provenance$probability_semantics,
                   "presence_pseudoabsence_suitability_not_calibrated_occurrence_probability")

  # ODMAP must NOT claim "Strictly leak-free" on pooled evaluation
  od <- esm_extract_odmap(ev)
  vm_txt <- od$Content[od$Element == "Validation method"]
  expect_false(grepl("Strictly leak-free", vm_txt, ignore.case = TRUE))
  expect_true(grepl("pooled_oof_with_pooled_weights", vm_txt, fixed = TRUE))

  # D1: esm_fit_nested_ffs selects predictors, weights, AND threshold inside each outer training split
  nf <- esm_fit_nested_ffs(
    ds, outer_folds = flds, inner_k = 2L, ffs_num_trees = 40L,
    threshold_method = "msss",
    fit_args = list(num_trees = 50L, cv_num_trees = 30L),
    n_threads = 1L, seed = 11L
  )
  expect_true(!is.null(nf$outer_binary_eval))
  expect_identical(nf$outer_binary_eval$provenance$threshold_provenance, "independent_outer_fold")
  expect_identical(nf$outer_binary_eval$provenance$observation_weighting, "unit_total_weight_per_observation")
  expect_equal(nrow(nf$outer_binary_eval$split_thresholds), 6L) # 2 PA reps x 3 outer folds
  # Every unique presence contributes exact total weight 1 across its 2 PA replicate appearances!
  obs_w_sum <- tapply(nf$outer_binary_eval$records$obs_weight, nf$outer_binary_eval$records$obs_id, sum)
  expect_equal(as.numeric(obs_w_sum), rep(1.0, length(obs_w_sum)), tolerance = 1e-12)
  expect_equal(nf$outer_binary_eval$metrics$n_pres_unique, n_p, tolerance = 1e-12)
  expect_true(is.finite(nf$deployment_threshold$selected))
  expect_identical(nf$nested_eval$provenance$prediction_provenance, "outer_nested_oof")
})

test_that("v0.4.2 B3 + B4 + B5: versioned study checkpoints, linearUnits areas, and per-cell geographic areas", {
  # B4: US Survey Feet (EPSG:2263) projected raster uses linearUnits in esm_project
  set.seed(303)
  r_ft <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000,
                      crs = "EPSG:2263", nlyrs = 2)
  names(r_ft) <- c("v1", "v2")
  terra::values(r_ft[[1]]) <- rnorm(36)
  terra::values(r_ft[[2]]) <- rnorm(36)

  xy_tr <- as.data.frame(terra::xyFromCell(r_ft, 1:36)); names(xy_tr) <- c("x", "y")
  ev_tr <- as.data.frame(terra::values(r_ft, mat = TRUE))
  y_tr  <- c(rep(1L, 12L), rep(0L, 24L))
  ds_ft <- structure(
    list(coords = xy_tr, env_data = ev_tr, y = y_tr,
         pa_table = matrix(TRUE, nrow = 36L, ncol = 1L, dimnames = list(NULL, "PA1")),
         n_pres = 12L, n_pa_per_rep = 24L, n_replicates = 1L,
         accessible_area = NULL, provenance = list(stage = "syn")),
    class = "esm_dataset"
  )
  f_ft   <- esm_make_folds(ds_ft, method = "stratified_kfold", k = 3L, seed = 1L)
  expect_warning(
    fit_ft <- esm_fit(ds_ft, folds = f_ft, num_trees = 40L, cv_num_trees = 30L, n_threads = 1L, seed = 1L),
    "falling back to equal weights"
  )
  ev_ft  <- esm_evaluate(fit_ft, sfbi_method = "kde")
  prj_ft <- esm_project(fit_ft, scenarios = list(Cur = r_ft), eval = ev_ft, baseline = "Cur", n_threads = 1L)
  ft_m <- 1200 / 3937
  expect_equal(prj_ft$grid_meta$cell_area_km2, (1000 * ft_m)^2 / 1e6, tolerance = 1e-6)
  expect_identical(prj_ft$grid_meta$area_mode, "projected_constant")

  # B4: Empty CRS projected raster must error cleanly
  r_nocrs <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400, crs = "", nlyrs = 2)
  names(r_nocrs) <- c("v1", "v2")
  terra::values(r_nocrs[[1]]) <- rnorm(16); terra::values(r_nocrs[[2]]) <- rnorm(16)
  crs_warnings <- character()
  expect_error(withCallingHandlers(
    esm_project(fit_ft, scenarios = list(Cur = r_nocrs), eval = ev_ft, baseline = "Cur"),
    warning = function(warning) {
      crs_warnings <<- c(crs_warnings, conditionMessage(warning))
      invokeRestart("muffleWarning")
    }
  ), "empty CRS")
  expect_identical(crs_warnings, rep("[is.lonlat] unknown crs", 2L))

  # B5: Geographic lon/lat raster preserves exact per-cell area vector aligned to valid_cells
  r_ll <- terra::rast(nrows = 6, ncols = 6, xmin = 20, xmax = 26, ymin = 0, ymax = 60,
                      crs = "EPSG:4326", nlyrs = 2)
  names(r_ll) <- c("v1", "v2")
  terra::values(r_ll[[1]]) <- rnorm(36); terra::values(r_ll[[2]]) <- rnorm(36)
  prj_ll <- esm_project(fit_ft, scenarios = list(Cur = r_ll), eval = ev_ft, baseline = "Cur", n_threads = 1L)
  expect_identical(length(prj_ll$grid_meta$cell_area_vec_km2), 36L)
  expect_identical(prj_ll$grid_meta$area_mode, "geographic_per_cell")
  expect_true(prj_ll$grid_meta$cell_area_vec_km2[36L] > prj_ll$grid_meta$cell_area_vec_km2[1L] * 1.1)

  # B3: esm_run_study versioned checkpoint fingerprinting + mismatch rejection without overwrite
  td <- tempfile("fesm_b3_")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  r_b <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
                     crs = "EPSG:3035", nlyrs = 3)
  names(r_b) <- c("v1", "v2", "v3")
  terra::values(r_b[[1]]) <- seq(-2, 2, length.out = 144) + rnorm(144, 0, 0.2)
  terra::values(r_b[[2]]) <- rev(seq(-2, 2, length.out = 144)) + rnorm(144, 0, 0.2)
  terra::values(r_b[[3]]) <- rnorm(144)
  xy_occ <- as.data.frame(terra::xyFromCell(r_b, c(1:15, 20:25))); names(xy_occ) <- c("x", "y")
  occ_df <- data.frame(species = "SpA", x = xy_occ$x, y = xy_occ$y, stringsAsFactors = FALSE)

  st1 <- esm_run_study(
    occurrences = occ_df, env_baseline = r_b, scenarios = list(Current = r_b),
    out_dir = td, baseline = "Current",
    accessible_args = NULL,
    pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
    folds_args = list(method = "stratified_kfold", k = 3L),
    fit_args = list(backend = "ranger", num_trees = 40L, cv_num_trees = 30L),
    eval_args = list(threshold_source = "oof", threshold_method = "msss", sfbi_method = "kde"),
    filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
    project_args = list(scale = 1.0, save_novelty_mask = TRUE),
    n_workers = 1L, resume = TRUE, seed = 5L
  )
  expect_false(isTRUE(st1$species_results$SpA$resumed))
  ckpt_path <- file.path(td, "checkpoints", "SpA.rds")
  ckpt_before <- readRDS(ckpt_path)
  expect_identical(ckpt_before$checkpoint_schema_version, 1L)
  expect_true(nzchar(ckpt_before$fingerprint))

  # Identical rerun resumes cleanly
  st2 <- esm_run_study(
    occurrences = occ_df, env_baseline = r_b, scenarios = list(Current = r_b),
    out_dir = td, baseline = "Current",
    accessible_args = NULL,
    pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
    folds_args = list(method = "stratified_kfold", k = 3L),
    fit_args = list(backend = "ranger", num_trees = 40L, cv_num_trees = 30L),
    eval_args = list(threshold_source = "oof", threshold_method = "msss", sfbi_method = "kde"),
    filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
    project_args = list(scale = 1.0, save_novelty_mask = TRUE),
    n_workers = 1L, resume = TRUE, seed = 5L
  )
  expect_true(isTRUE(st2$species_results$SpA$resumed))

  # Changed seed under resume = TRUE MUST error and NOT overwrite checkpoint!
  expect_error(
    esm_run_study(
      occurrences = occ_df, env_baseline = r_b, scenarios = list(Current = r_b),
      out_dir = td, baseline = "Current",
      accessible_args = NULL,
      pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
      varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
      folds_args = list(method = "stratified_kfold", k = 3L),
      fit_args = list(backend = "ranger", num_trees = 40L, cv_num_trees = 30L),
      eval_args = list(threshold_source = "oof", threshold_method = "msss", sfbi_method = "kde"),
      filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
      project_args = list(scale = 1.0, save_novelty_mask = TRUE),
      n_workers = 1L, resume = TRUE, seed = 99L
    ),
    "fingerprint mismatch"
  )
  expect_identical(readRDS(ckpt_path)$fingerprint, ckpt_before$fingerprint)

  # Deleting required novelty-mask shard must be caught under resume = TRUE
  mp <- ckpt_before$shard_table$mask_shard_path[1L]
  expect_true(file.exists(mp))
  unlink(mp)
  expect_error(
    esm_run_study(
      occurrences = occ_df, env_baseline = r_b, scenarios = list(Current = r_b),
      out_dir = td, baseline = "Current",
      accessible_args = NULL,
      pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
      varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
      folds_args = list(method = "stratified_kfold", k = 3L),
      fit_args = list(backend = "ranger", num_trees = 40L, cv_num_trees = 30L),
      eval_args = list(threshold_source = "oof", threshold_method = "msss", sfbi_method = "kde"),
      filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
      project_args = list(scale = 1.0, save_novelty_mask = TRUE),
      n_workers = 1L, resume = TRUE, seed = 5L
    ),
    "missing required"
  )

  # Legacy unversioned checkpoint must be rejected cleanly without overwriting
  legacy_ckpt <- ckpt_before
  legacy_ckpt$checkpoint_schema_version <- NULL
  legacy_ckpt$fingerprint <- NULL
  saveRDS(legacy_ckpt, ckpt_path)
  expect_error(
    esm_run_study(
      occurrences = occ_df, env_baseline = r_b, scenarios = list(Current = r_b),
      out_dir = td, baseline = "Current",
      accessible_args = NULL,
      pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
      varselect_args = list(method = "vif_only", cor_max = 0.95, vif_max = 20),
      folds_args = list(method = "stratified_kfold", k = 3L),
      fit_args = list(backend = "ranger", num_trees = 40L, cv_num_trees = 30L),
      eval_args = list(threshold_source = "oof", threshold_method = "msss", sfbi_method = "kde"),
      filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
      project_args = list(scale = 1.0, save_novelty_mask = TRUE),
      n_workers = 1L, resume = TRUE, seed = 5L
    ),
    "Legacy unversioned checkpoint"
  )
  expect_true(is.null(readRDS(ckpt_path)$fingerprint))
})
