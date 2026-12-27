skip_on_cran()

test_that("v0.4.1 CRITICAL: OOF target encoding eliminates tree leakage, NA LOO prior is leak-free, covsel is strictly in-fold", {
  set.seed(401L)
  n <- 400L
  df_noise <- data.frame(
    cat_noise = factor(sample(c("A", "B", "C", "D"), n, replace = TRUE)),
    num_noise = stats::rnorm(n)
  )
  y_noise <- stats::rbinom(n, 1L, 0.5)

  # Default method = "oof" must NOT leak target labels to ranger trees (OOB AUC near 0.5, never ~1.0!)
  te_oof <- fastesm:::esm_target_encode(df_noise, y_noise, cols = "cat_noise", smoothing = 5.0, seed = 7L)
  expect_equal(te_oof$method, "oof")
  rf_df <- data.frame(y = factor(y_noise, levels = c(0L, 1L)), x = te_oof$data$cat_noise)
  rf_mod <- ranger::ranger(y ~ x, data = rf_df, probability = TRUE, num.trees = 200L, num.threads = 1L, seed = 9L)
  p_oob <- rf_mod$predictions[, "1"]
  auc_oob <- fastesm:::.fastesm_auc(y_noise, p_oob)
  expect_lt(auc_oob, 0.65)

  # LOO mode with NA category must use row-excluded prior p0_loo (flipping y[1] must not change enc[1]!)
  df_na <- data.frame(g = factor(c(NA, "A", "A", "B", "B", "A")))
  y_a <- c(1, 0, 1, 0, 1, 0)
  y_b <- c(0, 0, 1, 0, 1, 0)
  enc_a <- fastesm:::esm_target_encode(df_na, y_a, cols = "g", smoothing = 5.0, method = "loo")
  enc_b <- fastesm:::esm_target_encode(df_na, y_b, cols = "g", smoothing = 5.0, method = "loo")
  expect_equal(enc_a$data$g[1L], enc_b$data$g[1L], tolerance = 1e-12)
  # Single-row n=1 fallback uses fixed 0.5 prior (not y[1])
  enc_1a <- fastesm:::esm_target_encode(data.frame(g = factor("A")), y = 1, cols = "g", method = "loo")
  enc_1b <- fastesm:::esm_target_encode(data.frame(g = factor("A")), y = 0, cols = "g", method = "loo")
  expect_equal(enc_1a$data$g[1L], 0.5, tolerance = 1e-12)
  expect_equal(enc_1b$data$g[1L], 0.5, tolerance = 1e-12)

  # Strictly in-fold covsel with categorical predictor + keep_vars + min_per_block + tiny-n safety
  set.seed(402L)
  n2 <- 180L
  x1 <- stats::rnorm(n2); x2 <- stats::rnorm(n2); x3 <- stats::rnorm(n2)
  cat_s <- factor(ifelse(x1 > 0, "Hi", "Lo"))
  y2 <- as.integer(stats::runif(n2) < stats::plogis(2.0 * x1 - 1.5 * x2))
  ds2 <- structure(list(
    coords = data.frame(x = stats::runif(n2), y = stats::runif(n2), cell = seq_len(n2)),
    env_data = data.frame(x1 = x1, x2 = x2, x3 = x3, cat_s = cat_s),
    y = y2, pa_table = matrix(TRUE, nrow = n2, ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = sum(y2 == 1L), n_pa_per_rep = sum(y2 == 0L), n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")
  vs_c <- esm_select_predictors(
    ds2, method = "enet_rf_consensus", cor_max = NULL, vif_max = NULL,
    keep_vars = "x3", blocks = list(b1 = c("x1", "cat_s"), b2 = c("x2", "x3")),
    min_per_block = 1L, consensus_max_vars = 2L, num_trees = 80L, seed = 3L
  )
  expect_true("x3" %in% vs_c$selected_vars)
  expect_true(any(c("x1", "cat_s") %in% vs_c$selected_vars))

  # Elastic-net C++ reports convergence & KKT residual cleanly
  en <- fastesm:::elastic_net_binomial_cpp(
    X_std = scale(cbind(x1, x2, x3)), y01 = as.numeric(y2),
    sample_w = rep(1.0, n2), alpha = 0.5, max_iter = 200L, tol = 1e-6
  )
  expect_true(all(c("converged", "n_iter", "max_kkt_resid") %in% names(en)))
  expect_true(all(en$converged))
  expect_true(all(is.finite(en$max_kkt_resid) & en$max_kkt_resid < 1e-3))
})

test_that("v0.4.1 HIGH: Nested ESM matches coarse global cell IDs, transforms CRS, and aligns resampling", {
  set.seed(410L)
  r_glob <- terra::rast(nrows = 12L, ncols = 12L, xmin = 500000, xmax = 560000, ymin = 4100000, ymax = 4160000, crs = "EPSG:32634")
  xy_g <- terra::crds(r_glob, na.rm = FALSE)
  env_g <- c(
    terra::setValues(terra::rast(r_glob), (xy_g[, 1] - 530000) / 15000),
    terra::setValues(terra::rast(r_glob), (xy_g[, 2] - 4130000) / 15000)
  )
  names(env_g) <- c("g1", "g2")

  r_reg <- terra::rast(nrows = 20L, ncols = 20L, xmin = 515000, xmax = 545000, ymin = 4115000, ymax = 4145000, crs = "EPSG:32634")
  xy_r <- terra::crds(r_reg, na.rm = FALSE)
  env_r <- c(
    terra::setValues(terra::rast(r_reg), (xy_r[, 1] - 530000) / 8000),
    terra::setValues(terra::rast(r_reg), sin((xy_r[, 2] - 4115000) / 4000))
  )
  names(env_r) <- c("r1", "r2")

  # Global occurrences at coarse cell centers; regional occurrences shifted by +300m INSIDE SAME coarse 5km cells!
  occ_g <- data.frame(x = stats::runif(20L, 517000, 543000), y = stats::runif(20L, 4117000, 4143000))
  occ_r <- data.frame(x = occ_g$x[1:14] + 300, y = occ_g$y[1:14] - 250)

  ds_g <- esm_sample_pseudoabs(occ_g, env_g, n_pa = 60L, n_replicates = 1L, method = "random", seed = 1L)
  ds_r <- esm_sample_pseudoabs(occ_r, env_r, n_pa = 60L, n_replicates = 1L, method = "random", seed = 2L)

  nm <- suppressWarnings(esm_fit_nested(
    ds_g, ds_r, global_env_raster = env_g, coupling = "covariate", resample_method = "near",
    fit_args = list(num_trees = 50L, cv_num_trees = 30L, zero_weight_policy = "equal_fallback"), seed = 5L
  ))
  # Cell-ID overlap matching must catch shifted coordinates in the SAME coarse global cell!
  expect_gt(nm$provenance$n_overlap_cells, 0L)
  expect_equal(nm$provenance$n_overlap_oof_used, nm$provenance$n_overlap_cells)
  expect_true(nm$provenance$oof_coverage_complete)
  expect_equal(nm$resample_method, "near")

  # Reproject regional WGS84 coords to UTM global_env_raster seamlessly
  pts_ll <- sf::st_transform(sf::st_as_sf(ds_r$coords[, c("x", "y")], coords = c("x", "y"), crs = "EPSG:32634"), "EPSG:4326")
  ds_r_ll <- ds_r
  ds_r_ll$coords$x <- sf::st_coordinates(pts_ll)[, 1L]
  ds_r_ll$coords$y <- sf::st_coordinates(pts_ll)[, 2L]
  nm_ll <- suppressWarnings(esm_fit_nested(
    ds_g, ds_r_ll, global_env_raster = env_g, coupling = "covariate", regional_crs = "EPSG:4326",
    fit_args = list(num_trees = 50L, cv_num_trees = 30L, zero_weight_policy = "equal_fallback"), seed = 5L
  ))
  expect_equal(nm_ll$provenance$n_overlap_cells, nm$provenance$n_overlap_cells)
})

test_that("v0.4.1 HIGH: Dispersal blocks diagonal strong barriers, enforces symmetry, explicit suit_scale, int32 ages, >=2048 OpenMP 1T==2T", {
  # 1. Diagonal corner-blocking in BOTH migclim and kissmig
  r3 <- terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 300, ymin = 0, ymax = 300, crs = "EPSG:32634")
  init_m <- matrix(0L, 3L, 3L); init_m[1L, 1L] <- 1L
  bar_m  <- matrix(0L, 3L, 3L); bar_m[1L, 2L] <- 2L; bar_m[2L, 1L] <- 2L
  r_init <- terra::setValues(terra::rast(r3), as.vector(t(init_m)))
  r_bar  <- terra::setValues(terra::rast(r3), as.vector(t(bar_m)))
  r_suit <- terra::setValues(terra::rast(r3), rep(1.0, 9L))

  s_mc <- esm_simulate_dispersal(r_init, r_suit, engine = "radial_maturity", barriers = r_bar,
                                 disp_kernel = c(1.0), steps_per_period = 2L, n_reps = 5L, seed = 1L)
  s_km <- esm_simulate_dispersal(r_init, r_suit, engine = "moore_weighted", barriers = r_bar,
                                 moore_p_corner = 1.0, steps_per_period = 2L, n_reps = 5L, seed = 1L)
  pm_mc <- matrix(terra::values(s_mc$prob_final, mat = FALSE), 3L, 3L, byrow = TRUE)
  pm_km <- matrix(terra::values(s_km$prob_final, mat = FALSE), 3L, 3L, byrow = TRUE)
  expect_equal(pm_mc[2L, 2L], 0.0)
  expect_equal(pm_km[2L, 2L], 0.0)

  # Without barriers, length-1 disp_kernel = c(1.0) reaches diagonal (2,2) cleanly (nearest-ring Moore)
  s_open <- esm_simulate_dispersal(r_init, r_suit, engine = "radial_maturity",
                                   disp_kernel = c(1.0), steps_per_period = 1L, n_reps = 5L, seed = 1L)
  pm_op <- matrix(terra::values(s_open$prob_final, mat = FALSE), 3L, 3L, byrow = TRUE)
  expect_equal(pm_op[2L, 2L], 1.0)

  # 2. Symmetric oblique strong-barrier line-of-sight (forward == backward!)
  r_ob <- terra::rast(nrows = 4L, ncols = 5L, xmin = 0, xmax = 500, ymin = 0, ymax = 400, crs = "EPSG:32634")
  bm_ob <- matrix(0L, 4L, 5L); bm_ob[1L, 3L] <- 2L # asymmetric in old Bresenham!
  r_bar_ob <- terra::setValues(terra::rast(r_ob), as.vector(t(bm_ob)))
  r_su_ob  <- terra::setValues(terra::rast(r_ob), rep(1.0, 20L))
  i_fwd <- matrix(0L, 4L, 5L); i_fwd[1L, 1L] <- 1L
  i_bwd <- matrix(0L, 4L, 5L); i_bwd[2L, 4L] <- 1L
  sfwd <- esm_simulate_dispersal(terra::setValues(terra::rast(r_ob), as.vector(t(i_fwd))), r_su_ob,
                                 engine = "radial_maturity", barriers = r_bar_ob, disp_kernel = c(0, 0, 1.0, 1.0),
                                 steps_per_period = 1L, n_reps = 4L, seed = 1L)
  sbwd <- esm_simulate_dispersal(terra::setValues(terra::rast(r_ob), as.vector(t(i_bwd))), r_su_ob,
                                 engine = "radial_maturity", barriers = r_bar_ob, disp_kernel = c(0, 0, 1.0, 1.0),
                                 steps_per_period = 1L, n_reps = 4L, seed = 1L)
  pf_f <- matrix(terra::values(sfwd$prob_final, mat = FALSE), 4L, 5L, byrow = TRUE)[2L, 4L]
  pf_b <- matrix(terra::values(sbwd$prob_final, mat = FALSE), 4L, 5L, byrow = TRUE)[1L, 1L]
  expect_equal(pf_f, pf_b)

  # 3. Explicit suit_scale: reject 1.5 under default "0_1", clamp 1.005 gently, accept "0_1000" explicitly
  expect_error(esm_simulate_dispersal(r_init, r_suit * 1.5, suit_scale = "0_1"), "exceeds \\[0, 1\\]")
  expect_message(esm_simulate_dispersal(r_init, r_suit * 1.005, suit_scale = "0_1", n_reps = 1L, steps_per_period = 1L),
                 "Clamping minor")
  s_1000 <- esm_simulate_dispersal(r_init, r_suit * 950, suit_scale = "0_1000", n_reps = 2L, steps_per_period = 1L)
  expect_s3_class(s_1000, "esm_dispersal_sim")

  # 4. Maturity age >= 32768 (int32_t, zero int16_t overflow!) & kissmig extinction
  s_age <- esm_simulate_dispersal(r_init, r_suit, ini_mat_age = 40000L, full_mat_age = 40000L,
                                  steps_per_period = 2L, n_reps = 2L, seed = 1L)
  expect_equal(s_age$trajectory$mean_occupied_cells[1L], 1.0)
  s_ext <- esm_simulate_dispersal(r_init, r_suit, engine = "moore_weighted", moore_p_extinct = 1.0,
                                  steps_per_period = 2L, n_reps = 3L, seed = 1L)
  expect_equal(max(terra::values(s_ext$prob_final, mat = FALSE), na.rm = TRUE), 0.0)

  # 5. OpenMP >= 2048 cells (50 x 50 = 2500): bit-identical 1T == 2T!
  r50 <- terra::rast(nrows = 50L, ncols = 50L, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000, crs = "EPSG:32634")
  i50 <- rep(0L, 2500L); i50[1275L] <- 1L
  s1 <- esm_simulate_dispersal(terra::setValues(terra::rast(r50), i50), terra::setValues(terra::rast(r50), rep(0.7, 2500L)),
                               steps_per_period = 3L, n_reps = 8L, seed = 9L, n_threads = 1L)
  s2 <- esm_simulate_dispersal(terra::setValues(terra::rast(r50), i50), terra::setValues(terra::rast(r50), rep(0.7, 2500L)),
                               steps_per_period = 3L, n_reps = 8L, seed = 9L, n_threads = 2L)
  expect_identical(as.numeric(terra::values(s1$prob_final, mat = FALSE)),
                   as.numeric(terra::values(s2$prob_final, mat = FALSE)))
})

test_that("v0.4.1 HIGH: Empty analogous E-space returns NA for NDT and CENFA is invariant to env_fut NAs", {
  set.seed(420L)
  bg1 <- data.frame(e1 = stats::runif(300L, -10, -8), e2 = stats::runif(300L, -2, 2))
  bg2 <- data.frame(e1 = stats::runif(300L,  8,  10), e2 = stats::runif(300L, -2, 2))
  o1  <- data.frame(e1 = stats::runif(40L, -9.5, -8.5), e2 = stats::runif(40L, -1, 1))
  o2  <- data.frame(e1 = stats::runif(40L,  8.5,  9.5), e2 = stats::runif(40L, -1, 1))
  ov <- esm_niche_overlap(o1, o2, bg1 = bg1, bg2 = bg2, grid_res = 60L, bw = c(0.12, 0.12), n_perm = 49L, seed = 1L)
  expect_equal(ov$prop_analogous, 0.0)
  expect_true(is.na(ov$NDT$D))
  expect_true(is.na(ov$NDT$I))
  expect_true(is.na(ov$NDT$p_equiv_lower))

  # CENFA baseline metrics & sensitivity map strictly invariant to NAs in env_fut!
  r0 <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  cur <- c(
    terra::setValues(terra::rast(r0), xy[, 1] / 10 + stats::rnorm(400L, 0, 0.2)),
    terra::setValues(terra::rast(r0), xy[, 2] / 10 + stats::rnorm(400L, 0, 0.2))
  )
  names(cur) <- c("v1", "v2")
  fut_na <- cur + c(0.5, -0.3)
  v_f1 <- terra::values(fut_na[[1L]], mat = FALSE)
  v_f1[1:40] <- NA_real_
  terra::values(fut_na[[1L]]) <- v_f1
  sp_w <- terra::setValues(terra::rast(r0), as.numeric(xy[, 1] > 8 & xy[, 2] > 6))

  c_base <- esm_cnfa(cur, sp_w, env_fut = NULL, make_maps = TRUE)
  c_fut  <- esm_cnfa(cur, sp_w, env_fut = fut_na, make_maps = TRUE)
  expect_equal(c_fut$marginality, c_base$marginality, tolerance = 1e-12)
  expect_equal(c_fut$sensitivity, c_base$sensitivity, tolerance = 1e-12)
  expect_equal(unname(c_fut$s_factor), unname(c_base$s_factor), tolerance = 1e-12)
  # Sensitivity map must remain finite on cells 1:40 while exposure/vulnerability are NA there!
  expect_true(all(is.finite(terra::values(c_fut$maps[["sensitivity"]], mat = FALSE)[1:40])))
  expect_true(all(is.na(terra::values(c_fut$maps[["exposure"]], mat = FALSE)[1:40])))
  # map_mask = "valid_species" (default) vs "occupied"
  c_occ <- esm_cnfa(cur, sp_w, env_fut = NULL, map_mask = "occupied", make_maps = TRUE)
  expect_gt(sum(is.finite(terra::values(c_base$maps[["sensitivity"]], mat = FALSE))),
            sum(is.finite(terra::values(c_occ$maps[["sensitivity"]], mat = FALSE))))

  # ENphylo rejects misaligned species SpatRaster!
  skip_if_not_installed("ape")
  tr3 <- ape::compute.brlen(ape::rtree(3L, tip.label = c("s1", "s2", "s3")))
  r_bad <- terra::rast(nrows = 10L, ncols = 10L, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:32634")
  terra::values(r_bad) <- 1
  expect_error(esm_phylo_impute_niche(cur, list(s1 = sp_w, s2 = sp_w, s3 = r_bad), tr3, min_occ = 5L),
               "geometry does not match")
})

test_that("v0.4.1 HIGH + MEDIUM: Strict null retention, PSOCK 1-vs-2 determinism, same-cell CV grouping, pROC union grid, PA allow_relax & RNG invariance", {
  # 1. Exact union-threshold pROC on sparse 2-point test set (0.50 / 0.48 = 1.0416667, NOT inflated test-only trapezoid!)
  bg_s <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  te_s <- c(0.2, 0.8)
  pr_u <- esm_proc(bg_s, te_s, omission_E = 0.5, n_iter = 20L, seed = 1L)
  expect_equal(pr_u$auc_full, 0.50, tolerance = 1e-12)
  expect_equal(pr_u$ratio_full, 0.50 / 0.48, tolerance = 1e-12)

  # 2. Same-cell duplicate presences MUST NEVER split across train & test in ANY CV method
  set.seed(430L)
  r20 <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000, crs = "EPSG:32634")
  xy <- terra::crds(r20, na.rm = FALSE)
  env20 <- c(terra::setValues(terra::rast(r20), xy[, 1] / 10000), terra::setValues(terra::rast(r20), xy[, 2] / 10000))
  names(env20) <- c("b1", "b2")
  occ_dup <- data.frame(
    x = c(rep(5500, 3L), rep(10500, 3L), stats::runif(14L, 2000, 18000)),
    y = c(rep(5500, 3L), rep(10500, 3L), stats::runif(14L, 2000, 18000))
  )
  ds_dup <- esm_sample_pseudoabs(occ_dup, env20, n_pa = 60L, n_replicates = 1L, method = "random", seed = 1L)
  dup_cells <- ds_dup$coords$cell[ds_dup$y == 1L]
  for (cm in c("stratified_kfold", "spatial_block", "spatial_band", "knndm", "repeated_split", "loo")) {
    f_d <- esm_make_folds(ds_dup, method = cm, k = 4L, n_splits = 5L, seed = 2L)
    cal <- f_d$calib_list[[1L]]
    p_rows <- which(ds_dup$y[attr(cal, "row_idx")] == 1L)
    p_c <- ds_dup$coords$cell[attr(cal, "row_idx")[p_rows]]
    for (uc in unique(p_c[duplicated(p_c)])) {
      idx_u <- p_rows[p_c == uc]
      for (s in seq_len(ncol(cal))) {
        expect_equal(length(unique(cal[idx_u, s])), 1L)
      }
    }
    if (cm == "knndm") expect_equal(f_d$provenance$pred_coords_source, "replicate_land_coords")
  }

  # 3. Impossible disk_annulus errors by default (allow_relax = FALSE) and warns with allow_relax = TRUE
  expect_error(
    esm_sample_pseudoabs(occ_dup[1:8, ], env20, method = "disk_annulus", min_dist_m = 50000, max_dist_m = 60000),
    "left 0 candidate cells"
  )
  expect_warning(
    ds_rel <- esm_sample_pseudoabs(occ_dup[1:8, ], env20, method = "disk_annulus",
                                   min_dist_m = 50000, max_dist_m = 60000, allow_relax = TRUE),
    "falling back"
  )
  expect_true(ds_rel$provenance$fallback_pool)

  # 4. esm_clean_env_outliers separates unassessed_indices for NA rows
  df_o <- data.frame(v1 = c(stats::rnorm(30L), NA_real_, 25.0), v2 = c(stats::rnorm(30L), 0.1, -25.0))
  eo <- esm_clean_env_outliers(df_o, vars = c("v1", "v2"), min_methods = 2L)
  expect_equal(eo$unassessed_indices, 31L)
  expect_equal(eo$outlier_indices, 32L)
  expect_false(31L %in% eo$clean_indices)

  # 5. Strict min_retain on heavily masked raster refuses degraded draws (records NA, no random fallback!)
  env_hole <- env20
  v_h <- terra::values(env_hole[[1L]], mat = FALSE)
  # Keep ONLY observed presence cells + 15 PA cells valid so no shifted draw can retain >= 95%
  p_cells_h <- unique(ds_dup$coords$cell[ds_dup$y == 1L])
  pa_cells_h <- ds_dup$coords$cell[ds_dup$y == 0L][1:15]
  keep_h <- union(p_cells_h, pa_cells_h)
  v_h[setdiff(seq_len(terra::ncell(env_hole)), keep_h)] <- NA_real_
  terra::values(env_hole[[1L]]) <- v_h
  expect_warning(
    nt_fail <- esm_null_test(ds_dup, method = "torus", env_raster = env_hole, n_rep = 2L,
                             min_retain = 0.99, max_attempts = 20L,
                             fit_args = list(num_trees = 40L, cv_num_trees = 20L), seed = 1L),
    "failed strict retention"
  )
  expect_true(all(!nt_fail$null_dist$accepted))
  expect_true(all(is.na(nt_fail$null_dist$AUC)))

  # 6. PSOCK n_workers = 1 vs n_workers = 2 bit-identical & preserves caller .Random.seed!
  set.seed(777L)
  seed_before <- .Random.seed
  f_band <- esm_make_folds(ds_dup, method = "spatial_band", k = 3L, band_axis = "lat", seed = 5L)
  nt_w1 <- esm_null_test(ds_dup, folds = f_band, method = "random", n_rep = 4L,
                         fit_args = list(num_trees = 40L, cv_num_trees = 20L), n_workers = 1L, seed = 11L)
  expect_equal(nt_w1$provenance$fold_spec$band_axis, "lat")
  expect_identical(.Random.seed, seed_before)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    nt_w2 <- esm_null_test(ds_dup, folds = f_band, method = "random", n_rep = 4L,
                           fit_args = list(num_trees = 40L, cv_num_trees = 20L), n_workers = 2L, seed = 11L)
    expect_identical(nt_w1$null_dist$AUC, nt_w2$null_dist$AUC)
    expect_identical(.Random.seed, seed_before)
  }
})
