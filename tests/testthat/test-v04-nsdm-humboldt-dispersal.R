skip_on_cran()

test_that("esm_fit_nested & esm_project_nested satisfy algebraic coupling and zero OOF leakage", {
  set.seed(120L)
  # Coarse global 20x20 raster & fine regional 40x40 raster
  r_glob <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 40000, ymin = 0, ymax = 40000, crs = "EPSG:32634")
  xy_g <- terra::crds(r_glob, na.rm = FALSE)
  env_g <- c(
    terra::setValues(terra::rast(r_glob), (xy_g[, 1] - 20000) / 10000),
    terra::setValues(terra::rast(r_glob), (xy_g[, 2] - 20000) / 10000)
  )
  names(env_g) <- c("g1", "g2")

  r_reg <- terra::rast(nrows = 30L, ncols = 30L, xmin = 10000, xmax = 30000, ymin = 10000, ymax = 30000, crs = "EPSG:32634")
  xy_r <- terra::crds(r_reg, na.rm = FALSE)
  env_r <- c(
    terra::setValues(terra::rast(r_reg), (xy_r[, 1] - 20000) / 5000),
    terra::setValues(terra::rast(r_reg), sin(xy_r[, 2] / 3000))
  )
  names(env_r) <- c("r1", "r2")

  occ_g <- data.frame(x = stats::runif(25L, 12000, 32000), y = stats::runif(25L, 12000, 32000))
  occ_r <- occ_g[occ_g$x >= 10000 & occ_g$x <= 30000 & occ_g$y >= 10000 & occ_g$y <= 30000, , drop = FALSE]
  if (nrow(occ_r) < 12L) occ_r <- data.frame(x = stats::runif(16L, 14000, 26000), y = stats::runif(16L, 14000, 26000))

  ds_g <- esm_sample_pseudoabs(occ_g, env_g, n_pa = 80L, n_replicates = 1L, method = "random", seed = 1L)
  ds_r <- esm_sample_pseudoabs(occ_r, env_r, n_pa = 80L, n_replicates = 1L, method = "random", seed = 2L)

  # Multiplicative geometric & product
  nm_geom <- suppressWarnings(esm_fit_nested(ds_g, ds_r, coupling = "multiply", multiply_mode = "geometric",
                            fit_args = list(num_trees = 60L, cv_num_trees = 40L, zero_weight_policy = "equal_fallback"), seed = 1L))
  pr_geom <- esm_project_nested(nm_geom, env_g, env_r, threshold = 0.5)
  vg <- terra::values(pr_geom$global_pred, mat = FALSE)
  vr <- terra::values(pr_geom$regional_pred, mat = FALSE)
  vn <- terra::values(pr_geom$nested, mat = FALSE)
  expect_equal(vn, sqrt(pmax(0, vg) * pmax(0, vr)), tolerance = 1e-12)
  expect_true(all(vn >= 0 & vn <= 1, na.rm = TRUE))

  nm_prod <- suppressWarnings(esm_fit_nested(ds_g, ds_r, coupling = "multiply", multiply_mode = "product",
                            fit_args = list(num_trees = 60L, cv_num_trees = 40L, zero_weight_policy = "equal_fallback"), seed = 1L))
  pr_prod <- esm_project_nested(nm_prod, env_g, env_r)
  expect_equal(terra::values(pr_prod$nested, mat = FALSE),
               terra::values(pr_prod$global_pred, mat = FALSE) * terra::values(pr_prod$regional_pred, mat = FALSE),
               tolerance = 1e-12)

  # Zero-leakage OOF covariate coupling
  nm_cov <- suppressWarnings(esm_fit_nested(ds_g, ds_r, global_env_raster = env_g, coupling = "covariate",
                           fit_args = list(num_trees = 60L, cv_num_trees = 40L, zero_weight_policy = "equal_fallback"), seed = 1L))
  expect_true("nsdm_global_suit" %in% nm_cov$regional_fit$vars)
  expect_true(nm_cov$provenance$oof_coverage_complete)
  pr_cov <- esm_project_nested(nm_cov, env_g, env_r)
  vc <- terra::values(pr_cov$nested, mat = FALSE)
  expect_true(all(vc >= 0 & vc <= 1, na.rm = TRUE))
})

test_that("humboldt PNTI detects interior vs boundary truncation and NOT vs NDT separates analogous space", {
  set.seed(130L)
  bg <- data.frame(e1 = stats::runif(1500L, -3, 3), e2 = stats::runif(1500L, -3, 3))
  occ_interior <- data.frame(e1 = stats::rnorm(60L, 0.0, 0.35), e2 = stats::rnorm(60L, 0.0, 0.35))
  occ_boundary <- data.frame(e1 = stats::runif(60L, 2.3, 3.0),  e2 = stats::runif(60L, 2.3, 3.0))

  tr_int <- esm_niche_truncation(occ_interior, bg, grid_res = 80L)
  tr_bnd <- esm_niche_truncation(occ_boundary, bg, grid_res = 80L)
  expect_s3_class(tr_int, "esm_niche_truncation")
  expect_lt(tr_int$PNTI, 0.15)
  expect_equal(tr_int$risk_tier, "Low")
  expect_gt(tr_bnd$PNTI, 0.30)
  expect_equal(tr_bnd$risk_tier, "High")

  # E-space rarefaction reduces clustered occurrences
  occ_dup <- rbind(occ_interior, occ_interior, occ_interior)
  tr_rar <- esm_niche_truncation(occ_dup, bg, grid_res = 80L, rarefy_res = 15L)
  expect_lt(tr_rar$n_occ_used, tr_rar$n_occ_input)

  # NOT vs NDT: two backgrounds overlapping only on e1 in [-1, 1];
  # both species share identical niche inside [-0.5, 0.5] plus non-analogous tails -> NDT_D > NOT_D!
  bg1 <- data.frame(e1 = stats::runif(1200L, -4, 1), e2 = stats::runif(1200L, -2, 2))
  bg2 <- data.frame(e1 = stats::runif(1200L, -1, 4), e2 = stats::runif(1200L, -2, 2))
  o1  <- data.frame(e1 = c(stats::rnorm(35L, 0, 0.3), stats::runif(35L, -3.5, -2.0)),
                    e2 = stats::rnorm(70L, 0, 0.4))
  o2  <- data.frame(e1 = c(stats::rnorm(35L, 0, 0.3), stats::runif(35L,  2.0,  3.5)),
                    e2 = stats::rnorm(70L, 0, 0.4))
  ov1 <- esm_niche_overlap(o1, o2, bg1 = bg1, bg2 = bg2, grid_res = 80L,
                           analogous_only = "both", n_perm = 99L, seed = 7L, n_threads = 1L)
  ov2 <- esm_niche_overlap(o1, o2, bg1 = bg1, bg2 = bg2, grid_res = 80L,
                           analogous_only = "both", n_perm = 99L, seed = 7L, n_threads = 2L)
  expect_gt(ov1$NDT$D, ov1$NOT$D)
  expect_equal(ov1$NDT$D, ov2$NDT$D, tolerance = 1e-12)
  expect_equal(ov1$NOT$D, ov2$NOT$D, tolerance = 1e-12)
  expect_equal(ov1$p_values$ndt_equiv_D, ov2$p_values$ndt_equiv_D, tolerance = 1e-12)
})

test_that("esm_simulate_dispersal (MigClim / kissmig / megaSDM) respects strong barriers, LDD, maturity & 1T==2T", {
  nr <- 21L; nc <- 21L
  r0 <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 2100, ymin = 0, ymax = 2100, crs = "EPSG:32634")
  init_m <- matrix(0L, nr, nc); init_m[11L, 4L] <- 1L
  r_init <- terra::setValues(terra::rast(r0), as.vector(t(init_m)))
  r_suit <- c(
    terra::setValues(terra::rast(r0), rep(0.95, nr * nc)),
    terra::setValues(terra::rast(r0), rep(0.95, nr * nc)),
    terra::setValues(terra::rast(r0), rep(0.95, nr * nc))
  )
  # Solid vertical strong barrier at column 11 (code = 2)
  bar_m <- matrix(0L, nr, nc); bar_m[, 11L] <- 2L
  r_bar <- terra::setValues(terra::rast(r0), as.vector(t(bar_m)))

  # 1. MigClim with NO LDD: strong barrier completely prevents crossing to columns > 11
  sim_block1 <- esm_simulate_dispersal(
    init_occ = r_init, suit_stack = r_suit, engine = "radial_maturity",
    barriers = r_bar, barrier_type = "strong", disp_kernel = c(0.9, 0.6, 0.3), ldd_freq = 0.0,
    steps_per_period = 4L, n_reps = 10L, seed = 42L, n_threads = 1L
  )
  sim_block2 <- esm_simulate_dispersal(
    init_occ = r_init, suit_stack = r_suit, engine = "radial_maturity",
    barriers = r_bar, barrier_type = "strong", disp_kernel = c(0.9, 0.6, 0.3), ldd_freq = 0.0,
    steps_per_period = 4L, n_reps = 10L, seed = 42L, n_threads = 2L
  )
  expect_s3_class(sim_block1, "esm_dispersal_sim")
  # Bit-identical 1T == 2T!
  expect_equal(max(abs(terra::values(sim_block1$prob_final) - terra::values(sim_block2$prob_final)), na.rm = TRUE), 0.0)
  expect_equal(max(abs(terra::values(sim_block1$arrival_step) - terra::values(sim_block2$arrival_step)), na.rm = TRUE), 0.0)
  # Right side of barrier (cols 12..21) must have 0 colonization
  prob_mat <- matrix(terra::values(sim_block1$prob_final, mat = FALSE), nrow = nr, ncol = nc, byrow = TRUE)
  expect_equal(max(prob_mat[, 12:nc]), 0.0)
  expect_gt(sum(prob_mat[, 1:10] > 0), 5L)

  # 2. LDD jumps over strong barrier!
  sim_ldd <- esm_simulate_dispersal(
    init_occ = r_init, suit_stack = r_suit, engine = "radial_maturity",
    barriers = r_bar, barrier_type = "strong", disp_kernel = c(0.9, 0.6), ldd_freq = 0.4,
    ldd_range_cells = c(8L, 14L), steps_per_period = 4L, n_reps = 10L, seed = 99L
  )
  prob_ldd <- matrix(terra::values(sim_ldd$prob_final, mat = FALSE), nrow = nr, ncol = nc, byrow = TRUE)
  expect_gt(sum(prob_ldd[, 12:nc] > 0), 0L)

  # 3. Maturity delay (ini_mat_age = 3 slows colonization vs ini_mat_age = 1)
  sim_fast <- esm_simulate_dispersal(r_init, r_suit[[1L]], engine = "radial_maturity",
                                     disp_kernel = c(0.8), ini_mat_age = 1L,
                                     steps_per_period = 5L, n_reps = 8L, seed = 7L)
  sim_slow <- esm_simulate_dispersal(r_init, r_suit[[1L]], engine = "radial_maturity",
                                     disp_kernel = c(0.8), ini_mat_age = 3L,
                                     steps_per_period = 5L, n_reps = 8L, seed = 7L)
  expect_gt(sim_fast$trajectory$mean_occupied_cells[5L], sim_slow$trajectory$mean_occupied_cells[5L])

  # 4. kissmig & megaSDM engines execute cleanly with monotonic spread
  sim_k <- esm_simulate_dispersal(r_init, r_suit, engine = "moore_weighted",
                                  moore_p_exp = 1.0, steps_per_period = 3L, n_reps = 6L, seed = 5L)
  sim_m <- esm_simulate_dispersal(r_init, r_suit, engine = "radial_suitability",
                                  disp_kernel = c(0.9, 0.5), steps_per_period = 2L, n_reps = 6L, seed = 5L)
  expect_true(all(diff(sim_k$trajectory$mean_occupied_cells) >= -1e-9))
  expect_true(all(diff(sim_m$trajectory$mean_occupied_cells) >= -1e-9))
})
