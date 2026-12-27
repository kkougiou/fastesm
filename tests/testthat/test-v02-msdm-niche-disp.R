skip_on_cran()

test_that("esm_restrict_projection OBR, PRES, MCP, BMCP restrict disconnected patches accurately", {
  # Construct 20x20 grid with TWO disconnected suitable islands + ocean NA band
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000, crs = "EPSG:3857")
  m <- matrix(0.1, nrow = 20, ncol = 20)
  m[3:6, 3:6]     <- 0.9   # Island A (contains presence!)
  m[15:18, 15:18] <- 0.9   # Island B (suitable but UNOCCUPIED!)
  m[1:2, 1:20]    <- NA    # Ocean NA strip
  terra::values(r) <- as.numeric(t(m))

  # Single presence inside Island A (row 4, col 4 -> x ~ 3500, y ~ 16500)
  xy_a <- terra::xyFromCell(r, (4 - 1) * 20 + 4)
  pres <- data.frame(x = xy_a[, 1], y = xy_a[, 2])

  # 1. OBR: keeps ONLY Island A (16 cells), zeroes Island B (16 cells), preserves NA!
  obr <- esm_restrict_projection(r, pres, method = "OBR", threshold = 0.5)
  expect_s3_class(obr, "esm_restricted_projection")
  expect_equal(obr$n_before, 32L)
  expect_equal(obr$n_after, 16L)
  expect_equal(sum(is.na(terra::values(obr$raster))), 40L)

  # 2. PRES binary & gaussian decay
  pr_bin <- esm_restrict_projection(r, pres, method = "PRES", threshold = 0.5, buffer_m = 5000, decay = "binary")
  expect_equal(pr_bin$n_after, 16L)
  pr_gau <- esm_restrict_projection(r, pres, method = "PRES", buffer_m = 5000, decay = "gaussian")
  expect_true(max(terra::values(pr_gau$mask), na.rm = TRUE) <= 1.0)

  # 3. MCP & BMCP with 3 presences in Island A
  p3 <- terra::xyFromCell(r, c((3 - 1) * 20 + 3, (6 - 1) * 20 + 3, (6 - 1) * 20 + 6))
  mcp <- esm_restrict_projection(r, as.data.frame(p3), method = "MCP", threshold = 0.5)
  bmcp <- esm_restrict_projection(r, as.data.frame(p3), method = "BMCP", threshold = 0.5, buffer_m = 2000)
  expect_true(mcp$n_after > 0L && mcp$n_after <= 16L)
  expect_true(bmcp$n_after >= mcp$n_after && bmcp$n_after <= 16L)
})

test_that("esm_dispersal_constrain enforces exact O(H*W) stepwise dispersal limits", {
  # 10x10 projected grid, 1000 m cells
  r0 <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3857")
  m0 <- matrix(0L, 10, 10); m0[5, 2] <- 1L                     # t0: col 2
  m1 <- matrix(0L, 10, 10); m1[5, 4] <- 1L; m1[5, 9] <- 1L     # t1: col 4 (2 km away, REACHABLE) & col 9 (7 km, BLOCKED)
  m2 <- matrix(0L, 10, 10); m2[5, 6] <- 1L; m2[5, 10] <- 1L    # t2: col 6 (2 km from col 4, REACHABLE stepping-stone!) & col 10 (BLOCKED)

  st <- c(
    terra::setValues(r0, as.integer(t(m0))),
    terra::setValues(r0, as.integer(t(m1))),
    terra::setValues(r0, as.integer(t(m2)))
  )
  names(st) <- c("Cur", "Mid", "Late")

  disp <- esm_dispersal_constrain(st, max_dist_m = 2500, n_threads = 2L)
  expect_s3_class(disp, "esm_dispersal")
  expect_equal(disp$summary$n_constrained, c(1L, 1L, 1L))
  expect_equal(disp$summary$n_unconstrained, c(1L, 2L, 2L))
  # Verify stepping stone at (row 5, col 6) IS reached while (row 5, col 10) is 0
  v2 <- matrix(terra::values(disp$raster[[3L]], mat = FALSE), nrow = 10, ncol = 10, byrow = TRUE)
  expect_equal(v2[5, 6], 1)
  expect_equal(v2[5, 10], 0)

  # Zero dispersal keeps only cells occupied in t0
  disp0 <- esm_dispersal_constrain(st, max_dist_m = 0)
  expect_equal(disp0$summary$n_constrained, c(1L, 0L, 0L))
})

test_that("esm_niche_overlap and esm_niche_breadth are accurate and thread-deterministic", {
  set.seed(101)
  bg <- data.frame(tmean = rnorm(600, 15, 4), prec = rnorm(600, 700, 200), elev = rnorm(600, 800, 300))
  # Identical vs separated niches
  e1 <- data.frame(tmean = rnorm(60, 12, 1.2), prec = rnorm(60, 900, 80), elev = rnorm(60, 1200, 120))
  e2_same <- data.frame(tmean = rnorm(60, 12, 1.2), prec = rnorm(60, 900, 80), elev = rnorm(60, 1200, 120))
  e2_diff <- data.frame(tmean = rnorm(60, 21, 1.2), prec = rnorm(60, 400, 80), elev = rnorm(60, 200, 120))

  ov_same <- esm_niche_overlap(e1, e2_same, bg1 = bg, bg2 = bg, grid_res = 60L, n_perm = 99L, seed = 7L, n_threads = 1L)
  ov_diff_1t <- esm_niche_overlap(e1, e2_diff, bg1 = bg, bg2 = bg, grid_res = 60L, n_perm = 99L, seed = 7L, n_threads = 1L)
  ov_diff_2t <- esm_niche_overlap(e1, e2_diff, bg1 = bg, bg2 = bg, grid_res = 60L, n_perm = 99L, seed = 7L, n_threads = 2L)

  expect_s3_class(ov_same, "esm_niche_overlap")
  expect_true(ov_same$D > 0.70 && ov_same$I > 0.85)
  expect_true(ov_same$coue["stability"] > 0.90)
  expect_true(ov_diff_1t$D < 0.30)
  expect_true(ov_diff_1t$coue["expansion"] > 0.40)
  expect_true(ov_diff_1t$p_values$equiv_D_lower <= 0.05)
  # Thread determinism: 1T vs 2T bit-exact!
  expect_equal(ov_diff_1t$D, ov_diff_2t$D, tolerance = 1e-15)
  expect_equal(ov_diff_1t$null_equiv$D, ov_diff_2t$null_equiv$D, tolerance = 1e-15)

  # Niche breadth: uniform suitability -> B2 == 1; single-cell -> B2 == 0
  nb_u <- esm_niche_breadth(rep(0.5, 100L), env_data = bg, occ_env = e1)
  expect_equal(nb_u$B2, 1.0, tolerance = 1e-12)
  expect_true(is.finite(nb_u$marginality) && nb_u$marginality > 0)
  expect_true(is.finite(nb_u$specialization) && nb_u$specialization > 1)
  nb_1 <- esm_niche_breadth(c(1.0, rep(0.0, 99L)))
  expect_equal(nb_1$B2, 0.0, tolerance = 1e-12)
})

test_that("esm_run_formulations, esm_variance_partition, and esm_response_curves work cleanly", {
  set.seed(55)
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:3857")
  xy <- terra::crds(r, na.rm = FALSE)
  env <- c(
    terra::setValues(r, xy[, 1]),
    terra::setValues(r, xy[, 2]),
    terra::setValues(r, xy[, 1] * 0.5 + rnorm(400, 0, 2)),
    terra::setValues(r, rnorm(400))
  )
  names(env) <- c("bio1", "bio12", "lulc1", "elev")
  pres_idx <- which(xy[, 1] > 11 & xy[, 2] > 11)
  occ <- data.frame(x = xy[sample(pres_idx, 18L), 1], y = xy[sample(pres_idx, 18L), 2])
  ds <- esm_sample_pseudoabs(occ, env, method = "random", n_pa = 45L, n_replicates = 1L, seed = 5L)

  blks <- list(climate = c("bio1", "bio12"), lulc = "lulc1", static = "elev")
  fm <- esm_run_formulations(
    ds, blocks = blks,
    formulations = list(CC_LULC = c("climate", "lulc", "static"), CC = c("climate", "static")),
    fit_args = list(num_trees = 60L, cv_num_trees = 40L),
    seed = 5L
  )
  expect_s3_class(fm, "esm_formulations")
  expect_equal(nrow(fm$comparison), 2L)
  expect_true(all(c("CC_LULC", "CC") %in% fm$comparison$formulation))

  # Response curves 1D + 2D + ggplot
  rc1 <- esm_response_curves(fm$fits$CC_LULC, type = "1d", n_grid = 25L, plot = TRUE)
  expect_true(is.data.frame(rc1$data) && nrow(rc1$data) > 0L)
  expect_s3_class(rc1$plot, "ggplot")
  rc2 <- esm_response_curves(fm$fits$CC_LULC, vars = fm$fits$CC_LULC$vars[1:2], type = "2d", n_grid = 12L, plot = TRUE)
  expect_equal(nrow(rc2$data), 144L)
  expect_s3_class(rc2$plot, "ggplot")

  # Variance partitioning ANOVA + ggplot
  grid_vp <- expand.grid(gcm = c("G1", "G2", "G3"), ssp = c("SSP1", "SSP5"), period = c("2050", "2090"))
  grid_vp$SRC_FullDisp <- ifelse(grid_vp$ssp == "SSP5", -45, -15) +
    ifelse(grid_vp$period == "2090", -15, 0) + rnorm(nrow(grid_vp), 0, 2)
  vp <- esm_variance_partition(grid_vp, response = "SRC_FullDisp", factors = c("gcm", "ssp", "period"))
  expect_s3_class(vp, "esm_variance_partition")
  expect_equal(sum(vp$table$pct_seq), 100, tolerance = 1e-9)
  expect_true(vp$table$pct_seq[vp$table$term == "ssp"] > 50)
  p_vp <- plot(vp)
  expect_s3_class(p_vp, "ggplot")
})
