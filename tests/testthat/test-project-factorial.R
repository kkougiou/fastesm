skip_on_cran()

test_that("esm_project matches native predict.ranger exactly, is bit-identical across chunk_cells & raster streaming, and sanitizes unseen factor levels", {
  set.seed(601)
  # Build small synthetic raster grid (20x20 = 400 cells) with 2 continuous + 1 categorical layer
  r_cur <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                       crs = "EPSG:3035", nlyrs = 3)
  names(r_cur) <- c("bio1", "bio12", "lulc")
  v1 <- seq(-2, 2, length.out = 400) + rnorm(400, 0, 0.2)
  v2 <- rep(seq(-1.5, 1.5, length.out = 20), each = 20) + rnorm(400, 0, 0.2)
  lc <- sample(1:3, 400, replace = TRUE)
  # Make an entire middle row chunk (rows 6..10 -> cells 101..200) NA to test all-NA chunk safety!
  v1[101:200] <- NA_real_
  terra::values(r_cur) <- cbind(v1, v2, lc)
  terra::set.cats(r_cur, layer = 3L, value = data.frame(id = 1:3, lulc = c("forest", "shrub", "grass")))

  # Future raster: warmer bio1 + shifted bio12 + UNSEEN category "urban" (id=4) in cells 1..10
  r_fut <- terra::rast(r_cur)
  lc_f <- lc
  lc_f[1:10] <- 4L
  terra::values(r_fut) <- cbind(v1 + 2.5, v2 - 0.8, lc_f)
  terra::set.cats(r_fut, layer = 3L, value = data.frame(id = 1:4, lulc = c("forest", "shrub", "grass", "urban")))

  # Presences concentrated in warm/high-v2 cells (strong signal across OS C++ RNGs)
  valid_all <- which(!is.na(v1))
  xy_all <- terra::xyFromCell(r_cur, valid_all)
  p_prob <- 1 / (1 + exp(-(2.5 * v1[valid_all] + 1.5 * v2[valid_all])))
  p_idx <- sample(seq_along(valid_all), size = 25L, prob = p_prob)
  pres_df <- data.frame(x = xy_all[p_idx, 1L], y = xy_all[p_idx, 2L])

  ds <- esm_sample_pseudoabs(pres_df, r_cur, method = "random", n_pa = 80L, n_replicates = 1L, seed = 61L)
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 5L, seed = 61L)
  # Check the default on its own merits. The first pair can have a small
  # positive score even though neither categorical pair exceeds zero.
  ordinary <- esm_fit(ds, folds = folds, backend = "ranger", num_trees = 80L,
                      keep_raw_models = TRUE, seed = 61L)
  scores <- pmax(2 * ordinary$pair_weights$auc_oof - 1, 0)
  expect_true(any(scores > 0))
  expect_false(ordinary$provenance$fallback_equal)
  expect_equal(ordinary$pair_weights$weight, scores)
  expect_true(all(ordinary$provenance$training_prior$prior == .5))

  # A strict threshold of one forces the existing fallback, keeping the
  # categorical pairs in all the chunk, level and prediction checks below.
  expect_warning(
    fit <- esm_fit(ds, folds = folds, backend = "ranger", num_trees = 80L,
                   keep_raw_models = TRUE, seed = 61L, min_weight = 1),
    "All bivariate models had weight <= min_weight; falling back to equal weights"
  )
  expect_true(fit$provenance$fallback_equal)
  expect_true(all(fit$pair_weights$retained))
  expect_true(all(fit$pair_weights$weight == 1))
  expect_true(all(fit$provenance$training_prior$prior == .5))
  ev <- esm_evaluate(fit)

  # 1. Raster streaming with small chunk_cells = 60L (forces multiple row chunks including all-NA rows!)
  td <- tempfile("shards_test_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  pr_r1 <- esm_project(
    fit, scenarios = list(Current = r_cur, Future = r_fut), eval = ev,
    baseline = "Current", scale = 1.0, chunk_cells = 60L,
    shard_dir = td, species_id = "SpTest", save_novelty_mask = TRUE,
    return_matrices = TRUE, check_ranges = FALSE
  )
  # Same raster streaming with large chunk_cells = 10000L
  pr_r2 <- esm_project(
    fit, scenarios = list(Current = r_cur, Future = r_fut), eval = ev,
    baseline = "Current", scale = 1.0, chunk_cells = 10000L,
    return_matrices = TRUE, check_ranges = FALSE
  )

  # Exact bit-for-bit equality across chunk sizes
  expect_identical(pr_r1$suitability, pr_r2$suitability)
  expect_identical(pr_r1$shape, pr_r2$shape)
  expect_identical(pr_r1$binary$Opt_Shape100, pr_r2$binary$Opt_Shape100)

  # 2. Exact parity vs direct native predict.ranger() on valid seen-category rows!
  vc <- pr_r1$grid_meta$valid_cells
  df_cur <- terra::extract(r_cur, vc)
  df_fut <- terra::extract(r_fut, vc)
  pr_df <- esm_project(
    fit, scenarios = list(Current = df_cur, Future = df_fut), eval = ev,
    baseline = "Current", scale = 1.0, chunk_cells = 75L,
    return_matrices = TRUE, check_ranges = FALSE
  )
  expect_identical(pr_r1$suitability, pr_df$suitability)
  expect_identical(pr_r1$shape, pr_df$shape)

  # Native predict.ranger reference on Current (all factor levels seen)
  raw_mods <- fit$raw_models$models
  raw_w    <- fit$raw_models$weights
  p_nat <- numeric(nrow(df_cur))
  for (k in seq_along(raw_mods)) {
    pk <- stats::predict(raw_mods[[k]], data = df_cur, num.threads = 1L)$predictions[, "1"]
    p_nat <- p_nat + raw_w[k] * pk
  }
  p_nat <- p_nat / sum(raw_w)
  expect_lt(max(abs(pr_r1$suitability[, "Current"] - p_nat), na.rm = TRUE), 1e-13)

  # 3. Unseen factor level ("urban") sanitized cleanly -> NA suitability, Shape = Inf, binary = 0L
  unseen_pos <- which(as.character(df_fut$lulc) == "urban")
  expect_gt(length(unseen_pos), 0L)
  expect_true(all(is.na(pr_r1$suitability[unseen_pos, "Future"])))
  expect_true(all(is.infinite(pr_r1$shape[unseen_pos, "Future"])))
  expect_true(all(pr_r1$binary$Opt_Shape100[unseen_pos, "Future"] == 0L))

  # 4. scale = 1000.0 produces binary classifications identical to scale = 1.0
  pr_1000 <- esm_project(
    fit, scenarios = list(Current = df_cur, Future = df_fut), eval = ev,
    baseline = "Current", scale = 1000.0, return_matrices = TRUE, check_ranges = FALSE
  )
  expect_identical(pr_df$binary$Opt_Shape100, pr_1000$binary$Opt_Shape100)
  expect_lt(max(abs(pr_1000$suitability[, "Current"] - 1000 * pr_df$suitability[, "Current"]), na.rm = TRUE), 1e-11)

  # 5. Shard merge round-trip matches in-memory binary matrix bit-for-bit!
  cube_dir <- tempfile("cube_test_")
  on.exit(unlink(cube_dir, recursive = TRUE), add = TRUE)
  cb <- esm_cube_merge(
    cube_dir = cube_dir,
    shard_table = pr_r1$shard_table,
    grid_meta = pr_r1$grid_meta,
    species_meta = data.frame(species = "SpTest", stringsAsFactors = FALSE),
    src_summary = pr_r1$src_summary
  )
  sl_fut <- esm_cube_slice(cb, "Opt_Shape100", "Future")[, 1L]
  exp_fut <- ifelse(is.na(pr_r1$binary$Opt_Shape100[, "Future"]), 0L, pr_r1$binary$Opt_Shape100[, "Future"])
  expect_identical(as.integer(sl_fut), as.integer(exp_fut))
})

test_that("esm_classify_interaction passes all sign-fixed synthetic assertions and esm_calc_src guards zero-baseline", {
  # All 9 canonical cases + opposing-sign edge cases
  dA  <- c( 0.0,  2.0, -2.0, -5.0,  0.0, -3.0, -3.0, -3.0, -5.0, -6.0, -6.0)
  dB  <- c( 0.0,  3.0,  4.0,  0.0, -4.0, -2.0, -2.0, -2.0, -3.0,  3.0,  2.0)
  dAB <- c( 0.0,  6.0,  1.0, -5.0, -4.0, -5.0, -8.0, -4.0, -2.0, -3.0, -7.0)
  res <- esm_classify_interaction(dA, dB, dAB, tol = 0.5, driver_a = "Climate", driver_b = "LULC")

  expected <- c(
    "No Change",
    "Net Gain",
    "Net Gain",
    "Only Climate",
    "Only LULC",
    "Additive",
    "Synergistic (Super-additive)",
    "Antagonistic (Sub-additive)",
    "Antagonistic (Mitigative)",
    "Additive",
    "Synergistic (Super-additive)"
  )
  expect_identical(as.character(res$class), expected)
  expect_equal(res$I, dAB - (dA + dB))

  # Zero-baseline SRC must return NA_real_ (never NaN or Inf)
  s0 <- esm_calc_src(c(0L, 0L, 0L, 0L), c(0L, 1L, 0L, 0L))
  expect_equal(s0$N_Cur, 0)
  expect_true(is.na(s0$PercLoss) && !is.nan(s0$PercLoss))
  expect_true(is.na(s0$SRC_FullDisp) && !is.nan(s0$SRC_FullDisp))

  # Multi-scale paired Wilcoxon comparison
  src_mock <- data.frame(
    species = rep(paste0("Sp", 1:10), each = 2L),
    regime = "Opt_Shape100",
    scenario = "SSP585",
    scale = rep(c("Domain", "Core"), times = 10L),
    SRC_FullDisp = as.vector(rbind(seq(-50, -10, length.out = 10), seq(-70, -20, length.out = 10))),
    stringsAsFactors = FALSE
  )
  cmp <- esm_compare_scales(src_mock, metric = "SRC_FullDisp")
  expect_equal(nrow(cmp$wilcoxon), 1L)
  expect_equal(cmp$wilcoxon$n_species, 10L)
  expect_lt(cmp$wilcoxon$p_holm, 0.01)
  expect_equal(cmp$wilcoxon$rank_biserial, 1.0)
})

test_that("esm_calc_factorial runs single-species counterfactuals with independent Shape masking", {
  set.seed(602)
  n_p <- 20L; n_a <- 80L
  df <- data.frame(
    clim = c(rnorm(n_p, 1.5, 0.6), rnorm(n_a, 0, 1.2)),
    lulc = c(rnorm(n_p, -1.0, 0.6), rnorm(n_a, 0.5, 1.2)),
    elev = rnorm(n_p + n_a, 1000, 200)
  )
  coords <- data.frame(x = runif(n_p + n_a, 0, 100), y = runif(n_p + n_a, 0, 100))
  ds <- structure(list(
    coords = coords, env_data = df, y = c(rep(1L, n_p), rep(0L, n_a)),
    pa_table = matrix(TRUE, n_p + n_a, 1L, dimnames = list(NULL, "PA1")),
    n_pres = n_p, n_pa_per_rep = n_a, n_replicates = 1L, provenance = list(stage = "mock")
  ), class = "esm_dataset")
  f <- esm_make_folds(ds, method = "stratified_kfold", k = 4L, seed = 62L)
  fit <- esm_fit(ds, folds = f, num_trees = 60L, seed = 62L)
  ev  <- esm_evaluate(fit)

  cur_e <- df[1:30, ]
  fut_e <- cur_e
  fut_e$clim <- cur_e$clim + 3.0
  fut_e$lulc <- cur_e$lulc + 2.0

  fac <- esm_calc_factorial(
    fit = fit, eval = ev, cur_env = cur_e, fut_env = fut_e,
    driver_a_vars = "clim", driver_b_vars = "lulc",
    shape_cutoff = 100, response = "suitability", tol = 0.02,
    driver_a = "Climate", driver_b = "LULC"
  )
  expect_s3_class(fac, "esm_factorial")
  expect_equal(nrow(fac$cells), 30L)
  expect_equal(sum(fac$summary$n_cells), 30L)
})
