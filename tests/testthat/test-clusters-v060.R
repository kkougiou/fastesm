test_that("T04 Cluster 1: esm_select_thinning, spatial_block_opt, esm_homogenize_na, esm_interp_scenarios", {
  set.seed(101)
  r_base <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000,
                        ymin = 0, ymax = 20000, crs = "EPSG:3035")
  xy <- terra::crds(r_base)
  env <- c(
    terra::setValues(r_base, xy[, 1] / 10000 + rnorm(400, sd = 0.2)),
    terra::setValues(r_base, xy[, 2] / 10000 + rnorm(400, sd = 0.2))
  )
  names(env) <- c("bio1", "bio12")

  # 1. esm_select_thinning (distances_m shortcut + explicit list)
  occ <- data.frame(x = runif(45, 500, 19500), y = runif(45, 500, 19500))
  sel <- esm_select_thinning(occ, env, distances_m = c(0, 1500, 3500, 6000), min_occ = 5L, seed = 1L)
  expect_s3_class(sel, "esm_thinning_selection")
  expect_equal(sum(sel$diagnostics$selected), 1L)
  expect_gte(nrow(sel$selected_data), 5L)

  sel_low <- esm_select_thinning(
    list(raw = occ, sub = occ[seq(1, 45, by = 2), ]),
    env, method = "lowest_moran"
  )
  expect_s3_class(sel_low, "esm_thinning_selection")

  # 2. esm_make_folds(method = "spatial_block_opt")
  n <- 120L
  coords <- data.frame(x = runif(n, 0, 20000), y = runif(n, 0, 20000))
  ed <- data.frame(bio1 = coords$x / 10000 + rnorm(n, sd = 0.3),
                   bio12 = coords$y / 10000 + rnorm(n, sd = 0.3))
  y <- rbinom(n, 1L, stats::plogis(0.9 * scale(ed$bio1)[, 1] - 0.7 * scale(ed$bio12)[, 1]))
  ds <- structure(
    list(y = as.integer(y), coords = coords, env_data = ed,
         pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
         provenance = list(stage = "sample_pseudoabs", is_lonlat = FALSE)),
    class = "esm_dataset"
  )
  fl_opt <- esm_make_folds(ds, method = "spatial_block_opt", k = 4L, num_grids = 10L, seed = 3L)
  expect_s3_class(fl_opt, "esm_folds")
  expect_identical(fl_opt$method_used, "spatial_block_opt")
  expect_false(is.null(fl_opt$block_grid[[1L]]))
  expect_gt(nrow(fl_opt$block_grid[[1L]]$candidates), 0L)

  # 3. esm_homogenize_na (single stack + multi-scenario list)
  e1 <- env; e2 <- env + 1.0
  e1[[1L]][c(1L, 12L)] <- NA_real_
  e1[[2L]][c(12L, 25L)] <- NA_real_
  e2[[1L]][c(30L)] <- NA_real_
  h_one <- esm_homogenize_na(e1)
  expect_identical(which(is.na(terra::values(h_one[[1L]]))), c(1L, 12L, 25L))
  expect_identical(which(is.na(terra::values(h_one[[2L]]))), c(1L, 12L, 25L))
  h_list <- esm_homogenize_na(list(cur = e1, fut = e2))
  expect_identical(which(is.na(terra::values(h_list$cur[[1L]]))), c(1L, 12L, 25L, 30L))
  expect_identical(which(is.na(terra::values(h_list$fut[[2L]]))), c(1L, 12L, 25L, 30L))

  # 4. esm_interp_scenarios (single-layer SpatRaster, multi-layer SpatRaster, and matrix)
  r_2020 <- terra::setValues(r_base, 10)
  r_2024 <- terra::setValues(r_base, 14)
  ts1 <- esm_interp_scenarios(r_2020, r_2024, y1 = 2020, y2 = 2024, name_prefix = "ssp245")
  expect_s4_class(ts1, "SpatRaster")
  expect_identical(names(ts1), paste0("ssp245_", 2020:2024))
  expect_equal(as.numeric(terra::values(ts1[[3L]])[1L]), 12, tolerance = 1e-12)

  ts_stk <- esm_interp_scenarios(env, env + c(4, 8), y1 = 2020, y2 = 2022)
  expect_true(is.list(ts_stk) && length(ts_stk) == 3L)
  expect_equal(as.numeric(terra::values(ts_stk[["2021"]][[2L]])[1L]),
               as.numeric(terra::values(env[[2L]])[1L]) + 4, tolerance = 1e-12)
})

test_that("T05 Cluster 2: esm_varimp_perm, esm_plot_pdp, esm_plot_bpdp, esm_plot_extrapolation (light mode)", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  set.seed(202)
  n <- 150L
  env <- data.frame(
    strong = rnorm(n),
    medium = rnorm(n),
    noise  = rnorm(n)
  )
  y <- rbinom(n, 1L, stats::plogis(2.2 * env$strong - 0.9 * env$medium))
  ds <- structure(
    list(y = as.integer(y), coords = data.frame(x = runif(n), y = runif(n)), env_data = env,
         pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
         provenance = list(stage = "sample_pseudoabs")),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  mf <- esm_fit_multi(ds, algorithms = c("rf", "glm", "gam"), folds = folds,
                      num_trees = 40L, cv_num_trees = 30L, seed = 1L)
  ens <- esm_ensemble(mf, method = "weighted_mean")

  # 1. Permutation variable importance ranks strong > noise for BOTH esm_fit & esm_ensemble
  for (obj in list(mf$fits$glm, ens)) {
    vi_cor <- esm_varimp_perm(obj, n_perm = 6L, metric = "cor", seed = 5L)
    vi_auc <- esm_varimp_perm(obj, n_perm = 6L, metric = "auc", seed = 5L)
    expect_s3_class(vi_cor, "esm_varimp_perm")
    expect_identical(vi_cor$summary$variable[1L], "strong")
    expect_gt(vi_cor$summary$mean_imp[vi_cor$summary$variable == "strong"],
              vi_cor$summary$mean_imp[vi_cor$summary$variable == "noise"])
    expect_gt(vi_auc$summary$mean_imp[vi_auc$summary$variable == "strong"],
              vi_auc$summary$mean_imp[vi_auc$summary$variable == "noise"])
  }

  # 2. Light-mode PDP, BPDP, and Extrapolation plots
  p_pdp  <- plot(ens, type = "pdp", n_grid = 20L, max_bg = 25L)
  p_bpdp <- plot(ens, type = "bpdp", vars = c("strong", "medium"), n_grid = 15L)
  expect_s3_class(p_pdp, "ggplot")
  expect_s3_class(p_bpdp, "ggplot")
  expect_identical(p_pdp$theme$plot.background$fill, "#FFFFFF")
  expect_identical(p_bpdp$theme$plot.background$fill, "#FFFFFF")

  r_t <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10, crs = "EPSG:3035")
  r_p <- c(terra::setValues(r_t, rnorm(100, 1.5)), terra::setValues(r_t, rnorm(100, -1.0)), terra::setValues(r_t, rnorm(100)))
  names(r_p) <- c("strong", "medium", "noise")
  sh_r <- esm_calc_shape(env, r_p, metric = "mahalanobis", univar_comb = TRUE)
  p_ex_map <- esm_plot_extrapolation(sh_r, type = "map")
  p_ex_uc  <- esm_plot_extrapolation(sh_r, type = "univar_comb")
  p_ex_den <- esm_plot_extrapolation(sh_r, type = "density")
  expect_s3_class(p_ex_map, "ggplot")
  expect_s3_class(p_ex_uc, "ggplot")
  expect_s3_class(p_ex_den, "ggplot")
  expect_identical(p_ex_map$theme$plot.background$fill, "#FFFFFF")
})

test_that("T06 Cluster 3 (fastesm): esm_uncertainty_map (pair_sd, algorithm_sd, bootstrap) and esm_plot_src_density", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  set.seed(303)
  n <- 120L
  env <- data.frame(bio1 = rnorm(n), bio12 = rnorm(n), bio15 = rnorm(n))
  y <- rbinom(n, 1L, stats::plogis(1.3 * env$bio1 - 0.9 * env$bio12))
  ds <- structure(
    list(y = as.integer(y), coords = data.frame(x = runif(n), y = runif(n)), env_data = env,
         pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
         provenance = list(stage = "sample_pseudoabs")),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  mf <- esm_fit_multi(ds, algorithms = c("glm", "gam", "sre"), folds = folds, seed = 1L)
  ens <- esm_ensemble(mf, method = "weighted_mean")

  r_t <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000, crs = "EPSG:3035")
  r_cur <- c(terra::setValues(r_t, rnorm(64)), terra::setValues(r_t, rnorm(64)), terra::setValues(r_t, rnorm(64)))
  names(r_cur) <- c("bio1", "bio12", "bio15")
  r_fut <- r_cur + c(0.8, -0.5, 0.2)

  u_pair <- esm_uncertainty_map(mf$fits$glm, list(cur = r_cur, fut = r_fut), method = "pair_sd")
  u_alg  <- esm_uncertainty_map(ens, list(cur = r_cur, fut = r_fut), method = "algorithm_sd", stat = "iqr")
  u_boot <- esm_uncertainty_map(mf$fits$glm, list(cur = data.frame(bio1 = rnorm(25), bio12 = rnorm(25), bio15 = rnorm(25))),
                                method = "bootstrap", n_boot = 4L, stat = "sd", seed = 7L)

  expect_s3_class(u_pair, "esm_uncertainty")
  expect_s4_class(u_pair$uncertainty, "SpatRaster")
  expect_s4_class(u_alg$uncertainty, "SpatRaster")
  expect_true(is.matrix(u_boot$uncertainty) && all(u_boot$uncertainty >= 0, na.rm = TRUE))

  src_df <- data.frame(
    scenario = rep(paste0("GCM_", 1:10), 2),
    regime = rep(c("Opt_Shape100", "Opt_Untrunc"), each = 10),
    SRC_FullDisp = c(rnorm(10, -30, 8), rnorm(10, -10, 6))
  )
  p_src <- esm_plot_src_density(src_df)
  expect_s3_class(p_src, "ggplot")
  expect_identical(p_src$theme$plot.background$fill, "#FFFFFF")
})


test_that("esm_select_thinning retains 100% of well-separated occurrences including last row", {
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0, ymax = 30000, crs = "EPSG:3035")
  xy <- terra::crds(r, na.rm = FALSE)
  env <- c(
    terra::setValues(terra::rast(r), (xy[, 1L] - 15000) / 8000),
    terra::setValues(terra::rast(r), (xy[, 2L] - 15000) / 8000)
  )
  names(env) <- c("bio1", "bio12")
  # 10 points spaced 3,000 m apart horizontally -> none should be dropped at 10 m thinning!
  occ <- data.frame(x = seq(1500, 28500, by = 3000), y = rep(15000, 10L))
  res <- esm_select_thinning(occ, env, distances_m = c(0, 10, 5000), min_occ = 4L, seed = 1L)
  n_d0  <- res$diagnostics$n_occ[res$diagnostics$dist_m == 0]
  n_d10 <- res$diagnostics$n_occ[res$diagnostics$dist_m == 10]
  expect_equal(n_d0, 10L)
  expect_equal(n_d10, 10L)
  # Ensure 10 m thinning keeps the final row x = 28500
  res10 <- esm_select_thinning(occ, env, distances_m = c(10), min_occ = 4L, seed = 1L)
  expect_equal(nrow(res10$selected_data), 10L)
  expect_true(28500 %in% res10$selected_data$x)
})
