skip_on_cran()

test_that("exact dismo 1.3-16 formulas (geo_dist, geo_idw, circles .avgDist, conv_hull) and 1T == 2T", {
  expect_true(utils::packageVersion("fastesm") >= "1.2.0")

  # 1. geo_dist exact formula: 1 / max(1, d / scale)
  tr_x <- c(0, 1000); tr_y <- c(0, 0)
  q_x <- c(0, 500, 2000, 5000); q_y <- c(0, 0, 0, 0)
  gd <- fastesm:::geo_dist_predict_cpp(tr_x, tr_y, q_x, q_y, scale = 1000,
                                       is_lonlat = FALSE, earth_radius_m = 6378137.0, n_threads = 1L)
  expect_equal(gd$min_dist, c(0, 500, 1000, 4000), tolerance = 1e-12)
  expect_equal(gd$pred, c(1.0, 1.0, 1.0, 0.25), tolerance = 1e-12)

  # 2. geo_idw presence-precedence duplicates + max_nbrs = 7
  idw_x <- c(0, 0, 10, 20, 30, 40, 50, 60, 70, 80)
  idw_y <- rep(0, 10)
  # Duplicate at (0,0) with both 0 and 1 -> presence (1) MUST win!
  idw_lbl <- c(0L, 1L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 1L)
  p_idw <- fastesm:::geo_idw_predict_cpp(idw_x, idw_y, idw_lbl, c(0, 5), c(0, 0),
                                         idp = 2.0, max_nbrs = 7L, is_lonlat = FALSE,
                                         earth_radius_m = 6378137.0, n_threads = 1L)
  expect_equal(p_idw[1L], 1.0, tolerance = 1e-12)
  # At x=5, the 7 nearest unique points are x = 0(1), 10(0), 20(0), 30(0), 40(0), 50(0), 60(0)
  d7 <- c(5, 5, 15, 25, 35, 45, 55)
  w7 <- d7^(-2)
  expect_equal(p_idw[2L], w7[1L] / sum(w7), tolerance = 1e-12)

  # 3. circles exact dismo 1.3-16 .avgDist default radius (half median of within-row 10% quantiles incl. 0 diag)
  cx <- c(0, 100, 200, 300, 400); cy <- rep(0, 5)
  dmat <- as.matrix(stats::dist(cbind(cx, cy)))
  q10 <- apply(dmat, 1L, stats::quantile, probs = 0.1, type = 7L)
  rad_expected <- 0.5 * stats::median(q10)
  rad_cpp <- fastesm:::geo_circles_radius_cpp(cx, cy, is_lonlat = FALSE, earth_radius_m = 6378137.0)
  expect_equal(rad_cpp, rad_expected, tolerance = 1e-12)

  # 4. conv_hull inclusive boundary + dateline span > 180 error
  hx <- c(0, 10, 10, 0); hy <- c(0, 0, 10, 10)
  ch <- fastesm:::geo_convhull_predict_cpp(hx, hy, c(5, 0, 10, 11, -1), c(5, 5, 10, 5, 5), n_threads = 1L)
  expect_equal(ch$pred, c(1, 1, 1, 0, 0))
  expect_error(fastesm:::.fesm_check_convhull_lonlat(c(-170, 170, 175), is_lonlat = TRUE), "180")

  # 5. esm_pwd_sample exact greedy matching with injected order + NO silent SSB >= 1 skip
  train_p <- data.frame(x = c(0, 0), y = c(0, 1))
  test_p  <- data.frame(x = c(10, 20, 30), y = c(0, 0, 0))
  # Test absences closer than presences -> SSB = 20 / 9.75 = 2.05 > 1 initially! Must STILL run matching, never skip!
  test_a  <- data.frame(x = c(2, 11, 21, 5), y = c(0, 0, 0, 0))
  pwd <- fastesm:::esm_pwd_sample(test_p, test_a, train_p, tr = 0.33, nearest = TRUE,
                        n_pairs = 1L, is_lonlat = FALSE, order = c(1L, 2L, 3L), seed = 1L)
  expect_s3_class(pwd, "esm_pwd_sample")
  expect_gt(pwd$ssb_before, 1.0)
  expect_equal(as.integer(pwd$matched_idx[, 1L]), c(2L, 3L, NA_integer_))
  expect_equal(pwd$unmatched_pres, 3L)
  expect_true(abs(pwd$ssb_after - 1.0) < abs(pwd$ssb_before - 1.0))
})

test_that("esm_geo_null 3-state buffered CV, multi-replicate pairing, cAUC, and projection", {
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  r1 <- terra::setValues(r, (xy[, 1] / 20000) + 0.1 * sin(xy[, 2] / 3000))
  r2 <- terra::setValues(r, (xy[, 2] / 20000) - 0.1 * cos(xy[, 1] / 3000))
  env_stack <- c(r1, r2); names(env_stack) <- c("bio1", "bio2")

  pres_cells <- which(xy[, 1] > 11000 & xy[, 2] > 11000)[seq(1L, 48L, by = 3L)]
  pa_pool <- setdiff(seq_len(terra::ncell(r)), pres_cells)
  set.seed(7)
  pa1 <- sample(pa_pool, 50L)
  pa2 <- sample(pa_pool, 50L)
  u_pa <- sort(unique(c(pa1, pa2)))
  all_cells <- c(pres_cells, u_pa)
  all_xy <- terra::xyFromCell(env_stack, all_cells)
  pa_tab <- matrix(FALSE, nrow = length(all_cells), ncol = 2L, dimnames = list(NULL, c("PA1", "PA2")))
  pa_tab[seq_along(pres_cells), ] <- TRUE
  pa_tab[length(pres_cells) + match(pa1, u_pa), 1L] <- TRUE
  pa_tab[length(pres_cells) + match(pa2, u_pa), 2L] <- TRUE

  ds <- structure(
    list(
      coords = data.frame(x = all_xy[, 1], y = all_xy[, 2], cell = all_cells),
      env_data = as.data.frame(terra::extract(env_stack, all_cells)),
      y = c(rep(1L, length(pres_cells)), rep(0L, length(u_pa))),
      pa_table = pa_tab, n_pres = length(pres_cells),
      n_pa_per_rep = 50L, n_replicates = 2L, accessible_area = NULL,
      provenance = list(stage = "test", is_lonlat = FALSE)
    ),
    class = "esm_dataset"
  )

  # Build explicit 3-state buffered CV folds (containing -1L excluded buffer rows!)
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  # Inject explicit -1L excluded rows into split 1 of PA1 to verify 3-state exclusion contract
  st1 <- fastesm:::.fesm_fold_state_mat(folds, 1L)
  st1[st1[, 1L] == 1L, 1L][1:2] <- -1L
  folds$state_list <- list(st1, fastesm:::.fesm_fold_state_mat(folds, 2L))
  names(folds$state_list) <- c("PA1", "PA2")
  for (ri in 1:2) {
    attr(folds$state_list[[ri]], "row_idx") <- which(pa_tab[, ri])
    folds$calib_list[[ri]] <- folds$state_list[[ri]] == 1L
    attr(folds$calib_list[[ri]], "row_idx") <- which(pa_tab[, ri])
  }

  fit_glm <- esm_fit(ds, vars = c("bio1", "bio2"), folds = folds, algorithm = "glm", seed = 1L)
  ev_glm  <- esm_evaluate(fit_glm)

  # Refuse summary-only obs_eval without folds!
  expect_error(esm_geo_null(ds, obs_eval = ev_glm), "requires explicit matching `folds`")

  # All 4 geographic null baselines + projection + 1T == 2T
  for (gm in c("geo_dist", "geo_idw", "circles", "conv_hull")) {
    g1 <- esm_geo_null(ds, obs_fit = fit_glm, method = gm, env_raster = env_stack, n_threads = 1L)
    g2 <- esm_geo_null(ds, obs_fit = fit_glm, method = gm, env_raster = env_stack, n_threads = 2L)
    expect_s3_class(g1, "esm_geo_null")
    expect_identical(g1$oof_geo, g2$oof_geo)
    expect_identical(g1$summary, g2$summary)
    expect_true(inherits(g1$projection, "SpatRaster"))
    expect_equal(g1$summary$cAUC_unclamped, g1$summary$AUC_model + 0.5 - g1$summary$AUC_geo, tolerance = 1e-12)
    expect_equal(g1$summary$cAUC, g1$summary$AUC_model + 0.5 - max(0.5, g1$summary$AUC_geo), tolerance = 1e-12)
    expect_true(is.finite(g1$ssb$SSB) && g1$ssb$SSB > 0)
  }

  # Multi-fit support
  mfit <- esm_fit_multi(ds, vars = c("bio1", "bio2"), folds = folds, algorithms = c("glm", "gam"), seed = 1L)
  gm_res <- esm_geo_null(ds, obs_fit = mfit, method = "geo_dist")
  expect_equal(nrow(gm_res$summary), 2L)
  expect_identical(sort(gm_res$summary$algorithm), c("gam", "glm"))
})
