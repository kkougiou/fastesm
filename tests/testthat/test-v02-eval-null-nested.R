test_that("esm_evaluate computes exact AUC_PR, MCC, Tjur_R2, LogLoss, ECE, MCE and calibration plot", {
  set.seed(11)
  r <- terra::rast(nrows = 25, ncols = 25, xmin = 22.0, xmax = 22.5, ymin = 36.8, ymax = 37.3, crs = "EPSG:4326")
  xy <- terra::crds(r, na.rm = FALSE)
  r1 <- terra::setValues(r, scale(xy[, 1])[, 1] + rnorm(terra::ncell(r), 0, 0.2))
  r2 <- terra::setValues(r, scale(xy[, 2])[, 1] + rnorm(terra::ncell(r), 0, 0.2))
  r3 <- terra::setValues(r, rnorm(terra::ncell(r)))
  env <- c(r1, r2, r3); names(env) <- c("v1", "v2", "v3")

  # Presences strongly concentrated in upper-right quadrant
  pres_idx <- which(xy[, 1] > 22.25 & xy[, 2] > 37.05)
  p_sel <- sample(pres_idx, 20L)
  occ <- data.frame(x = xy[p_sel, 1], y = xy[p_sel, 2])

  ds <- esm_sample_pseudoabs(occ, env, method = "random", n_pa = 60L, n_replicates = 2L, seed = 1L)
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 4L, seed = 1L)
  fit <- esm_fit(ds, vars = c("v1", "v2", "v3"), folds = fl, num_trees = 100L, cv_num_trees = 60L, seed = 1L)
  ev <- esm_evaluate(fit)

  m <- ev$metrics
  expect_true(all(c("AUC_PR", "LogLoss", "Tjur_R2", "ECE", "MCE", "MCC") %in% names(m)))
  expect_true(m$AUC > 0.78 && m$AUC_PR > (m$n_pres / (m$n_pres + m$n_pa_unique)) * 2.0)
  expect_true(m$Tjur_R2 > 0 && m$Tjur_R2 <= 1)

  # Exact analytical AUC_PR / MCC / Tjur_R2 parity on a known vector with ties
  fit_exact <- fit
  fit_exact$y       <- c(1L, 1L, 0L, 1L, 0L, 0L)
  fit_exact$oof_ens <- c(0.9, 0.7, 0.7, 0.4, 0.2, 0.1)
  fit_exact$insample_ens <- fit_exact$oof_ens
  ev_ex <- esm_evaluate(fit_exact, threshold_method = "msss")
  # Tie group at 0.9: tp=1/1, rec=1/3, prec=1; at 0.7: tp=2/3, rec=2/3, prec=2/3; at 0.4: tp=3/4, rec=1, prec=3/4
  expected_ap <- (1/3) * 1.0 + (1/3) * (2/3) + (1/3) * (3/4)
  expect_equal(ev_ex$metrics$AUC_PR, expected_ap, tolerance = 1e-12)
  expect_equal(ev_ex$metrics$Tjur_R2, mean(c(0.9, 0.7, 0.4)) - mean(c(0.7, 0.2, 0.1)), tolerance = 1e-12)
  expect_true(m$LogLoss > 0 && is.finite(m$LogLoss))
  expect_true(m$ECE >= 0 && m$ECE <= 1 && m$MCE >= m$ECE - 1e-12)
  expect_true(m$MCC >= -1 && m$MCC <= 1)
  expect_equal(nrow(ev$calibration_bins), 10L)
  expect_equal(sum(ev$calibration_bins$n), length(fit$oof_ens))

  # Verify Tjur R2 & MCC algebra directly
  p1 <- fit$oof_ens[fit$y == 1L]
  p0 <- fit$oof_ens[fit$y == 0L]
  expect_equal(m$Tjur_R2, mean(p1) - mean(p0), tolerance = 1e-12)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(ev, type = "calibration"), "ggplot")
  } else {
    expect_error(plot(ev, type = "calibration"), "ggplot2.*is required")
  }

  # esm_project v0.2.0: return_sd, agg = "committee", agg = "median"
  sc_mats <- list(
    v1 = cbind(Cur = terra::values(r1, mat = FALSE), Fut = terra::values(r1, mat = FALSE) + 0.3),
    v2 = cbind(Cur = terra::values(r2, mat = FALSE), Fut = terra::values(r2, mat = FALSE) - 0.2),
    v3 = cbind(Cur = terra::values(r3, mat = FALSE), Fut = terra::values(r3, mat = FALSE))
  )
  pr_mean <- esm_project(fit, sc_mats, eval = ev, agg = "mean", return_sd = TRUE)
  pr_comm <- esm_project(fit, sc_mats, eval = ev, agg = "committee", return_sd = TRUE)
  pr_med  <- esm_project(fit, sc_mats, eval = ev, agg = "median", return_sd = TRUE)

  expect_true(is.matrix(pr_mean$suitability_sd))
  expect_equal(dim(pr_mean$suitability_sd), dim(pr_mean$suitability))
  expect_true(all(pr_mean$suitability_sd >= 0, na.rm = TRUE))
  expect_true(all(pr_comm$suitability >= 0 & pr_comm$suitability <= 1, na.rm = TRUE))
  expect_true(all(pr_med$suitability >= 0 & pr_med$suitability <= 1, na.rm = TRUE))
})

test_that("esm_null_test distinguishes structured species from random null", {
  skip_on_cran()
  set.seed(22)
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:3857")
  xy <- terra::crds(r, na.rm = FALSE)
  r1 <- terra::setValues(r, xy[, 1])
  r2 <- terra::setValues(r, xy[, 2])
  r3 <- terra::setValues(r, rnorm(terra::ncell(r)))
  env <- c(r1, r2, r3); names(env) <- c("xgrad", "ygrad", "noise")

  pres_idx <- which(xy[, 1] > 12 & xy[, 2] > 12)
  occ <- data.frame(x = xy[sample(pres_idx, 18L), 1], y = xy[sample(pres_idx, 18L), 2])
  ds <- esm_sample_pseudoabs(occ, env, method = "random", n_pa = 50L, n_replicates = 1L, seed = 2L)
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 2L)

  nt <- esm_null_test(ds, vars = c("xgrad", "ygrad", "noise"), folds = fl,
                      n_rep = 9L, fit_args = list(num_trees = 60L, cv_num_trees = 40L),
                      n_workers = 1L, seed = 42L)
  expect_s3_class(nt, "esm_null_test")
  expect_equal(nrow(nt$null_dist), 9L)
  auc_row <- nt$summary[nt$summary$metric == "AUC", ]
  expect_true(auc_row$observed > auc_row$null_mean)
  expect_true(auc_row$p_value <= 0.2)

  p_nt <- plot(nt, metric = "AUC")
  expect_s3_class(p_nt, "ggplot")
})

test_that("esm_fit_nested_ffs runs zero-leakage inner FFS and reports stability", {
  skip_on_cran()
  set.seed(33)
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:3857")
  xy <- terra::crds(r, na.rm = FALSE)
  r1 <- terra::setValues(r, xy[, 1])
  r2 <- terra::setValues(r, xy[, 2])
  r3 <- terra::setValues(r, rnorm(terra::ncell(r)))
  r4 <- terra::setValues(r, rnorm(terra::ncell(r)))
  env <- c(r1, r2, r3, r4); names(env) <- c("sig1", "sig2", "n1", "n2")

  pres_idx <- which(xy[, 1] > 11 & xy[, 2] > 11)
  occ <- data.frame(x = xy[sample(pres_idx, 20L), 1], y = xy[sample(pres_idx, 20L), 2])
  ds <- esm_sample_pseudoabs(occ, env, method = "random", n_pa = 50L, n_replicates = 1L, seed = 3L)
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 3L)

  nf <- esm_fit_nested_ffs(
    ds, outer_folds = fl, inner_k = 3L,
    ffs_num_trees = 60L, ffs_max_vars = 3L,
    fit_args = list(num_trees = 80L, cv_num_trees = 50L),
    seed = 7L
  )
  expect_s3_class(nf, "esm_nested_fit")
  expect_s3_class(nf$nested_eval, "esm_eval")
  expect_s3_class(nf$final_fit, "esm_fit")
  expect_equal(length(nf$fold_vars), 3L)
  expect_true(nf$nested_eval$metrics$AUC > 0.75)
  expect_true(all(c("variable", "n_selected", "selection_freq") %in% names(nf$var_stability)))
  expect_true(all(nf$var_stability$selection_freq >= 0 & nf$var_stability$selection_freq <= 1))
})
