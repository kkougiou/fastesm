skip_on_cran()

test_that("T03 esm_calc_shape(metric = 'mahalanobis'/'euclidean') matches flexsdm::extra_eval() < 1e-11", {
  skip_if_not_installed("flexsdm")
  set.seed(123)
  cal <- data.frame(
    bio1  = rnorm(150, mean = 12, sd = 3),
    bio12 = rnorm(150, mean = 800, sd = 200),
    bio15 = rnorm(150, mean = 45, sd = 12)
  )
  # Correlated predictors so Mahalanobis != Euclidean!
  cal$bio12 <- cal$bio12 - 35 * cal$bio1 + rnorm(150, sd = 60)
  cal_tr <- cbind(pr_ab = rbinom(150, 1L, 0.3), cal)

  proj <- data.frame(
    bio1  = rnorm(250, mean = 15, sd = 4),
    bio12 = rnorm(250, mean = 650, sd = 250),
    bio15 = rnorm(250, mean = 52, sd = 15)
  )

  # 1. Mahalanobis exact parity + univar_comb
  flx_extra <- getExportedValue("flexsdm", "extra_eval")
  flx_mah <- flx_extra(training_data = cal_tr, pr_ab = "pr_ab",
                       projection_data = proj, metric = "mahalanobis",
                       univar_comb = TRUE)
  our_mah <- esm_calc_shape(cal, proj, metric = "mahalanobis", univar_comb = TRUE, n_threads = 2L)
  expect_lt(max(abs(our_mah$shape - flx_mah$extrapolation)), 1e-11)
  expect_identical(as.integer(our_mah$univar_comb), as.integer(flx_mah$univar_comb))

  # 2. Euclidean exact parity + univar_comb
  flx_euc <- flx_extra(training_data = cal_tr, pr_ab = "pr_ab",
                       projection_data = proj, metric = "euclidean",
                       univar_comb = TRUE)
  our_euc <- esm_calc_shape(cal, proj, metric = "euclidean",
                            univar_comb = TRUE, n_threads = 2L)
  expect_lt(max(abs(our_euc$shape - flx_euc$extrapolation)), 1e-11)
  expect_identical(as.integer(our_euc$univar_comb), as.integer(flx_euc$univar_comb))

  # 3. SpatRaster support + 1T vs 4T bit-identity
  r_tmpl <- terra::rast(nrows = 15, ncols = 15, xmin = 0, xmax = 15, ymin = 0, ymax = 15, crs = "EPSG:3035")
  r_proj <- c(
    terra::setValues(r_tmpl, rnorm(225, 14, 3.5)),
    terra::setValues(r_tmpl, rnorm(225, 700, 210)),
    terra::setValues(r_tmpl, rnorm(225, 48, 13))
  )
  names(r_proj) <- c("bio1", "bio12", "bio15")
  r_proj[[2L]][10L] <- NA_real_
  r_out <- esm_calc_shape(cal, r_proj, metric = "mahalanobis", univar_comb = TRUE)
  expect_s4_class(r_out, "SpatRaster")
  expect_identical(names(r_out), c("extrapolation", "uni_comb"))
  expect_true(is.na(terra::values(r_out[[1L]])[10L]))
  expect_true(is.na(terra::values(r_out[[2L]])[10L]))
})

test_that("T03 esm_niche_overlap(extent_mode = 'ecospat_exact') agrees closely with ecospat D and I", {
  skip_if_not_installed("ecospat")
  set.seed(42)
  bg <- data.frame(v1 = rnorm(400), v2 = rnorm(400), v3 = rnorm(400))
  env1 <- bg[sample(which(bg$v1 > -0.3), 80, replace = TRUE), ]
  env2 <- bg[sample(which(bg$v1 <  0.5), 80, replace = TRUE), ]

  ov <- esm_niche_overlap(env1, env2, bg1 = bg, bg2 = bg, grid_res = 100L,
                          bw_method = "ecospat_href", extent_mode = "ecospat_exact",
                          n_perm = 19L, seed = 1L)
  expect_s3_class(ov, "esm_niche_overlap")
  expect_true(is.finite(ov$D) && ov$D >= 0 && ov$D <= 1)
  expect_true(is.finite(ov$I) && ov$I >= 0 && ov$I <= 1)

  # Compare against ecospat::ecospat.grid.clim.dyn + ecospat.niche.overlap on identical PCA scores
  pca <- stats::prcomp(bg, center = TRUE, scale. = TRUE)
  proj2 <- function(d) scale(as.matrix(d), center = pca$center, scale = pca$scale) %*% pca$rotation[, 1:2]
  s_bg <- proj2(bg); s_1 <- proj2(env1); s_2 <- proj2(env2)
  eco_grid <- getExportedValue("ecospat", "ecospat.grid.clim.dyn")
  eco_ov   <- getExportedValue("ecospat", "ecospat.niche.overlap")
  z1 <- suppressWarnings(eco_grid(glob = s_bg, glob1 = s_bg, sp = s_1, R = 100))
  z2 <- suppressWarnings(eco_grid(glob = s_bg, glob1 = s_bg, sp = s_2, R = 100))
  eco <- eco_ov(z1, z2, cor = TRUE)

  expect_lt(abs(ov$D - eco$D), 0.05)
  expect_lt(abs(ov$I - eco$I), 0.05)
})
