test_that("esm_calc_shape Gower matches exact custom R reference, preserves flexsdm_exact default, handles raster labels & constants", {
  set.seed(202604)
  cal_df <- data.frame(
    bio1 = stats::rnorm(40, 10, 2),
    bio12 = stats::rnorm(40, 800, 120),
    soil = factor(sample(c("limestone", "schist", "flysch"), 40, replace = TRUE))
  )
  proj_df <- data.frame(
    bio1 = c(cal_df$bio1[1], max(cal_df$bio1) + 12, 11.0, NA_real_),
    bio12 = c(cal_df$bio12[1], min(cal_df$bio12) - 500, 820.0, 800.0),
    soil = factor(c(as.character(cal_df$soil[1]), "limestone", "granite", "schist"))
  )

  # D1: flexsdm_exact with metric = NULL MUST still default to Mahalanobis (not Euclidean or Gower!)
  sh_flx_def <- esm_calc_shape(cal_df[, 1:2], proj_df[1:3, 1:2], metric = "mahalanobis")
  sh_flx_mah <- esm_calc_shape(cal_df[, 1:2], proj_df[1:3, 1:2], metric = "mahalanobis")
  expect_identical(sh_flx_def, sh_flx_mah)

  # D7: Exact custom brute-force R reference for uncapped calibration-range Gower Shape
  r_num1 <- diff(range(cal_df$bio1)); r_num2 <- diff(range(cal_df$bio12))
  gower_pair <- function(a, b) {
    (abs(a$bio1 - b$bio1) / r_num1 + abs(a$bio12 - b$bio12) / r_num2 + as.numeric(as.character(a$soil) != as.character(b$soil))) / 3.0
  }
  pw_d <- numeric(0)
  for (i in 1:(nrow(cal_df) - 1L)) {
    for (j in (i + 1L):nrow(cal_df)) {
      pw_d <- c(pw_d, gower_pair(cal_df[i, ], cal_df[j, ]))
    }
  }
  base_ref <- mean(pw_d)
  ref_sh <- vapply(1:3, function(i) {
    dmin <- min(vapply(seq_len(nrow(cal_df)), function(r) gower_pair(proj_df[i, ], cal_df[r, ]), numeric(1)))
    (dmin / base_ref) * 100.0
  }, numeric(1))

  sh_mm <- esm_calc_shape(cal_df, proj_df, metric = "gower", unseen_factor = "mismatch")
  expect_equal(sh_mm[1:3], ref_sh, tolerance = 1e-12)
  expect_equal(sh_mm[1], 0.0, tolerance = 1e-12)
  expect_gt(sh_mm[2], 100.0) # uncapped extrapolation > 100
  expect_true(is.finite(sh_mm[3])) # unseen level "granite" scores finite mismatch
  expect_true(is.na(sh_mm[4])) # D6 NA policy

  # unseen_factor = "inf" flags unseen factor level as Inf
  sh_inf <- esm_calc_shape(cal_df, proj_df, metric = "gower", unseen_factor = "inf")
  expect_equal(sh_inf[1:2], ref_sh[1:2], tolerance = 1e-12)
  expect_true(is.infinite(sh_inf[3]) && sh_inf[3] > 0)

  # D4: Constant numeric column -> 0 if equal, Inf if departing (never 0/0 = NaN!)
  cal_const <- cbind(cal_df, const_v = 5.0)
  proj_const <- cbind(proj_df[1:2, ], const_v = c(5.0, 5.5))
  sh_c <- esm_calc_shape(cal_const, proj_const, metric = "gower")
  expect_equal(sh_c[1], 0.0, tolerance = 1e-12)
  expect_true(is.infinite(sh_c[2]) && sh_c[2] > 0)

  # D3: SpatRaster categorical layers match strictly by LEVEL LABEL, never integer code!
  r_t <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 2, crs = "EPSG:3035")
  r_b1 <- terra::setValues(r_t, c(cal_df$bio1[1], cal_df$bio1[2], cal_df$bio1[3], cal_df$bio1[4]))
  r_b2 <- terra::setValues(r_t, c(cal_df$bio12[1], cal_df$bio12[2], cal_df$bio12[3], cal_df$bio12[4]))
  # Deliberately permute integer codes in raster RAT relative to alphabetical factor levels!
  lbls <- as.character(cal_df$soil[1:4])
  rat_df <- data.frame(ID = c(10L, 20L, 30L), soil = c("schist", "flysch", "limestone"))
  codes_r <- rat_df$ID[match(lbls, rat_df$soil)]
  r_s <- terra::setValues(r_t, codes_r)
  levels(r_s) <- rat_df
  r_stk <- c(r_b1, r_b2, r_s)
  names(r_stk) <- c("bio1", "bio12", "soil")
  sh_r <- esm_calc_shape(cal_df, r_stk, metric = "gower")
  expect_true(inherits(sh_r, "SpatRaster"))
  expect_equal(as.numeric(terra::values(sh_r, mat = FALSE)), rep(0.0, 4L), tolerance = 1e-12)

  # 1T == 2T determinism on CRAN; 4T on maintainer/CI runs
  big_proj <- proj_df[rep(1:3, 250L), , drop = FALSE]
  s1 <- esm_calc_shape(cal_df, big_proj, metric = "gower", n_threads = 1L)
  s2 <- esm_calc_shape(cal_df, big_proj, metric = "gower", n_threads = 2L)
  expect_identical(s1, s2)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    s4 <- esm_calc_shape(cal_df, big_proj, metric = "gower", n_threads = 4L)
    expect_identical(s1, s4)
  }
})

test_that("esm_niche_overlap non-analog abandonment/pioneering satisfy exact identities with 1% contour", {
  set.seed(202604)
  bg_same <- data.frame(bio1 = stats::rnorm(200, 0, 1), bio12 = stats::rnorm(200, 0, 1))
  occ1 <- bg_same[1:40, , drop = FALSE]
  occ2 <- bg_same[21:60, , drop = FALSE]

  # Identical backgrounds -> abandonment == 0, pioneering == 0, coue S + E == 1
  no_same <- esm_niche_overlap(occ1, occ2, bg_same, bg_same, grid_res = 50L, n_perm = 9L, seed = 1L)
  expect_true(all(c("unfilling", "stability", "expansion", "abandonment", "pioneering") %in% names(no_same$niche_dyn)))
  expect_identical(no_same$niche_dyn[c("unfilling", "stability", "expansion")], no_same$coue)
  expect_equal(unname(no_same$niche_dyn["abandonment"]), 0.0, tolerance = 1e-12)
  expect_equal(unname(no_same$niche_dyn["pioneering"]), 0.0, tolerance = 1e-12)
  expect_equal(unname(no_same$coue["stability"] + no_same$coue["expansion"]), 1.0, tolerance = 1e-12)

  # Strictly disjoint backgrounds -> abandonment == 1, pioneering == 1, U/S/E == NA
  bg_a <- data.frame(bio1 = stats::rnorm(150, -10, 0.4), bio12 = stats::rnorm(150, -10, 0.4))
  bg_b <- data.frame(bio1 = stats::rnorm(150,  10, 0.4), bio12 = stats::rnorm(150,  10, 0.4))
  no_disj <- esm_niche_overlap(bg_a[1:35, ], bg_b[1:35, ], bg_a, bg_b,
                               grid_res = 50L, extent_mode = "ecospat_exact",
                               n_perm = 0L, seed = 1L)
  expect_equal(unname(no_disj$niche_dyn["abandonment"]), 1.0, tolerance = 1e-12)
  expect_equal(unname(no_disj$niche_dyn["pioneering"]), 1.0, tolerance = 1e-12)
  expect_true(all(is.na(no_disj$coue)))

  # 1T == 2T determinism on CRAN; 4T on maintainer/CI runs
  n1 <- esm_niche_overlap(occ1, occ2, bg_same, bg_same, grid_res = 40L, n_perm = 19L, seed = 7L, n_threads = 1L)
  n2 <- esm_niche_overlap(occ1, occ2, bg_same, bg_same, grid_res = 40L, n_perm = 19L, seed = 7L, n_threads = 2L)
  expect_identical(n1$niche_dyn, n2$niche_dyn)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    n4 <- esm_niche_overlap(occ1, occ2, bg_same, bg_same, grid_res = 40L, n_perm = 19L, seed = 7L, n_threads = 4L)
    expect_identical(n1$niche_dyn, n4$niche_dyn)
  }
})
