test_that("esm_calc_mess, esm_calc_exdet, and esm_limiting_factor match exact analytical formulas <= 1e-12", {
  set.seed(501)
  # Strongly correlated calibration covariates to test both Type-1 univariate and Type-2 correlation novelty!
  z <- seq(-2, 2, length.out = 200)
  cal <- cbind(bio1 = z, bio12 = 0.92 * z + rnorm(200, 0, 0.15))

  proj <- rbind(
    c(0.0,  0.0),   # 1: Strictly analogous interior point (NT1 = 0, NT2 << 1, MESS > 0)
    c(-4.0, 0.0),   # 2: Type-1 univariate outside bio1 min -> NT1 = (-4 - (-2)) / 4 = -0.5, MoD = "bio1"
    c(1.5, -1.5),   # 3: Inside univariate ranges of both bio1 & bio12, but breaks correlation -> Type-2 (NT1 = 0, NT2 > 1)!
    c(NA,   0.5)    # 4: NA propagation
  )
  colnames(proj) <- colnames(cal)

  ms1 <- esm_calc_mess(cal, proj, n_threads = 1L)
  ms2 <- esm_calc_mess(cal, proj, n_threads = 2L)
  expect_equal(ms1$mess, ms2$mess, tolerance = 1e-14)
  expect_gt(ms1$mess[1L], 50)
  expect_equal(ms1$mess[2L], -50.0, tolerance = 1e-12)
  expect_identical(ms1$mod[2L], "bio1")
  expect_true(is.na(ms1$mess[4L]) && is.na(ms1$mod[4L]))

  ex1 <- esm_calc_exdet(cal, proj, ridge = 1e-8, n_threads = 1L)
  ex2 <- esm_calc_exdet(cal, proj, ridge = 1e-8, n_threads = 2L)
  expect_equal(ex1$exdet, ex2$exdet, tolerance = 1e-14)
  expect_identical(ex1$class[1:3], c("Analogous", "Type1_Univariate", "Type2_Correlation"))
  expect_equal(ex1$nt1[2L], -0.5, tolerance = 1e-12)
  expect_equal(ex1$exdet[2L], -0.5, tolerance = 1e-12)
  expect_identical(ex1$mod[2L], "bio1")
  expect_equal(ex1$nt1[3L], 0.0)
  expect_gt(ex1$nt2[3L], 1.0)
  expect_true(!is.na(ex1$mod[3L]))
  expect_true(is.na(ex1$mod[1L]))
  expect_true(is.na(ex1$exdet[4L]))

  # SpatRaster path for esm_limiting_factor, esm_calc_mess, esm_calc_exdet
  r1 <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 2)
  r2 <- r1
  terra::values(r1) <- proj[, 1L]
  terra::values(r2) <- proj[, 2L]
  rs <- c(r1, r2); names(rs) <- colnames(cal)
  r_ex <- esm_calc_exdet(cal, rs, n_threads = 2L)
  r_lf <- esm_limiting_factor(cal, rs, metric = "exdet", n_threads = 2L)
  expect_s4_class(r_ex, "SpatRaster")
  expect_equal(names(r_ex), c("ExDet", "NT1", "NT2", "MoD"))
  expect_s4_class(r_lf, "SpatRaster")
  expect_equal(as.numeric(terra::values(r_ex[["ExDet"]], mat = FALSE)), ex1$exdet, tolerance = 1e-12)
})

test_that("esm_niche_matrix matches pairwise esm_niche_overlap <= 1e-12 and 1T == 2T", {
  set.seed(502)
  bg <- data.frame(v1 = rnorm(400), v2 = rnorm(400), v3 = rnorm(400))
  sp_list <- list(
    spA = data.frame(v1 = rnorm(35, -0.5, 0.5), v2 = rnorm(35, 0.2, 0.6), v3 = rnorm(35, 0, 0.8)),
    spB = data.frame(v1 = rnorm(35, -0.4, 0.5), v2 = rnorm(35, 0.3, 0.6), v3 = rnorm(35, 0, 0.8)),
    spC = data.frame(v1 = rnorm(35,  1.2, 0.5), v2 = rnorm(35, -1.0, 0.5), v3 = rnorm(35, 0.5, 0.7))
  )
  nm1 <- esm_niche_matrix(sp_list, bg = bg, grid_res = 60L, bw = c(0.35, 0.35), n_threads = 1L)
  nm2 <- esm_niche_matrix(sp_list, bg = bg, grid_res = 60L, bw = c(0.35, 0.35), n_threads = 2L)
  expect_s3_class(nm1, "esm_niche_matrix")
  expect_equal(nm1$D, nm2$D, tolerance = 1e-14)
  expect_equal(nm1$I, nm2$I, tolerance = 1e-14)
  expect_equal(diag(nm1$D), c(spA = 1, spB = 1, spC = 1))
  expect_gt(nm1$D["spA", "spB"], nm1$D["spA", "spC"])

  # Exact parity with pairwise esm_niche_overlap under shared background & fixed bw
  ov <- esm_niche_overlap(sp_list$spA, sp_list$spB, bg1 = bg, bg2 = bg,
                          grid_res = 60L, bw = c(0.35, 0.35), n_perm = 0L, n_threads = 1L)
  nm_ab <- esm_niche_matrix(sp_list[c("spA", "spB")], bg = bg, grid_res = 60L, bw = c(0.35, 0.35), n_threads = 1L)
  expect_equal(nm_ab$D["spA", "spB"], ov$D, tolerance = 1e-12)
  expect_equal(nm_ab$I["spA", "spB"], ov$I, tolerance = 1e-12)
})

test_that("esm_tune_rf, esm_plot_folds, esm_plot_niche, and esm_auto_report work end-to-end", {
  skip_on_cran()
  set.seed(503)
  n <- 90L
  df <- data.frame(v1 = rnorm(n), v2 = rnorm(n), v3 = rnorm(n))
  y  <- as.integer(df$v1 + 0.7 * df$v2 + rnorm(n, 0, 0.5) > 0)
  ds <- structure(list(
    coords = data.frame(x = runif(n, 0, 10000), y = runif(n, 0, 10000), cell = seq_len(n)),
    env_data = df, y = y,
    pa_table = matrix(TRUE, n, 1L, dimnames = list(NULL, "PA1")),
    n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L), n_replicates = 1L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "spatial_block", k = 4L, seed = 3L)

  tn <- esm_tune_rf(
    ds, folds = fl,
    min_node_size = c(3L, 8L),
    sample_fraction = c(0.7, 0.9),
    weighting = c("somers_d"),
    metric = "AUC",
    num_trees = 80L, cv_num_trees = 50L,
    seed = 9L
  )
  expect_s3_class(tn, "esm_tune")
  expect_equal(nrow(tn$results), 4L)
  expect_s3_class(tn$best_fit, "esm_fit")
  expect_s3_class(tn$best_eval, "esm_eval")

  skip_if_not_installed("ggplot2")
  pf <- plot(fl, dataset = ds)
  expect_true(inherits(pf, "ggplot") || inherits(pf, "patchwork"))

  ov <- esm_niche_overlap(df[y == 1L, ], df[y == 0L, ], bg1 = df, bg2 = df, grid_res = 40L, n_perm = 0L)
  pn <- plot(ov, type = "contour", labels = c("Present", "Background"))
  expect_s3_class(pn, "ggplot")

  out_dir <- tempfile("esm_rep_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  rep_out <- esm_auto_report(
    out_dir = out_dir,
    fit = tn$best_fit,
    eval = tn$best_eval,
    dataset = ds,
    folds = fl,
    niche = ov,
    write_xlsx = TRUE,
    dpi = 150L
  )
  expect_true(dir.exists(file.path(out_dir, "plots")))
  expect_true(dir.exists(file.path(out_dir, "tables")))
  expect_true(file.exists(file.path(out_dir, "tables", "odmap_v1.csv")))
  expect_gt(length(rep_out$plots), 2L)
  expect_gt(length(rep_out$tables), 2L)
})
