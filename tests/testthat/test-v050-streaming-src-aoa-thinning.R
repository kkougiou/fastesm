skip_on_cran()

test_that("v0.5.0 esm_project disk GeoTIFF streaming matches in-memory and outputs area-weighted km^2 SRC", {
  set.seed(5101)
  # Lon/lat grid spanning 30 deg -> 60 deg N so cell areas vary strongly by latitude!
  nr <- 16L; nc <- 16L
  mk_r <- function(shift = 0) {
    r1 <- terra::rast(nrows = nr, ncols = nc, xmin = 10, xmax = 26, ymin = 30, ymax = 62, crs = "EPSG:4326")
    xy <- terra::crds(r1, df = TRUE)
    v1 <- (xy$y - 45) / 10 + shift + rnorm(nr * nc, 0, 0.2)
    v2 <- (xy$x - 18) / 5  - shift + rnorm(nr * nc, 0, 0.2)
    v3 <- sin(xy$x * 0.2) + rnorm(nr * nc, 0, 0.2)
    # Leave top 2 rows all-NA to verify empty-chunk sequential writeValues handling
    v1[seq_len(2L * nc)] <- NA_real_
    r2 <- r1; r3 <- r1
    terra::values(r1) <- v1; terra::values(r2) <- v2; terra::values(r3) <- v3
    stk <- c(r1, r2, r3); names(stk) <- c("b1", "b2", "b3")
    stk
  }
  r_cur <- mk_r(0)
  r_fut <- mk_r(0.8)
  scens <- list(Cur = r_cur, Fut = r_fut)

  # Sample presences biased toward southern (larger-area) cells
  valid_xy <- terra::crds(r_cur[[1L]], df = TRUE, na.rm = TRUE)
  p_prob <- exp(-(valid_xy$y - 36)^2 / 80)
  pres <- valid_xy[sample.int(nrow(valid_xy), 20L, prob = p_prob), , drop = FALSE]

  ds   <- esm_sample_pseudoabs(pres, env_raster = r_cur, method = "random",
                               n_pa = 60L, n_replicates = 2L, seed = 11L)
  flds <- esm_make_folds(ds, method = "spatial_block", k = 4L, seed = 12L)
  fit  <- esm_fit(ds, folds = flds, num_trees = 60L, cv_num_trees = 30L, seed = 13L)
  ev   <- esm_evaluate(fit, sfbi_method = "kde")

  # Reference in-memory projection
  pr_mem <- esm_project(fit, scens, eval = ev, baseline = "Cur",
                        regimes = list(Opt = list(threshold = "optimal_composite", shape_cutoff = Inf)),
                        chunk_cells = 64L, return_sd = TRUE, return_matrices = TRUE)

  # Disk-streamed GeoTIFF projection (return_matrices = FALSE by default!)
  tdir <- tempfile("esm_proj_stream_")
  on.exit(unlink(tdir, recursive = TRUE), add = TRUE)
  pr_dsk <- esm_project(fit, scens, eval = ev, baseline = "Cur",
                        regimes = list(Opt = list(threshold = "optimal_composite", shape_cutoff = Inf)),
                        raster_out_dir = tdir, write_suitability = TRUE, write_sd = TRUE,
                        write_shape = TRUE, overwrite = TRUE,
                        wopt = list(datatype = "FLT8S"), chunk_cells = 64L)

  expect_null(pr_dsk$suitability)
  expect_null(pr_dsk$suitability_sd)
  expect_null(pr_dsk$shape)
  expect_true(file.exists(pr_dsk$raster_files$suitability))
  expect_true(file.exists(pr_dsk$raster_files$suitability_sd))
  expect_true(file.exists(pr_dsk$raster_files$shape))

  # Exact cell-by-cell numerical parity between streamed GeoTIFF and in-memory matrices
  vc <- pr_mem$grid_meta$valid_cells
  expect_equal(terra::values(pr_dsk$rasters$suitability)[vc, , drop = FALSE],
               pr_mem$suitability, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(terra::values(pr_dsk$rasters$suitability_sd)[vc, , drop = FALSE],
               pr_mem$suitability_sd, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(terra::values(pr_dsk$rasters$shape)[vc, , drop = FALSE],
               pr_mem$shape, tolerance = 1e-12, ignore_attr = TRUE)

  # Area-weighted km^2 SRC columns match exact manual calculation and esm_calc_src()
  req_cols <- c("Area_Cur_km2", "Area_Fut_FullDisp_km2", "Area_Fut_NoDisp_km2",
                "Gain_km2", "Loss_km2", "PercLoss_km2", "PercGain_km2",
                "SRC_FullDisp_km2", "SRC_NoDisp_km2")
  expect_true(all(req_cols %in% names(pr_dsk$src_summary)))
  expect_equal(pr_dsk$src_summary, pr_mem$src_summary, tolerance = 1e-12)

  # Exact manual area verification on Fut scenario
  b0 <- pr_mem$binary$Opt[, "Cur"]
  b1 <- pr_mem$binary$Opt[, "Fut"]
  av <- pr_mem$grid_meta$cell_area_vec_km2
  row_f <- pr_mem$src_summary[pr_mem$src_summary$scenario == "Fut", ]
  expect_equal(row_f$Area_Cur_km2, sum(av[b0 == 1L], na.rm = TRUE), tolerance = 1e-12)
  expect_equal(row_f$Area_Fut_FullDisp_km2, sum(av[b1 == 1L], na.rm = TRUE), tolerance = 1e-12)
  expect_equal(row_f$Loss_km2, sum(av[b0 == 1L & b1 == 0L], na.rm = TRUE), tolerance = 1e-12)

  # esm_calc_src on raw binary matrices with explicit cell_area_km2 reproduces exact area-weighted SRC
  src_raw <- esm_calc_src(b0, b1, cell_area_km2 = av)
  expect_equal(src_raw$Area_Cur_km2, row_f$Area_Cur_km2, tolerance = 1e-12)
  expect_equal(src_raw$SRC_FullDisp_km2, row_f$SRC_FullDisp_km2, tolerance = 1e-12)
})

test_that("v0.5.0 3-state fold contract with buffer_m excludes buffer points from both train and test", {
  set.seed(5102)
  n <- 80L
  coords <- data.frame(x = runif(n, 0, 10000), y = runif(n, 0, 10000))
  env_df <- data.frame(b1 = rnorm(n), b2 = rnorm(n), b3 = rnorm(n))
  y <- c(rep(1L, 25L), rep(0L, n - 25L))
  ds <- structure(
    list(coords = coords, env_data = env_df, y = y,
         pa_table = matrix(TRUE, n, 1L, dimnames = list(NULL, "PA1")),
         n_pres = 25L, n_replicates = 1L),
    class = "esm_dataset"
  )

  # Zero buffer: state_list == 1L matches calib_list == TRUE and 0L matches FALSE
  f0 <- esm_make_folds(ds, method = "spatial_block", k = 4L, buffer_m = 0, is_lonlat = FALSE, seed = 1L)
  expect_true("state_list" %in% names(f0))
  expect_identical(as.logical(f0$state_list[[1L]] == 1L), as.logical(f0$calib_list[[1L]]))
  expect_identical(as.logical(f0$state_list[[1L]] == 0L), as.logical(!f0$calib_list[[1L]]))
  expect_identical(attr(f0$state_list[[1L]], "row_idx"), attr(f0$calib_list[[1L]], "row_idx"))
  expect_equal(sum(f0$state_list[[1L]] == -1L), 0L)

  # Positive buffer: points within 1500 m of held-out test points are coded -1L (excluded)
  fb <- esm_make_folds(ds, method = "spatial_block", k = 4L, buffer_m = 1500, is_lonlat = FALSE, seed = 1L)
  st <- fb$state_list[[1L]]
  expect_true(any(st == -1L))
  # Excluded points are FALSE in calib_list (never trained on) AND != 0L in state_list (never tested on)
  expect_true(all(!fb$calib_list[[1L]][st == -1L]))
  # Verify every retained train point in split 1 is >= 1500 m from every test point in split 1
  tr1 <- which(st[, 1L] == 1L)
  te1 <- which(st[, 1L] == 0L)
  if (length(tr1) > 0L && length(te1) > 0L) {
    dmat <- as.matrix(stats::dist(coords))[tr1, te1, drop = FALSE]
    expect_true(min(dmat) >= 1500 - 1e-9)
  }

  # esm_fit runs cleanly on 3-state buffered folds
  fit_b <- esm_fit(ds, folds = fb, num_trees = 40L, cv_num_trees = 20L, seed = 2L)
  expect_s3_class(fit_b, "esm_fit")
})

test_that("v0.5.0 esm_aoa matches exact analytical Meyer & Pebesma (2021) formulas, streams rasters, and 1T == 2T", {
  set.seed(5103)
  n_tr <- 60L; n_q <- 80L
  tr_df <- data.frame(v1 = rnorm(n_tr, 0, 1), v2 = rnorm(n_tr, 10, 2), v3 = rnorm(n_tr, -5, 3))
  q_df  <- data.frame(v1 = c(rnorm(60, 0, 1), rnorm(20, 6, 1)),
                      v2 = c(rnorm(60, 10, 2), rnorm(20, 22, 2)),
                      v3 = c(rnorm(60, -5, 3), rnorm(20, 12, 3)))
  q_df$v1[5L] <- NA_real_
  f_vec <- rep(1:4, length.out = n_tr)
  wts <- c(v1 = 0.5, v2 = 0.3, v3 = 0.2)

  a1 <- esm_aoa(tr_df, q_df, folds = f_vec, weights = wts, compute_lpd = TRUE, n_threads = 1L)
  a2 <- esm_aoa(tr_df, q_df, folds = f_vec, weights = wts, compute_lpd = TRUE, n_threads = 2L)
  expect_s3_class(a1, "esm_aoa")
  expect_identical(a1$DI, a2$DI)
  expect_identical(a1$AOA, a2$AOA)
  expect_identical(a1$LPD, a2$LPD)
  expect_true(is.na(a1$DI[5L]) && is.na(a1$AOA[5L]) && is.na(a1$LPD[5L]))

  # Exact independent R reference matching CAST::trainDI() + CAST::aoa() formulas
  sc_tr <- scale(as.matrix(tr_df))
  tw <- sweep(sc_tr, 2L, wts, "*")
  D_tt <- as.matrix(stats::dist(tw))
  diag(D_tt) <- NA_real_
  d_bar_ref <- mean(rowMeans(D_tt, na.rm = TRUE))
  tdi_ref <- numeric(n_tr)
  for (i in seq_len(n_tr)) {
    tr_idx <- which(f_vec != f_vec[i])
    tdi_ref[i] <- min(D_tt[i, tr_idx]) / d_bar_ref
  }
  thr_ref <- min(stats::quantile(tdi_ref, 0.75, names = FALSE) + 1.5 * stats::IQR(tdi_ref), max(tdi_ref))

  expect_equal(a1$d_bar, d_bar_ref, tolerance = 1e-12)
  expect_equal(a1$threshold, thr_ref, tolerance = 1e-12)

  # Check query DI, AOA, LPD on complete rows
  mu <- attr(sc_tr, "scaled:center"); sd <- attr(sc_tr, "scaled:scale")
  qw <- sweep(sweep(sweep(as.matrix(q_df), 2L, mu, "-"), 2L, sd, "/"), 2L, wts, "*")
  for (qi in c(1L, 10L, 65L, 75L)) {
    dists <- sqrt(rowSums(sweep(tw, 2L, qw[qi, ], "-")^2))
    di_r  <- min(dists) / d_bar_ref
    expect_equal(a1$DI[qi], di_r, tolerance = 1e-12)
    expect_identical(a1$AOA[qi], as.integer(di_r <= thr_ref))
    expect_identical(a1$LPD[qi], sum((dists / d_bar_ref) < thr_ref))
  }
  # Extrapolated tail rows (61..80) should be outside AOA
  expect_true(mean(a1$AOA[61:80] == 0L) > 0.9)

  # SpatRaster chunked & disk-streamed parity
  r_q <- terra::rast(nrows = 8L, ncols = 10L, xmin = 0, xmax = 10, ymin = 0, ymax = 8, nlyrs = 3L)
  names(r_q) <- c("v1", "v2", "v3")
  terra::values(r_q) <- as.matrix(q_df)
  tf <- tempfile(fileext = ".tif")
  on.exit(unlink(tf), add = TRUE)
  ar <- esm_aoa(tr_df, r_q, folds = f_vec, weights = wts, compute_lpd = TRUE,
                chunk_rows = 3L, filename = tf, overwrite = TRUE,
                wopt = list(datatype = "FLT8S"), n_threads = 2L)
  expect_true(file.exists(tf))
  expect_equal(terra::values(ar$DI, mat = FALSE), a1$DI, tolerance = 1e-12)
  expect_equal(terra::values(ar$AOA, mat = FALSE), as.numeric(a1$AOA), tolerance = 1e-12)
  expect_equal(terra::values(ar$LPD, mat = FALSE), as.numeric(a1$LPD), tolerance = 1e-12)
})

test_that("v0.5.0 spatial hash grid thin_points_cpp is 100% bit-identical to brute-force thinning", {
  set.seed(5104)
  n <- 350L
  ord <- sample.int(n)

  # 1. Euclidean grid (> 64 points triggers FlatGrid2D)
  xe <- runif(n, 0, 5000); ye <- runif(n, 0, 5000)
  min_d <- 350.0
  got_e <- fastesm:::thin_points_cpp(xe, ye, min_d, FALSE, ord)
  # Brute-force reference in R
  keep_e <- logical(n); kx <- numeric(0); ky <- numeric(0)
  for (step in seq_len(n)) {
    i <- ord[step]
    if (length(kx) == 0L || all((xe[i] - kx)^2 + (ye[i] - ky)^2 >= min_d^2)) {
      keep_e[i] <- TRUE; kx <- c(kx, xe[i]); ky <- c(ky, ye[i])
    }
  }
  expect_identical(got_e, keep_e)

  # 2. Geographic Haversine including antimeridian wrap (+/-180 deg)
  lon <- c(runif(200L, 21.5, 23.0), runif(150L, 179.5, 180.0), runif(150L, -180.0, -179.5))
  lat <- c(runif(200L, 36.5, 38.0), runif(300L, -18.0, -16.0))
  n_g <- length(lon)
  ord_g <- sample.int(n_g)
  min_dg <- 15000.0
  got_g <- fastesm:::thin_points_cpp(lon, lat, min_dg, TRUE, ord_g)

  hav_r <- function(lon1, lat1, lon2, lat2) {
    d2r <- pi / 180
    dl <- (lat2 - lat1) * d2r; dlo <- (lon2 - lon1) * d2r
    a <- pmin(1, pmax(0, sin(0.5 * dl)^2 + cos(lat1 * d2r) * cos(lat2 * d2r) * sin(0.5 * dlo)^2))
    2 * 6371008.8 * asin(sqrt(a))
  }
  keep_g <- logical(n_g); gx <- numeric(0); gy <- numeric(0)
  for (step in seq_len(n_g)) {
    i <- ord_g[step]
    if (length(gx) == 0L || all(hav_r(lon[i], lat[i], gx, gy) >= min_dg)) {
      keep_g[i] <- TRUE; gx <- c(gx, lon[i]); gy <- c(gy, lat[i])
    }
  }
  expect_identical(got_g, keep_g)
})

test_that("v0.5.0 esm_aoa 1T == 8T bit-identical on maintainer runs", {
  skip_on_cran()
  set.seed(5105)
  tr_df <- data.frame(a = rnorm(200), b = rnorm(200), c = rnorm(200))
  q_df  <- data.frame(a = rnorm(4000), b = rnorm(4000), c = rnorm(4000))
  fv <- rep(1:5, length.out = 200L)
  a1 <- esm_aoa(tr_df, q_df, folds = fv, compute_lpd = TRUE, n_threads = 1L)
  a8 <- esm_aoa(tr_df, q_df, folds = fv, compute_lpd = TRUE, n_threads = 8L)
  expect_identical(a1$DI, a8$DI)
  expect_identical(a1$AOA, a8$AOA)
  expect_identical(a1$LPD, a8$LPD)
})
