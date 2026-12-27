skip_on_cran()

test_that("Cycle 3 F4: raster esm_variance_partition matches cell-wise lm/anova/drop1 to <= 1e-12", {
  skip_if_not_installed("terra")
  set.seed(401L)

  make_stack <- function(balanced = TRUE, nrow = 6L, ncol = 6L) {
    des <- expand.grid(
      gcm = c("G1", "G2", "G3"),
      ssp = c("S245", "S585"),
      pair = c("p12", "p13", "p23"),
      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    if (!balanced) {
      des <- des[-c(2L, 8L, 14L), , drop = FALSE]
      rownames(des) <- NULL
    }
    L <- nrow(des)
    nc <- nrow * ncol
    vals <- matrix(NA_real_, nrow = nc, ncol = L)
    for (i in seq_len(nc)) {
      eg <- stats::rnorm(3L, sd = 0.7)[match(des$gcm, c("G1", "G2", "G3"))]
      es <- stats::rnorm(2L, sd = 0.4)[match(des$ssp, c("S245", "S585"))]
      ep <- stats::rnorm(3L, sd = 0.5)[match(des$pair, c("p12", "p13", "p23"))]
      vals[i, ] <- 0.5 + eg + es + ep + stats::rnorm(L, sd = 0.15)
    }
    vals[1L, ] <- 0.5
    vals[2L, 1L] <- NA_real_
    r <- terra::rast(nrows = nrow, ncols = ncol, nlyrs = L,
                     xmin = 0, xmax = ncol * 1000, ymin = 0, ymax = nrow * 1000,
                     crs = "EPSG:3035")
    terra::values(r) <- vals
    list(raster = r, design = des, vals = vals)
  }

  lm_oracle <- function(y, des, facs, method = "anova_type2", inter = NULL) {
    df <- des[, facs, drop = FALSE]
    for (fc in facs) df[[fc]] <- as.factor(df[[fc]])
    df$.y <- as.numeric(y) - mean(as.numeric(y))
    rhs <- paste(c(facs, inter), collapse = " + ")
    mod <- stats::lm(stats::as.formula(paste(".y ~", rhs)), data = df)
    an1 <- stats::anova(mod)
    if (method == "anova_type1") {
      ss <- an1[["Sum Sq"]]
      pct <- 100.0 * ss / sum(ss)
      names(pct) <- c(paste0("pct_", rownames(an1)[-nrow(an1)]), "pct_residual")
      return(list(pct = pct, r2 = summary(mod)$r.squared))
    }
    dr1 <- stats::drop1(mod)
    terms <- c(facs, inter)
    ss <- numeric(length(terms) + 1L)
    for (k in seq_along(terms)) ss[k] <- dr1[terms[k], "Sum of Sq"]
    ss[length(terms) + 1L] <- an1["Residuals", "Sum Sq"]
    pct <- 100.0 * ss / sum(ss)
    names(pct) <- c(paste0("pct_", terms), "pct_residual")
    list(pct = pct, r2 = summary(mod)$r.squared)
  }

  facs <- c("gcm", "ssp", "pair")
  for (bal in c(TRUE, FALSE)) {
    fx <- make_stack(balanced = bal)
    for (mth in c("anova_type2", "anova_type1")) {
      vp <- esm_variance_partition(fx$raster, design = fx$design, factors = facs,
                                   method = mth, chunk_rows = 2L, n_threads = 1L)
      expect_s3_class(vp, "esm_variance_partition")
      expect_s4_class(vp$raster, "SpatRaster")
      expect_true(isTRUE(vp$metadata$is_raster))
      expect_identical(vp$n, 34L)

      m <- terra::values(vp$raster, mat = TRUE)
      expect_false(any(is.nan(m)))
      # Constant cell 1: total_var == 0, shares & dominant_source NA
      expect_equal(unname(m[1L, "total_var"]), 0.0, tolerance = 0)
      expect_true(all(is.na(m[1L, c(paste0("pct_", facs), "pct_residual", "r_squared", "dominant_source")])))
      # Partial NA cell 2 under omit_cell: all NA
      expect_true(all(is.na(m[2L, ])))

      for (ci in 3:12) {
        ref <- lm_oracle(fx$vals[ci, ], fx$design, facs, method = mth)
        expect_lte(max(abs(m[ci, names(ref$pct)] - ref$pct)), 1e-12)
        expect_lte(abs(unname(m[ci, "r_squared"]) - ref$r2), 1e-12)
        expect_lte(abs(unname(m[ci, "total_var"]) - stats::var(fx$vals[ci, ])), 1e-12)
        expect_lte(abs(unname(m[ci, "total_sd"]) - stats::sd(fx$vals[ci, ])), 1e-12)
      }
    }
  }

  # Constant-offset shift invariance: adding +100 preserves exact shares to <= 1e-12
  fx_s <- make_stack(balanced = TRUE)
  vp_base <- esm_variance_partition(fx_s$raster, design = fx_s$design, factors = facs, method = "anova_type2")
  vp_shft <- esm_variance_partition(fx_s$raster + 100.0, design = fx_s$design, factors = facs, method = "anova_type2")
  expect_lte(max(abs(terra::values(vp_base$raster)[3:36, paste0("pct_", facs)] -
                     terra::values(vp_shft$raster)[3:36, paste0("pct_", facs)])), 1e-12)

  # Explicit 2-way interaction gcm:ssp parity vs anova()/drop1()
  fx_int <- make_stack(balanced = TRUE)
  vp_int1 <- esm_variance_partition(fx_int$raster, design = fx_int$design, factors = facs,
                                    interactions = list(c("gcm", "ssp")),
                                    method = "anova_type1", n_threads = 1L)
  m_int1 <- terra::values(vp_int1$raster, mat = TRUE)
  ref_int1 <- lm_oracle(fx_int$vals[5L, ], fx_int$design, facs, method = "anova_type1", inter = "gcm:ssp")
  expect_lte(max(abs(m_int1[5L, names(ref_int1$pct)] - ref_int1$pct)), 1e-12)

  vp_int2 <- esm_variance_partition(fx_int$raster, design = fx_int$design, factors = facs,
                                    include_interactions = TRUE,
                                    method = "anova_type2", n_threads = 1L)
  m_int2 <- terra::values(vp_int2$raster, mat = TRUE)
  expect_true("pct_gcm:ssp" %in% colnames(m_int2))
  expect_lte(abs(sum(m_int2[5L, c(paste0("pct_", vp_int2$metadata$terms), "pct_residual")]) - 100.0), 1e-12)
})

test_that("Cycle 3 F4: vc_mom matches exact balanced ANOVA EMS to <= 1e-12 and handles refit_cell", {
  skip_if_not_installed("terra")
  set.seed(402L)
  des <- expand.grid(
    gcm = c("G1", "G2", "G3"),
    ssp = c("S1", "S2"),
    pair = c("P1", "P2", "P3"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  L <- nrow(des) # 18 balanced layers
  nc <- 25L
  vals <- matrix(NA_real_, nrow = nc, ncol = L)
  for (i in seq_len(nc)) {
    eg <- stats::rnorm(3L, sd = 0.8)[match(des$gcm, c("G1", "G2", "G3"))]
    es <- stats::rnorm(2L, sd = 0.5)[match(des$ssp, c("S1", "S2"))]
    ep <- stats::rnorm(3L, sd = 0.6)[match(des$pair, c("P1", "P2", "P3"))]
    vals[i, ] <- 0.5 + eg + es + ep + stats::rnorm(L, sd = 0.1)
  }
  # Partial NA on cell 2 (still estimable) and collapsed factor on cell 3 (not estimable)
  vals[2L, 1L] <- NA_real_
  vals[3L, des$ssp == "S1"] <- NA_real_

  r <- terra::rast(nrows = 5L, ncols = 5L, nlyrs = L, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000, crs = "EPSG:3035")
  terra::values(r) <- vals

  facs <- c("gcm", "ssp", "pair")
  vp_vc <- esm_variance_partition(r, design = des, factors = facs, method = "vc_mom",
                                  na_action = "refit_cell", n_threads = 1L)
  m_vc <- terra::values(vp_vc$raster, mat = TRUE)

  # Balanced EMS oracle for main-effects additive model:
  # E[MS_g] = sigma_e^2 + (L/n_g)*sigma_g^2, so sigma_g^2 = max(0, (MS_g - MS_e) / (L/n_g))
  for (ci in 4:15) {
    df <- des
    for (fc in facs) df[[fc]] <- as.factor(df[[fc]])
    df$.y <- vals[ci, ]
    an <- stats::anova(stats::lm(.y ~ gcm + ssp + pair, data = df))
    ms_e <- an["Residuals", "Mean Sq"]
    vc_g <- max(0.0, (an["gcm", "Mean Sq"] - ms_e) / (L / 3L))
    vc_s <- max(0.0, (an["ssp", "Mean Sq"] - ms_e) / (L / 2L))
    vc_p <- max(0.0, (an["pair", "Mean Sq"] - ms_e) / (L / 3L))
    vc_e <- max(0.0, ms_e)
    ref_pct <- 100.0 * c(vc_g, vc_s, vc_p, vc_e) / (vc_g + vc_s + vc_p + vc_e)
    got_pct <- as.numeric(m_vc[ci, c("pct_gcm", "pct_ssp", "pct_pair", "pct_residual")])
    expect_lte(max(abs(got_pct - ref_pct)), 1e-12)
  }

  # Cell 2 partial-NA refit_cell matches lm/drop1 on finite subset to <= 1e-12
  vp_rf <- esm_variance_partition(r, design = des, factors = facs, method = "anova_type2",
                                  na_action = "refit_cell", n_threads = 1L)
  m_rf <- terra::values(vp_rf$raster, mat = TRUE)
  ok2 <- which(is.finite(vals[2L, ]))
  df2 <- des[ok2, , drop = FALSE]
  for (fc in facs) df2[[fc]] <- as.factor(df2[[fc]])
  df2$.y <- vals[2L, ok2]
  mod2 <- stats::lm(.y ~ gcm + ssp + pair, data = df2)
  dr2  <- stats::drop1(mod2)
  an2  <- stats::anova(mod2)
  ss2  <- c(dr2["gcm", "Sum of Sq"], dr2["ssp", "Sum of Sq"], dr2["pair", "Sum of Sq"], an2["Residuals", "Sum Sq"])
  ref2 <- 100.0 * ss2 / sum(ss2)
  expect_lte(max(abs(as.numeric(m_rf[2L, c("pct_gcm", "pct_ssp", "pct_pair", "pct_residual")]) - ref2)), 1e-12)

  # Cell 3 collapsed ssp level must yield NA shares cleanly, never NaN
  expect_true(all(is.na(m_rf[3L, c("pct_gcm", "pct_ssp", "pct_pair", "pct_residual", "dominant_source")])))
  expect_false(any(is.nan(m_rf)))
  expect_true(all(is.finite(m_vc[2L, c("pct_gcm", "pct_ssp", "pct_pair", "pct_residual")])))
  expect_lte(abs(sum(m_vc[2L, c("pct_gcm", "pct_ssp", "pct_pair", "pct_residual")]) - 100.0), 1e-10)
})

test_that("Cycle 3 F4: list-of-SpatRasters, esm_cube, GeoTIFF streaming, print/plot, and 1T==8T work cleanly", {
  skip_if_not_installed("terra")
  set.seed(403L)
  des <- expand.grid(
    gcm = c("G1", "G2"),
    ssp = c("S1", "S2"),
    pair = c("P1", "P2"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  L <- nrow(des)
  r0 <- terra::rast(nrows = 8L, ncols = 8L, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000, crs = "EPSG:3035")
  r_list <- lapply(seq_len(L), function(k) {
    rk <- terra::rast(r0)
    terra::values(rk) <- stats::runif(64L)
    rk
  })
  names(r_list) <- paste(des$gcm, des$ssp, des$pair, sep = "_")

  vp_mem <- esm_variance_partition(r_list, design = des, factors = c("gcm", "ssp", "pair"),
                                   method = "anova_type2", chunk_rows = 3L, n_threads = 1L)
  expect_output(print(vp_mem), "<esm_variance_partition \\[raster\\]>")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    gg <- plot(vp_mem)
    expect_s3_class(gg, "ggplot")
  }

  # GeoTIFF streaming parity and overwrite = FALSE guard
  tf <- tempfile(fileext = ".tif")
  on.exit(unlink(tf), add = TRUE)
  vp_disk <- esm_variance_partition(terra::rast(r_list), design = des, factors = c("gcm", "ssp", "pair"),
                                    method = "anova_type2", chunk_rows = 3L,
                                    filename = tf, overwrite = FALSE, n_threads = 1L)
  expect_true(file.exists(tf))
  expect_equal(terra::values(vp_mem$raster), terra::values(vp_disk$raster), tolerance = 1e-12)
  expect_error(
    esm_variance_partition(terra::rast(r_list), design = des, factors = c("gcm", "ssp", "pair"),
                           filename = tf, overwrite = FALSE),
    "already exists"
  )

  # esm_cube dispatch (cube_mode = "richness")
  cdir <- tempfile("vp_cube_")
  on.exit(unlink(cdir, recursive = TRUE, force = TRUE), add = TRUE)
  gm <- list(nrow = 4L, ncol = 4L, ext = c(0, 4000, 0, 4000), crs = "EPSG:3035",
             valid_cells = seq_len(16L), cell_area_km2 = rep(1.0, 16L))
  sm <- data.frame(species = c("sp1", "sp2", "sp3"), stringsAsFactors = FALSE)
  sdir <- tempfile("vp_shards_")
  dir.create(sdir, recursive = TRUE)
  on.exit(unlink(sdir, recursive = TRUE, force = TRUE), add = TRUE)
  rows_sh <- list()
  for (reg in c("R1", "R2")) {
    for (sc in c("S1", "S2")) {
      for (sp in sm$species) {
        sh <- fastesm:::esm_shard_alloc(16L)
        sh <- fastesm:::esm_shard_fill_chunk(sh, sample(0:1, 16L, replace = TRUE), 0L)
        p_sh <- file.path(sdir, paste0(reg, "_", sc, "_", sp, ".bin"))
        fastesm:::esm_shard_write(sh, p_sh)
        rows_sh[[length(rows_sh) + 1L]] <- data.frame(
          species = sp, regime = reg, scenario = sc, shard_path = p_sh, stringsAsFactors = FALSE
        )
      }
    }
  }
  cube <- esm_cube_merge(cdir, do.call(rbind, rows_sh), gm, sm)
  cube_des <- expand.grid(regime = c("R1", "R2"), scenario = c("S1", "S2"), stringsAsFactors = FALSE)
  vp_cube <- esm_variance_partition(cube, design = cube_des, factors = c("regime", "scenario"),
                                    cube_mode = "richness", n_threads = 1L)
  expect_s3_class(vp_cube, "esm_variance_partition")
  expect_s4_class(vp_cube$raster, "SpatRaster")

  # Input guards
  expect_error(esm_variance_partition(terra::rast(r_list), design = NULL), "requires a `design`")
  expect_error(esm_variance_partition(terra::rast(r_list), design = des[-1L, ]), "must equal number of raster layers")
  expect_error(esm_variance_partition(terra::rast(r_list), design = des, factors = c("gcm", "ssp"), var_tol = -1), "non-negative")

  # 1T == 8T bit-identical
  skip_on_cran()
  vp_8t <- esm_variance_partition(terra::rast(r_list), design = des, factors = c("gcm", "ssp", "pair"),
                                  method = "anova_type2", chunk_rows = 3L, n_threads = 8L)
  expect_identical(terra::values(vp_mem$raster), terra::values(vp_8t$raster))
  vp_vc1 <- esm_variance_partition(terra::rast(r_list), design = des, factors = c("gcm", "ssp", "pair"),
                                   method = "vc_mom", chunk_rows = 3L, n_threads = 1L)
  vp_vc8 <- esm_variance_partition(terra::rast(r_list), design = des, factors = c("gcm", "ssp", "pair"),
                                   method = "vc_mom", chunk_rows = 3L, n_threads = 8L)
  expect_identical(terra::values(vp_vc1$raster), terra::values(vp_vc8$raster))
})
