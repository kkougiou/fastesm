skip_on_cran()

test_that("esm_accessible_area(method = 'alpha_hull') builds concave metric hulls in projected and lon/lat CRS", {
  # Build a C-shaped (horseshoe) occurrence set on a metric grid where a convex hull
  # bridges the open bay, whereas an alpha hull trims the long bridging triangles.
  r_m <- terra::rast(
    nrows = 60L, ncols = 60L,
    xmin = 400000, xmax = 460000, ymin = 3880000, ymax = 3940000,
    crs = "EPSG:2100"
  )
  terra::values(r_m) <- 1.0

  theta <- seq(0.25 * pi, 1.75 * pi, length.out = 28L)
  rad_outer <- 22000
  rad_inner <- 16000
  cx <- 430000; cy <- 3910000
  occ_c <- data.frame(
    x = c(cx + rad_outer * cos(theta), cx + rad_inner * cos(theta)),
    y = c(cy + rad_outer * sin(theta), cy + rad_inner * sin(theta))
  )

  m_chull <- esm_accessible_area(occ_c, r_m, method = "convex_hull_buffer", buffer_m = 0)
  m_alpha <- esm_accessible_area(occ_c, r_m, method = "alpha_hull", alpha = 1.5)
  m_alpha2 <- esm_accessible_area(occ_c, r_m, method = "alpha_hull", alpha = 1.5)
  m_alpha_buf <- esm_accessible_area(occ_c, r_m, method = "alpha_hull", alpha = 1.5, buffer_m = 2000)
  m_alpha_m <- esm_accessible_area(occ_c, r_m, method = "alpha_hull", alpha_m = 10000)

  expect_s3_class(m_alpha, "sf")
  expect_true(all(sf::st_is_valid(m_alpha)))
  expect_false(any(sf::st_is_empty(m_alpha)))

  # Concave alpha hull must have strictly smaller area than convex hull on the C-shape
  area_ch <- as.numeric(sf::st_area(m_chull))
  area_ah <- as.numeric(sf::st_area(m_alpha))
  area_ah_buf <- as.numeric(sf::st_area(m_alpha_buf))
  expect_lt(area_ah, 0.80 * area_ch)
  expect_gt(area_ah_buf, area_ah)
  expect_equal(area_ah, as.numeric(sf::st_area(m_alpha2)), tolerance = 1e-9)

  # Provenance metadata populated cleanly
  prov <- attr(m_alpha, "provenance")
  expect_identical(prov$method, "alpha_hull")
  expect_equal(prov$alpha, 1.5)
  expect_equal(prov$buffer_m, 0)
  expect_gt(prov$n_triangles_total, prov$n_triangles_kept)
  expect_gt(prov$mean_edge_m, 0)

  # Explicit alpha_m override works cleanly
  prov_m <- attr(m_alpha_m, "provenance")
  expect_true(is.na(prov_m$alpha))
  expect_equal(prov_m$alpha_m_used, 10000)
  expect_lt(as.numeric(sf::st_area(m_alpha_m)), area_ch)

  # study_mask clipping works cleanly
  clip_box <- sf::st_sf(
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(
        c(405000, 3885000), c(430000, 3885000),
        c(430000, 3935000), c(405000, 3935000),
        c(405000, 3885000)
      ))),
      crs = "EPSG:2100"
    )
  )
  m_clip <- esm_accessible_area(occ_c, r_m, method = "alpha_hull", alpha = 1.5, study_mask = clip_box)
  expect_true(attr(m_clip, "provenance")$clipped)
  expect_lt(as.numeric(sf::st_area(m_clip)), area_ah)

  # Geographic CRS (EPSG:4326) projects internally to local LAEA and returns EPSG:4326
  r_ll <- terra::rast(nrows = 20L, ncols = 20L, xmin = 22.5, xmax = 26.5, ymin = 34.8, ymax = 35.8, crs = "EPSG:4326")
  terra::values(r_ll) <- 1.0
  pts_ll <- sf::st_coordinates(sf::st_transform(
    sf::st_as_sf(occ_c, coords = c("x", "y"), crs = "EPSG:2100"),
    "EPSG:4326"
  ))
  occ_ll <- data.frame(lon = pts_ll[, 1L], lat = pts_ll[, 2L])
  m_ll <- esm_accessible_area(occ_ll, r_ll, method = "alpha_hull", alpha = 1.5)
  expect_s3_class(m_ll, "sf")
  expect_true(sf::st_is_longlat(m_ll))
  expect_false(any(sf::st_is_empty(m_ll)))

  # Input guards
  expect_error(
    esm_accessible_area(occ_c[1:2, ], r_m, method = "alpha_hull"),
    "At least 3 unique"
  )
  expect_error(
    esm_accessible_area(occ_c, r_m, method = "alpha_hull", alpha = -1),
    "positive finite"
  )

  # hybrid_eoo with eoo_hull = "alpha" trims the concave bay before adaptive buffering
  m_hyb_conv <- esm_accessible_area(
    occ_c, r_m,
    method = "hybrid_eoo", eoo_hull = "convex",
    eoo_threshold_km2 = 100, broad_buffer_m = 2000
  )
  m_hyb_alpha <- esm_accessible_area(
    occ_c, r_m,
    method = "hybrid_eoo", eoo_hull = "alpha", alpha = 1.5,
    eoo_threshold_km2 = 100, broad_buffer_m = 2000
  )
  expect_s3_class(m_hyb_alpha, "sf")
  expect_true(all(sf::st_is_valid(m_hyb_alpha)))
  expect_identical(attr(m_hyb_conv, "provenance")$eoo_hull, "convex")
  expect_identical(attr(m_hyb_alpha, "provenance")$eoo_hull, "alpha")
  expect_lt(attr(m_hyb_alpha, "provenance")$eoo_km2, attr(m_hyb_conv, "provenance")$eoo_km2)
  expect_lt(as.numeric(sf::st_area(m_hyb_alpha)), as.numeric(sf::st_area(m_hyb_conv)))
  expect_gt(attr(m_hyb_alpha, "provenance")$n_triangles_total, attr(m_hyb_alpha, "provenance")$n_triangles_kept)

  # Lon/lat hybrid_eoo with eoo_hull = "alpha"
  m_hyb_ll <- esm_accessible_area(
    occ_ll, r_ll,
    method = "hybrid_eoo", eoo_hull = "alpha", alpha = 1.5,
    eoo_threshold_km2 = 100, broad_buffer_m = 2000
  )
  expect_s3_class(m_hyb_ll, "sf")
  expect_true(sf::st_is_longlat(m_hyb_ll))
  expect_identical(attr(m_hyb_ll, "provenance")$eoo_hull, "alpha")
})

test_that("antimeridian, collinear, omitted occ, Mercator EOO, and SRE quantile guards", {
  # 1. Collinear n >= 3 occurrences with zero buffer_m rejected cleanly
  r_m <- terra::rast(
    nrows = 30L, ncols = 30L,
    xmin = 400000, xmax = 430000, ymin = 3880000, ymax = 3910000,
    crs = "EPSG:2100"
  )
  terra::values(r_m) <- 1.0
  occ_col <- data.frame(
    x = c(405000, 410000, 415000, 420000),
    y = c(3895000, 3895000, 3895000, 3895000)
  )
  expect_warning(
    expect_error(
      esm_accessible_area(occ_col, r_m, method = "alpha_hull", alpha = 2),
      "non-collinear"
    ),
    "collinear occurrences.*falling back to convex hull"
  )
  # With positive buffer_m, collinear occurrences succeed as a valid 2D polygon
  expect_warning(
    m_col_buf <- esm_accessible_area(occ_col, r_m, method = "alpha_hull", alpha = 2, buffer_m = 2000),
    "collinear occurrences.*falling back to convex hull"
  )
  expect_s3_class(m_col_buf, "sf")
  expect_true(all(sf::st_dimension(m_col_buf) == 2L))

  # 2. Antimeridian +/-179 deg occurrences use circular-mean local LAEA (A11)
  r_anti <- terra::rast(
    nrows = 20L, ncols = 40L,
    xmin = -180, xmax = 180, ymin = -20, ymax = -14,
    crs = "EPSG:4326"
  )
  terra::values(r_anti) <- 1.0
  occ_anti <- data.frame(
    x = c(179.5, 179.8, -179.8, -179.5, 179.6, -179.6),
    y = c(-17.0, -16.6, -16.7, -17.1, -17.5, -17.4)
  )
  m_anti <- esm_accessible_area(occ_anti, r_anti, method = "alpha_hull", alpha = 2)
  prov_anti <- attr(m_anti, "provenance")
  expect_lt(prov_anti$mean_edge_m, 300000)
  expect_true(all(sf::st_is_valid(m_anti)))

  # 3. Isolated outlier excluded by alpha-hull pruning triggers warning + omitted_occ_idx provenance (A11)
  occ_out <- data.frame(
    x = c(410000, 411000, 412000, 410500, 411500, 412500, 428000),
    y = c(3890000, 3890000, 3890000, 3891000, 3891000, 3891000, 3908000)
  )
  expect_warning(
    m_out <- esm_accessible_area(occ_out, r_m, method = "alpha_hull", alpha_m = 2500),
    "excluded"
  )
  expect_gte(attr(m_out, "provenance")$n_occ_omitted, 1L)
  expect_true(7L %in% attr(m_out, "provenance")$omitted_occ_idx)

  # 4. Mercator EPSG:3857 hybrid_eoo computes equal-area LAEA EOO (not sec^2 inflated: A16)
  r_merc <- terra::rast(
    nrows = 20L, ncols = 20L,
    xmin = 1000000, xmax = 1200000, ymin = 8300000, ymax = 8500000,
    crs = "EPSG:3857"
  )
  terra::values(r_merc) <- 1.0
  occ_merc <- data.frame(
    x = c(1050000, 1150000, 1150000, 1050000),
    y = c(8350000, 8350000, 8450000, 8450000)
  )
  m_merc <- esm_accessible_area(occ_merc, r_merc, method = "hybrid_eoo", eoo_hull = "convex")
  # Native 100km x 100km Web Mercator square at ~60N is 10,000 km^2 planar, ~2,500 km^2 true equal-area
  expect_lt(attr(m_merc, "provenance")$eoo_km2, 4000)
  expect_gt(attr(m_merc, "provenance")$eoo_km2, 1500)

  # 5. All-NA env_raster under hybrid_eoo warns and records has_valid_support = FALSE (A12)
  r_na <- r_m
  terra::values(r_na) <- NA_real_
  expect_warning(
    m_na <- esm_accessible_area(occ_out[1:6, ], r_na, method = "hybrid_eoo"),
    "0 valid non-NA cells"
  )
  expect_false(attr(m_na, "provenance")$has_valid_support)

  # 6. Reversed sre_quantiles rejected cleanly (A15)
  r_env <- c(r_m, r_m)
  names(r_env) <- c("v1", "v2")
  terra::values(r_env[[1L]]) <- seq_len(terra::ncell(r_m))
  terra::values(r_env[[2L]]) <- rev(seq_len(terra::ncell(r_m)))
  expect_error(
    esm_sample_pseudoabs(occ_out[1:6, ], r_env, method = "env_sre",
                         n_pa = 20L, sre_quantiles = c(0.95, 0.05), seed = 1L),
    "sre_quantiles"
  )
})
