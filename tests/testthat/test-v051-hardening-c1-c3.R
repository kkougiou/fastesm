skip_on_cran()

test_that("v0.5.1 C1: non-metre projected rasters (km and US Survey Feet) honour exact metric distances & buffers", {
  # 1. Kilometre-unit projected CRS (+units=km) with coordinates in [0, 20] x [0, 20]
  crs_km <- "+proj=laea +lat_0=40 +lon_0=20 +datum=WGS84 +units=km +no_defs"
  r_km <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = crs_km)
  xy_km <- terra::crds(r_km, na.rm = FALSE)
  env_km <- c(
    terra::setValues(terra::rast(r_km), xy_km[, 1L] / 10),
    terra::setValues(terra::rast(r_km), xy_km[, 2L] / 10)
  )
  names(env_km) <- c("bio1", "bio12")

  # Accessible area 3000 m buffer around a point at (10, 10) km -> bbox should be ~[7, 13] km!
  m_km <- esm_accessible_area(data.frame(x = 10, y = 10), env_km, method = "point_buffer", buffer_m = 3000)
  bb_km <- sf::st_bbox(m_km)
  expect_equal(as.numeric(bb_km["xmax"] - bb_km["xmin"]), 6.0, tolerance = 0.25)
  expect_equal(as.numeric(bb_km["ymax"] - bb_km["ymin"]), 6.0, tolerance = 0.25)

  # US Survey Feet (EPSG:2263, 1 ft_us ~ 0.3048006 m): 304.8 m buffer ~ 1000 ft half-width (~2000 ft span)
  r_ft <- terra::rast(nrows = 20L, ncols = 20L, xmin = 950000, xmax = 970000, ymin = 190000, ymax = 210000, crs = "EPSG:2263")
  terra::values(r_ft) <- seq_len(400L)
  m_ft <- esm_accessible_area(data.frame(x = 960000, y = 200000), r_ft, method = "point_buffer", buffer_m = 304.8006)
  bb_ft <- sf::st_bbox(m_ft)
  expect_equal(as.numeric(bb_ft["xmax"] - bb_ft["xmin"]), 2000.0, tolerance = 80.0)

  # Occurrence spatial thinning on km raster: 2500 m thins points 1.5 km apart but keeps point 5 km away
  occ_km <- data.frame(
    species = "sp1",
    x = c(5.5, 6.5, 11.5),
    y = c(5.5, 6.5, 11.5)
  )
  cl_km <- esm_clean_occurrences(occ_km, env_km, thin_dist_m = 2500, min_occ = 1L, seed = 1L)
  expect_equal(nrow(cl_km$data), 2L)
  expect_equal(cl_km$provenance$linear_unit_m, 1000.0, tolerance = 1e-6)

  # Pseudo-absence geo_buffer on km raster: min_dist_m = 4000 must exclude all cells < 4 km from presences
  occ_p <- data.frame(x = c(4.5, 5.5, 6.5, 7.5, 8.5, 9.5), y = c(4.5, 5.5, 6.5, 7.5, 8.5, 9.5))
  ds_km <- esm_sample_pseudoabs(occ_p, env_km, n_pa = 30L, n_replicates = 1L,
                                method = "geo_buffer", min_dist_m = 4000, seed = 2L)
  expect_false(ds_km$provenance$is_lonlat)
  expect_equal(ds_km$provenance$linear_unit_m, 1000.0, tolerance = 1e-6)
  pa_xy <- as.matrix(ds_km$coords[ds_km$y == 0L, c("x", "y")])
  pr_xy <- as.matrix(ds_km$coords[ds_km$y == 1L, c("x", "y")])
  min_d_km <- apply(pa_xy, 1L, function(pt) min(sqrt((pr_xy[, 1L] - pt[1L])^2 + (pr_xy[, 2L] - pt[2L])^2)))
  expect_true(all(min_d_km >= 3.99))

  # esm_make_folds on km raster [0,20]x[0,20] must NOT misclassify as lon/lat and must apply linear_unit_m to buffer_m!
  ds_f <- esm_sample_pseudoabs(
    data.frame(x = seq(2.5, 17.5, length.out = 12L), y = seq(2.5, 17.5, length.out = 12L)),
    env_km, n_pa = 50L, n_replicates = 1L, method = "random", seed = 3L
  )
  f_km <- esm_make_folds(ds_f, method = "knndm", k = 3L, buffer_m = 3000, n_threads = 1L, seed = 4L)
  expect_s3_class(f_km, "esm_folds")
  expect_true(any(f_km$state_list[[1L]] == -1L))
  expect_true(any(f_km$state_list[[1L]] == 1L))

  # esm_kde_bias grid_fast vs exact on km raster agree closely
  kb_fast  <- esm_kde_bias(occ_p, env_km, bandwidth_m = 3000, method = "grid_fast", n_threads = 1L)
  kb_exact <- esm_kde_bias(occ_p, env_km, bandwidth_m = 3000, method = "exact",     n_threads = 1L)
  expect_gt(stats::cor(terra::values(kb_fast, mat = FALSE), terra::values(kb_exact, mat = FALSE)), 0.95)

  # esm_restrict_projection PRES & BMCP on km raster honour 3000 m (3 km) strictly
  m_suit <- matrix(0.1, 20L, 20L)
  m_suit[4:6, 4:6]     <- 0.9   # Island A around (4.5..5.5, 14.5..15.5) km
  m_suit[16:18, 16:18] <- 0.9   # Island B ~15 km away
  r_suit_km <- terra::setValues(terra::rast(r_km), as.numeric(t(m_suit)))
  p_isl <- as.data.frame(terra::xyFromCell(r_suit_km, c((4L - 1L) * 20L + 4L, (6L - 1L) * 20L + 4L, (6L - 1L) * 20L + 6L)))
  pr_km   <- esm_restrict_projection(r_suit_km, p_isl, method = "PRES", threshold = 0.5, buffer_m = 3000, decay = "binary")
  bmcp_km <- esm_restrict_projection(r_suit_km, p_isl, method = "BMCP", threshold = 0.5, buffer_m = 3000)
  expect_equal(pr_km$n_after, 9L)
  expect_equal(bmcp_km$n_after, 9L)

  # esm_dispersal_constrain on km raster (1 km cells): max_dist_m = 2500 reaches 2 km, blocks 7 km
  r10 <- terra::rast(nrows = 10L, ncols = 10L, xmin = 0, xmax = 10, ymin = 0, ymax = 10, crs = crs_km)
  s0 <- matrix(0L, 10L, 10L); s0[5L, 2L] <- 1L
  s1 <- matrix(0L, 10L, 10L); s1[5L, 4L] <- 1L; s1[5L, 9L] <- 1L
  st_km <- c(terra::setValues(terra::rast(r10), as.integer(t(s0))),
             terra::setValues(terra::rast(r10), as.integer(t(s1))))
  names(st_km) <- c("t0", "t1")
  dp_km <- esm_dispersal_constrain(st_km, max_dist_m = 2500, n_threads = 1L)
  expect_equal(dp_km$summary$n_constrained[2L], 1L)
})

test_that("v0.5.1 C1: EPSG:4326 metric buffering is immune to sf_use_s2(FALSE) and knndm handles lon/lat", {
  old_s2 <- sf::sf_use_s2(FALSE)
  on.exit(sf::sf_use_s2(old_s2), add = TRUE)

  r_ll <- terra::rast(nrows = 20L, ncols = 20L, xmin = 18, xmax = 24, ymin = 36, ymax = 42, crs = "EPSG:4326")
  xy_ll <- terra::crds(r_ll, na.rm = FALSE)
  env_ll <- c(
    terra::setValues(terra::rast(r_ll), (xy_ll[, 1L] - 21) / 3),
    terra::setValues(terra::rast(r_ll), (xy_ll[, 2L] - 39) / 3)
  )
  names(env_ll) <- c("bio1", "bio12")

  # 50 km buffer at 39N should span ~0.9 deg lat (strictly < 3 deg, NEVER 50000 deg!)
  m_ll <- esm_accessible_area(data.frame(lon = 21, lat = 39), env_ll, method = "point_buffer", buffer_m = 50000)
  bb_ll <- sf::st_bbox(m_ll)
  dlat <- as.numeric(bb_ll["ymax"] - bb_ll["ymin"])
  expect_gt(dlat, 0.7)
  expect_lt(dlat, 1.3)

  # BMCP under sf_use_s2(FALSE) keeps local island and excludes island ~4 deg away
  m_s <- matrix(0.1, 20L, 20L)
  m_s[4:6, 4:6]     <- 0.9
  m_s[16:18, 16:18] <- 0.9
  r_s_ll <- terra::setValues(terra::rast(r_ll), as.numeric(t(m_s)))
  p3_ll <- as.data.frame(terra::xyFromCell(r_s_ll, c((4L - 1L) * 20L + 4L, (6L - 1L) * 20L + 4L, (6L - 1L) * 20L + 6L)))
  bmcp_ll <- esm_restrict_projection(r_s_ll, p3_ll, method = "BMCP", threshold = 0.5, buffer_m = 50000)
  expect_equal(bmcp_ll$n_after, 9L)

  # knndm on EPSG:4326 lon/lat dataset runs cleanly with Haversine clustering
  set.seed(511L)
  occ_ll <- data.frame(
    species = "sp_ll",
    lon = stats::runif(16L, 18.5, 23.5),
    lat = stats::runif(16L, 36.5, 41.5)
  )
  ds_ll <- esm_sample_pseudoabs(occ_ll, env_ll, n_pa = 60L, n_replicates = 1L, method = "random", seed = 5L)
  expect_true(ds_ll$provenance$is_lonlat)
  f_ll <- esm_make_folds(ds_ll, method = "knndm", k = 4L, n_threads = 1L, seed = 6L)
  expect_s3_class(f_ll, "esm_folds")
  expect_equal(f_ll$method_used, "knndm")
})

test_that("v0.5.1 C1 & Day-1: pseudoabs CRS checks, zero-variance guard, ID predictor retention, lon/lat env outliers, CoordinateCleaner WGS84", {
  r_utm <- terra::rast(nrows = 20L, ncols = 20L, xmin = 500000, xmax = 520000, ymin = 4100000, ymax = 4120000, crs = "EPSG:32634")
  xy <- terra::crds(r_utm, na.rm = FALSE)

  # 1. Predictor layer literally named "ID" is NEVER dropped (and NA in "ID" is respected!)
  v_id <- (xy[, 1L] - 510000) / 5000
  v_id[1L] <- NA_real_
  env_id <- c(
    terra::setValues(terra::rast(r_utm), v_id),
    terra::setValues(terra::rast(r_utm), (xy[, 2L] - 4110000) / 5000)
  )
  names(env_id) <- c("ID", "bio1")

  occ_id <- data.frame(
    species = "sp_id",
    x = c(xy[1L, 1L], seq(503500, 516500, length.out = 10L)),
    y = c(xy[1L, 2L], seq(4103500, 4116500, length.out = 10L))
  )
  cl_id <- esm_clean_occurrences(occ_id, env_id, dedup = "coord", min_occ = 1L)
  expect_equal(nrow(cl_id$data), 10L) # Cell 1 dropped because layer "ID" is NA there!

  ds_id <- esm_sample_pseudoabs(occ_id[-1L, ], env_id, n_pa = 40L, n_replicates = 1L, seed = 1L)
  expect_true("ID" %in% names(ds_id$env_data))
  expect_true("bio1" %in% names(ds_id$env_data))

  th_id <- esm_thin_env(occ_id[-1L, c("x", "y")], env_raster = env_id, nbins = 5L)
  expect_true(th_id$n_after >= 1L && th_id$n_after <= th_id$n_before)

  # 2. esm_clean_env_outliers accepts lon/lat with env_raster (with and without explicit vars) and keeps "ID"
  v_out <- (xy[, 1L] - 510000) / 5000
  v_out[400L] <- 80.0
  env_out <- c(
    terra::setValues(terra::rast(r_utm), v_out),
    terra::setValues(terra::rast(r_utm), (xy[, 2L] - 4110000) / 5000)
  )
  names(env_out) <- c("ID", "bio1")
  pts_ll_df <- data.frame(
    lon = c(seq(502500, 515500, length.out = 20L), xy[400L, 1L]),
    lat = c(seq(4102500, 4115500, length.out = 20L), xy[400L, 2L])
  )
  eo_auto <- esm_clean_env_outliers(pts_ll_df, env_raster = env_out, min_methods = 2L)
  eo_vars <- esm_clean_env_outliers(pts_ll_df, env_raster = env_out, vars = c("ID", "bio1"), min_methods = 2L)
  expect_true(21L %in% eo_auto$outlier_indices)
  expect_true(21L %in% eo_vars$outlier_indices)

  # 3. Misaligned accessible_area reprojects cleanly; misaligned target_weights CRS errors cleanly
  aa_utm <- esm_accessible_area(occ_id[-1L, ], env_id, method = "convex_hull_buffer", buffer_m = 3000)
  aa_wgs <- sf::st_transform(aa_utm, 4326L)
  ds_aa <- esm_sample_pseudoabs(occ_id[-1L, ], env_id, accessible_area = aa_wgs, n_pa = 20L, n_replicates = 1L, seed = 2L)
  expect_s3_class(ds_aa, "esm_dataset")

  tw_bad <- terra::rast(nrows = 10L, ncols = 10L, xmin = 20, xmax = 22, ymin = 36, ymax = 38, crs = "EPSG:4326")
  terra::values(tw_bad) <- 1.0
  expect_error(
    esm_sample_pseudoabs(occ_id[-1L, ], env_id, method = "target_group", target_weights = tw_bad, n_pa = 20L),
    "CRS does not match"
  )

  # 4. Zero-variance features in env_kmeans / use_env_uniform warn and fall back cleanly
  env_const <- c(
    terra::setValues(terra::rast(r_utm), rep(5.0, 400L)),
    terra::setValues(terra::rast(r_utm), rep(10.0, 400L))
  )
  names(env_const) <- c("c1", "c2")
  expect_warning(
    ds_km0 <- esm_sample_pseudoabs(occ_id[-1L, ], env_const, method = "env_kmeans", n_pa = 20L, n_replicates = 1L, seed = 3L),
    "zero variance"
  )
  expect_s3_class(ds_km0, "esm_dataset")
  expect_warning(
    ds_un0 <- esm_sample_pseudoabs(occ_id[-1L, ], env_const, method = "env_grid_balanced", n_pa = 20L, n_replicates = 1L, seed = 3L),
    "zero variance"
  )
  expect_s3_class(ds_un0, "esm_dataset")

  # 5. CoordinateCleaner on projected UTM coords reprojects to WGS84 cleanly
  if (requireNamespace("CoordinateCleaner", quietly = TRUE)) {
    cl_cc <- esm_clean_occurrences(occ_id[-1L, ], env_id, use_coordinate_cleaner = TRUE, dedup = "coord", min_occ = 1L)
    expect_gt(nrow(cl_cc$data), 0L)
  }
})

test_that("v0.5.1 C3: ecospat_href KDE bandwidth parity & unified PCA-env seam across overlap/matrix/truncation", {
  set.seed(520L)
  bg <- data.frame(
    b1 = stats::rnorm(1200L, 0, 2.0),
    b2 = stats::rnorm(1200L, 0, 1.0),
    b3 = stats::rnorm(1200L, 0, 1.5)
  )
  o1 <- data.frame(
    b1 = stats::rnorm(25L, -0.8, 0.5),
    b2 = stats::rnorm(25L,  0.2, 0.4),
    b3 = stats::rnorm(25L,  0.1, 0.5)
  )
  o2 <- data.frame(
    b1 = stats::rnorm(25L,  0.8, 0.5),
    b2 = stats::rnorm(25L, -0.2, 0.4),
    b3 = stats::rnorm(25L, -0.1, 0.5)
  )

  # Default bw_method = "ecospat_href" computes exact [0,1]^2 adehabitatHR href bandwidth per entity
  ov_href <- esm_niche_overlap(o1, o2, bg1 = bg, bg2 = bg, grid_res = 60L, n_perm = 0L, n_threads = 1L)
  expect_equal(ov_href$provenance$bw_method, "ecospat_href")

  # Independent R verification of [0,1]^2 rescaled href formula
  pca_ref <- stats::prcomp(bg, center = TRUE, scale. = TRUE)
  p_bg <- scale(as.matrix(bg), center = pca_ref$center, scale = pca_ref$scale) %*% pca_ref$rotation[, 1:2]
  p_o1 <- scale(as.matrix(o1), center = pca_ref$center, scale = pca_ref$scale) %*% pca_ref$rotation[, 1:2]
  p_o2 <- scale(as.matrix(o2), center = pca_ref$center, scale = pca_ref$scale) %*% pca_ref$rotation[, 1:2]
  rx <- diff(range(c(p_bg[, 1L], p_o1[, 1L], p_o2[, 1L])))
  ry <- diff(range(c(p_bg[, 2L], p_o1[, 2L], p_o2[, 2L])))
  href_r1 <- sqrt(0.5 * (stats::var(p_o1[, 1L]) / rx^2 + stats::var(p_o1[, 2L]) / ry^2)) * (nrow(p_o1)^(-1 / 6))
  expect_equal(ov_href$provenance$bw_by_entity$occ[[1L]], c(href_r1 * rx, href_r1 * ry), tolerance = 1e-10)

  # Differs meaningfully from silverman_bg when n_bg >> n_occ
  ov_silv <- esm_niche_overlap(o1, o2, bg1 = bg, bg2 = bg, grid_res = 60L,
                               bw_method = "silverman_bg", n_perm = 0L, n_threads = 1L)
  expect_equal(ov_silv$provenance$bw_method, "silverman_bg")
  expect_false(isTRUE(all.equal(ov_href$D, ov_silv$D, tolerance = 1e-4)))

  # Explicit bw overrides bw_method -> "fixed"
  ov_fix <- esm_niche_overlap(o1, o2, bg1 = bg, bg2 = bg, grid_res = 60L,
                              bw = c(0.35, 0.35), n_perm = 0L, n_threads = 1L)
  expect_equal(ov_fix$provenance$bw_method, "fixed")

  # esm_niche_matrix under ecospat_href matches pairwise esm_niche_overlap to <= 1e-12!
  nm <- esm_niche_matrix(list(sp1 = o1, sp2 = o2), bg = bg, grid_res = 60L,
                         bw_method = "ecospat_href", n_threads = 1L)
  expect_equal(nm$provenance$bw_method, "ecospat_href")
  expect_equal(nm$D["sp1", "sp2"], ov_href$D, tolerance = 1e-12)
  expect_equal(nm$I["sp1", "sp2"], ov_href$I, tolerance = 1e-12)

  # esm_niche_truncation supports both bw_method modes cleanly
  tr_href <- esm_niche_truncation(o1, bg, grid_res = 60L, bw_method = "ecospat_href")
  tr_silv <- esm_niche_truncation(o1, bg, grid_res = 60L, bw_method = "silverman_bg")
  expect_equal(tr_href$provenance$bw_method, "ecospat_href")
  expect_equal(tr_silv$provenance$bw_method, "silverman_bg")
  expect_true(is.finite(tr_href$PNTI) && tr_href$PNTI >= 0 && tr_href$PNTI <= 1)
})

test_that("v0.5.1 C3 & Day-1: injective artifact IDs, cube bounds/UTF-8 Greek paths, preflight geometry/all-scenarios, aoa NA guards", {
  # 1. Injective artifact ID sanitizer rejects collisions and traversal/dot names
  expect_error(fastesm:::.fesm_safe_artifact_ids(c("Sp/A", "Sp:A"), "species"), "collision")
  expect_error(fastesm:::.fesm_safe_artifact_ids(c("SSP2/4.5", "SSP2 4.5"), "scenario"), "collision")
  expect_error(fastesm:::.fesm_safe_artifact_ids("..", "species"), "Unsafe")

  # This filesystem test needs UTF-8 character conversion even when checks start in C locale.
  if (.Platform$OS.type == "windows") {
    original_ctype <- Sys.getlocale("LC_CTYPE")
    expect_true(nzchar(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
  }

  # 2. esm_cube_merge rejects colliding scenario names; UTF-8/Greek paths + strict 1-based bounds work cleanly
  u8_dir <- file.path(tempdir(), paste0("esm_cube_\u03b4\u03bf\u03ba\u03b9\u03bc\u03ae_\u03b1\u03b2_", Sys.getpid()))
  on.exit({
    unlink(u8_dir, recursive = TRUE, force = TRUE)
    if (.Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", original_ctype)
  }, add = TRUE)
  dir.create(u8_dir, recursive = TRUE, showWarnings = FALSE)

  n_vc <- 120L
  b1 <- as.integer(seq_len(n_vc) %% 2L == 0L)
  b2 <- as.integer(seq_len(n_vc) %% 3L == 0L)
  sh1 <- esm_shard_alloc(n_vc); sh1 <- esm_shard_fill_chunk(sh1, b1, 0)
  sh2 <- esm_shard_alloc(n_vc); sh2 <- esm_shard_fill_chunk(sh2, b2, 0)
  p1 <- file.path(u8_dir, "sp1.bin")
  p2 <- file.path(u8_dir, "sp2.bin")
  esm_shard_write(sh1, p1)
  esm_shard_write(sh2, p2)

  gmeta <- list(nrow = 10L, ncol = 12L, ext = c(0, 12000, 0, 10000),
                crs = "EPSG:32634", valid_cells = seq_len(n_vc), cell_area_km2 = rep(1.0, n_vc))
  smeta <- data.frame(species = c("sp1", "sp2"), stringsAsFactors = FALSE)

  # Colliding scenario names error cleanly before writing cube
  st_col <- data.frame(
    species = c("sp1", "sp2", "sp1", "sp2"),
    regime = "Opt",
    scenario = c("SSP2/4.5", "SSP2/4.5", "SSP2 4.5", "SSP2 4.5"),
    shard_path = c(p1, p2, p1, p2),
    stringsAsFactors = FALSE
  )
  expect_error(esm_cube_merge(file.path(u8_dir, "bad"), st_col, gmeta, smeta), "collision")

  # Valid merge + open + slice + richness inside Greek UTF-8 directory
  st_ok <- data.frame(species = c("sp1", "sp2"), regime = "Opt", scenario = "Cur",
                      shard_path = c(p1, p2), stringsAsFactors = FALSE)
  cb <- esm_cube_merge(file.path(u8_dir, "cube_\u03b1"), st_ok, gmeta, smeta)
  sl <- esm_cube_slice(cb, "Opt", "Cur")
  expect_identical(as.integer(sl[, "sp1"]), b1)
  expect_identical(as.integer(sl[, "sp2"]), b2)
  expect_identical(as.integer(esm_cube_richness(cb, "Opt", "Cur")), b1 + b2)

  # Out-of-bounds / 0 / NA species indices error cleanly (zero C++ out-of-bounds read!)
  expect_error(esm_cube_slice(cb, "Opt", "Cur", species = 0L), "out of bounds")
  expect_error(esm_cube_slice(cb, "Opt", "Cur", species = 99L), "out of bounds")
  expect_error(esm_cube_slice(cb, "Opt", "Cur", species = NA_integer_), "finite whole")
  expect_error(esm_cube_richness(cb, "Opt", "Cur", species = 0L), "out of bounds")
  expect_error(esm_cube_richness(cb, "Opt", "Cur", species = NA_integer_), "finite whole")

  # 3. esm_preflight checks duplicate layer names, CRS mismatch, compareGeom mismatch, and scenario 2 scale shift
  r_base <- terra::rast(nrows = 12L, ncols = 12L, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:32634")
  xy_p <- terra::crds(r_base, na.rm = FALSE)
  env_b <- c(
    terra::setValues(terra::rast(r_base), xy_p[, 1L] / 1000),
    terra::setValues(terra::rast(r_base), xy_p[, 2L] / 1000)
  )
  names(env_b) <- c("bio1", "bio12")

  # Duplicate layer names on baseline
  env_dup <- env_b
  names(env_dup) <- c("bio1", "bio1")
  pf_dup <- esm_preflight(env_dup, sample_n = 100L)
  expect_false(pf_dup$pass)
  expect_true("duplicate_layer_names" %in% pf_dup$issues$check)

  # Scenario 1 valid; Scenario 2 shifted x100; Scenario 3 mismatched geometry; Scenario 4 mismatched CRS
  env_s1 <- env_b + 0.5
  env_s2 <- env_b * 100.0
  env_s3 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:32634")
  env_s3 <- c(terra::setValues(terra::rast(env_s3), 1:36), terra::setValues(terra::rast(env_s3), 1:36))
  names(env_s3) <- c("bio1", "bio12")
  env_s4 <- env_b
  terra::crs(env_s4) <- "EPSG:3857"

  pf_sc <- esm_preflight(env_b, scenarios = list(S1 = env_s1, S2_scale = env_s2, S3_geom = env_s3, S4_crs = env_s4),
                         sample_n = 144L)
  expect_false(pf_sc$pass)
  expect_true("unit_scale_mismatch" %in% pf_sc$issues$check)
  expect_true("geometry_mismatch" %in% pf_sc$issues$check)
  expect_true("crs_mismatch" %in% pf_sc$issues$check)

  # 4. esm_run_study rejects colliding species names before fitting
  occ_col <- data.frame(
    species = rep(c("Sp/A", "Sp:A"), each = 6L),
    x = rep(seq(2000, 10000, length.out = 6L), 2L),
    y = rep(seq(2000, 10000, length.out = 6L), 2L),
    stringsAsFactors = FALSE
  )
  expect_error(
    esm_run_study(
      occurrences = occ_col,
      env_baseline = env_b,
      scenarios = list(Current = env_b),
      out_dir = file.path(u8_dir, "study_col"),
      clean_args = list(min_occ = 3L),
      n_workers = 1L
    ),
    "collision"
  )

  # 5. esm_aoa rejects NA / non-positive n_threads and chunk_rows cleanly
  tr_df <- data.frame(a = stats::rnorm(30L), b = stats::rnorm(30L))
  q_df  <- data.frame(a = stats::rnorm(10L), b = stats::rnorm(10L))
  expect_error(esm_aoa(tr_df, q_df, n_threads = NA_integer_), "n_threads")
  expect_error(esm_aoa(tr_df, q_df, n_threads = 0L), "n_threads")
  expect_error(esm_aoa(tr_df, q_df, chunk_rows = NA_integer_), "chunk_rows")
  expect_error(esm_aoa(tr_df, q_df, chunk_rows = 0L), "chunk_rows")
})
