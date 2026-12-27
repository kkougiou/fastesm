skip_on_cran()

test_that("esm_restrict_projection LQ, presences_as_patches, and output scales work cleanly", {
  r_tmpl <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000,
                        ymin = 0, ymax = 20000, crs = "EPSG:3035")
  mat <- matrix(0.1, nrow = 20, ncol = 20)
  # Patch A (occupied): rows 2..3, cols 2..3
  mat[2:3, 2:3] <- 0.85
  # Patch B (occupied): rows 2..3, cols 5..6 (edge-to-edge dist from A = 2000 m, col 3 -> col 5)
  mat[2:3, 5:6] <- 0.80
  # Patch C (occupied): rows 2..3, cols 13..14 (edge-to-edge dist from B = 7000 m)
  mat[2:3, 13:14] <- 0.75
  # Patch D (unoccupied near A): rows 6..7, cols 2..3 (edge-to-edge dist from A = 3000 m -> 2000 m if row 5..6)
  mat[5:6, 2:3] <- 0.90  # row 3 -> row 5 = 2000 m!
  # Patch E (unoccupied far): rows 16..18, cols 16..18 (edge-to-edge dist > 10000 m)
  mat[16:18, 16:18] <- 0.95

  r01 <- terra::setValues(r_tmpl, as.numeric(t(mat)))
  names(r01) <- "suit"

  cell_rc <- function(r, c) terra::cellFromRowCol(r01, r, c)
  p_cells <- c(cell_rc(2, 2), cell_rc(2, 5), cell_rc(2, 13))
  pres_xy <- as.data.frame(terra::xyFromCell(r01, p_cells))

  # 1. OBR default drops D and E, keeps A, B, C
  obr_def <- esm_restrict_projection(r01, pres_xy, method = "OBR", threshold = 0.5)
  expect_false(obr_def$presences_as_patches)
  expect_equal(obr_def$n_rescued_presences, 0L)
  v_obr <- as.numeric(terra::values(obr_def$raster, mat = FALSE))
  expect_true(all(v_obr[c(cell_rc(2, 2), cell_rc(2, 5), cell_rc(2, 13))] >= 0.75))
  expect_equal(v_obr[cell_rc(5, 2)], 0)
  expect_equal(v_obr[cell_rc(17, 17)], 0)

  # 2. presences_as_patches rescues a sub-threshold confirmed presence
  sub_cell <- cell_rc(12, 2)  # suitability = 0.1 < 0.5
  pres_sub <- rbind(pres_xy, as.data.frame(terra::xyFromCell(r01, sub_cell)))
  obr_no_rescue <- esm_restrict_projection(r01, pres_sub, method = "OBR", threshold = 0.5)
  obr_rescue    <- esm_restrict_projection(r01, pres_sub, method = "OBR", threshold = 0.5,
                                       presences_as_patches = TRUE, output = "binary")
  expect_equal(as.numeric(terra::values(obr_no_rescue$mask, mat = FALSE))[sub_cell], 0)
  expect_equal(obr_rescue$n_rescued_presences, 1L)
  expect_equal(as.numeric(terra::values(obr_rescue$raster, mat = FALSE))[sub_cell], 1)

  # 3. LQ: nn distances among A, B, C are {2000, 2000, 7000} -> Q25 = 2000 m
  #    Patch D is 2000 m from A (kept), Patch E is >10000 m away (dropped)
  lq_res <- esm_restrict_projection(r01, pres_xy, method = "LQ", threshold = 0.5, lq_prob = 0.25)
  expect_true(lq_res$presences_as_patches)
  expect_equal(lq_res$lq_dist_m, 2000, tolerance = 1e-6)
  v_lq <- as.numeric(terra::values(lq_res$raster, mat = FALSE))
  expect_equal(v_lq[cell_rc(5, 2)], 0.90)
  expect_equal(v_lq[cell_rc(17, 17)], 0)

  # Single occupied patch degenerates cleanly to OBR
  lq_single <- esm_restrict_projection(r01, pres_xy[1, , drop = FALSE], method = "LQ", threshold = 0.5)
  expect_equal(lq_single$lq_dist_m, 0)
  expect_equal(lq_single$n_after, 4L)

  # 4. Output modes on BOTH [0, 1] and [0, 1000] scales with PRES
  r1000 <- r01 * 1000
  pr_cont_01   <- esm_restrict_projection(r01,   pres_xy, method = "PRES", buffer_m = 4500, threshold = 0.5, output = "continuous")
  pr_semi_01   <- esm_restrict_projection(r01,   pres_xy, method = "PRES", buffer_m = 4500, threshold = 0.5, output = "semi_binary")
  pr_bin_01    <- esm_restrict_projection(r01,   pres_xy, method = "PRES", buffer_m = 4500, threshold = 0.5, output = "binary")
  pr_semi_1000 <- esm_restrict_projection(r1000, pres_xy, method = "PRES", buffer_m = 4500, threshold = 500, output = "semi_binary")
  pr_bin_1000  <- esm_restrict_projection(r1000, pres_xy, method = "PRES", buffer_m = 4500, threshold = 500, output = "binary")

  # Sub-threshold cell inside buffer (row 2, col 4, value 0.1 / 100) kept in continuous, zeroed in semi_binary
  c_mid <- cell_rc(2, 4)
  expect_equal(as.numeric(terra::values(pr_cont_01$raster, mat = FALSE))[c_mid], 0.1)
  expect_equal(as.numeric(terra::values(pr_semi_01$raster, mat = FALSE))[c_mid], 0.0)
  expect_equal(as.numeric(terra::values(pr_semi_1000$raster, mat = FALSE))[c_mid], 0.0)
  # Suitable cell inside buffer keeps exact scale ([0, 1] vs [0, 1000])
  expect_equal(as.numeric(terra::values(pr_semi_01$raster, mat = FALSE))[cell_rc(2, 2)], 0.85)
  expect_equal(as.numeric(terra::values(pr_semi_1000$raster, mat = FALSE))[cell_rc(2, 2)], 850)
  expect_equal(as.numeric(terra::values(pr_bin_01$raster, mat = FALSE)),
               as.numeric(terra::values(pr_bin_1000$raster, mat = FALSE)))
  expect_true(all(as.numeric(terra::values(pr_bin_1000$raster, mat = FALSE)) %in% c(0, 1)))
})

test_that("esm_infer_target_absences enforces distinct min_other_species, geodesic min_dist_m, NA drop & determinism", {
  # Lon/lat grid over Peloponnese (~0.1 deg ~ 11 km)
  r_ll <- terra::rast(nrows = 10, ncols = 10, xmin = 22.0, xmax = 23.0,
                      ymin = 36.5, ymax = 37.5, crs = "EPSG:4326")
  terra::values(r_ll) <- seq_len(100)
  names(r_ll) <- "bio1"

  xy_all <- terra::xyFromCell(r_ll, seq_len(100))
  # Focal SpA at cell 1 (22.05, 37.45)
  # Cell 2 (~8.8 km east): 5 duplicate records of SpB ONLY (1 distinct non-focal species!)
  # Cell 3 (~17.6 km east): SpB + SpC (2 distinct non-focal species)
  # Cell 50 (~50+ km SE): SpB + SpC + SpD (3 distinct non-focal species)
  # Cell 99 (~100+ km SE): SpB + SpC (2 distinct non-focal species)
  # Plus NA and "" species rows that MUST be strictly dropped
  occ_df <- data.frame(
    species = c(
      "SpA",
      rep("SpB", 5),
      "SpB", "SpC",
      "SpB", "SpC", "SpD",
      "SpB", "SpC",
      NA_character_, "", "   "
    ),
    lon = c(
      xy_all[1, 1],
      rep(xy_all[2, 1], 5),
      xy_all[3, 1], xy_all[3, 1],
      xy_all[50, 1], xy_all[50, 1], xy_all[50, 1],
      xy_all[99, 1], xy_all[99, 1],
      xy_all[4, 1], xy_all[5, 1], xy_all[6, 1]
    ),
    lat = c(
      xy_all[1, 2],
      rep(xy_all[2, 2], 5),
      xy_all[3, 2], xy_all[3, 2],
      xy_all[50, 2], xy_all[50, 2], xy_all[50, 2],
      xy_all[99, 2], xy_all[99, 2],
      xy_all[4, 2], xy_all[5, 2], xy_all[6, 2]
    ),
    stringsAsFactors = FALSE
  )

  res2 <- esm_infer_target_absences(occ_df, r_ll, focal_species = "SpA",
                           min_other_species = 2L, min_dist_m = 0)
  expect_s3_class(res2, "esm_absences")
  expect_identical(res2$provenance$absence_type, "inferred_target_group")
  expect_equal(res2$provenance$n_dropped_na_species, 3L)
  # Cell 2 had 5 records of SpB only -> MUST NOT qualify for min_other_species = 2L
  expect_false(2L %in% res2$absences$cell)
  expect_equal(sort(res2$absences$cell), c(3L, 50L, 99L))
  expect_equal(res2$absences$n_other_species[match(c(3L, 50L, 99L), res2$absences$cell)], c(2L, 3L, 2L))

  # Geodesic distance filter: 25 km excludes cell 3 (~17.6 km), retains 50 and 99
  res_dist <- esm_infer_target_absences(occ_df, r_ll, focal_species = "SpA",
                               min_other_species = 2L, min_dist_m = 25000)
  expect_equal(sort(res_dist$absences$cell), c(50L, 99L))
  expect_true(all(res_dist$absences$min_dist_to_focal_m >= 25000))

  # Deterministic & input-order-independent subsampling under max_absences
  set.seed(99)
  occ_shuf <- occ_df[sample(nrow(occ_df)), , drop = FALSE]
  s1 <- esm_infer_target_absences(occ_df,   r_ll, focal_species = "SpA", min_other_species = 2L, max_absences = 2L, seed = 7L)
  s2 <- esm_infer_target_absences(occ_shuf, r_ll, focal_species = "SpA", min_other_species = 2L, max_absences = 2L, seed = 7L)
  expect_identical(s1$absences, s2$absences)
  expect_equal(nrow(s1$absences), 2L)
})

test_that("esm_clean_occurrences crs_in reprojects plain data.frame and errors on conflicting sf CRS", {
  # Projected EPSG:3035 raster over Greece (~22.2E..22.6E, 36.8N..37.2N)
  pts_ll <- sf::st_as_sf(
    data.frame(lon = seq(22.25, 22.55, length.out = 8),
               lat = seq(36.85, 37.15, length.out = 8),
               species = "Abies_cephalonica"),
    coords = c("lon", "lat"), crs = 4326L
  )
  pts_3035 <- sf::st_transform(pts_ll, 3035L)
  bb <- sf::st_bbox(pts_3035)
  r_proj <- terra::rast(nrows = 20, ncols = 20,
                        xmin = bb["xmin"] - 5000, xmax = bb["xmax"] + 5000,
                        ymin = bb["ymin"] - 5000, ymax = bb["ymax"] + 5000,
                        crs = "EPSG:3035")
  terra::values(r_proj) <- seq_len(400)
  names(r_proj) <- "bio1"

  # Positional check: crs_in is strictly after seed
  fm <- names(formals(esm_clean_occurrences))
  expect_equal(match("crs_in", fm), match("seed", fm) + 1L)

  # Plain data.frame in WGS84 reprojected cleanly into EPSG:3035
  df_ll <- data.frame(
    lon = seq(22.25, 22.55, length.out = 8),
    lat = seq(36.85, 37.15, length.out = 8),
    species = "Abies_cephalonica"
  )
  cl <- esm_clean_occurrences(df_ll, r_proj, species = "species", min_occ = 5L, crs_in = 4326L)
  expect_equal(nrow(cl$data), 8L)
  expect_true(all(cl$data$x > 1e6))

  # Conflicting sf CRS errors loudly
  expect_error(
    esm_clean_occurrences(pts_3035, r_proj, species = "species", min_occ = 5L, crs_in = 4326L),
    "Conflicting CRS"
  )
  # Matching sf CRS succeeds
  cl_sf <- esm_clean_occurrences(pts_3035, r_proj, species = "species", min_occ = 5L, crs_in = 3035L)
  expect_equal(nrow(cl_sf$data), 8L)
})

test_that("esm_mask_habitat enforces compareGeom, exact km2 accounting, na_mask_action, and AOH != AOO", {
  r_suit <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000,
                        ymin = 0, ymax = 10000, crs = "EPSG:3035")
  # Each cell = 1 km2 (1000 m x 1000 m)
  terra::values(r_suit) <- rep(c(0.8, 0.2), 50)
  names(r_suit) <- "suit"

  # Geometry mismatch errors loudly (no silent resampling)
  r_bad <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 10000,
                       ymin = 0, ymax = 10000, crs = "EPSG:3035")
  terra::values(r_bad) <- 0
  expect_error(esm_mask_habitat(r_suit, exclude_mask = r_bad), "geometry does not match")
  expect_error(esm_mask_habitat(r_suit, dem = r_bad, elevation_range = c(500, 1500)), "geometry does not match")

  # Fractional exclude_mask + DEM with NA cells
  r_lulc <- terra::rast(r_suit)
  mv <- rep(0.0, 100)
  mv[1:20]  <- 0.6   # exceeds max_cover = 0.25 -> 10 suitable cells removed
  mv[91:100] <- NA_real_  # 5 suitable cells have NA mask
  terra::values(r_lulc) <- mv

  r_dem <- terra::rast(r_suit)
  dv <- rep(1000, 100)
  dv[21:40] <- 200   # below elevation_range [600, 1800] -> 10 suitable cells removed
  terra::values(r_dem) <- dv

  # na_mask_action = "exclude"
  expect_warning(
    m_ex <- esm_mask_habitat(r_suit, exclude_mask = r_lulc, max_cover = 0.25,
                             dem = r_dem, elevation_range = c(600, 1800),
                             threshold = 0.5, na_mask_action = "exclude"),
    "Declare `mask_type`. Using legacy exclusion above max_cover.", fixed = TRUE
  )
  expect_s3_class(m_ex, "esm_habitat_mask")
  expect_identical(m_ex$summary$habitat_type, "indicative_projected_AOH_not_IUCN_AOO")
  expect_identical(m_ex$provenance$habitat_type, "indicative_projected_AOH_not_IUCN_AOO")
  expect_match(m_ex$provenance$iucn_caveat, "fastcons::biodiv_iucn_projected()", fixed = TRUE)
  expect_match(m_ex$provenance$iucn_caveat, "fastcons::biodiv_iucn_critb()", fixed = TRUE)
  expect_equal(m_ex$summary$post_km2 + m_ex$summary$removed_km2, m_ex$summary$pre_km2, tolerance = 1e-12)
  expect_equal(m_ex$summary$n_pre_cells, 45L)
  expect_equal(m_ex$summary$n_removed_cells, 20L)
  expect_equal(m_ex$summary$n_post_cells, 25L)
  expect_equal(m_ex$summary$n_excluded_na_cells, 10L)
  expect_true(all(is.na(as.numeric(terra::values(m_ex$raster, mat = FALSE))[91:100])))

  # na_mask_action = "keep"
  expect_warning(
    m_kp <- esm_mask_habitat(r_suit, exclude_mask = r_lulc, max_cover = 0.25,
                             dem = r_dem, elevation_range = c(600, 1800),
                             threshold = 0.5, na_mask_action = "keep"),
    "Declare `mask_type`. Using legacy exclusion above max_cover.", fixed = TRUE
  )
  expect_equal(m_kp$summary$post_km2 + m_kp$summary$removed_km2, m_kp$summary$pre_km2, tolerance = 1e-12)
  expect_equal(m_kp$summary$n_pre_cells, 50L)
  expect_equal(m_kp$summary$n_post_cells, 30L)
  expect_equal(m_kp$summary$n_removed_cells, 20L)

  # na_mask_action = "remove"
  expect_warning(
    m_rm <- esm_mask_habitat(r_suit, exclude_mask = r_lulc, max_cover = 0.25,
                             dem = r_dem, elevation_range = c(600, 1800),
                             threshold = 0.5, na_mask_action = "remove"),
    "Declare `mask_type`. Using legacy exclusion above max_cover.", fixed = TRUE
  )
  expect_equal(m_rm$summary$post_km2 + m_rm$summary$removed_km2, m_rm$summary$pre_km2, tolerance = 1e-12)
  expect_equal(m_rm$summary$n_pre_cells, 50L)
  expect_equal(m_rm$summary$n_removed_cells, 25L)
  expect_equal(m_rm$summary$n_post_cells, 25L)
  expect_gt(m_rm$breakdown$removed_na_km2, 0)
})
