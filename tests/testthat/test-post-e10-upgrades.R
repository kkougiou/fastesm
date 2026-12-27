skip_on_cran()

test_that("esm_accessible_area(method = 'hybrid_eoo') routes broad, narrow, degenerate, fallback, lon/lat, and km CRS accurately", {
  # 1. Projected metric raster (EPSG:3035, 1 km cells, 200 x 200 km)
  r_m <- terra::rast(nrows = 200L, ncols = 200L,
                     xmin = 5000000, xmax = 5200000,
                     ymin = 1600000, ymax = 1800000,
                     crs = "EPSG:3035", nlyrs = 2L)
  names(r_m) <- c("bio1", "bio12")
  terra::values(r_m) <- cbind(seq_len(terra::ncell(r_m)) / 1000, rep(500.0, terra::ncell(r_m)))

  # Broad taxon: 50 x 50 km square -> EOO = 2500 km^2 >= 1000, n_occ = 12 >= 10 -> broad_eoo (12.5 km)
  broad_occ <- data.frame(
    x = c(5050000, 5100000, 5100000, 5050000, seq(5060000, 5090000, length.out = 8L)),
    y = c(1650000, 1650000, 1700000, 1700000, seq(1660000, 1690000, length.out = 8L))
  )
  m_broad <- esm_accessible_area(broad_occ, r_m, method = "hybrid_eoo")
  p_broad <- attr(m_broad, "provenance")
  expect_s3_class(m_broad, "sf")
  expect_identical(p_broad$method, "hybrid_eoo")
  expect_identical(p_broad$regime, "broad_eoo")
  expect_equal(p_broad$eoo_km2, 2500.0, tolerance = 1e-6)
  expect_identical(p_broad$n_occ, 12L)
  expect_equal(p_broad$buffer_m_used, 12500.0)
  expect_equal(p_broad$buffer_m, 12500.0)
  expect_true(p_broad$n_cells >= 2500L)

  # Narrow EOO taxon: 10 x 10 km square -> EOO = 100 km^2 < 1000, plenty of land cells -> narrow_buffered (30 km)
  narrow_occ <- data.frame(
    x = c(5095000, 5105000, 5105000, 5095000, seq(5096000, 5104000, length.out = 8L)),
    y = c(1695000, 1695000, 1705000, 1705000, seq(1696000, 1704000, length.out = 8L))
  )
  m_narrow <- esm_accessible_area(narrow_occ, r_m, method = "hybrid_eoo")
  p_narrow <- attr(m_narrow, "provenance")
  expect_identical(p_narrow$regime, "narrow_buffered")
  expect_equal(p_narrow$eoo_km2, 100.0, tolerance = 1e-6)
  expect_identical(p_narrow$n_occ, 12L)
  expect_equal(p_narrow$buffer_m_used, 30000.0)
  expect_gte(p_narrow$n_cells, 250L)

  # Broad EOO but small sample size (n_occ = 4 < min_occ_broad = 10) -> must stay in narrow regime!
  small_n_occ <- broad_occ[1:4, ]
  m_small_n <- esm_accessible_area(small_n_occ, r_m, method = "hybrid_eoo")
  p_small_n <- attr(m_small_n, "provenance")
  expect_identical(p_small_n$regime, "narrow_buffered")
  expect_equal(p_small_n$eoo_km2, 2500.0, tolerance = 1e-6)
  expect_identical(p_small_n$n_occ, 4L)
  expect_equal(p_small_n$buffer_m_used, 30000.0)

  # Degenerate hull (single point & collinear points -> EOO = 0) -> narrow_buffered without error
  m_pt1 <- esm_accessible_area(data.frame(x = 5100000, y = 1700000), r_m, method = "hybrid_eoo")
  expect_identical(attr(m_pt1, "provenance")$regime, "narrow_buffered")
  expect_equal(attr(m_pt1, "provenance")$eoo_km2, 0.0)
  expect_equal(attr(m_pt1, "provenance")$buffer_m_used, 30000.0)

  collin_occ <- data.frame(x = seq(5080000, 5120000, length.out = 12L), y = rep(1700000, 12L))
  m_lin <- esm_accessible_area(collin_occ, r_m, method = "hybrid_eoo")
  expect_identical(attr(m_lin, "provenance")$regime, "narrow_buffered")
  expect_equal(attr(m_lin, "provenance")$eoo_km2, 0.0)

  # Sparse archipelago / island mask: < 250 finite land cells inside 30 km -> auto-expands to 60 km narrow_fallback
  # and clips strictly to non-NA land footprint!
  r_isl <- terra::rast(nrows = 200L, ncols = 200L,
                       xmin = 5000000, xmax = 5200000,
                       ymin = 1600000, ymax = 1800000,
                       crs = "EPSG:3035")
  xy_isl <- terra::crds(r_isl, na.rm = FALSE)
  # Small home island (10 x 10 km = 100 cells around center) + neighbouring mainland ring at 42..58 km away
  d_c <- sqrt((xy_isl[, 1L] - 5100000)^2 + (xy_isl[, 2L] - 1700000)^2)
  v_isl <- ifelse(d_c <= 5500 | (d_c >= 42000 & d_c <= 58000), 1.0, NA_real_)
  terra::values(r_isl) <- v_isl
  names(r_isl) <- "bio1"

  isl_occ <- data.frame(x = c(5099000, 5101000, 5100000), y = c(1699000, 1699000, 1701000))
  m_fb <- esm_accessible_area(isl_occ, r_isl, method = "hybrid_eoo", min_cells = 250L)
  p_fb <- attr(m_fb, "provenance")
  expect_identical(p_fb$regime, "narrow_fallback")
  expect_equal(p_fb$buffer_m_used, 60000.0)
  expect_gte(p_fb$n_cells, 250L)
  expect_true(p_fb$clipped)
  # Verify polygon is clipped to non-NA land: zero pure-sea cells fall inside m_fb
  r_inside <- terra::mask(terra::setValues(terra::rast(r_isl), 1L), terra::vect(m_fb))
  sea_inside <- sum(!is.na(terra::values(r_inside, mat = FALSE)) & is.na(v_isl))
  expect_identical(as.integer(sea_inside), 0L)

  # Explicit study_mask clipping works with hybrid_eoo
  mask_box <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(
    c(xmin = 5092000, xmax = 5108000, ymin = 1692000, ymax = 1708000), crs = sf::st_crs("EPSG:3035")
  )))
  m_sm <- esm_accessible_area(narrow_occ, r_m, method = "hybrid_eoo", study_mask = mask_box, min_cells = 400L)
  p_sm <- attr(m_sm, "provenance")
  expect_identical(p_sm$regime, "narrow_fallback") # 16 x 16 = 256 cells < 400 -> triggers fallback
  expect_true(p_sm$clipped)
  bb_sm <- sf::st_bbox(m_sm)
  expect_lte(as.numeric(bb_sm["xmax"]), 5108000 + 1e-6)
  expect_gte(as.numeric(bb_sm["xmin"]), 5092000 - 1e-6)

  # Geographic CRS (EPSG:4326) under BOTH sf_use_s2(TRUE) and sf_use_s2(FALSE)
  r_ll <- terra::rast(nrows = 60L, ncols = 60L, xmin = 20, xmax = 24, ymin = 36, ymax = 40, crs = "EPSG:4326")
  terra::values(r_ll) <- seq_len(terra::ncell(r_ll))
  names(r_ll) <- "bio1"
  # ~1 deg x 1 deg at 38N is ~111 km x 87.5 km ~ 9700 km^2 -> broad_eoo
  occ_ll_broad <- data.frame(
    lon = c(21.5, 22.5, 22.5, 21.5, seq(21.6, 22.4, length.out = 8L)),
    lat = c(37.5, 37.5, 38.5, 38.5, seq(37.6, 38.4, length.out = 8L))
  )
  for (use_s2 in c(TRUE, FALSE)) {
    old_s2 <- sf::sf_use_s2(use_s2)
    on.exit(sf::sf_use_s2(old_s2), add = TRUE)
    m_ll <- esm_accessible_area(occ_ll_broad, r_ll, method = "hybrid_eoo")
    p_ll <- attr(m_ll, "provenance")
    expect_identical(p_ll$regime, "broad_eoo")
    expect_gt(p_ll$eoo_km2, 9000)
    expect_lt(p_ll$eoo_km2, 10500)
    expect_equal(p_ll$buffer_m_used, 12500.0)
  }

  # Non-metre projected CRS (+units=km): 40 x 40 km = 1600 km^2 -> broad_eoo
  crs_km <- "+proj=laea +lat_0=38 +lon_0=22 +datum=WGS84 +units=km +no_defs"
  r_km <- terra::rast(nrows = 100L, ncols = 100L, xmin = 0, xmax = 100, ymin = 0, ymax = 100, crs = crs_km)
  terra::values(r_km) <- seq_len(terra::ncell(r_km))
  names(r_km) <- "bio1"
  occ_km <- data.frame(
    x = c(30, 70, 70, 30, seq(35, 65, length.out = 8L)),
    y = c(30, 30, 70, 70, seq(35, 65, length.out = 8L))
  )
  m_km <- esm_accessible_area(occ_km, r_km, method = "hybrid_eoo")
  p_km <- attr(m_km, "provenance")
  expect_identical(p_km$regime, "broad_eoo")
  expect_equal(p_km$eoo_km2, 1600.0, tolerance = 1e-6)
  expect_equal(p_km$buffer_m_used, 12500.0)

  # Seamless handoff into esm_sample_pseudoabs() carries provenance
  ds_h <- esm_sample_pseudoabs(narrow_occ, r_m, accessible_area = m_narrow, n_pa = 40L, seed = 1L)
  expect_s3_class(ds_h, "esm_dataset")
  expect_identical(ds_h$provenance$accessible_area$regime, "narrow_buffered")
  expect_equal(ds_h$provenance$accessible_area$buffer_m_used, 30000.0)
})

test_that("esm_truncate_extrapolation supports eoo_tiered, clamped_percentile, evvia_percentile, and symmetric Three-State", {
  # 1. Backward compatibility (fixed scalar threshold on vectors and SpatRaster)
  v_suit <- c(0.9, 0.8, 0.7, 0.2, NA_real_)
  v_nov  <- c(10, 50, 50.1, 120, 80)
  v_fix  <- esm_truncate_extrapolation(v_suit, v_nov, threshold = 50)
  expect_identical(v_fix, c(0.9, 0.8, 0.0, 0.0, NA_real_))
  expect_null(attr(v_fix, "threshold_used"))

  # 2. eoo_tiered mode: narrow <= 500 -> 50, intermediate (500, 5000] -> 75, broad > 5000 -> 100
  nov_span <- seq(0, 150, length.out = 100L)
  suit_span <- rep(0.8, 100L)
  t_nar <- esm_truncate_extrapolation(suit_span, nov_span, mode = "eoo_tiered", eoo_km2 = 500)
  t_int1 <- esm_truncate_extrapolation(suit_span, nov_span, mode = "eoo_tiered", eoo_km2 = 500.01)
  t_int2 <- esm_truncate_extrapolation(suit_span, nov_span, mode = "eoo_tiered", eoo_km2 = 5000)
  t_brd <- esm_truncate_extrapolation(suit_span, nov_span, mode = "eoo_tiered", eoo_km2 = 5000.01)
  expect_equal(attr(t_nar, "threshold_used"), 50.0)
  expect_equal(attr(t_int1, "threshold_used"), 75.0)
  expect_equal(attr(t_int2, "threshold_used"), 75.0)
  expect_equal(attr(t_brd, "threshold_used"), 100.0)
  expect_true(all(t_nar[nov_span <= 50] == 0.8))
  expect_true(all(t_nar[nov_span > 50] == 0.0))

  # Hard floor invariant: even if a sub-floor tier_thresholds is supplied, eoo_tiered NEVER goes below shape_bounds[1]
  t_floor <- esm_truncate_extrapolation(
    suit_span, nov_span, mode = "eoo_tiered", eoo_km2 = 50,
    tier_thresholds = c(15, 75, 100), shape_bounds = c(50, 100)
  )
  expect_equal(attr(t_floor, "threshold_used"), 50.0)
  expect_true(all(t_floor[nov_span < 50] == 0.8))

  # 3. clamped_percentile vs evvia_percentile: clamped_percentile NEVER masks Shape < 50 and caps at 100
  q_breaks <- c(250, 1200, 6000)
  nov_low  <- seq(0, 30, length.out = 100L)  # All cells strictly analogue (Shape <= 30 < 50)
  c_low <- esm_truncate_extrapolation(
    suit_span, nov_low, mode = "clamped_percentile",
    eoo_km2 = 100, evvia_eoo_quartiles = q_breaks, shape_bounds = c(50, 100)
  )
  e_low <- esm_truncate_extrapolation(
    suit_span, nov_low, mode = "evvia_percentile",
    eoo_km2 = 100, evvia_eoo_quartiles = q_breaks
  )
  expect_equal(attr(c_low, "threshold_used"), 50.0)
  expect_true(all(c_low == 0.8)) # Zero analogue cells deleted!
  expect_lt(attr(e_low, "threshold_used"), 10.0)
  expect_true(any(e_low == 0.0)) # Unclamped Evvia percentile deletes analogue habitat

  nov_high <- seq(0, 400, length.out = 100L)
  c_hi <- esm_truncate_extrapolation(
    suit_span, nov_high, mode = "clamped_percentile",
    eoo_km2 = 12000, evvia_eoo_quartiles = q_breaks, shape_bounds = c(50, 100)
  )
  e_hi <- esm_truncate_extrapolation(
    suit_span, nov_high, mode = "evvia_percentile",
    eoo_km2 = 12000, evvia_eoo_quartiles = q_breaks
  )
  expect_equal(attr(c_hi, "threshold_used"), 100.0)
  expect_gt(attr(e_hi, "threshold_used"), 250.0)

  # Interior quantile value inside [50, 100] preserved identically by clamped_percentile & cohort EOO vector support
  nov_mid <- seq(0, 140, length.out = 101L) # median = 70
  cohort_eoos <- seq(100, 10000, length.out = 40L)
  c_mid <- esm_truncate_extrapolation(
    rep(0.8, 101L), nov_mid, mode = "clamped_percentile",
    eoo_km2 = 6000, evvia_eoo_quartiles = cohort_eoos, shape_bounds = c(50, 100)
  )
  expect_equal(attr(c_mid, "threshold_used"), 70.0, tolerance = 1e-10)

  # 4. Symmetric baseline + future Three-State accounting (numeric vector exact hand-verified fixture)
  # 10 cells:
  #  1-3: baseline suitable (0.8) & baseline analogue (nov=10<=50), future suitable (0.7) & future analogue (nov=20<=50) -> Retained (3)
  #  4-5: baseline suitable (0.8) & baseline analogue (nov=15<=50), future unsuitable (0.2) & future analogue (nov=30<=50) -> Lost_analogue (2)
  #  6-7: baseline suitable (0.8) & baseline analogue (nov=40<=50), future non-analogue (nov=80>50, suit=0.9 or 0.1) -> Non_analogue (2)
  #  8  : baseline suitable (0.8) BUT baseline non-analogue (nov=60>50) -> excluded by symmetric baseline mask!
  #  9  : baseline unsuitable (0.1) & baseline analogue (nov=10<=50), future suitable (0.9) & analogue (nov=10) -> Gained_analogue (1)
  # 10  : NA cell
  b_suit <- c(0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.1, NA_real_)
  b_nov  <- c(10,  10,  10,  15,  15,  40,  40,  60,  10,  10)
  f_suit <- c(0.7, 0.7, 0.7, 0.2, 0.2, 0.9, 0.1, 0.9, 0.9, NA_real_)
  f_nov  <- c(20,  20,  20,  30,  30,  80,  80,  20,  10,  10)

  ts_vec <- esm_truncate_extrapolation(
    suit = f_suit, novelty = f_nov,
    mode = "eoo_tiered", eoo_km2 = 200,
    baseline_suit = b_suit, baseline_novelty = b_nov,
    bin_threshold = 0.5, return_three_state = TRUE
  )
  expect_type(ts_vec, "list")
  expect_equal(ts_vec$threshold_used, 50.0)
  expect_identical(ts_vec$mode, "eoo_tiered")
  # Symmetric baseline truncation masked cell 8 to 0
  expect_equal(ts_vec$truncated_baseline_suit[8L], 0.0)
  expect_equal(ts_vec$truncated_suit[6:7], c(0.0, 0.0))
  expect_identical(ts_vec$three_state$n_baseline_suitable, 7L)
  expect_identical(ts_vec$three_state$counts, c(Retained = 3L, Lost_analogue = 2L, Non_analogue = 2L))
  expect_equal(sum(ts_vec$three_state$percentages), 100.0, tolerance = 1e-12)
  expect_equal(unname(ts_vec$three_state$percentages), 100 * c(3, 2, 2) / 7, tolerance = 1e-12)
  expect_identical(ts_vec$three_state$n_gained_analogue, 1L)
  expect_identical(ts_vec$three_state$untruncated$n_baseline_suitable, 8L)

  # 5. Symmetric Three-State on SpatRaster (including NA mask and exact 3-layer raster output)
  r0 <- terra::rast(nrows = 2L, ncols = 5L, xmin = 0, xmax = 5000, ymin = 0, ymax = 2000, crs = "EPSG:3035")
  rb_s <- terra::setValues(terra::rast(r0), b_suit)
  rb_n <- terra::setValues(terra::rast(r0), b_nov)
  rf_s <- terra::setValues(terra::rast(r0), f_suit)
  rf_n <- terra::setValues(terra::rast(r0), f_nov)

  ts_r <- esm_truncate_extrapolation(
    suit = rf_s, novelty = rf_n,
    mode = "eoo_tiered", eoo_km2 = 200,
    baseline_suit = rb_s, baseline_novelty = rb_n,
    bin_threshold = 0.5, return_three_state = TRUE
  )
  expect_s4_class(ts_r$truncated_suit, "SpatRaster")
  expect_s4_class(ts_r$truncated_baseline_suit, "SpatRaster")
  expect_s4_class(ts_r$three_state$masks, "SpatRaster")
  expect_identical(names(ts_r$three_state$masks), c("Retained", "Lost_analogue", "Non_analogue"))
  expect_identical(ts_r$three_state$counts, c(Retained = 3L, Lost_analogue = 2L, Non_analogue = 2L))
  expect_equal(sum(ts_r$three_state$percentages), 100.0, tolerance = 1e-12)
  # Masks are mutually exclusive (sum across 3 layers <= 1 everywhere, NA on cell 10)
  m_vals <- terra::values(ts_r$three_state$masks, mat = TRUE)
  expect_true(all(is.na(m_vals[10L, ])))
  expect_true(all(rowSums(m_vals[1:9, ]) <= 1))
  expect_equal(sum(rowSums(m_vals[1:9, ])), 7)

  # Missing baseline arguments or continuous missing bin_threshold error cleanly
  expect_error(
    esm_truncate_extrapolation(rf_s, rf_n, return_three_state = TRUE),
    "baseline_suit"
  )
  expect_error(
    esm_truncate_extrapolation(rf_s, rf_n, baseline_suit = rb_s, baseline_novelty = rb_n, return_three_state = TRUE),
    "bin_threshold"
  )
})

test_that("esm_phylo_impute_niche supports multiPhylo posterior averaging + SD and deterministic Pagel-lambda diagnostics", {
  skip_on_cran()
  skip_if_not_installed("ape")
  set.seed(123L)

  r0 <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  env_r <- c(
    terra::setValues(terra::rast(r0), (xy[, 1L] - 10) / 5),
    terra::setValues(terra::rast(r0), (xy[, 2L] - 10) / 5),
    terra::setValues(terra::rast(r0), (xy[, 1L] - xy[, 2L]) / 7)
  )
  names(env_r) <- c("temp", "prec", "arid")

  # Structured 2-clade phylogeny: clade A (sp1..sp4) in low x/y, clade B (sp5..sp8) in high x/y, plus rare sp9
  tr1 <- ape::read.tree(text = "((((sp1:1,sp2:1):2,(sp3:1,sp4:1):2):4,((sp5:1,sp6:1):2,(sp7:1,sp8:1):2):4):1,sp9:4);")
  # Posterior set of 5 distinct trees varying sp9 placement & branch lengths (and tip ordering!)
  tr2 <- ape::read.tree(text = "((((sp1:1.2,sp2:0.8):1.8,(sp3:1.1,sp9:1.1):2.1):3.5,((sp5:1,sp6:1):2,(sp7:1,sp8:1):2):4):1,sp4:5);")
  tr3 <- ape::read.tree(text = "(((sp5:1,sp6:1):2,((sp7:1,sp8:1):1.5,sp9:1.5):2.5):4,((sp1:1,sp2:1):2,(sp3:1,sp4:1):2):4);")
  tr4 <- ape::read.tree(text = "((((sp1:1,sp9:1):2,(sp2:1,sp3:1):2):4,(sp4:2,((sp5:1,sp6:1):2,(sp7:1,sp8:1):2):2):2):1);")
  tr5 <- ape::read.tree(text = "((((sp5:1.2,sp9:0.9):2.2,(sp6:1,sp7:1):2):3.8,((sp1:1,sp2:1):2,(sp3:1,sp4:1):2):4):1,sp8:4);")
  mphy <- structure(list(tr1, tr2, tr3, tr4, tr5), class = "multiPhylo")

  mk_occ <- function(cx, cy, n = 22L) {
    data.frame(x = pmin(19.5, pmax(0.5, stats::rnorm(n, cx, 1.2))),
               y = pmin(19.5, pmax(0.5, stats::rnorm(n, cy, 1.2))))
  }
  occ_list <- list(
    sp1 = mk_occ(3.5, 3.5), sp2 = mk_occ(4.2, 4.0),
    sp3 = mk_occ(5.5, 4.8), sp4 = mk_occ(6.0, 5.2),
    sp5 = mk_occ(14.5, 14.0), sp6 = mk_occ(15.2, 14.8),
    sp7 = mk_occ(16.0, 15.5), sp8 = mk_occ(16.8, 16.2),
    sp9 = data.frame(x = c(10.0, 10.4), y = c(10.0, 10.2)) # Rare: 2 cells < min_occ = 10
  )

  # 1. Single-tree call: backward compatible + phylo_signal + n_trees == 1
  ep1 <- esm_phylo_impute_niche(env_r, occ_list, tr1, min_occ = 10L, project = TRUE, n_threads = 1L)
  expect_s3_class(ep1, "esm_phylo_impute_niche")
  expect_identical(ep1$n_trees, 1L)
  expect_null(ep1$suitability_sd)
  expect_s3_class(ep1$phylo_signal, "data.frame")
  expect_identical(ep1$phylo_signal$predictor, c("temp", "prec", "arid"))
  expect_true(all(is.finite(ep1$phylo_signal$lambda)))
  expect_true(all(ep1$phylo_signal$lambda >= 0 & ep1$phylo_signal$lambda <= 1))
  expect_true(all(is.finite(ep1$phylo_signal$p_value) & ep1$phylo_signal$p_value >= 0 & ep1$phylo_signal$p_value <= 1))
  expect_true(all(ep1$phylo_signal$logLik >= ep1$phylo_signal$logLik_0 - 1e-10))
  # Strong clade structure on temp & prec yields strong phylogenetic signal (lambda > 0.7)
  expect_gt(ep1$phylo_signal$lambda[ep1$phylo_signal$predictor == "temp"], 0.7)
  expect_gt(ep1$phylo_signal$lambda[ep1$phylo_signal$predictor == "prec"], 0.7)

  # 2. 1-tree multiPhylo matches single-tree identically with 0 SD
  mphy1 <- structure(list(tr1), class = "multiPhylo")
  ep_m1 <- esm_phylo_impute_niche(env_r, occ_list, mphy1, min_occ = 10L, project = TRUE, n_threads = 1L)
  expect_identical(ep_m1$n_trees, 1L)
  expect_s4_class(ep_m1$suitability_sd, "SpatRaster")
  expect_equal(max(abs(terra::values(ep_m1$suitability) - terra::values(ep1$suitability)), na.rm = TRUE), 0.0, tolerance = 1e-12)
  expect_equal(max(abs(terra::values(ep_m1$suitability_sd)), na.rm = TRUE), 0.0)

  # 3. 5-tree multiPhylo matches exact manual average and sample SD of 5 single-tree runs!
  ep_multi <- esm_phylo_impute_niche(env_r, occ_list, mphy, min_occ = 10L, project = TRUE, n_threads = 1L)
  expect_identical(ep_multi$n_trees, 5L)
  expect_s4_class(ep_multi$suitability_sd, "SpatRaster")
  expect_identical(names(ep_multi$suitability_sd), names(ep_multi$suitability))

  singles <- lapply(mphy, function(tr) esm_phylo_impute_niche(env_r, occ_list, tr, min_occ = 10L, project = TRUE, n_threads = 1L))
  sp_ord <- rownames(ep_multi$niche_axes)

  # Exact niche_axes and s_factors posterior mean match
  ref_mar <- Reduce(`+`, lapply(singles, function(x) x$niche_axes[sp_ord, , drop = FALSE])) / 5.0
  ref_sf  <- Reduce(`+`, lapply(singles, function(x) x$s_factors[sp_ord, , drop = FALSE])) / 5.0
  expect_equal(ep_multi$niche_axes, ref_mar, tolerance = 1e-12)
  expect_equal(ep_multi$s_factors, ref_sf, tolerance = 1e-12)

  # Exact cell-wise suitability mean & sample SD for imputed sp9 and calibrated sp1
  sp9_mat <- do.call(cbind, lapply(singles, function(x) as.numeric(terra::values(x$suitability[["sp9"]], mat = FALSE))))
  ref_sp9_mean <- rowMeans(sp9_mat)
  ref_sp9_sd   <- apply(sp9_mat, 1L, stats::sd)
  got_sp9_mean <- as.numeric(terra::values(ep_multi$suitability[["sp9"]], mat = FALSE))
  got_sp9_sd   <- as.numeric(terra::values(ep_multi$suitability_sd[["sp9"]], mat = FALSE))
  expect_equal(got_sp9_mean, ref_sp9_mean, tolerance = 1e-12)
  expect_equal(got_sp9_sd, ref_sp9_sd, tolerance = 1e-12)
  expect_gt(max(got_sp9_sd, na.rm = TRUE), 0.01) # Non-trivial posterior uncertainty for imputed sp9!
  expect_equal(max(abs(terra::values(ep_multi$suitability_sd[["sp1"]], mat = FALSE)), na.rm = TRUE), 0.0)

  # Determinism across repeated calls & clean print output
  ep_multi2 <- esm_phylo_impute_niche(env_r, occ_list, mphy, min_occ = 10L, project = TRUE, n_threads = 1L)
  expect_identical(ep_multi$phylo_signal, ep_multi2$phylo_signal)
  expect_output(print(ep_multi), "5 trees")

  # Star phylogeny (zero off-diagonal covariance) -> lambda == 0, p_value == 1
  tr_star <- ape::stree(9L, type = "star", tip.label = paste0("sp", 1:9))
  tr_star$edge.length <- rep(1.0, nrow(tr_star$edge))
  ep_star <- esm_phylo_impute_niche(env_r, occ_list, tr_star, min_occ = 10L, project = FALSE, n_threads = 1L)
  expect_true(all(ep_star$phylo_signal$lambda == 0.0))
  expect_true(all(ep_star$phylo_signal$p_value == 1.0))

  # Edge case: only 2 calibrated species -> phylo_signal returns NA gracefully without error
  tr3_min <- ape::read.tree(text = "((sp1:1,sp5:1):1,sp9:2);")
  ep_2cal <- esm_phylo_impute_niche(env_r, occ_list[c("sp1", "sp5", "sp9")], tr3_min, min_occ = 10L, project = FALSE)
  expect_true(all(is.na(ep_2cal$phylo_signal$lambda)))
  expect_identical(unique(ep_2cal$phylo_signal$n_calibrated), 2L)
})
