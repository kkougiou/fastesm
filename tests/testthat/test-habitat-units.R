# Small synthetic grid. The first row has smaller cell areas than the second.
mask_grid <- function(values) {
  terra::rast(
    nrows = 2, ncols = 2, xmin = 20, xmax = 22, ymin = 20, ymax = 60,
    crs = "EPSG:4326", vals = values
  )
}

test_that("metre masks exclude zero and the exact boundary, preserving sea NA", {
  x <- mask_grid(rep(1, 4))
  distance <- mask_grid(c(0, 10, 11, NA_real_))
  terra::units(distance) <- "m"
  result <- esm_mask_habitat(x, distance, mask_type = "distance_le_m", distance_m = 10)

  expect_equal(as.numeric(terra::values(result$raster)), c(0, 0, 1, NA_real_))
  expect_equal(result$summary$n_removed_cells, 2L)
  expect_equal(result$provenance$distance_m, 10)
  expect_identical(result$provenance$mask_type, "distance_le_m")
  expect_true(terra::compareGeom(result$raster, x))
  expect_equal(as.numeric(terra::values(distance)), c(0, 10, 11, NA_real_))
})

test_that("declared mask semantics reject invalid values, units and contradictory inputs", {
  x <- mask_grid(rep(1, 4))
  binary <- mask_grid(c(0, 0, 1, 1))
  fractions <- mask_grid(c(0, 0.25, 0.251, 1))
  mixed <- mask_grid(c(-1, 0, 1, 2))
  expect_error(esm_mask_habitat(x, binary, mask_type = "distance"), "mask_type")
  expect_error(esm_mask_habitat(x, fractions, mask_type = "binary_exclude"), "binary")
  expect_error(esm_mask_habitat(x, mixed, mask_type = "fraction_threshold"), "fraction")
  expect_error(esm_mask_habitat(x, mixed, mask_type = "distance_le_m", distance_m = 0), "negative")
  expect_error(esm_mask_habitat(x, binary, mask_type = "distance_le_m"), "distance_m")
  expect_error(esm_mask_habitat(x, binary, mask_type = "binary_exclude", distance_m = 1), "distance_m")
  expect_error(esm_mask_habitat(x, binary, 1, mask_type = "binary_exclude"), "max_cover")
  expect_error(esm_mask_habitat(x, mask_type = "binary_exclude"), "exclude_mask")
  expect_error(esm_mask_habitat(x, fractions, 1.1, mask_type = "fraction_threshold"), "max_cover")
  expect_error(esm_mask_habitat(x, mask_grid(c(0, 1, Inf, 0)), mask_type = "binary_exclude"), "finite")
  expect_error(esm_mask_habitat(x, terra::shift(binary, dx = 1), mask_type = "binary_exclude"),
               "geometry")
  terra::units(binary) <- "km"
  expect_error(esm_mask_habitat(x, binary, mask_type = "distance_le_m", distance_m = 1), "units")
  terra::units(fractions) <- "%"
  expect_error(esm_mask_habitat(x, fractions, 0.25, mask_type = "fraction_threshold"), "units")
  terra::units(fractions) <- "1"
  frac <- esm_mask_habitat(x, fractions, 0.25, mask_type = "fraction_threshold")
  expect_equal(as.numeric(terra::values(frac$raster)), c(1, 1, 0, 0))
  plain <- mask_grid(c(1, 0, 0, 1))
  bin <- esm_mask_habitat(x, plain, mask_type = "binary_exclude")
  expect_equal(as.numeric(terra::values(bin$raster)), c(0, 1, 1, 0))
  expect_warning(legacy <- esm_mask_habitat(x, plain, 0), "mask_type")
  expect_equal(legacy$summary, bin$summary)
})

test_that("a named mask type from a lookup vector keeps the same unit checks", {
  x <- mask_grid(rep(1, 4))
  mask <- mask_grid(c(0, 0, 1, 1))
  types <- c(land = "binary_exclude", cover = "fraction_threshold", road = "distance_le_m")
  expect_error(esm_mask_habitat(x, mask, 1, mask_type = types["land"]), "max_cover")
  expect_error(esm_mask_habitat(x, mask, 2, mask_type = types["cover"]), "max_cover")
  result <- esm_mask_habitat(x, mask, mask_type = types["road"], distance_m = 0)
  expect_equal(as.numeric(terra::values(result$raster)), c(0, 0, 1, 1))
  expect_identical(result$provenance$mask_type, "distance_le_m")
})

test_that("suitable area and cell percentages have separate observable denominators", {
  x <- mask_grid(rep(1, 4))
  distance <- mask_grid(c(0, 0, 1, 1))
  run_mask <- function(input = x, bounds = NULL) {
    esm_mask_habitat(
      input, distance, mask_type = "distance_le_m", distance_m = 0,
      removed_pct_bounds = bounds
    )
  }
  result <- run_mask(bounds = c(0, 50))
  expect_equal(result$summary$pct_removed_cells, 50)
  expect_lt(result$summary$pct_removed, 50)
  expect_equal(result$summary$n_pre_cells, 4L)
  expect_equal(result$summary$pre_km2, sum(terra::values(terra::cellSize(x, unit = "km"))))
  expect_error(run_mask(bounds = c(50, 100)), "outside")
  expect_error(run_mask(bounds = c(100, 0)), "removed_pct_bounds")
  expect_error(run_mask(bounds = c(-1, 100)), "removed_pct_bounds")
  empty <- run_mask(mask_grid(rep(0, 4)))
  expect_true(is.na(empty$summary$pct_removed))
  expect_true(is.na(empty$summary$pct_removed_cells))
  expect_error(run_mask(mask_grid(rep(0, 4)), c(0, 100)), "undefined")
})

test_that("missing mask cells and elevation overlap are counted once", {
  x <- mask_grid(rep(1, 4))
  mask <- mask_grid(c(1, 0, NA, 0))
  dem <- mask_grid(c(0, 0, 100, 100))
  evaluate <- function(action) {
    esm_mask_habitat(
      x, mask, dem = dem, elevation_range = c(50, 150),
      mask_type = "binary_exclude", na_mask_action = action
    )
  }
  excluded <- evaluate("exclude")
  expect_equal(excluded$summary$n_pre_cells, 3L)
  expect_equal(excluded$summary$n_removed_cells, 2L)
  expect_gt(excluded$breakdown$removed_overlap_km2, 0)
  expect_equal(evaluate("keep")$summary$pct_removed_cells, 50)
  expect_equal(evaluate("remove")$summary$pct_removed_cells, 75)
  expect_error(esm_mask_habitat(x, dem = terra::shift(dem, dx = 1),
                                elevation_range = c(50, 150)), "geometry")
})
