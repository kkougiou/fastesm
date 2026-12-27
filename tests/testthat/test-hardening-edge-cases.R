##============================================================================##
## Predictor identity and sampling support ----
##============================================================================##

test_that("coordinates and original cell IDs cannot replace predictor bands", {
  # The six bands have disjoint values, deliberately unlike the grid coordinates.
  grid <- terra::rast(
    nrows = 8,
    ncols = 9,
    nlyrs = 6,
    xmin = 480000,
    xmax = 489000,
    ymin = 6200000,
    ymax = 6208000,
    crs = "EPSG:32755"
  )
  truth <- matrix(seq_len(432L) + 1000, ncol = 6)
  truth[12L, 3L] <- NaN
  terra::values(grid) <- truth
  names(grid) <- c("x", "y", "cell", ".orig_cell", "heat sum", "rain-day")
  occurrences <- terra::xyFromCell(grid, c(21, 32, 40))
  area <- terra::as.polygons(terra::ext(481000, 488000, 6201000, 6207000), crs = terra::crs(grid))

  # A crop changes local cell IDs. Check each extracted value on the original grid.
  for (order in list(1:6, c(4, 2, 6, 3, 5, 1))) {
    for (method in c("random", "env_sre", "env_kmeans", "geo_sre_joint_kmeans")) {
      sampled <- esm_sample_pseudoabs(
        occurrences,
        grid[[order]],
        accessible_area = area,
        method = method,
        n_pa = 5L,
        n_replicates = 2L,
        seed = 41L
      )
      cells <- terra::cellFromXY(grid, as.matrix(sampled$coords[, c("x", "y")]))
      expect_equal(sampled$coords$cell, cells)
      expect_identical(names(sampled$env_data), names(grid)[order])
      expect_equal(unname(as.matrix(sampled$env_data)), truth[cells, order])
      expect_false(12L %in% cells)
      expect_false(any(cells[sampled$y == 0] %in% c(21, 32, 40)))
    }
  }

  # Duplicate and blank names make cross-scenario band matching ambiguous.
  for (bad in c("x", "", "  ")) {
    invalid <- grid
    names(invalid) <- c("x", bad, "cell", ".orig_cell", "heat sum", "rain-day")
    expect_error(esm_sample_pseudoabs(occurrences, invalid), "env_raster.*unique, non-empty")
  }
})

test_that("rare occurrences and incomplete rasters give explicit outcomes", {
  grid <- terra::rast(
    nrows = 3,
    ncols = 3,
    xmin = 0,
    xmax = 300,
    ymin = 0,
    ymax = 300,
    crs = "EPSG:3035"
  )
  points <- terra::xyFromCell(grid, c(1, 5))
  constant <- terra::setValues(grid, 1)
  expect_warning(
    data <- esm_sample_pseudoabs(points, constant, method = "env_kmeans", n_pa = 2),
    "zero variance"
  )
  expect_equal(data$n_pres, 2)
  expect_error(esm_fit(data, algorithm = "glm"), "At least 2 predictors")
  expect_error(esm_sample_pseudoabs(points, terra::setValues(grid, NA_real_)), "complete cells")
  for (value in c(Inf, -Inf)) {
    invalid <- terra::setValues(grid, c(rep(1, 8), value))
    expect_error(esm_sample_pseudoabs(points, invalid), "env_raster.*finite")
  }
  single <- terra::crop(constant, terra::ext(0, 100, 200, 300))
  expect_error(esm_sample_pseudoabs(points[1, , drop = FALSE], single), "No valid candidate")
  expect_error(esm_fit(NULL), "dataset.*esm_dataset")
  expect_error(esm_project(NULL, list()), "fit.*esm_fit")
  expect_error(esm_sample_pseudoabs(points, NULL), "env_raster.*SpatRaster")
  expect_error(esm_select_predictors(1), "data.*esm_dataset.*SpatRaster")
  expect_error(esm_run_study(points, NULL, list(), tempfile()), "env_baseline.*SpatRaster")
})

##============================================================================##

##============================================================================##
## Numerical and geographic boundaries ----
##============================================================================##

test_that("native finite and missing-value checks agree above the parallel thresholds", {
  # Exercise the actual OpenMP branches wherever OpenMP is available.
  query <- rep(c(NA_real_, NaN, Inf, -Inf, 3), 1024L)
  zeros <- numeric(length(query))
  training <- rbind(c(0, 0), c(1, 1), c(2, 0))
  tree <- fastesm:::build_exact_kdtree_xptr_cpp(training)
  for (threads in 1:2) {
    distances <- fastesm:::min_dist_to_set_cpp(query, zeros, 0, 0, FALSE, threads)
    expect_identical(distances, rep(c(NA_real_, NA_real_, Inf, Inf, 3), 1024L))
    expect_identical(
      fastesm:::msdm_priori_cpp(query, zeros, 0, 0, 0L, FALSE, n_threads = threads),
      distances
    )
    projection <- cbind(query, zeros)
    expected <- rep(c(NA_real_, NA_real_, NA_real_, NA_real_, 100), 1024L)
    expect_identical(fastesm:::shape_kdtree_cpp(training, projection, 1, threads), expected)
    expect_identical(fastesm:::shape_kdtree_xptr_query_cpp(tree, projection, 1, threads), expected)
    direct <- fastesm:::aoa_kdtree_query_cpp(training, projection, 1, 2, TRUE, threads)
    cached <- fastesm:::aoa_kdtree_xptr_query_cpp(tree, projection, 1, 2, TRUE, threads)
    expect_identical(direct, cached)
    expect_true(all(is.na(direct[[1L]][!is.finite(query)])))
  }
})

test_that("dispersal counts describe the simulated trajectory and consensus excludes zero", {
  grid <- terra::rast(
    nrows = 3,
    ncols = 3,
    xmin = 0,
    xmax = 300,
    ymin = 0,
    ymax = 300,
    crs = "EPSG:3035"
  )
  initial <- terra::setValues(grid, as.integer(1:9 == 5))
  suitable <- terra::setValues(grid, c(NA_real_, NaN, 0, 0, 1, 0, 0, 0, 0))
  for (bad in list(0, -1, 1.1, NA_real_, Inf, -Inf, NaN, "1", TRUE, c(1, 2), numeric())) {
    expect_error(esm_simulate_dispersal(initial, suitable, n_reps = bad), "n_reps.*integer")
    expect_error(
      esm_simulate_dispersal(initial, suitable, steps_per_period = bad),
      "steps_per_period.*integer"
    )
    expect_error(
      esm_simulate_dispersal(initial, suitable, consensus_prob = bad),
      "consensus_prob.*finite"
    )
  }
  expect_error(
    esm_simulate_dispersal(initial, suitable, steps_per_period = .Machine$integer.max),
    "steps_per_period.*trajectory"
  )
  for (engine in c("radial_maturity", "radial_suitability", "moore_weighted")) {
    result <- esm_simulate_dispersal(
      initial,
      c(suitable, suitable),
      engine = engine,
      n_reps = 3,
      steps_per_period = 2,
      consensus_prob = 1,
      n_threads = 2L
    )
    expect_identical(result$metadata$n_reps, 3L)
    expect_identical(result$metadata$steps_per_period, 2L)
    expect_identical(result$metadata$n_steps, 4L)
    expect_identical(result$trajectory$step, 0:4)
    probability <- terra::values(result$prob_final, mat = FALSE)
    binary <- terra::values(result$binary_final, mat = FALSE)
    expect_equal(binary, as.numeric(probability == 1))
    expect_true(any(probability == 0, na.rm = TRUE))
    expect_true(all(is.na(binary[1:2])))
  }
})

test_that("southern antimeridian neighbours use spherical distance or request a projected CRS", {
  # Adjacent end columns are less than 110 km apart at 17 degrees south.
  globe <- terra::rast(
    nrows = 6,
    ncols = 360,
    xmin = -180,
    xmax = 180,
    ymin = -20,
    ymax = -14,
    crs = "EPSG:4326"
  )
  globe <- terra::setValues(globe, 1)
  points <- data.frame(x = c(179.5, -179.5, 178.5, -178.5), y = c(-17.5, -17.5, -15.5, -15.5))
  cleaned <- esm_clean_occurrences(
    points,
    globe,
    lon = "x",
    lat = "y",
    thin_dist_m = 110000,
    min_occ = 2L
  )
  expect_equal(nrow(cleaned$data), 3L)
  expect_error(esm_select_thinning(points, globe, distances_m = 0), "antimeridian.*projected CRS")
  hull <- esm_accessible_area(points, globe, method = "alpha_hull", alpha = 2)
  expect_true(all(sf::st_is_valid(hull)))
  expect_lt(attr(hull, "provenance")$mean_edge_m, 400000)
  origin <- points[1, , drop = FALSE]
  neighbour <- terra::cellFromXY(globe, as.matrix(points[2, , drop = FALSE]))
  sampled <- esm_sample_pseudoabs(
    origin,
    globe,
    method = "geo_buffer",
    n_pa = 2200,
    min_dist_m = 110000
  )
  expect_false(neighbour %in% sampled$coords$cell)
  restricted <- esm_restrict_projection(globe, origin, method = "PRES", buffer_m = 110000)
  expect_equal(terra::values(restricted$raster, mat = FALSE)[neighbour], 1)
  for (method in c("MCP", "BMCP", "OBR", "LQ")) {
    expect_error(
      esm_restrict_projection(globe, points, method = method),
      "antimeridian.*projected CRS"
    )
  }
  expect_error(esm_simulate_dispersal(globe, globe), "antimeridian.*projected CRS")
})

##============================================================================##

##============================================================================##
## Projection, storage and reporting ----
##============================================================================##

test_that("chunked projections and reopened cubes retain cell order on both sides of 180", {
  # Calibrate a small deterministic model on a southern geographic grid.
  grid <- terra::rast(
    nrows = 3,
    ncols = 360,
    nlyrs = 2,
    xmin = -180,
    xmax = 180,
    ymin = -19,
    ymax = -16,
    crs = "EPSG:4326"
  )
  cells <- seq_len(terra::ncell(grid))
  terra::values(grid) <- cbind(sin(cells / 7), cos(cells / 9))
  names(grid) <- c("heat", "rain")
  # Give presences a repeatable environmental signal for out-of-fold weighting.
  occupied <- which(sin(cells / 7) + cos(cells / 9) > 1)
  records <- terra::xyFromCell(grid, occupied[seq(1, 140, by = 4)])
  data <- esm_sample_pseudoabs(records, grid, n_pa = 70, seed = 25L)
  folds <- esm_make_folds(data, method = "stratified_kfold", k = 3L, seed = 31L)
  fit <- esm_fit(data, folds = folds, algorithm = "glm", seed = 1L)

  # A shifted extent, different resolution or different CRS invalidates cell matching.
  shifted <- terra::shift(grid, dx = 1)
  coarse <- terra::aggregate(grid, fact = 3)
  other_crs <- grid
  terra::crs(other_crs) <- "EPSG:32755"
  for (future in list(shifted, coarse, other_crs)) {
    expect_error(esm_project(fit, list(now = grid, later = future)), "later.*geometry")
  }

  # Compare every raster prediction with the same row of the tabular input.
  root <- tempfile("run \u03b4\u03bf\u03ba\u03b9\u03bc\u03ae_fastesm ")
  dir.create(root)
  projected <- esm_project(
    fit,
    list(now = grid),
    chunk_cells = 360L,
    return_matrices = TRUE,
    shard_dir = file.path(root, "shards"),
    species_id = "taxon"
  )
  reference <- esm_project(fit, list(now = terra::as.data.frame(grid)))
  expect_equal(projected$suitability, reference$suitability, tolerance = 0)
  expect_equal(projected$grid_meta$valid_cells, cells)
  expect_true(all(is.finite(projected$suitability[c(1, 360, 721, 1080), ])))

  # Read the persisted shards from a new handle under a decimal comma.
  old <- options(OutDec = ",")
  on.exit(options(old), add = TRUE)
  expect_identical(format(0.25), "0,25")
  archive <- file.path(root, "binary cube")
  esm_cube_merge(archive, projected$shard_table, projected$grid_meta, data.frame(species = "taxon"))
  cube <- esm_cube_open(archive)
  binary <- projected$binary$Default_Untrunc[, 1L]
  expect_equal(as.vector(esm_cube_slice(cube, "Default_Untrunc", "now")), as.vector(binary))
  expect_equal(esm_cube_richness(cube, "Default_Untrunc", "now"), as.integer(binary))

  # A valid report and a readable CSV must survive the same path and locale.
  path <- file.path(root, "study metadata.csv")
  protocol <- esm_extract_odmap(fit, file = path)
  expect_identical(utils::read.csv(path, stringsAsFactors = FALSE)$Content, protocol$Content)
  report <- esm_report(
    root,
    odmap = protocol,
    format = "html",
    use_pandoc = "never",
    write_xlsx = FALSE
  )
  expect_true(file.exists(report$html))
  expect_true(any(grepl("odmap_v1", readLines(report$html, warn = FALSE), fixed = TRUE)))
})

test_that("study licences are explicit and a blank RMM licence retains the template field", {
  fit <- structure(list(provenance = list(stage = "synthetic")), class = "esm_fit")
  for (input in list(NULL, "", "   ", NA_character_, "[USER_TO_FILL]", "CC BY", "CC BY-SA")) {
    meta <- list("Data availability" = "Repository")
    meta$license <- input
    expected <- if (isTRUE(input %in% c("CC BY", "CC BY-SA"))) input else NULL
    path <- tempfile(fileext = ".csv")
    protocol <- esm_extract_odmap(fit, study_meta = meta, file = path)
    saved <- utils::read.csv(path, stringsAsFactors = FALSE)
    expect_identical(saved$Content, protocol$Content)
    expect_identical(
      saved$Content[saved$Element == "Data availability"],
      paste0("Repository\nStudy licence: ", if (is.null(expected)) "[USER_TO_FILL]" else expected)
    )

    # The controlled vocabulary has no placeholder. Do not silently substitute "other".
    if (requireNamespace("rangeModelMetadata", quietly = TRUE)) {
      rmm <- esm_extract_odmap(fit, study_meta = meta, format = "rmm")
      expect_true("license" %in% names(rmm$authorship))
      expect_identical(rmm$authorship$license, expected)
      expect_identical(rmm$code$fullDataLink, "Repository")
      checked <- suppressMessages(rangeModelMetadata::rmmCheckValue(rmm, returnData = TRUE))
      unmatched <- checked$field[!is.na(checked$not_matched)]
      expect_false(any(grepl("authorship.*license", unmatched)))
    }
  }
})

test_that("Shape novelty uses six ordered original colour stops", {
  # Test the scale returned to the caller, including the two endpoints.
  grid <- terra::rast(nrows = 2L, ncols = 3L, crs = "EPSG:3035")
  grid <- terra::setValues(grid, 0:5)
  plot <- fastesm:::esm_plot_extrapolation(grid, type = "map", cap_quantile = 1)
  colours <- toupper(plot$scales$get_scales("fill")$palette(seq(0, 1, length.out = 6L)))
  expect_identical(colours, c("#FFF2CE", "#EFC975", "#D99A36", "#B66B22", "#88441F", "#502817"))
  brewer <- c(
    "#FFFFE5",
    "#FFF7BC",
    "#FEE391",
    "#FEC44F",
    "#FE9929",
    "#EC7014",
    "#CC4C02",
    "#8C2D04"
  )
  expect_length(intersect(colours, brewer), 0L)
  lightness <- grDevices::convertColor(t(grDevices::col2rgb(colours)) / 255, "sRGB", "Lab")[, 1L]
  expect_true(all(diff(lightness) < 0))
})

##============================================================================##
