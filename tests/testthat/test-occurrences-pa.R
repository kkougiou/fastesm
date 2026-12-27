skip_on_cran()

test_that("esm_clean_occurrences filters NAs, deduplicates cells, tracks excluded taxa, and conditionally thins", {
  set.seed(301)
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 22.0, xmax = 22.8, ymin = 36.8, ymax = 37.6,
                   crs = "EPSG:4326", nlyrs = 2)
  names(r) <- c("bio1", "bio12")
  v1 <- rnorm(1600, 15, 2); v2 <- rnorm(1600, 700, 100)
  v1[1:40] <- NA_real_ # top row NA
  terra::values(r) <- cbind(v1, v2)

  # SpA: 30 records (above min_thin_n = 20 -> thinned), SpB: 8 records (< 20 -> unthinned), SpC: 3 records (< min_occ = 5 -> excluded)
  occ <- rbind(
    data.frame(species = "SpA", lon = runif(30, 22.1, 22.7), lat = runif(30, 36.9, 37.5)),
    data.frame(species = "SpA", lon = c(22.1, 0.0, NA), lat = c(37.59, 0.0, 37.1)), # NA row + zero + NA coord
    data.frame(species = "SpB", lon = seq(22.11, 22.25, by = 0.02), lat = seq(37.01, 37.15, by = 0.02)),
    data.frame(species = "SpC", lon = c(22.2, 22.3, 22.4), lat = c(37.1, 37.2, 37.3))
  )

  cl <- esm_clean_occurrences(occ, r, species = "species", dedup = "cell",
                              thin_dist_m = 8000, min_thin_n = 20L, min_occ = 5L, seed = 7L)
  expect_s3_class(cl, "esm_occurrences")
  expect_true("SpA" %in% cl$data$species)
  expect_true("SpB" %in% cl$data$species)
  expect_false("SpC" %in% cl$data$species)
  expect_identical(cl$excluded_taxa$species, "SpC")
  expect_true(cl$summary$thinned[cl$summary$species == "SpA"])
  expect_false(cl$summary$thinned[cl$summary$species == "SpB"])
  expect_equal(cl$summary$n_final[cl$summary$species == "SpB"], 8L)

  # Verify minimum Haversine separation >= 8000 m on kept SpA points
  spa_pts <- cl$data[cl$data$species == "SpA", ]
  if (nrow(spa_pts) > 1L) {
    sf_pts <- sf::st_as_sf(spa_pts, coords = c("x", "y"), crs = 4326)
    dmat <- as.numeric(sf::st_distance(sf_pts))
    expect_true(all(dmat[dmat > 0] >= 7999))
  }
})

test_that("esm_accessible_area and esm_sample_pseudoabs produce valid multi-replicate PA.table across strategies", {
  set.seed(302)
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0, ymax = 30000,
                   crs = "EPSG:3035", nlyrs = 3)
  names(r) <- c("clim1", "clim2", "lulc")
  xs <- rep(seq(500, 29500, by = 1000), times = 30)
  ys <- rep(seq(29500, 500, by = -1000), each = 30)
  terra::values(r) <- cbind(xs / 1000 + rnorm(900, 0, 0.5), ys / 1000, sample(1:4, 900, TRUE))
  terra::set.cats(r, layer = 3L, value = data.frame(id = 1:4, lulc = c("forest", "shrub", "grass", "barren")))

  pres <- data.frame(x = seq(5500, 14500, by = 1000), y = seq(5500, 14500, by = 1000))
  M <- esm_accessible_area(pres, r, method = "convex_hull_buffer", buffer_m = 10000)
  expect_s3_class(M, "sf")

  # Multi-replicate random PA.table (n_replicates = 3)
  ds3 <- esm_sample_pseudoabs(pres, r, accessible_area = M, method = "random",
                              n_pa = 40L, n_replicates = 3L, seed = 11L)
  expect_s3_class(ds3, "esm_dataset")
  expect_equal(ds3$n_pres, 10L)
  expect_equal(ncol(ds3$pa_table), 3L)
  expect_true(all(ds3$pa_table[1:10, ]))
  expect_equal(colSums(ds3$pa_table), c(PA1 = 50, PA2 = 50, PA3 = 50))
  expect_true(is.factor(ds3$env_data$lulc))

  # Geo-buffer exclusion (all sampled PAs >= 3000 m from every presence)
  ds_geo <- esm_sample_pseudoabs(pres, r, accessible_area = M, method = "geo_buffer",
                                 n_pa = 30L, min_dist_m = 3000, seed = 12L)
  pa_xy <- ds_geo$coords[ds_geo$y == 0L, c("x", "y")]
  for (i in seq_len(nrow(pa_xy))) {
    dists <- sqrt((pa_xy$x[i] - pres$x)^2 + (pa_xy$y[i] - pres$y)^2)
    expect_gte(min(dists), 2999.9)
  }

  # SRE exclusion + target-group weighting
  ds_sre <- esm_sample_pseudoabs(pres, r, accessible_area = M, method = "env_sre", n_pa = 30L, seed = 13L)
  expect_equal(sum(ds_sre$y == 0L), 30L)

  w_r <- terra::rast(r[[1]]); terra::values(w_r) <- runif(900, 0.1, 10)
  ds_tg <- esm_sample_pseudoabs(pres, r, accessible_area = M, method = "target_group",
                                n_pa = 30L, target_weights = w_r, seed = 14L)
  expect_equal(sum(ds_tg$y == 0L), 30L)
})
