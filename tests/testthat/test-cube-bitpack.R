skip_on_cran()

test_that("esm_cube bit-packing round-trips identically across 64-bit word boundaries (1, 64, 65, 112, 300 species)", {
  set.seed(202)
  n_cells <- 500L
  for (n_sp in c(1L, 64L, 65L, 112L, 300L)) {
    tmp_dir <- tempfile(paste0("cube_", n_sp, "_"))
    shard_dir <- file.path(tmp_dir, "shards")
    cube_dir  <- file.path(tmp_dir, "cube")
    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

    truth <- matrix(sample(c(0L, 1L), n_cells * n_sp, replace = TRUE, prob = c(0.8, 0.2)),
                    nrow = n_cells, ncol = n_sp)
    sp_names <- sprintf("sp_%03d", seq_len(n_sp))
    colnames(truth) <- sp_names

    shard_paths <- character(n_sp)
    for (s in seq_len(n_sp)) {
      sh <- esm_shard_alloc(n_cells)
      # Write in irregular non-64-aligned chunks (137, 200, 163)!
      sh <- esm_shard_fill_chunk(sh, truth[1:137, s], cell_offset_0 = 0)
      sh <- esm_shard_fill_chunk(sh, truth[138:337, s], cell_offset_0 = 137)
      sh <- esm_shard_fill_chunk(sh, truth[338:500, s], cell_offset_0 = 337)
      shard_paths[s] <- file.path(shard_dir, paste0(sp_names[s], ".bin"))
      esm_shard_write(sh, shard_paths[s])
    }

    st <- data.frame(species = sp_names, regime = "Opt_Shape100", scenario = "current",
                     shard_path = shard_paths, stringsAsFactors = FALSE)
    gmeta <- list(nrow = 25L, ncol = 25L, ext = c(0, 25, 0, 25), crs = "EPSG:3035",
                  valid_cells = seq_len(n_cells), cell_area_km2 = rep(1.0, n_cells))
    cube <- esm_cube_merge(cube_dir, st, gmeta, data.frame(species = sp_names, stringsAsFactors = FALSE))

    got_all <- esm_cube_slice(cube, "Opt_Shape100", "current")
    expect_identical(got_all, truth)

    # Richness via hardware popcount matches rowSums identically (all & subset)
    expect_identical(esm_cube_richness(cube, "Opt_Shape100", "current"), as.integer(rowSums(truth)))
    sub_sp <- unique(c(1L, min(64L, n_sp), n_sp))
    expect_identical(esm_cube_richness(cube, "Opt_Shape100", "current", species = sub_sp),
                     as.integer(rowSums(truth[, sub_sp, drop = FALSE])))

    if (n_sp == 65L) {
      r_sr <- esm_cube_to_raster(cube, "Opt_Shape100", "current", mode = "richness")
      expect_equal(as.integer(terra::values(r_sr, mat = FALSE)[seq_len(n_cells)]),
                   as.integer(rowSums(truth)))
    }
  }
})
