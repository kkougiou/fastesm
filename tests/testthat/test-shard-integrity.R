test_that("a second regime with non-zero padding cannot enter a cube", {
  files <- c(tempfile(), tempfile())
  writeBin(raw(8), files[1])
  writeBin(as.raw(c(1, rep(0, 6), 128)), files[2])
  tab <- data.frame(species = "a", regime = c("empty", "damaged"),
                    scenario = "now", shard_path = files)
  dest <- tempfile()
  expect_error(esm_cube_merge(dest, tab, list(valid_cells = 1:5), data.frame(species = "a")),
               "padding")
  expect_false(file.exists(file.path(dest, "bits_empty_now.bin")))
})

test_that("the independent expectation detects altered count, order, length and padding", {
  for (n in c(1L, 64L, 65L, 112L, 300L)) {
    expected <- as.raw(seq_len(n) %% 2)
    bytes <- esm_shard_fill_chunk(esm_shard_alloc(n), expected)
    expect_error(.publish_shard(raw(length(bytes)), expected, tempfile()), "zero")
    expect_error(.publish_shard(bytes[-1], expected, tempfile()), "length")
    if (n > 1L) {
      swapped <- bytes
      swapped[1] <- as.raw(bitwXor(as.integer(swapped[1]), 3L))
      expect_error(.publish_shard(swapped, expected, tempfile()), "order")
    }
    if (n %% 64L) {
      padded <- bytes
      padded[length(bytes)] <- as.raw(128L)
      expect_error(.publish_shard(padded, expected, tempfile()), "padding")
    }
    path <- tempfile()
    saved <- .publish_shard(bytes, expected, path)
    expect_equal(saved$count, sum(as.integer(expected)))
    expect_identical(readBin(path, "raw", length(bytes)), as.vector(bytes))
    dest <- tempfile()
    tab <- data.frame(species = "alpha", regime = "a", scenario = "b", shard_path = path)
    esm_cube_merge(dest, tab, list(valid_cells = seq_len(n)), data.frame(species = "alpha"))
    reopened <- esm_cube_open(dest)
    expect_identical(as.integer(esm_cube_slice(reopened, "a", "b")), as.integer(expected))
    expect_identical(esm_cube_richness(reopened, "a", "b"), as.integer(expected))
    expect_equal(.publish_shard(raw(length(bytes)), raw(n), tempfile())$count, 0)
  }
  expect_error(esm_shard_fill_chunk(esm_shard_alloc(65), 1, 65), "offset")
  expect_error(esm_shard_fill_chunk(esm_shard_alloc(64), 2, 0), "binary")
})

test_that("projection binds ordered masks, exact threshold ties and non-finite rows", {
  set.seed(632)
  y <- rep(c(1L, 0L, 0L), 30)
  env <- data.frame(a = rnorm(90) + y, b = runif(90) + .25 * y)
  ds <- structure(list(coords = data.frame(x = 1:90, y = 90:1), env_data = env, y = y,
                       pa_table = matrix(TRUE, 90, 1, dimnames = list(NULL, "PA1")),
                       n_pres = 30L, n_pa_per_rep = 60L, n_replicates = 1L,
                       provenance = list(stage = "synthetic")), class = "esm_dataset")
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3, seed = 632)
  fit <- esm_fit(ds, vars = names(env), folds = folds, num_trees = 40, seed = 632)
  cells <- c(66L, 1:64)
  env$a[5] <- NA
  scenes <- list(now = env, future = env)
  args <- list(fit = fit, scenarios = scenes, valid_cells = cells,
               return_matrices = TRUE, chunk_cells = 11L, check_ranges = FALSE)
  cut <- do.call(esm_project, args)$suitability[1, 1]
  args$regimes <- list(tied = list(threshold = cut),
                       absent = list(threshold = 2),
                       masked = list(threshold = 0, shape_cutoff = -1))
  args$shard_dir <- tempfile()
  args$save_novelty_mask <- TRUE
  pr <- do.call(esm_project, args)
  tab <- pr$shard_table
  expect_true(all(c("shard_count", "shard_sha256", "mask_count", "mask_sha256") %in% names(tab)))
  expect_equal(tab$shard_count[tab$regime == "absent"], c(0, 0))
  mask_row <- which(tab$regime == "masked" & tab$scenario == "future")
  expect_equal(tab$mask_count[mask_row], 64)
  expect_equal(tab$shard_count[mask_row], 0)
  meta <- list(valid_cells = cells)
  species <- data.frame(species = "taxon_1")
  dest <- tempfile()
  esm_cube_merge(dest, tab, meta, species)
  cube <- esm_cube_open(dest)
  truth <- as.integer(is.finite(pr$suitability[, 1]) & pr$suitability[, 1] >= cut)
  expect_equal(truth[c(1, 6)], c(1L, 0L))
  expect_identical(as.integer(esm_cube_slice(cube, "tied", "now")), truth)
  expect_identical(esm_cube_richness(cube, "tied", "now"), truth)
  missing_masks <- tab
  missing_masks$mask_shard_path <- NULL
  expect_error(esm_cube_merge(tempfile(), missing_masks, meta, species), "mask")
  writeBin(raw(16), tab$mask_shard_path[mask_row])
  expect_error(esm_cube_merge(tempfile(), tab, meta, species), "checksum")
  args$valid_cells <- c(1, 1)
  expect_error(do.call(esm_project, args), "valid_cells")
  args$valid_cells <- c(1, 91)
  expect_error(do.call(esm_project, args), "valid_cells")
})
