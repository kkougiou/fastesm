##============================================================================##
## 1. Small deterministic study with two regimes and optional mask files ----
##============================================================================##

.resume_args <- function(mask = TRUE) {
  set.seed(720)
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0,
                   ymax = 20000, crs = "EPSG:3035", nlyrs = 3)
  names(r) <- c("a", "b", "c")
  terra::values(r) <- cbind(rep(1:20, each = 20), rep(1:20, 20), rnorm(400))
  xy <- terra::xyFromCell(r, seq(1, 100, by = 4))
  occ <- data.frame(species = "alpha", x = xy[, 1], y = xy[, 2])
  list(occurrences = occ, env_baseline = r, scenarios = list(Current = r, Next = r + .5),
       out_dir = tempfile(), accessible_args = NULL,
       pa_args = list(method = "random", n_pa = 70L, n_replicates = 1L),
       folds_args = list(method = "stratified_kfold", k = 3L),
       fit_args = list(num_trees = 40L, cv_num_trees = 30L),
       eval_args = list(sfbi_method = "kde"),
       filter_args = list(min_auc = 0, min_tss = -1, min_cbi = -1),
       project_args = list(save_novelty_mask = mask, chunk_cells = 72,
                           regimes = list(all = list(threshold = 0), high = list(threshold = .7))),
       seed = 41L)
}

test_that("a same-length corrupt range or mask cannot be resumed or merged", {
  args <- .resume_args()
  study <- do.call(esm_run_study, args)
  taxon <- study$species_results$alpha
  expect_true(taxon$passed, info = taxon$error)
  checkpoint <- file.path(args$out_dir, "checkpoints", "alpha.rds")
  before <- unname(tools::md5sum(checkpoint))
  for (path in c(taxon$shard_table$shard_path[1], taxon$shard_table$mask_shard_path[2])) {
    valid <- readBin(path, "raw", 56)
    damaged <- valid
    damaged[1] <- as.raw(bitwXor(as.integer(valid[1]), 1L))
    writeBin(damaged, path)
    expect_error(do.call(esm_run_study, args), "checksum")
    expect_identical(readBin(path, "raw", 56), damaged)
    expect_identical(unname(tools::md5sum(checkpoint)), before)
    writeBin(valid, path)
  }
  again <- do.call(esm_run_study, args)
  expect_true(again$species_results$alpha$resumed)
  expect_identical(again$eval_summary, study$eval_summary)
  expect_identical(again$src_summary, study$src_summary)
  expect_identical(again$species_results$alpha$sp_seed, 1041L)
})

##============================================================================##
## 2. Stale input identities, interrupted publication and legacy state ----
##============================================================================##

test_that("a study checks all input cells, row order, settings and checkpoint contents", {
  args <- .resume_args(FALSE)
  first <- do.call(esm_run_study, args)
  taxon <- first$species_results$alpha
  expect_true(taxon$passed, info = taxon$error)
  path <- file.path(args$out_dir, "checkpoints", "alpha.rds")
  good <- readRDS(path)
  original <- unname(tools::md5sum(path))
  changed <- args
  changed$seed <- 42L
  expect_error(do.call(esm_run_study, changed), "fingerprint mismatch")
  changed <- args
  changed$scenarios <- rev(args$scenarios)
  expect_error(do.call(esm_run_study, changed), "fingerprint mismatch")
  changed <- args
  changed$occurrences <- args$occurrences[25:1, ]
  expect_error(do.call(esm_run_study, changed), "fingerprint mismatch")
  changed <- args
  changed$fit_args$num_trees <- 41L
  expect_error(do.call(esm_run_study, changed), "fingerprint mismatch")
  changed <- args
  unsampled <- setdiff(21:40, round(seq(1, 400, length.out = 256)))[1]
  changed$scenarios$Next[unsampled] <- 999
  expect_error(do.call(esm_run_study, changed), "fingerprint mismatch")
  expect_identical(unname(tools::md5sum(path)), original)

  stale <- good
  stale$versions["fastesm"] <- "0.0.0"
  saveRDS(stale, path)
  expect_error(do.call(esm_run_study, args), "version|checksum")
  stale <- good
  stale$shard_table <- stale$shard_table[-1, ]
  saveRDS(stale, path)
  expect_error(do.call(esm_run_study, args), "checksum|incomplete")
  stale <- good
  stale$payload_sha256 <- NULL
  saveRDS(stale, path)
  expect_error(do.call(esm_run_study, args), "unverifiable|checksum")
  writeBin(as.raw(1:8), path)
  expect_error(do.call(esm_run_study, args), "unreadable")
  expect_identical(readBin(path, "raw", 8), as.raw(1:8))
  saveRDS(good, path)
  expect_true(file.rename(path, paste0(path, ".pending")))
  incomplete <- good
  incomplete$payload_sha256 <- NULL
  incomplete$shard_table$shard_path[1] <- tempfile()
  expect_error(.publish_checkpoint(incomplete, path, 400, FALSE, names(args$scenarios)),
               "missing required")
  expect_error(do.call(esm_run_study, args), "missing.*checkpoint")
  expect_false(file.exists(path))
  args$resume <- FALSE
  rebuilt <- do.call(esm_run_study, args)
  expect_true(rebuilt$provenance$complete)
  expect_false(rebuilt$species_results$alpha$resumed)
  expect_true(all(file.exists(good$shard_table$shard_path)))
  expect_false(any(good$shard_table$shard_path %in%
                     rebuilt$species_results$alpha$shard_table$shard_path))
})

test_that("resumed and freshly fitted cubes agree with and without mask outputs", {
  for (mask in c(FALSE, TRUE)) {
    args <- .resume_args(mask)
    fresh <- do.call(esm_run_study, args)
    files <- list.files(fresh$cube$cube_dir, pattern = "[.]bin$", full.names = TRUE)
    hashes <- unname(tools::md5sum(files))
    expect_length(files, if (mask) 8 else 4)
    warm <- do.call(esm_run_study, args)
    expect_true(warm$species_results$alpha$resumed)
    expect_identical(unname(tools::md5sum(files)), hashes)
    expect_identical(warm$var_contrib, fresh$var_contrib)
    expect_identical(warm$cube$has_novelty_mask, mask)
    expect_true(warm$provenance$complete)
  }
})

test_that("a two-worker study can resume serially without changing taxon seeds", {
  args <- .resume_args()
  args$occurrences <- rbind(args$occurrences, transform(args$occurrences, species = "beta"))
  args$n_workers <- 2L
  first <- do.call(esm_run_study, args)
  expect_true(first$provenance$complete)
  expect_equal(first$provenance$n_workers, 2L)
  args$n_workers <- 1L
  again <- do.call(esm_run_study, args)
  expect_true(all(vapply(again$species_results, `[[`, logical(1), "resumed")))
  expect_identical(unname(vapply(again$species_results, `[[`, integer(1), "sp_seed")),
                   c(1041L, 2041L))
  expect_identical(first$eval_summary, again$eval_summary)
})
