##============================================================================##
## 1. Small deterministic study with two regimes and optional mask files ----
##============================================================================##

.batch_args <- function(mask = TRUE) {
  set.seed(720)
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0,
                   ymax = 20000, crs = "EPSG:3035", nlyrs = 3)
  names(r) <- c("a", "b", "c")
  terra::values(r) <- cbind(rep(1:20, each = 20), rep(1:20, 20), rnorm(400))
  xy <- terra::xyFromCell(r, seq(1, 100, by = 4))
  occ <- data.frame(species = "alpha", x = xy[, 1], y = xy[, 2])
  list(taxa = occ, env_baseline = r, scenarios = list(Current = r, Next = r + .5),
       checkpoint_dir = tempfile(), accessible_args = NULL,
       pa_args = list(method = "random", n_pa = 70L, n_replicates = 1L),
       folds_args = list(method = "stratified_kfold", k = 3L),
       fit_args = list(num_trees = 40L, cv_num_trees = 30L),
       eval_args = list(sfbi_method = "kde"),
       filter_args = list(min_auc = 0, min_tss = -1, min_cbi = -1),
       project_args = list(save_novelty_mask = mask, chunk_cells = 72,
                           regimes = list(all = list(threshold = 0), high = list(threshold = .7))),
       seed = 41L)
}
.commit_info <- function(used, limit = 150) {
  list(available = TRUE, committed_gb = used, commit_limit_gb = limit)
}

test_that("commit capacity uses strict limits, incremental MiB and checked telemetry", {
  for (bound in c(115, 110, 108)) {
    limit <- if (bound == 108) 108 else 150
    caller <- if (bound == 110) 110 else 130
    info <- .commit_info(bound - 3, limit)
    expect_equal(.batch_capacity(info, caller, 1, 24L), 2L)
    expect_equal(.batch_capacity(info, caller, .125, 24L), 23L)
  }
  expect_equal(.batch_capacity(.commit_info(130), 150, 1, 24L), 0L)
  expect_error(.batch_capacity(NULL, 130, 1, 24L), "telemetry")
  expect_error(.batch_capacity(.commit_info(50, NA), 130, 1, 24L), "telemetry")
  expect_error(.batch_capacity(.commit_info(NA), 130, 1, 24L), "telemetry")
  expect_error(esm_batch_run(NULL, checkpoint_dir = tempfile(), max_commit_gb = 0), "max_commit")
})

test_that("a spike pauses admission and a lost worker leaves a visible failure", {
  events <- c(115, 112.5, 113, 112, 111)
  read_commit <- function() {
    value <- events[1]
    events <<- events[-1L]
    .commit_info(value)
  }
  tasks <- lapply(1:3, function(i) list(sp_idx = i, sp_name = letters[i]))
  run <- function(tasks, ctx, control) {
    if (tasks[[1]]$sp_idx == 1L) stop("injected socket loss")
    list(results = list(list(status = "ok")), measured = 112)
  }
  control <- list(workers = 24L, max_commit_gb = 130, worker_budget_mb = 800)
  out <- .batch_schedule(tasks, list(seed = 41L), control, read_commit, run)
  expect_equal(out$record$retries, 1L)
  expect_equal(out$record$peak_commit_gb, 115)
  expect_equal(out$record$effective_workers, 2L)
  expect_match(out$results[[1]]$error, "socket loss")
  expect_equal(out$results[[2]]$sp_seed, 2041L)
  expect_equal(out$results[[3]]$status, "ok")
  expect_error(.batch_schedule(tasks, list(), control, function() .commit_info(131), run),
               "commit")
  expect_error(.batch_schedule(tasks, list(), control, function() NULL, run), "telemetry")
})

test_that("equal weights exclude unusable and rank-deficient fits", {
  slots <- list(list(oof_j = c(NA_real_, .2)), list(oof_j = NA_real_),
                list(oof_j = .8, mod_full = list(stop_status = "rank_deficient")))
  expect_identical(.batch_eligible(slots), c(TRUE, FALSE, FALSE))
  expect_error(.batch_eligible(slots[-1]), "No eligible")
})

test_that("parallel taxa retain seeds, adaptive prediction and verified restart", {
  expect_equal(formals(esm_batch_run)$worker_budget_mb, 1024)
  a <- .batch_args()
  a$taxa <- rbind(a$taxa, transform(a$taxa, species = "beta"))
  a$n_workers <- 20L
  a$worker_budget_mb <- 256
  x <- do.call(esm_batch_run, a)
  b <- x$provenance$batch
  cat("batch requested", b$requested_workers, "actual", b$effective_workers,
      "peak GB", b$peak_commit_gb, "retries", b$retries, "MiB", b$worker_budget_mb, "\n")
  expect_true(x$provenance$complete, info = paste(x$provenance$failed_species, collapse = ","))
  expect_equal(b$requested_workers, 20L)
  expect_equal(b$effective_workers, 2L)
  expect_lt(b$peak_commit_gb, 115)
  expect_true(all(b$projected_commit_gb < 115))
  expect_equal(b$threads, 1L)
  expect_equal(x$species_results$beta$sp_seed, 2041L)
  expect_equal(x$species_results$alpha$provenance$rf_batch$budget_mb, 128)
  a$n_workers <- 1L
  again <- do.call(esm_batch_run, a)
  expect_true(all(vapply(again$species_results, function(x) x$resumed, logical(1))))
  expect_identical(again$eval_summary, x$eval_summary)
  expect_identical(again$src_summary, x$src_summary)
  ref <- a
  ref$occurrences <- ref$taxa
  ref$taxa <- ref$checkpoint_dir <- ref$worker_budget_mb <- NULL
  ref$out_dir <- tempfile()
  direct <- do.call(esm_run_study, ref)
  expect_identical(direct$eval_summary, x$eval_summary)
  expect_identical(direct$src_summary, x$src_summary)
})

test_that("the batch honours strict rejection and records equal fallback", {
  a <- .batch_args(FALSE)
  a$fit_args$min_weight <- 2
  a$fit_args$zero_weight_policy <- "error"
  x <- do.call(esm_batch_run, a)
  expect_false(x$provenance$complete)
  expect_identical(x$provenance$failed_species, "alpha")
  expect_match(x$species_results$alpha$error, "min_weight")
  a$fit_args$zero_weight_policy <- "equal_fallback"
  expect_warning(y <- do.call(esm_batch_run, a), "falling back to equal")
  expect_true(y$species_results$alpha$fallback_equal)
  expect_identical(y$species_results$alpha$zero_weight_policy, "equal_fallback")
  expect_true(do.call(esm_batch_run, a)$species_results$alpha$resumed)
})

test_that("a surviving checkpoint is unchanged after an interrupted neighbour restarts", {
  a <- .batch_args()
  a$taxa <- rbind(a$taxa, transform(a$taxa, species = "beta"))
  original <- .fesm_study_worker_exec
  interrupt <- TRUE
  testthat::local_mocked_bindings(.fesm_study_worker_exec = function(task, ctx) {
    if (interrupt && task$sp_idx == 1L) stop("injected worker loss")
    original(task, ctx)
  }, .package = "fastesm")
  one <- do.call(esm_batch_run, a)
  expect_false(one$provenance$complete)
  expect_identical(one$provenance$failed_species, "alpha")
  before <- one$species_results$beta
  files <- c(file.path(a$checkpoint_dir, "checkpoints", "beta.rds"),
             before$shard_table$shard_path, before$shard_table$mask_shard_path)
  original_bytes <- tools::md5sum(files)
  expect_false(anyNA(original_bytes))
  interrupt <- FALSE
  two <- do.call(esm_batch_run, a)
  expect_true(two$provenance$complete)
  expect_true(two$species_results$beta$resumed)
  expect_identical(two$species_results$alpha$sp_seed, one$species_results$alpha$sp_seed)
  expect_identical(two$species_results$beta$eval, before$eval)
  expect_identical(tools::md5sum(files), original_bytes)
})

test_that("scenario staging is checked against remaining capacity before allocation", {
  expect_error(.batch_stage(.commit_info(114.9), 130, 100000L, 31L, 12L),
               "scenario")
  expect_silent(.batch_stage(.commit_info(90), 130, 100000L, 31L, 12L))
})
