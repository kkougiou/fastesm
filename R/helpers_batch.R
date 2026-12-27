## 1. Admission and eligibility ----

.batch_capacity <- function(info, ceiling_gb, reserve_gb, requested) {
  valid <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!isTRUE(info$available) || !valid(info$committed_gb) || info$committed_gb < 0 ||
      !valid(info$commit_limit_gb) || info$commit_limit_gb <= 0) {
    stop("No verified host commit telemetry. Batch admission suspended.", call. = FALSE)
  }
  limit <- min(115, 130, info$commit_limit_gb, ceiling_gb)
  capacity <- min(requested, max(0, ceiling((limit - info$committed_gb) / reserve_gb) - 1))
  if (capacity > 0 && info$committed_gb + capacity * reserve_gb >= limit) capacity <- capacity - 1
  as.integer(capacity)
}

.batch_stage <- function(info, ceiling_gb, cells, scenarios, predictors) {
  # Reserve two copies of each eight-byte value or character pointer while
  # the shared scenario matrices are assembled. Release before worker sizing.
  staging_gb <- max(1, as.double(cells) * scenarios * predictors * 16) / 1e9
  if (.batch_capacity(info, ceiling_gb, staging_gb, 1L) == 0L) {
    stop("Insufficient commit headroom for scenario staging.", call. = FALSE)
  }
  invisible(staging_gb)
}

.batch_eligible <- function(slots) {
  eligible <- vapply(slots, function(slot) {
    any(is.finite(slot$oof_j)) && !identical(slot$mod_full$stop_status, "rank_deficient")
  }, logical(1))
  if (!any(eligible)) stop("No eligible pair has usable out-of-fold predictions.", call. = FALSE)
  eligible
}

.batch_measure <- function() {
  info <- host_memory_info_cpp()
  .batch_capacity(info, 130, 1, 1L)
  info$committed_gb
}

## 2. A wave owns its cluster and releases it before the next admission ----

.batch_wave <- function(tasks, ctx, control) {
  if (length(tasks) == 1L) {
    result <- .fesm_study_worker_exec(tasks[[1]], ctx)
    return(list(results = list(result), measured = .batch_measure()))
  }
  cl <- parallel::makePSOCKcluster(length(tasks), rscript_args = "--vanilla")
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  # Resolve worker libraries before loading any study namespace.
  check_origin <- function(paths, version, origins) {
    .libPaths(paths, include.site = FALSE)
    # R CMD check can expose the same package through a Windows junction.
    resolved <- normalizePath(find.package(names(origins)), winslash = "/", mustWork = TRUE)
    stopifnot(identical(.libPaths(), paths), identical(as.character(getRversion()), version),
              identical(resolved, unname(origins)))
    TRUE
  }
  environment(check_origin) <- baseenv()
  packages <- c("fastesm", "bivrfexact", "fastnulls", "ranger", "terra", "sf")
  if (requireNamespace("mgcv", quietly = TRUE)) packages <- c(packages, "mgcv")
  resolved <- normalizePath(find.package(packages), winslash = "/", mustWork = TRUE)
  origins <- stats::setNames(resolved, packages)
  parallel::clusterCall(cl, check_origin, .libPaths(), as.character(getRversion()), origins)
  .fesm_init_psock_cluster(cl, temp_dir = ctx$temp_dir, init_terra = TRUE)
  parallel::clusterCall(cl, .fesm_worker_cache_set, key = "study_ctx", value = ctx)
  ids <- ctx$study_scenarios$bundle$map_ids
  if (length(ids)) {
    on.exit(try(parallel::clusterCall(cl, mmap_matrix_unmap_cpp, ids), silent = TRUE),
            add = TRUE, after = FALSE)
  }
  # The host now includes the cost of starting workers and copying the context.
  info <- host_memory_info_cpp()
  reserve <- control$worker_budget_mb * 1024^2 / 1e9
  if (.batch_capacity(info, control$max_commit_gb, reserve, length(tasks)) < length(tasks)) {
    return(list(paused = TRUE, measured = info$committed_gb))
  }
  results <- parallel::clusterApply(cl, tasks, .fesm_study_worker_exec)
  list(results = results, measured = c(info$committed_gb, .batch_measure()))
}

.batch_schedule <- function(tasks, ctx, control, read_commit = host_memory_info_cpp,
                            run_wave = .batch_wave) {
  budget <- control$worker_budget_mb * 1024^2 / 1e9
  startup <- .4 + 2 * as.numeric(utils::object.size(ctx)) / 1e9
  workers <- .fesm_resolve_workers(control$workers)
  results <- vector("list", length(tasks))
  widths <- integer()
  projections <- numeric()
  measured <- control$initial_gb
  reasons <- character()
  retries <- 0L
  first <- 1L
  paused <- FALSE
  while (first <= length(tasks)) {
    info <- read_commit()
    requested <- min(workers, length(tasks) - first + 1L)
    reserve <- budget + startup
    width <- .batch_capacity(info, control$max_commit_gb, reserve, requested)
    if (width <= 1L) {
      reserve <- budget
      width <- .batch_capacity(info, control$max_commit_gb, reserve, 1L)
    }
    measured <- c(measured, info$committed_gb)
    if (width < requested) reasons <- c(reasons, "commit pressure")
    if (width > 0L) {
      indices <- seq.int(first, length.out = width)
      wave <- tryCatch(run_wave(tasks[indices], ctx, control), error = function(e) {
        # A lost connection leaves every unacknowledged result in this wave uncertain.
        failures <- lapply(tasks[indices], function(task) {
          list(status = "error", species = task$sp_name, passed = FALSE, resumed = FALSE,
               sp_seed = as.integer(ctx$seed) + task$sp_idx * 1000L, error = conditionMessage(e))
        })
        list(results = failures, failure = conditionMessage(e))
      })
      measured <- c(measured, wave$measured)
      if (!isTRUE(wave$paused)) {
        reasons <- c(reasons, wave$failure)
        results[indices] <- wave$results
        projections <- c(projections, info$committed_gb + width * reserve)
        widths <- c(widths, width)
        first <- first + width
        paused <- FALSE
        next
      }
    }
    if (paused) stop("Insufficient verified commit headroom after retry.", call. = FALSE)
    paused <- TRUE
    reasons <- c(reasons, "admission paused")
    retries <- retries + 1L
    Sys.sleep(.1)
  }
  peaks <- vapply(results, function(x) x$sampled_commit_gb %||% 0, numeric(1))
  record <- list(requested_workers = control$workers, effective_workers = max(widths),
                 staging_gb = control$staging_gb, startup_per_worker_gb = startup,
                 wave_sizes = widths, peak_commit_gb = max(measured, peaks),
                 projected_commit_gb = projections, max_commit_gb = control$max_commit_gb,
                 worker_budget_mb = control$worker_budget_mb, threads = 1L,
                 retries = retries, fallbacks = unique(reasons))
  list(results = results, record = record)
}

## 3. Public checkpointed batch runner ----

#' Run a taxon batch with verified checkpoints and system commit limits
#'
#' @param taxa Occurrence records as accepted by [esm_run_study()].
#' @param ... Additional study arguments, including `env_baseline` and `scenarios`.
#' @param checkpoint_dir Study output root containing checkpoints, shards and cube.
#' @param max_commit_gb Caller ceiling in decimal GB. Admissions stay strictly below
#'   this value, 115 GB and the reported system limit.
#' @param resume Reuse only verified complete taxon checkpoints.
#' @param n_workers Requested concurrent taxa. Each uses one thread.
#' @param worker_budget_mb Incremental working allowance per taxon in MiB.
#'   Half is available for adaptive RF prediction. Allow for fitting and other
#'   allocations when choosing this value. This reservation is an estimate.
#' @details The scheduler samples system commit before each wave and at processing
#'   boundaries. Short peaks between readings and unrelated allocations can escape
#'   observation. A missing reading prevents unchecked admission. After one pause
#'   with insufficient capacity, the run stops and verified checkpoints remain.
#'   Lifecycle: experimental (added in v2.4.0).
#' @return An `esm_study` with taxon outcomes, sampled peak system commit,
#'   wave sizes, reservations and retries in `provenance$batch`.
#' @examples
#' names(formals(esm_batch_run))
#' \dontrun{
#' esm_batch_run(
#'   records, env_baseline = climate,
#'   scenarios = list(Current = climate),
#'   checkpoint_dir = tempfile(), n_workers = 2L
#' )
#' }
#' @export
esm_batch_run <- function(taxa, ..., checkpoint_dir, max_commit_gb = 130, resume = TRUE,
                          n_workers = 1L, worker_budget_mb = 1024) {
  valid <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!valid(max_commit_gb)) stop("Use a positive max_commit_gb.")
  if (!valid(worker_budget_mb)) stop("Use a positive worker_budget_mb.")
  if (!is.logical(resume) || length(resume) != 1L || is.na(resume)) stop("Invalid resume flag.")
  if (!is.character(checkpoint_dir) || length(checkpoint_dir) != 1L ||
      is.na(checkpoint_dir) || !nzchar(checkpoint_dir)) stop("Supply checkpoint_dir.")
  workers <- .fesm_resolve_workers(n_workers)
  info <- host_memory_info_cpp()
  if (!.batch_capacity(info, max_commit_gb, worker_budget_mb * 1024^2 / 1e9, 1L)) {
    stop("Insufficient commit headroom to prepare the study.")
  }
  control <- list(workers = as.integer(n_workers), max_commit_gb = min(130, max_commit_gb),
                  worker_budget_mb = worker_budget_mb, initial_gb = info$committed_gb)
  esm_run_study(occurrences = taxa, ..., out_dir = checkpoint_dir, n_workers = workers,
                resume = resume, .batch_control = control)
}
