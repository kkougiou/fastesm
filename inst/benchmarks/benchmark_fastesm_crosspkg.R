##============================================================================##
## `fastesm` Wave 4 cross-package RF and multi-algorithm benchmark ----
##============================================================================##
#
# This benchmark is intentionally additive to the older multi-algorithm and
# real-data scripts.  It uses the public `flexsdm` California landscape
# (72,801 complete cells, four scenarios, six predictor pairs, `sp2`) and
# keeps peer fitting outside prediction timings.  The peer packages remain
# optional benchmark-only dependencies: none is added to DESCRIPTION.
#
# Every completed row records the same raw timing schema used by the locked
# Wave 4 plotter.  `[equal work]` rows compare the same fitted models and
# prediction arrays; `[task output]` rows retain the extra disk I/O, raster
# assembly, or different learner/workflow performed by the peer.

##============================================================================##
## Main benchmark entry point ----
##============================================================================##

run_fastesm_crosspkg_benchmark <- function(
    out_csv = NULL,
    reps_csv = NULL,
    n_reps = 5L,
    seed = 2026L
) {
  if (!requireNamespace("fastesm", quietly = TRUE)) {
    stop("Package 'fastesm' is required for the cross-package benchmark.", call. = FALSE)
  }
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Package 'terra' is required for the cross-package benchmark.", call. = FALSE)
  }
  if (!requireNamespace("flexsdm", quietly = TRUE)) {
    stop("Package 'flexsdm' is required for the California benchmark landscape.", call. = FALSE)
  }
  n_reps <- as.integer(n_reps)
  if (length(n_reps) != 1L || is.na(n_reps) || n_reps != 5L) {
    stop("`n_reps` must be exactly 5; the peer-only 3-replicate cap is automatic.", call. = FALSE)
  }

  suppressPackageStartupMessages(library(fastesm))
  fast_predict <- bivrfexact::predict_biv_esm
  predict_fit <- get(".fesm_predict_any_chunk", envir = asNamespace("fastesm"))

  ##============================================================================##
  ## Paths, temporary-workspace hygiene, and diagnostics ----
  ##============================================================================##

  temporary_roots <- character(0)
  diagnostic_messages <- character(0)

  new_temporary_root <- function(prefix) {
    path <- tempfile(pattern = prefix)
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    temporary_roots <<- c(temporary_roots, path)
    path
  }

  sanitise_text <- function(text) {
    text <- as.character(text)
    if (length(text) == 0L) {
      return(character(0))
    }
    for (path in unique(c(temporary_roots, tempdir()))) {
      text <- gsub(path, "<temporary>", text, fixed = TRUE)
    }
    # Package messages can contain a temporary path before this script has
    # registered the corresponding root.  Do not expose drive-local paths in
    # logs, CSV notes, or benchmark tables.
    text <- gsub(r"([A-Za-z]:[\\/][^\r\n]+)", "<temporary>", text, perl = TRUE)
    text <- gsub("(^|[\\\\/])tmp[\\\\/][^[:space:]]+", "<temporary>", text,
                 perl = TRUE)
    text
  }

  record_diagnostics <- function(messages, source) {
    messages <- sanitise_text(messages)
    messages <- messages[nzchar(messages)]
    if (length(messages) > 0L) {
      diagnostic_messages <<- c(
        diagnostic_messages,
        paste0(source, ": ", messages)
      )
    }
  }

  quiet_call <- function(fn, source = "peer") {
    warning_messages <- character(0)
    message_messages <- character(0)
    value <- NULL
    captured <- capture.output({
      value <- withCallingHandlers(
        fn(),
        warning = function(condition) {
          warning_messages <<- c(warning_messages, conditionMessage(condition))
          invokeRestart("muffleWarning")
        },
        message = function(condition) {
          message_messages <<- c(message_messages, conditionMessage(condition))
          invokeRestart("muffleMessage")
        }
      )
    }, type = "output")
    # Verbose peer output is captured so it cannot leak temporary paths into
    # logs.  Warning/message conditions are retained after sanitisation; the
    # large routine progress transcript is intentionally not replayed.
    record_diagnostics(c(warning_messages, message_messages), source)
    value
  }

  remove_temporary_root <- function(path) {
    resolved <- normalizePath(path, winslash = "/", mustWork = FALSE)
    boundary <- paste0(normalizePath(tempdir(), winslash = "/"), "/")
    registered <- normalizePath(temporary_roots, winslash = "/", mustWork = FALSE)
    stopifnot(startsWith(resolved, boundary), resolved %in% registered)
    unlink(path, recursive = TRUE, force = TRUE)
  }

  with_temporary_workdir <- function(prefix, fn) {
    path <- new_temporary_root(prefix)
    old_wd <- getwd()
    on.exit(setwd(old_wd), add = TRUE)
    on.exit(remove_temporary_root(path), add = TRUE)
    setwd(path)
    fn()
  }

  on.exit({
    if (length(diagnostic_messages) > 0L) {
      for (message in unique(diagnostic_messages)) {
        cat("[peer-diagnostic] ", message, "\n", sep = "")
      }
    }
    for (path in unique(temporary_roots)) {
      if (dir.exists(path)) {
        remove_temporary_root(path)
      }
    }
  }, add = TRUE)

  ##============================================================================##
  ## Timing, raw-replicate recording, and parity helpers ----
  ##============================================================================##

  rows <- list()
  replicate_rows <- list()

  checkpoint <- function() {
    if (!is.null(out_csv) && length(rows)) {
      dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(do.call(rbind, rows), paste0(out_csv, ".partial"), row.names = FALSE)
    }
    if (!is.null(reps_csv) && length(replicate_rows)) {
      dir.create(dirname(reps_csv), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(do.call(rbind, replicate_rows), paste0(reps_csv, ".partial"), row.names = FALSE)
    }
    if (length(rows)) cat("COMPLETED_ROW", tail(rows, 1L)[[1L]]$task_id,
                          tail(rows, 1L)[[1L]]$status, "\n")
  }

  bench_reps <- function(fn, requested_reps = n_reps, allow_peer_cap = FALSE,
                         source = "peer") {
    warm_start <- as.numeric(Sys.time())
    warm_value <- quiet_call(fn, source = paste0(source, " warmup"))
    warmup_s <- as.numeric(Sys.time()) - warm_start
    actual_reps <- as.integer(requested_reps)
    peer_capped <- FALSE
    if (isTRUE(allow_peer_cap) && is.finite(warmup_s) && warmup_s > 60) {
      actual_reps <- 3L
      peer_capped <- TRUE
    }
    times <- numeric(actual_reps)
    value <- warm_value
    for (replicate in seq_len(actual_reps)) {
      start <- as.numeric(Sys.time())
      value <- quiet_call(fn, source = paste0(source, " replicate ", replicate))
      elapsed <- as.numeric(Sys.time()) - start
      if (!is.finite(elapsed) || elapsed <= 0) {
        stop("A timed peer or fastesm prediction was below the clock resolution.", call. = FALSE)
      }
      times[replicate] <- elapsed
    }
    list(
      times = times,
      value = value,
      warmup_s = as.numeric(warmup_s),
      n_reps = actual_reps,
      peer_capped = peer_capped
    )
  }

  ratio_summary <- function(numerator, denominator) {
    ratios <- as.numeric(outer(numerator, denominator, "/"))
    c(
      med = stats::median(ratios),
      q25 = unname(stats::quantile(ratios, 0.25)),
      q75 = unname(stats::quantile(ratios, 0.75))
    )
  }

  record_replicates <- function(task_id, task, method_role, method_label,
                                threads, timing) {
    replicate_rows[[length(replicate_rows) + 1L]] <<- data.frame(
      package = "fastesm_crosspkg",
      task_id = task_id,
      task = task,
      method_role = method_role,
      method_label = method_label,
      threads = as.integer(threads),
      rep = seq_along(timing$times),
      elapsed_s = as.numeric(timing$times),
      inner_calls = 1L,
      warmup_s = timing$warmup_s,
      stringsAsFactors = FALSE
    )
  }

  add_skip <- function(task_id, task, peer, reason) {
    rows[[length(rows) + 1L]] <<- data.frame(
      package = "fastesm_crosspkg",
      task_id = task_id,
      task = task,
      peer = peer,
      peer_version = NA_character_,
      n_reps = 0L,
      has_8t = FALSE,
      work_scope = "skipped",
      status = paste0("SKIPPED: ", sanitise_text(reason)),
      peer_1t_med_s = NA_real_,
      peer_1t_iqr_s = NA_real_,
      our_1t_med_s = NA_real_,
      our_1t_iqr_s = NA_real_,
      our_8t_med_s = NA_real_,
      our_8t_iqr_s = NA_real_,
      speedup_1t_med = NA_real_,
      speedup_1t_q25 = NA_real_,
      speedup_1t_q75 = NA_real_,
      speedup_8t_med = NA_real_,
      speedup_8t_q25 = NA_real_,
      speedup_8t_q75 = NA_real_,
      parity_label = NA_character_,
      parity_val = NA_character_,
      max_abs_diff = NA_real_,
      thread_max_abs_diff = NA_real_,
      thread_identical = NA,
      peer_warmup_s = NA_real_,
      our_1t_warmup_s = NA_real_,
      our_8t_warmup_s = NA_real_,
      peer_reps_capped = NA,
      note = sanitise_text(reason),
      r_version = R.version.string,
      pkg_version = as.character(utils::packageVersion("fastesm")),
      stringsAsFactors = FALSE
    )
    checkpoint()
  }

  add_row <- function(task_id, task, peer, peer_version, peer_timing,
                      our_1t, our_8t, work_scope, parity_label, parity_val,
                      max_abs_diff = NA_real_, note = "") {
    thread_diff <- max(abs(as.numeric(our_1t$value) - as.numeric(our_8t$value)),
                       na.rm = TRUE)
    if (!is.finite(thread_diff)) {
      thread_diff <- NA_real_
    }
    thread_identical <- identical(as.numeric(our_1t$value), as.numeric(our_8t$value))
    status <- if (isTRUE(thread_identical)) "OK" else "FAIL: 1T/8T mismatch"
    speed_1 <- ratio_summary(peer_timing$times, our_1t$times)
    speed_8 <- ratio_summary(peer_timing$times, our_8t$times)

    record_replicates(task_id, task, "peer_1t", paste0(peer, " (1T)"),
                      1L, peer_timing)
    record_replicates(task_id, task, "our_1t", "fastesm (1T)", 1L, our_1t)
    record_replicates(task_id, task, "our_8t", "fastesm (8T)", 8L, our_8t)

    rows[[length(rows) + 1L]] <<- data.frame(
      package = "fastesm_crosspkg",
      task_id = task_id,
      task = task,
      peer = peer,
      peer_version = as.character(peer_version),
      n_reps = peer_timing$n_reps,
      has_8t = TRUE,
      work_scope = work_scope,
      status = status,
      peer_1t_med_s = stats::median(peer_timing$times),
      peer_1t_iqr_s = stats::IQR(peer_timing$times),
      our_1t_med_s = stats::median(our_1t$times),
      our_1t_iqr_s = stats::IQR(our_1t$times),
      our_8t_med_s = stats::median(our_8t$times),
      our_8t_iqr_s = stats::IQR(our_8t$times),
      speedup_1t_med = unname(speed_1[["med"]]),
      speedup_1t_q25 = unname(speed_1[["q25"]]),
      speedup_1t_q75 = unname(speed_1[["q75"]]),
      speedup_8t_med = unname(speed_8[["med"]]),
      speedup_8t_q25 = unname(speed_8[["q25"]]),
      speedup_8t_q75 = unname(speed_8[["q75"]]),
      parity_label = parity_label,
      parity_val = as.character(parity_val),
      max_abs_diff = as.numeric(max_abs_diff),
      thread_max_abs_diff = thread_diff,
      thread_identical = thread_identical,
      peer_warmup_s = peer_timing$warmup_s,
      our_1t_warmup_s = our_1t$warmup_s,
      our_8t_warmup_s = our_8t$warmup_s,
      peer_reps_capped = peer_timing$peer_capped,
      note = sanitise_text(note),
      r_version = R.version.string,
      pkg_version = as.character(utils::packageVersion("fastesm")),
      stringsAsFactors = FALSE
    )
    checkpoint()
  }

  run_peer_task <- function(task_id, task, peer, peer_version, peer_fn,
                            our_fn, work_scope, parity_label, parity_val,
                            max_abs_diff = NA_real_, note = "") {
    peer_timing <- tryCatch(
      bench_reps(peer_fn, requested_reps = n_reps, allow_peer_cap = TRUE,
                 source = paste0(task_id, " peer")),
      error = function(error) error
    )
    if (inherits(peer_timing, "error")) {
      add_skip(task_id, task, peer, conditionMessage(peer_timing))
      return(invisible(FALSE))
    }
    our_1t <- tryCatch(
      bench_reps(our_fn(1L), requested_reps = peer_timing$n_reps,
                 source = paste0(task_id, " fastesm 1T")),
      error = function(error) error
    )
    if (inherits(our_1t, "error")) {
      add_skip(task_id, task, peer, conditionMessage(our_1t))
      return(invisible(FALSE))
    }
    our_8t <- tryCatch(
      bench_reps(our_fn(8L), requested_reps = peer_timing$n_reps,
                 source = paste0(task_id, " fastesm 8T")),
      error = function(error) error
    )
    if (inherits(our_8t, "error")) {
      add_skip(task_id, task, peer, conditionMessage(our_8t))
      return(invisible(FALSE))
    }
    add_row(
      task_id = task_id,
      task = task,
      peer = peer,
      peer_version = peer_version,
      peer_timing = peer_timing,
      our_1t = our_1t,
      our_8t = our_8t,
      work_scope = work_scope,
      parity_label = parity_label,
      parity_val = parity_val,
      max_abs_diff = max_abs_diff,
      note = note
    )
    invisible(TRUE)
  }

  ##============================================================================##
  ## Peer exports and California input preparation ----
  ##============================================================================##

  get_peer_export <- function(package, symbol) {
    if (!requireNamespace(package, quietly = TRUE)) {
      return(NULL)
    }
    getExportedValue(package, symbol)
  }

  env_ca <- terra::rast(system.file("external/somevar.tif", package = "flexsdm"))
  data_env <- new.env(parent = emptyenv())
  utils::data("spp", package = "flexsdm", envir = data_env)
  spp_df <- as.data.frame(data_env$spp)
  sp2_df <- spp_df[spp_df$species == "sp2", , drop = FALSE]
  extracted_sp2 <- terra::extract(env_ca, sp2_df[, c("x", "y")], ID = FALSE)
  keep_sp2 <- stats::complete.cases(extracted_sp2)
  sp2_df <- cbind(sp2_df[keep_sp2, , drop = FALSE], extracted_sp2[keep_sp2, , drop = FALSE])
  pred_names <- names(env_ca)
  if (nrow(sp2_df) == 0L || any(!pred_names %in% names(sp2_df))) {
    stop("The flexsdm California sp2 records did not yield complete predictor data.", call. = FALSE)
  }
  if (sum(sp2_df$pr_ab == 1L) != 25L || sum(sp2_df$pr_ab == 0L) != 69L) {
    stop("Complete-predictor California sp2 records must contain 25 presences and 69 absences.",
         call. = FALSE)
  }
  set.seed(seed)
  sp2_df$part <- sample(rep(1:4, length.out = nrow(sp2_df)))

  raster_values <- terra::values(env_ca, mat = TRUE)
  valid_idx <- which(stats::complete.cases(raster_values))
  n_cells <- length(valid_idx)
  if (n_cells != 72801L) {
    stop(sprintf("Expected 72,801 complete California cells; found %d.", n_cells), call. = FALSE)
  }
  scenario_rasters <- list(
    cur = env_ca,
    f1 = env_ca + c(0.5, -0.2, 0.3, -0.1),
    f2 = env_ca + c(1.0, -0.4, 0.6, -0.2),
    f3 = env_ca + c(1.5, -0.6, 0.9, -0.3)
  )
  scenario_matrices <- stats::setNames(lapply(pred_names, function(variable) {
    matrix(
      unlist(lapply(scenario_rasters, function(raster) {
        terra::values(raster[[variable]], mat = FALSE)[valid_idx]
      }), use.names = FALSE),
      nrow = n_cells,
      ncol = length(scenario_rasters),
      dimnames = list(NULL, names(scenario_rasters))
    )
  }), pred_names)
  scenario_data <- lapply(seq_along(scenario_rasters), function(index) {
    as.data.frame(lapply(scenario_matrices, function(values) values[, index]))
  })

  dataset_sp2 <- structure(list(
    y = as.integer(sp2_df$pr_ab),
    coords = sp2_df[, c("x", "y")],
    env_data = sp2_df[, pred_names, drop = FALSE],
    pa_table = matrix(TRUE, nrow = nrow(sp2_df), ncol = 1L,
                      dimnames = list(NULL, "PA1")),
    provenance = list(
      stage = "sample_pseudoabs",
      crs = terra::crs(env_ca),
      is_lonlat = terra::is.lonlat(env_ca)
    )
  ), class = "esm_dataset")
  folds_sp2 <- esm_make_folds(
    dataset_sp2,
    method = "stratified_kfold",
    k = 4L,
    seed = seed
  )

  ## The prediction helper always returns a complete N x 4 numeric matrix.
  fast_prediction <- function(fit, threads) {
    value <- predict_fit(fit, scenario_matrices, n_threads = as.integer(threads))
    value <- as.matrix(value)
    stopifnot(nrow(value) == n_cells, ncol(value) == length(scenario_rasters))
    value
  }

  extract_raster_values <- function(value, raster_index = NULL) {
    if (inherits(value, "SpatRaster")) {
      values <- as.numeric(terra::values(value, mat = FALSE))
    } else if (is.matrix(value) || is.data.frame(value)) {
      values <- as.numeric(as.matrix(value))
    } else if (is.list(value) && length(value) > 0L) {
      return(extract_raster_values(value[[1L]], raster_index = raster_index))
    } else {
      values <- as.numeric(value)
    }
    if (!is.null(raster_index) && length(values) != n_cells) {
      full_n <- terra::ncell(scenario_rasters[[raster_index]])
      if (length(values) == full_n) {
        values <- values[valid_idx]
      }
    }
    values
  }

  extract_prediction_matrix <- function(values_list, scale = 1) {
    matrix_values <- lapply(seq_along(values_list), function(index) {
      values <- extract_raster_values(values_list[[index]], raster_index = index)
      if (length(values) != n_cells) {
        stop(sprintf("Peer prediction returned %d cells; expected %d.",
                     length(values), n_cells), call. = FALSE)
      }
      as.numeric(values) / scale
    })
    do.call(cbind, matrix_values)
  }

  ##============================================================================##
  ## Fit the fastesm RF-ESM once (shared by RF task-output peers) ----
  ##============================================================================##

  fit_fastesm_rf <- tryCatch(
    quiet_call(function() {
      esm_fit(
        dataset_sp2,
        vars = pred_names,
        folds = folds_sp2,
        algorithm = "rf",
        backend = "ranger",
        class_balance = "equal_weight",
        weighting = "equal",
        num_trees = 250L,
        cv_num_trees = 100L,
        mtry = 2L,
        min_node_size = 10L,
        n_threads = 1L,
        keep_raw_models = TRUE,
        seed = seed
      )
    }, source = "fastesm RF fit"),
    error = function(error) error
  )
  if (inherits(fit_fastesm_rf, "error")) {
    stop(sanitise_text(conditionMessage(fit_fastesm_rf)), call. = FALSE)
  }

  fast_rf_current <- fast_prediction(fit_fastesm_rf, 1L)

  ##============================================================================##
  ## 1. ecospat RF ESM: exact same-fit parity and public projection ----
  ##============================================================================##

  ecospat_modeling <- NULL
  ecospat_ensemble <- NULL
  ecospat_raw_models <- NULL
  ecospat_root <- NULL
  if (requireNamespace("ecospat", quietly = TRUE) &&
      requireNamespace("biomod2", quietly = TRUE)) {
    suppressPackageStartupMessages(suppressWarnings(
      library("biomod2", character.only = TRUE)
    ))
    ecospat_model_fn <- get_peer_export("ecospat", "ecospat.ESM.Modeling")
    ecospat_ensemble_fn <- get_peer_export("ecospat", "ecospat.ESM.EnsembleModeling")
    ecospat_projection_fn <- get_peer_export("ecospat", "ecospat.ESM.Projection")
    biomod_format_fn <- get_peer_export("biomod2", "BIOMOD_FormatingData")
    if (all(vapply(list(ecospat_model_fn, ecospat_ensemble_fn,
                        ecospat_projection_fn, biomod_format_fn),
                   is.function, logical(1)))) {
      ecospat_root <- new_temporary_root("ecospat_esm_")
      ecospat_modeling <- tryCatch(
        quiet_call(function() {
          formatted <- biomod_format_fn(
            resp.name = "sp2",
            resp.var = sp2_df$pr_ab,
            resp.xy = cbind(seq_len(nrow(sp2_df)), seq_len(nrow(sp2_df))),
            expl.var = sp2_df[, pred_names, drop = FALSE],
            dir.name = ecospat_root,
            na.rm = TRUE,
            seed.val = seed
          )
          ecospat_model_fn(
            data = formatted,
            NbRunEval = 1L,
            DataSplit = 80,
            Prevalence = 0.5,
            weighting.score = "SomersD",
            models = "RF",
            tune = FALSE,
            parallel = FALSE,
            cleanup = FALSE,
            modeling.id = "wave4_ecospat_rf",
            outdir = ecospat_root
          )
        }, source = "ecospat ESM.Modeling"),
        error = function(error) error
      )
      if (inherits(ecospat_modeling, "error")) {
        add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
                 "ecospat::ecospat.ESM.Modeling (RF)", conditionMessage(ecospat_modeling))
        add_skip("rf_ecospat_projection", "RF ESM public 4-scenario projection",
                 "ecospat::ecospat.ESM.Projection (RF)", conditionMessage(ecospat_modeling))
        ecospat_modeling <- NULL
      } else {
        ecospat_ensemble <- tryCatch(
          quiet_call(function() {
            ecospat_ensemble_fn(
              ESM.modeling.output = ecospat_modeling,
              weighting.score = "SomersD",
              threshold = NULL,
              models = "RF"
            )
          }, source = "ecospat ESM.EnsembleModeling"),
          error = function(error) error
        )
        if (inherits(ecospat_ensemble, "error")) {
          add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
                   "ecospat::ecospat.ESM.EnsembleModeling", conditionMessage(ecospat_ensemble))
          add_skip("rf_ecospat_projection", "RF ESM public 4-scenario projection",
                   "ecospat::ecospat.ESM.Projection (RF)", conditionMessage(ecospat_ensemble))
          ecospat_modeling <- NULL
        }
      }
    } else {
      add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
               "ecospat + biomod2", "Required ecospat/biomod2 exports were unavailable.")
      add_skip("rf_ecospat_projection", "RF ESM public 4-scenario projection",
               "ecospat + biomod2", "Required ecospat/biomod2 exports were unavailable.")
    }
  } else {
    add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
             "ecospat::ecospat.ESM.Modeling (RF)", "ecospat or biomod2 is not installed.")
    add_skip("rf_ecospat_projection", "RF ESM public 4-scenario projection",
             "ecospat::ecospat.ESM.Projection (RF)", "ecospat or biomod2 is not installed.")
  }

  if (!is.null(ecospat_modeling) && !inherits(ecospat_modeling, "error")) {
    ecospat_raw_models <- tryCatch({
      if (is.null(ecospat_modeling$mymodels) || is.null(ecospat_ensemble$weights)) {
        stop("ecospat output lacks `$mymodels` or ensemble `$weights`.", call. = FALSE)
      }
      weights <- as.numeric(ecospat_ensemble$weights)
      names(weights) <- names(ecospat_ensemble$weights)
      model_list <- list()
      model_weights <- numeric(0)
      model_vars <- list()
      model_ids <- character()
      for (model_object in ecospat_modeling$mymodels) {
        if ((is.character(model_object) && length(model_object) == 1L) ||
            !isS4(model_object)) {
          # ecospat records a failed bivariate calibration as the literal
          # string "failed"; retain the successful positively weighted fits.
          next
        }
        species_id <- methods::slot(model_object, "sp.name")
        weight_name <- paste0("RF.", species_id)
        if (!weight_name %in% names(weights) || !is.finite(weights[[weight_name]]) ||
            weights[[weight_name]] <= 0) {
          next
        }
        model_dir <- file.path(ecospat_modeling$wd, species_id, "models",
                               methods::slot(model_object, "modeling.id"))
        if (!dir.exists(model_dir)) {
          candidate_dirs <- sort(list.dirs(
            file.path(ecospat_modeling$wd, species_id, "models"),
            full.names = TRUE,
            recursive = FALSE
          ), decreasing = TRUE)
          if (length(candidate_dirs) > 0L) {
            model_dir <- candidate_dirs[[1L]]
          }
        }
        model_file <- file.path(model_dir, paste0(species_id, "_allData_allRun_RF"))
        if (!file.exists(model_file)) {
          candidates <- list.files(model_dir, pattern = "_RF$", full.names = TRUE)
          model_file <- if (length(candidates) > 0L) candidates[[1L]] else ""
        }
        if (!nzchar(model_file) || !file.exists(model_file)) {
          next
        }
        model_environment <- new.env(parent = emptyenv())
        loaded_name <- load(model_file, envir = model_environment)
        biomod_model <- model_environment[[loaded_name[[1L]]]]
        raw_model <- methods::slot(biomod_model, "model")
        model_list[[length(model_list) + 1L]] <- raw_model
        model_weights <- c(model_weights, unname(weights[[weight_name]]))
        model_ids <- c(model_ids, species_id)
        model_vars[[length(model_vars) + 1L]] <- all.vars(stats::formula(raw_model))[-1L]
      }
      if (length(model_list) == 0L) {
        stop("No positively weighted ecospat RF model files were recoverable.", call. = FALSE)
      }
      list(
        models = model_list,
        weights = model_weights / sum(model_weights),
        vars = model_vars,
        model_ids = model_ids,
        successful_modeling = {
          successful <- ecospat_modeling$mymodels[
            vapply(ecospat_modeling$mymodels, isS4, logical(1))
          ]
          filtered <- ecospat_modeling
          filtered$mymodels <- successful
          filtered
        }
      )
    }, error = function(error) error)

    if (inherits(ecospat_raw_models, "error")) {
      add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
               "ecospat::ecospat.ESM.Modeling (RF)", conditionMessage(ecospat_raw_models))
      add_skip("rf_ecospat_projection", "RF ESM public 4-scenario projection",
               "ecospat::ecospat.ESM.Projection (RF)", conditionMessage(ecospat_raw_models))
    } else {
      ecospat_native_predict <- function() {
        output <- matrix(0, nrow = n_cells, ncol = length(scenario_data))
        for (scenario in seq_along(scenario_data)) {
          scenario_values <- scenario_data[[scenario]]
          for (model_index in seq_along(ecospat_raw_models$models)) {
            raw_model <- ecospat_raw_models$models[[model_index]]
            probability <- as.matrix(stats::predict(
              raw_model,
              newdata = scenario_values[, ecospat_raw_models$vars[[model_index]], drop = FALSE],
              type = "prob"
            ))
            positive_name <- if ("1" %in% colnames(probability)) "1" else colnames(probability)[ncol(probability)]
            output[, scenario] <- output[, scenario] +
              ecospat_raw_models$weights[[model_index]] * probability[, positive_name]
          }
        }
        output
      }
      ecospat_bundle <- tryCatch(
        quiet_call(function() bivrfexact::as_biv_esm_bundle_biomod(
          models_obj = ecospat_raw_models$successful_modeling,
          eval_obj = ecospat_ensemble,
          biomod_root = ecospat_modeling$wd,
          positive_class = "1"
        ), source = "bivrfexact ecospat adapter"),
        error = function(error) error
      )
      if (inherits(ecospat_bundle, "error")) {
        add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
                 "ecospat::ecospat.ESM.Modeling (RF)", conditionMessage(ecospat_bundle))
      } else {
        native_probe <- tryCatch(quiet_call(ecospat_native_predict, "ecospat native RF probe"),
                                 error = function(error) error)
        compiled_probe <- tryCatch(quiet_call(function() fast_predict(
          ecospat_bundle, scenario_matrices, n_threads = 1L
        ), "compiled ecospat RF probe"), error = function(error) error)
        if (inherits(native_probe, "error") || inherits(compiled_probe, "error")) {
          reason <- if (inherits(native_probe, "error")) conditionMessage(native_probe) else conditionMessage(compiled_probe)
          add_skip("rf_ecospat_equal", "RF ESM native prediction (same fitted models)",
                   "ecospat::ecospat.ESM.Modeling (RF)", reason)
        } else {
          stopifnot(all(is.finite(native_probe)), all(is.finite(compiled_probe)),
                    identical(dim(native_probe), dim(compiled_probe)),
                    length(ecospat_raw_models$models) == 6L)
          ecospat_diff <- max(abs(as.numeric(native_probe) - as.numeric(compiled_probe)))
          stopifnot(ecospat_diff <= 1e-12)
          run_peer_task(
            task_id = "rf_ecospat_equal",
            task = "RF ESM 4-scenario prediction (same fitted RF models)",
            peer = "ecospat::ecospat.ESM.Modeling (RF)",
            peer_version = utils::packageVersion("ecospat"),
            peer_fn = ecospat_native_predict,
            our_fn = function(threads) function() fast_predict(
              ecospat_bundle, scenario_matrices, n_threads = threads
            ),
            work_scope = "equal_work",
            parity_label = "max|diff| same fitted models",
            parity_val = sprintf("%.17g", ecospat_diff),
            max_abs_diff = ecospat_diff,
            note = "Exact native randomForest predictions and compiled bivrfexact predictions use the same ecospat RF models and weights; fitting excluded."
          )
        }
      }

      public_projection <- function(read_values = FALSE) {
        with_temporary_workdir("ecospat_projection_", function() {
          results <- vector("list", length(scenario_rasters))
          for (scenario_index in seq_along(scenario_rasters)) {
            projection <- quiet_call(function() ecospat_projection_fn(
              ESM.modeling.output = ecospat_modeling,
              new.env = scenario_rasters[[scenario_index]],
              name.env = names(scenario_rasters)[[scenario_index]],
              models = "RF", parallel = FALSE, cleanup = FALSE
            ), source = "ecospat ESM.Projection")
            if (read_values) {
              files <- projection$pred.biva[grepl("[.]tif$", projection$pred.biva)]
              combined <- numeric(n_cells)
              for (model_index in seq_along(ecospat_raw_models$model_ids)) {
                model_id <- ecospat_raw_models$model_ids[model_index]
                selected <- files[startsWith(normalizePath(files, winslash = "/"),
                  paste0(normalizePath(file.path(ecospat_modeling$wd, model_id), winslash = "/"), "/"))]
                stopifnot(length(selected) == 1L)
                values <- extract_raster_values(terra::rast(selected), scenario_index) / 1000
                stopifnot(length(values) == n_cells, all(is.finite(values)))
                combined <- combined + ecospat_raw_models$weights[model_index] * values
              }
              results[[scenario_index]] <- combined
            }
          }
          if (read_values) do.call(cbind, results) else invisible(NULL)
        })
      }
      projection_probe <- tryCatch(quiet_call(function() public_projection(read_values = TRUE), "ecospat public projection probe"),
                                    error = function(error) error)
      if (inherits(projection_probe, "error")) {
        add_skip("rf_ecospat_projection", "RF ESM public 4-scenario projection",
                 "ecospat::ecospat.ESM.Projection (RF)", conditionMessage(projection_probe))
      } else {
        public_difference <- max(abs(projection_probe - native_probe))
        stopifnot(is.finite(public_difference), public_difference <= 0.001 + 1e-12)
        run_peer_task(
          task_id = "rf_ecospat_projection",
          task = "RF ESM public 4-scenario projection (workflow and disk output)",
          peer = "ecospat::ecospat.ESM.Projection (RF)",
          peer_version = utils::packageVersion("ecospat"),
          peer_fn = public_projection,
          our_fn = function(threads) function() fast_predict(
            ecospat_bundle, scenario_matrices, n_threads = threads
          ),
          work_scope = "task_output",
          parity_label = "max|quantised diff|",
          parity_val = sprintf("%.3g", public_difference),
          max_abs_diff = public_difference,
          note = "Public ecospat.ESM.Projection is timed end-to-end over four scenarios and its temporary RData/TIF workflow; fastesm timing is compiled in-memory prediction. Raster parity is checked after the peer's 0-1000 integer quantisation; the same-fit native row checks unquantised predictions."
        )
      }
    }
  }

  ##============================================================================##
  ## 2. biomod2 RF and RFd task-output projections ----
  ##============================================================================##

  biomod_format_fn <- get_peer_export("biomod2", "BIOMOD_FormatingData")
  biomod_model_fn <- get_peer_export("biomod2", "BIOMOD_Modeling")
  biomod_projection_fn <- get_peer_export("biomod2", "BIOMOD_Projection")
  biomod_built_fn <- get_peer_export("biomod2", "get_built_models")
  biomod_predictions_fn <- get_peer_export("biomod2", "get_predictions")

  biomod_fits <- list()
  if (requireNamespace("biomod2", quietly = TRUE) &&
      all(vapply(list(biomod_format_fn, biomod_model_fn, biomod_projection_fn,
                      biomod_built_fn, biomod_predictions_fn),
                 is.function, logical(1)))) {
    suppressPackageStartupMessages(suppressWarnings(
      library("biomod2", character.only = TRUE)
    ))
    biomod_root <- new_temporary_root("biomod2_fits_")
    formatted_biomod <- tryCatch(
      quiet_call(function() biomod_format_fn(
        resp.name = "sp2",
        resp.var = sp2_df$pr_ab,
        resp.xy = cbind(seq_len(nrow(sp2_df)), seq_len(nrow(sp2_df))),
        expl.var = sp2_df[, pred_names, drop = FALSE],
        dir.name = biomod_root,
        na.rm = TRUE,
        seed.val = seed
      ), source = "biomod2 BIOMOD_FormatingData"),
      error = function(error) error
    )
    if (inherits(formatted_biomod, "error")) {
      for (algorithm in c("RF", "RFd")) {
        add_skip(paste0("rf_biomod2_", tolower(algorithm)),
                 paste0(algorithm, " 4-scenario projection (fit once; disk output)"),
                 paste0("biomod2 (", algorithm, ")"), conditionMessage(formatted_biomod))
      }
    } else {
      fit_biomod_algorithm <- function(algorithm) {
        arguments <- list(
          bm.format = formatted_biomod,
          modeling.id = paste0("wave4_", tolower(algorithm)),
          models = algorithm,
          CV.strategy = "kfold",
          CV.k = 4L,
          CV.nb.rep = 1L,
          CV.do.full.models = TRUE,
          metric.eval = "AUCroc",
          var.import = 0L,
          nb.cpu = 1L,
          seed.val = seed,
          do.progress = FALSE
        )
        if (identical(algorithm, "RF")) {
          arguments$OPT.strategy <- "user.defined"
          arguments$OPT.user.base <- "default"
          arguments$OPT.user.val <- list(
            RF.binary.randomForest.randomForest = list(
              for_all_datasets = list(ntree = 250L, mtry = 2L, nodesize = 10L)
            )
          )
        }
        quiet_call(function() do.call(biomod_model_fn, arguments),
                   source = paste0("biomod2 ", algorithm, " fit"))
      }
      for (algorithm in c("RF", "RFd")) {
        biomod_fits[[algorithm]] <- tryCatch(
          fit_biomod_algorithm(algorithm),
          error = function(error) error
        )
      }
    }
  } else {
    for (algorithm in c("RF", "RFd")) {
      add_skip(paste0("rf_biomod2_", tolower(algorithm)),
               paste0(algorithm, " 4-scenario projection (fit once; disk output)"),
               paste0("biomod2 (", algorithm, ")"), "biomod2 is not installed or required exports were unavailable.")
    }
  }

  choose_biomod_models <- function(model_object, algorithm) {
    built <- biomod_built_fn(model_object)
    full <- built[grepl(paste0("allData_allRun_", algorithm, "$"), built)]
    if (length(full) == 0L) {
      full <- built[grepl(paste0("allRun_", algorithm, "$"), built)]
    }
    if (length(full) == 0L) {
      full <- built[grepl(algorithm, built, fixed = TRUE)]
    }
    if (length(full) == 0L) {
      stop(sprintf("No full biomod2 %s model was found.", algorithm), call. = FALSE)
    }
    full
  }

  project_biomod <- function(model_object, algorithm, return_values = TRUE) {
    chosen <- choose_biomod_models(model_object, algorithm)
    with_temporary_workdir(paste0("biomod2_projection_", tolower(algorithm), "_"), function() {
      projected <- lapply(seq_along(scenario_rasters), function(index) {
        # biomod2 can create only a relative projection directory in its
        # argument checker; ensure its recorded absolute destination exists.
        dir.create(file.path(model_object@dir.name, model_object@sp.name,
          paste0("proj_scenario_", index)), recursive = TRUE, showWarnings = FALSE)
        projection <- quiet_call(function() biomod_projection_fn(
          bm.mod = model_object,
          new.env = scenario_rasters[[index]],
          proj.name = paste0("scenario_", index),
          models.chosen = chosen,
          nb.cpu = 1L,
          build.clamping.mask = FALSE,
          do.stack = TRUE
        ), source = paste0("biomod2 ", algorithm, " projection"))
        if (!isTRUE(return_values)) {
          return(NULL)
        }
        prediction <- quiet_call(function() biomod_predictions_fn(projection),
                                  source = paste0("biomod2 ", algorithm, " get_predictions"))
        extract_raster_values(prediction, raster_index = index) / 1000
      })
      if (isTRUE(return_values)) {
        extract_prediction_matrix(projected)
      } else {
        invisible(NULL)
      }
    })
  }

  for (algorithm in c("RF", "RFd")) {
    task_id <- paste0("rf_biomod2_", tolower(algorithm))
    task <- paste0(algorithm, " 4-scenario projection (fit once; disk output)")
    fit_object <- biomod_fits[[algorithm]]
    if (is.null(fit_object) || inherits(fit_object, "error")) {
      if (!is.null(fit_object) && inherits(fit_object, "error")) {
        add_skip(task_id, task, paste0("biomod2 (", algorithm, ")"), conditionMessage(fit_object))
      }
      next
    }
    peer_values <- tryCatch(
      quiet_call(function() project_biomod(fit_object, algorithm, return_values = TRUE),
                 source = paste0("biomod2 ", algorithm, " parity probe")),
      error = function(error) error
    )
    if (inherits(peer_values, "error")) {
      add_skip(task_id, task, paste0("biomod2 (", algorithm, ")"), conditionMessage(peer_values))
      next
    }
    spatial_r <- stats::cor(as.numeric(peer_values), as.numeric(fast_rf_current),
                            use = "complete.obs")
    run_peer_task(
      task_id = task_id,
      task = task,
      peer = paste0("biomod2 (", algorithm, ")"),
      peer_version = utils::packageVersion("biomod2"),
      peer_fn = function() project_biomod(fit_object, algorithm, return_values = FALSE),
      our_fn = function(threads) function() fast_prediction(fit_fastesm_rf, threads),
      work_scope = "task_output",
      parity_label = "spatial r",
      parity_val = sprintf("r = %.6f across 72,801 x 4 predictions", spatial_r),
      note = paste0("Task output: biomod2 ", algorithm,
                    " writes a raster projection and uses one multivariate model; fastesm uses six in-memory bivariate RF-ESM pairs. Fitting is excluded from timed predictions.")
    )
  }

  ##============================================================================##
  ## 3. flexsdm, sdm, and tidysdm RF task-output projections ----
  ##============================================================================##

  fit_raf_fn <- get_peer_export("flexsdm", "fit_raf")
  sdm_predict_fn <- get_peer_export("flexsdm", "sdm_predict")
  if (is.function(fit_raf_fn) && is.function(sdm_predict_fn)) {
    fit_flex_rf <- tryCatch(
      quiet_call(function() fit_raf_fn(
        data = sp2_df,
        response = "pr_ab",
        predictors = pred_names,
        partition = "part",
        ntree = 250L
      ), source = "flexsdm fit_raf"),
      error = function(error) error
    )
    if (inherits(fit_flex_rf, "error")) {
      add_skip("rf_flexsdm", "RF 4-scenario projection (fit_raf; task output)",
               "flexsdm::fit_raf", conditionMessage(fit_flex_rf))
    } else {
      flex_prediction <- function() {
        lapply(scenario_rasters, function(raster) quiet_call(function() sdm_predict_fn(
          models = fit_flex_rf,
          pred = raster,
          thr = NULL
        ), source = "flexsdm sdm_predict"))
      }
      flex_probe <- tryCatch(
        quiet_call(function() extract_prediction_matrix(flex_prediction()),
                   source = "flexsdm parity probe"),
        error = function(error) error
      )
      if (inherits(flex_probe, "error")) {
        add_skip("rf_flexsdm", "RF 4-scenario projection (fit_raf; task output)",
                 "flexsdm::fit_raf", conditionMessage(flex_probe))
      } else {
        spatial_r <- stats::cor(as.numeric(flex_probe), as.numeric(fast_rf_current),
                                use = "complete.obs")
        run_peer_task(
          task_id = "rf_flexsdm",
          task = "RF 4-scenario projection (fit_raf; task output)",
          peer = "flexsdm::fit_raf + sdm_predict",
          peer_version = utils::packageVersion("flexsdm"),
          peer_fn = function() extract_prediction_matrix(flex_prediction()),
          our_fn = function(threads) function() fast_prediction(fit_fastesm_rf, threads),
          work_scope = "task_output",
          parity_label = "spatial r",
          parity_val = sprintf("r = %.6f across 72,801 x 4 predictions", spatial_r),
          note = "Task output: flexsdm fits one multivariate RF and predicts four SpatRaster scenarios; fastesm uses six bivariate RF-ESM pairs. Fitting is excluded from timed predictions."
        )
      }
    }
  } else {
    add_skip("rf_flexsdm", "RF 4-scenario projection (fit_raf; task output)",
             "flexsdm::fit_raf", "Required flexsdm exports were unavailable.")
  }

  sdm_data_fn <- get_peer_export("sdm", "sdmData")
  sdm_fit_fn <- get_peer_export("sdm", "sdm")
  if (requireNamespace("sdm", quietly = TRUE) &&
      is.function(sdm_data_fn) && is.function(sdm_fit_fn)) {
    suppressPackageStartupMessages(library("sdm", character.only = TRUE))
    formula_sdm <- stats::as.formula(paste("pr_ab ~", paste(pred_names, collapse = " + ")))
    fit_sdm <- tryCatch(
      quiet_call(function() sdm_fit_fn(
        formula_sdm,
        data = sp2_df,
        methods = "rf"
      ), source = "sdm rf fit"),
      error = function(error) error
    )
    if (inherits(fit_sdm, "error")) {
      # Some sdm builds require the sdmData S4 constructor; retry only that
      # package-specific route, without changing the RF method or data.
      fit_sdm <- tryCatch(
        quiet_call(function() {
          data_sdm <- sdm_data_fn(formula_sdm, train = sp2_df)
          sdm_fit_fn(formula_sdm, data = data_sdm, methods = "rf")
        }, source = "sdmData rf fit"),
        error = function(error) error
      )
    }
    if (inherits(fit_sdm, "error")) {
      add_skip("rf_sdm", "RF 4-scenario prediction (sdm; task output)",
               "sdm (rf)", conditionMessage(fit_sdm))
    } else {
      sdm_prediction <- function() {
        lapply(scenario_rasters, function(raster) quiet_call(function() {
          predict(fit_sdm, newdata = raster, method = "rf", mean = TRUE)
        }, source = "sdm rf predict"))
      }
      sdm_probe <- tryCatch(
        quiet_call(function() extract_prediction_matrix(sdm_prediction()),
                   source = "sdm parity probe"),
        error = function(error) error
      )
      if (inherits(sdm_probe, "error")) {
        add_skip("rf_sdm", "RF 4-scenario prediction (sdm; task output)",
                 "sdm (rf)", conditionMessage(sdm_probe))
      } else {
        spatial_r <- stats::cor(as.numeric(sdm_probe), as.numeric(fast_rf_current),
                                use = "complete.obs")
        run_peer_task(
          task_id = "rf_sdm",
          task = "RF 4-scenario prediction (sdm; task output)",
          peer = "sdm (rf)",
          peer_version = utils::packageVersion("sdm"),
          peer_fn = function() extract_prediction_matrix(sdm_prediction()),
          our_fn = function(threads) function() fast_prediction(fit_fastesm_rf, threads),
          work_scope = "task_output",
          parity_label = "spatial r",
          parity_val = sprintf("r = %.6f across 72,801 x 4 predictions", spatial_r),
          note = "Task output: sdm uses its default 1000-tree RF regression fit to numeric 0/1 responses and predicts four SpatRaster scenarios; fastesm uses six bivariate classification RF-ESM pairs. Fitting is excluded from timed predictions."
        )
      }
    }
  } else {
    add_skip("rf_sdm", "RF 4-scenario prediction (sdm; task output)",
             "sdm (rf)", "sdm or its sdmData/sdm exports were unavailable.")
  }

  tidysdm_spec_fn <- get_peer_export("tidysdm", "sdm_spec_rf")
  tidysdm_predict_fn <- get_peer_export("tidysdm", "predict_raster")
  parsnip_set_args_fn <- get_peer_export("parsnip", "set_args")
  workflow_fn <- get_peer_export("workflows", "workflow")
  add_model_fn <- get_peer_export("workflows", "add_model")
  add_formula_fn <- get_peer_export("workflows", "add_formula")
  workflow_fit_fn <- get_peer_export("workflows", "fit")
  if (requireNamespace("tidysdm", quietly = TRUE) &&
      requireNamespace("parsnip", quietly = TRUE) &&
      requireNamespace("workflows", quietly = TRUE) &&
      all(vapply(list(tidysdm_spec_fn, tidysdm_predict_fn, parsnip_set_args_fn, workflow_fn,
                      add_model_fn, add_formula_fn, workflow_fit_fn),
                 is.function, logical(1)))) {
    tidysdm_fit <- tryCatch(
      quiet_call(function() {
        response_data <- sp2_df
        response_data$pr_ab <- factor(response_data$pr_ab, levels = c(0, 1))
        specification <- tidysdm_spec_fn(tune = "none")
        specification <- parsnip_set_args_fn(
          specification,
          mtry = 2L,
          trees = 250L,
          min_n = 10L
        )
        workflow <- workflow_fn() |>
          add_model_fn(specification) |>
          add_formula_fn(stats::as.formula(paste("pr_ab ~", paste(pred_names, collapse = " + "))))
        workflow_fit_fn(workflow, data = response_data)
      }, source = "tidysdm RF fit"),
      error = function(error) error
    )
    if (inherits(tidysdm_fit, "error")) {
      add_skip("rf_tidysdm", "RF 4-scenario prediction (tidysdm; task output)",
               "tidysdm (rand_forest + predict_raster)", conditionMessage(tidysdm_fit))
    } else {
      tidysdm_prediction <- function() {
        lapply(scenario_rasters, function(raster) quiet_call(function() {
          tidysdm_predict_fn(tidysdm_fit, raster = raster)
        }, source = "tidysdm predict_raster"))
      }
      tidysdm_probe <- tryCatch(
        quiet_call(function() extract_prediction_matrix(tidysdm_prediction()),
                   source = "tidysdm parity probe"),
        error = function(error) error
      )
      if (inherits(tidysdm_probe, "error")) {
        add_skip("rf_tidysdm", "RF 4-scenario prediction (tidysdm; task output)",
                 "tidysdm (rand_forest + predict_raster)", conditionMessage(tidysdm_probe))
      } else {
        spatial_r <- stats::cor(as.numeric(tidysdm_probe), as.numeric(fast_rf_current),
                                use = "complete.obs")
        run_peer_task(
          task_id = "rf_tidysdm",
          task = "RF 4-scenario prediction (tidysdm; task output)",
          peer = "tidysdm (rand_forest + predict_raster)",
          peer_version = utils::packageVersion("tidysdm"),
          peer_fn = function() extract_prediction_matrix(tidysdm_prediction()),
          our_fn = function(threads) function() fast_prediction(fit_fastesm_rf, threads),
          work_scope = "task_output",
          parity_label = "spatial r",
          parity_val = sprintf("r = %.6f across 72,801 x 4 predictions", spatial_r),
          note = "Task output: tidysdm fits a ranger random-forest workflow and writes/returns four raster predictions; fastesm uses six bivariate RF-ESM pairs. Fitting is excluded from timed predictions."
        )
      }
    }
  } else {
    add_skip("rf_tidysdm", "RF 4-scenario prediction (tidysdm; task output)",
             "tidysdm (rand_forest + predict_raster)", "tidysdm/workflows exports were unavailable.")
  }

  ##============================================================================##
  ## 4. biomod2 non-RF multi-algorithm suite ----
  ##============================================================================##

  multialgo_names <- c(
    glm = "GLM",
    gam = "GAM",
    gbm = "GBM",
    ann = "ANN",
    maxnet = "MAXNET",
    mars = "MARS"
  )
  fastesm_algorithm_available <- c(
    glm = TRUE,
    gam = TRUE,
    gbm = requireNamespace("gbm", quietly = TRUE),
    ann = requireNamespace("nnet", quietly = TRUE),
    maxnet = requireNamespace("maxnet", quietly = TRUE),
    mars = requireNamespace("earth", quietly = TRUE)
  )
  fastesm_multialgo_fits <- list()
  biomod_multialgo_fits <- list()

  for (algorithm in names(multialgo_names)) {
    task_id <- paste0("ma_biomod2_", algorithm)
    task <- paste0(multialgo_names[[algorithm]], " 4-scenario projection (biomod2)")
    if (!isTRUE(fastesm_algorithm_available[[algorithm]])) {
      add_skip(task_id, task, paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
               paste0("The fastesm ", algorithm, " backend dependency is not installed."))
      next
    }
    fastesm_multialgo_fits[[algorithm]] <- tryCatch(
      quiet_call(function() esm_fit(
        dataset_sp2,
        vars = pred_names,
        folds = folds_sp2,
        algorithm = algorithm,
        class_balance = "equal_weight",
        weighting = "equal",
        keep_raw_models = TRUE,
        seed = seed,
        n_threads = 1L
      ), source = paste0("fastesm ", algorithm, " fit")),
      error = function(error) error
    )
    if (inherits(fastesm_multialgo_fits[[algorithm]], "error")) {
      add_skip(task_id, task, paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
               conditionMessage(fastesm_multialgo_fits[[algorithm]]))
    }
  }

  if (requireNamespace("biomod2", quietly = TRUE) &&
      is.function(biomod_format_fn) && is.function(biomod_model_fn) &&
      is.function(biomod_projection_fn) && is.function(biomod_built_fn) &&
      is.function(biomod_predictions_fn)) {
    if (!exists("formatted_biomod", inherits = FALSE)) {
      biomod_root_multialgo <- new_temporary_root("biomod2_multialgo_fits_")
      formatted_biomod <- tryCatch(
        quiet_call(function() biomod_format_fn(
          resp.name = "sp2",
          resp.var = sp2_df$pr_ab,
          resp.xy = cbind(seq_len(nrow(sp2_df)), seq_len(nrow(sp2_df))),
          expl.var = sp2_df[, pred_names, drop = FALSE],
          dir.name = biomod_root_multialgo,
          na.rm = TRUE,
          seed.val = seed
        ), source = "biomod2 multi-algorithm BIOMOD_FormatingData"),
        error = function(error) error
      )
    }
    if (inherits(formatted_biomod, "error")) {
      for (algorithm in names(multialgo_names)) {
        if (!inherits(fastesm_multialgo_fits[[algorithm]], "error") &&
            !is.null(fastesm_multialgo_fits[[algorithm]])) {
          add_skip(paste0("ma_biomod2_", algorithm),
                   paste0(multialgo_names[[algorithm]], " 4-scenario projection (biomod2)"),
                   paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
                   conditionMessage(formatted_biomod))
        }
      }
    } else {
      for (algorithm in names(multialgo_names)) {
        if (inherits(fastesm_multialgo_fits[[algorithm]], "error") ||
            is.null(fastesm_multialgo_fits[[algorithm]])) {
          next
        }
        biomod_multialgo_fits[[algorithm]] <- tryCatch(
          quiet_call(function() biomod_model_fn(
            bm.format = formatted_biomod,
            modeling.id = paste0("wave4_", algorithm),
            models = multialgo_names[[algorithm]],
            CV.strategy = "kfold",
            CV.k = 4L,
            CV.nb.rep = 1L,
            CV.do.full.models = TRUE,
            metric.eval = "AUCroc",
            var.import = 0L,
            nb.cpu = 1L,
            seed.val = seed,
            do.progress = FALSE
          ), source = paste0("biomod2 ", multialgo_names[[algorithm]], " fit")),
          error = function(error) error
        )
      }
    }
  }

  for (algorithm in names(multialgo_names)) {
    task_id <- paste0("ma_biomod2_", algorithm)
    task <- paste0(multialgo_names[[algorithm]], " 4-scenario projection (biomod2)")
    fast_fit <- fastesm_multialgo_fits[[algorithm]]
    peer_fit <- biomod_multialgo_fits[[algorithm]]
    if (inherits(fast_fit, "error") || is.null(fast_fit) ||
        inherits(peer_fit, "error") || is.null(peer_fit)) {
      if (inherits(peer_fit, "error")) {
        add_skip(task_id, task, paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
                 conditionMessage(peer_fit))
      }
      next
    }
    peer_values <- tryCatch(
      quiet_call(function() project_biomod(peer_fit, multialgo_names[[algorithm]],
                                          return_values = TRUE),
                 source = paste0("biomod2 ", multialgo_names[[algorithm]], " parity probe")),
      error = function(error) error
    )
    if (inherits(peer_values, "error")) {
      add_skip(task_id, task, paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
               conditionMessage(peer_values))
      next
    }
    fast_values <- tryCatch(
      quiet_call(function() fast_prediction(fast_fit, 1L),
                 source = paste0("fastesm ", algorithm, " parity probe")),
      error = function(error) error
    )
    if (inherits(fast_values, "error")) {
      add_skip(task_id, task, paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
               conditionMessage(fast_values))
      next
    }
    spatial_r <- stats::cor(as.numeric(peer_values), as.numeric(fast_values),
                            use = "complete.obs")
    run_peer_task(
      task_id = task_id,
      task = task,
      peer = paste0("biomod2 (", multialgo_names[[algorithm]], ")"),
      peer_version = utils::packageVersion("biomod2"),
      peer_fn = function() project_biomod(peer_fit, multialgo_names[[algorithm]],
                                          return_values = FALSE),
      our_fn = function(threads) function() fast_prediction(fast_fit, threads),
      work_scope = "task_output",
      parity_label = "spatial r",
      parity_val = sprintf("r = %.6f across 72,801 x 4 predictions", spatial_r),
      note = paste0("Task output: biomod2 ", multialgo_names[[algorithm]],
                    " writes four raster projections from one fitted model; fastesm evaluates six bivariate ",
                    multialgo_names[[algorithm]], " models in memory. Fitting is excluded from timed predictions.")
    )
  }

  ##============================================================================##
  ## Export and reproducibility checks ----
  ##============================================================================##

  summary <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
  replicates <- if (length(replicate_rows) > 0L) {
    do.call(rbind, replicate_rows)
  } else {
    data.frame()
  }
  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(summary, out_csv, row.names = FALSE, na = "NA")
  }
  if (!is.null(reps_csv)) {
    dir.create(dirname(reps_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(replicates, reps_csv, row.names = FALSE, na = "NA")
  }
  if (nrow(summary) > 0L) {
    print(summary[, c("task_id", "peer", "work_scope", "status", "n_reps",
                     "peer_1t_med_s", "our_1t_med_s", "our_8t_med_s",
                     "speedup_1t_med", "speedup_8t_med", "parity_val")])
  }
  if (nrow(summary) != 13L || any(summary$status != "OK")) {
    stop("Cross-package benchmark has missing or failed required rows; inspect saved CSV and diagnostics.", call. = FALSE)
  }
  invisible(list(summary = summary, replicates = replicates))
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  output_csv <- if (length(arguments) >= 1L) arguments[[1L]] else NULL
  replicate_csv <- if (length(arguments) >= 2L) arguments[[2L]] else NULL
  run_fastesm_crosspkg_benchmark(out_csv = output_csv, reps_csv = replicate_csv)
}
