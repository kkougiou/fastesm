# Internal helper: extract all common predictor layers across all scenarios ONCE on master
# over baseline valid_cells (preserving per-scenario NAs per A12) and wrap in SharedMmapMatrix when >= threshold.
.fesm_study_extract_scenarios <- function(scenarios, valid_cells, grid_meta, chunk_cells) {
  scen_names <- names(scenarios)
  n_scen <- length(scen_names)
  common_vars <- Reduce(intersect, lapply(scenarios, names))
  n_valid <- length(valid_cells)
  nr_tot <- as.integer(grid_meta$nrow)
  nc_tot <- as.integer(grid_meta$ncol)
  r_step <- max(1L, as.integer(floor(max(1L, as.integer(chunk_cells)) / nc_tot)))
  vc_sorted <- n_valid > 0L && isFALSE(is.unsorted(valid_cells, strictly = FALSE))

  is_fac_map <- stats::setNames(vapply(common_vars, function(v) {
    isTRUE(terra::is.factor(scenarios[[1L]][[v]]))
  }, logical(1)), common_vars)

  var_mats <- stats::setNames(lapply(common_vars, function(v) {
    if (isTRUE(is_fac_map[[v]])) {
      matrix(NA_character_, nrow = n_valid, ncol = n_scen, dimnames = list(NULL, scen_names))
    } else {
      matrix(NA_real_, nrow = n_valid, ncol = n_scen, dimnames = list(NULL, scen_names))
    }
  }), common_vars)

  if (n_valid > 0L && length(common_vars) > 0L) {
    for (si in seq_len(n_scen)) {
      r_sub <- scenarios[[si]][[common_vars]]
      terra::readStart(r_sub)
      ok_stop <- FALSE
      on.exit(if (!ok_stop) try(terra::readStop(r_sub), silent = TRUE), add = TRUE)
      for (r0 in seq(1L, nr_tot, by = r_step)) {
        nrows_c <- min(r_step, nr_tot - r0 + 1L)
        c_start <- (r0 - 1L) * nc_tot + 1L
        c_end   <- (r0 + nrows_c - 1L) * nc_tot
        if (vc_sorted) {
          lo_i <- findInterval(c_start - 1L, valid_cells) + 1L
          hi_i <- findInterval(c_end, valid_cells)
          pos <- if (lo_i <= hi_i) lo_i:hi_i else integer(0)
        } else {
          pos <- which(valid_cells >= c_start & valid_cells <= c_end)
        }
        if (length(pos) == 0L) next
        rel_idx <- valid_cells[pos] - c_start + 1L
        df_c <- terra::readValues(r_sub, row = r0, nrows = nrows_c, dataframe = TRUE)[rel_idx, common_vars, drop = FALSE]
        for (v in common_vars) {
          col <- df_c[[v]]
          if (isTRUE(is_fac_map[[v]]) || is.factor(col) || is.character(col)) {
            if (!is.character(var_mats[[v]])) {
              var_mats[[v]] <- matrix(as.character(var_mats[[v]]), nrow = n_valid, ncol = n_scen,
                                      dimnames = list(NULL, scen_names))
              is_fac_map[[v]] <- TRUE
            }
            var_mats[[v]][pos, si] <- as.character(col)
          } else {
            var_mats[[v]][pos, si] <- as.numeric(col)
          }
        }
      }
      terra::readStop(r_sub)
      ok_stop <- TRUE
    }
  }

  # SharedMmapMatrix backing files stay inside R's session tempdir().
  bundle <- .fesm_mmap_bundle_create(var_mats, temp_dir = tempdir())
  structure(
    list(
      bundle     = bundle,
      grid_meta  = grid_meta,
      scen_names = scen_names,
      vars       = common_vars
    ),
    class = "fesm_study_scenarios"
  )
}

# Top-level species worker for esm_run_study() — ZERO parent-frame closure capture!
.fesm_study_run_one_species <- function(sp_idx, sp_name, sp_safe_name, occ_sub, r_base_obj, scen_objs,
                                        valid_cells_vec, ckpt_d, shard_d,
                                        base_nm, acc_a, pa_a, vs_a, fld_a, fit_a, ev_a, flt_a, prj_a,
                                        do_resume, base_seed, force_1thread, tmp_d,
                                        shared_fp_hex, req_mask_shards, null_a = NULL) {
  if (!is.null(tmp_d)) {
    # Serial studies share terra's session settings with subsequent raster operations.
    previous_tempdir <- terra::terraOptions(print = FALSE)$tempdir
    on.exit(terra::terraOptions(tempdir = previous_tempdir), add = TRUE)
    dir.create(tmp_d, recursive = TRUE, showWarnings = FALSE)
    terra::terraOptions(tempdir = tmp_d)
  }
  sp_seed <- as.integer(base_seed) + as.integer(sp_idx) * 1000L
  occ_norm <- occ_sub[, sort(names(occ_sub)), drop = FALSE]
  rownames(occ_norm) <- NULL
  versions <- .study_versions(fit_a)
  expected_fp <- .study_hash(list(
    versions = versions,
    checkpoint_schema_version = 1L,
    shared_hex = shared_fp_hex,
    species    = sp_name,
    sp_seed    = sp_seed,
    occ_sub    = occ_norm
  ))

  sp_ckpt <- file.path(ckpt_d, paste0(sp_safe_name, ".rds"))
  taxon_dir <- file.path(shard_d, sp_safe_name)
  scenarios <- if (inherits(scen_objs, "fesm_study_scenarios")) {
    scen_objs$scen_names
  } else names(scen_objs)
  if (isTRUE(do_resume) && (file.exists(sp_ckpt) || dir.exists(taxon_dir))) {
    return(tryCatch({
      if (!file.exists(sp_ckpt)) stop("A missing checkpoint leaves unverified outputs.")
      cached <- .read_checkpoint(sp_ckpt, expected_fp, sp_name, sp_seed, versions,
                                 length(valid_cells_vec), req_mask_shards, scenarios)
      cached$resumed <- TRUE
      cached
    }, error = function(e) {
      list(species = sp_name, status = "checkpoint_mismatch", resumed = FALSE,
           passed = FALSE, error = paste0("Species '", sp_name, "': ", conditionMessage(e),
                                         " Use a fresh out_dir or resume = FALSE."))
    }))
  }

  if (inherits(r_base_obj, "PackedSpatRaster")) {
    rb_cached <- .fesm_worker_cache$study_r_base
    if (is.list(rb_cached) && identical(rb_cached$key, shared_fp_hex) && inherits(rb_cached$rast, "SpatRaster")) {
      r_base_use <- rb_cached$rast
    } else {
      r_base_use <- terra::unwrap(r_base_obj)
      .fesm_worker_cache$study_r_base <- list(key = shared_fp_hex, rast = r_base_use)
    }
  } else {
    r_base_use <- r_base_obj
  }

  scen_use <- if (inherits(scen_objs, "fesm_study_scenarios")) {
    scen_objs
  } else {
    lapply(scen_objs, function(s) if (inherits(s, "PackedSpatRaster")) terra::unwrap(s) else s)
  }

  if (force_1thread) {
    pa_a$n_threads  <- 1L
    vs_a$n_threads  <- 1L
    fld_a$n_threads <- 1L
    fit_a$n_threads <- 1L
    prj_a$n_threads <- 1L
    if (!is.null(null_a)) null_a$n_workers <- 1L
  }

  res <- tryCatch({
    M <- if (!is.null(acc_a)) {
      do.call(fastesm::esm_accessible_area, c(list(coords = occ_sub[, c("x", "y")], env_raster = r_base_use), acc_a))
    } else NULL

    ds <- do.call(fastesm::esm_sample_pseudoabs, c(
      list(coords = occ_sub[, c("x", "y")], env_raster = r_base_use, accessible_area = M, seed = sp_seed),
      pa_a
    ))

    fld <- do.call(fastesm::esm_make_folds, c(list(dataset = ds, seed = sp_seed + 1L), fld_a))

    vs <- do.call(fastesm::esm_select_predictors, c(list(data = ds, folds = fld, seed = sp_seed + 2L), vs_a))

    fit <- do.call(fastesm::esm_fit, c(list(dataset = ds, vars = vs, folds = fld, seed = sp_seed + 3L), fit_a))

    after_fit <- if (isTRUE(fit_a$.batch_fit)) .batch_measure() else NULL
    ev <- do.call(fastesm::esm_evaluate, c(list(fit = fit), ev_a))
    ev <- do.call(esm_filter_models, c(list(eval_obj = ev), flt_a))

    ev_m <- ev$metrics
    ev_m$species <- sp_name
    vc_m <- fit$var_contrib
    vc_m$species <- sp_name

    null_sum_sp <- NULL
    if (!is.null(null_a)) {
      na_call <- utils::modifyList(list(n_rep = 49L, method = "random", n_workers = 1L,
                                        seed = .fesm_tuple_seed(sp_seed, "study_null", sp_name)),
                                   null_a)
      na_call$dataset <- ds
      na_call$obs_fit <- fit
      na_call$folds   <- fld
      na_call$vars    <- vs$selected_vars
      if (is.null(na_call$env_raster) && is.null(na_call$bg_pool)) na_call$env_raster <- r_base_use
      nt_sp <- do.call(fastesm::esm_null_test, na_call)
      null_sum_sp <- nt_sp$summary
      null_sum_sp$species <- sp_name
    }

    proj_src <- NULL
    shard_tab <- NULL
    proj_prov <- NULL

    # Never overwrite the shards referenced by a previous successful checkpoint.
    dir.create(taxon_dir, recursive = TRUE, showWarnings = FALSE)
    if (isTRUE(ev$passed_filter)) {
      prj <- do.call(fastesm::esm_project, c(
        list(
          fit             = fit,
          scenarios       = scen_use,
          eval            = ev,
          baseline        = base_nm,
          valid_cells     = valid_cells_vec,
          shard_dir       = tempfile("run-", tmpdir = taxon_dir),
          species_id      = sp_name,
          return_matrices = FALSE
        ),
        prj_a
      ))
      proj_src  <- prj$src_summary
      shard_tab <- prj$shard_table
      proj_prov <- prj$provenance
    }

    out_sp <- list(
      checkpoint_schema_version = 1L,
      fingerprint = expected_fp,
      sp_seed     = sp_seed,
      versions    = versions,
      species     = sp_name,
      status      = "ok",
      resumed     = FALSE,
      passed      = isTRUE(ev$passed_filter),
      eval        = ev_m,
      var_contrib = vc_m,
      src_summary = proj_src,
      shard_table = shard_tab,
      provenance  = if (!is.null(proj_prov)) proj_prov else ev$provenance
    )
    if (isTRUE(fit_a$.batch_fit)) {
      out_sp$fallback_equal <- isTRUE(fit$provenance$fallback_equal)
      out_sp$zero_weight_policy <- fit_a$zero_weight_policy %||% "equal_fallback"
    }
    if (!is.null(null_sum_sp)) out_sp$null_summary <- null_sum_sp
    .publish_checkpoint(out_sp, sp_ckpt, length(valid_cells_vec), req_mask_shards, scenarios)
  }, error = function(e) {
    list(species = sp_name, sp_seed = sp_seed, status = "error", resumed = FALSE, passed = FALSE,
         error = conditionMessage(e), eval = NULL, var_contrib = NULL,
         src_summary = NULL, shard_table = NULL, provenance = NULL)
  })
  if (isTRUE(fit_a$.batch_fit) && identical(res$status, "ok")) {
    res$sampled_commit_gb <- max(after_fit, .batch_measure())
  }
  res
}

# PSOCK worker entrypoint consuming one-time exported study context from .fesm_worker_cache
.fesm_study_worker_exec <- function(task, ctx = .fesm_worker_cache$study_ctx) {
  .fesm_study_run_one_species(
    sp_idx          = task$sp_idx,
    sp_name         = task$sp_name,
    sp_safe_name    = task$sp_safe_name,
    occ_sub         = task$occ_sub,
    r_base_obj      = ctx$r_base_pack,
    scen_objs       = ctx$study_scenarios,
    valid_cells_vec = ctx$valid_cells,
    ckpt_d          = ctx$ckpt_dir,
    shard_d         = ctx$shard_dir,
    base_nm         = ctx$baseline,
    acc_a           = ctx$accessible_args,
    pa_a            = ctx$pa_args,
    vs_a            = ctx$varselect_args,
    fld_a           = ctx$folds_args,
    fit_a           = ctx$fit_args,
    ev_a            = ctx$eval_args,
    flt_a           = ctx$filter_args,
    prj_a           = ctx$project_args_exec,
    do_resume       = ctx$resume,
    base_seed       = ctx$seed,
    force_1thread   = TRUE,
    tmp_d           = ctx$temp_dir,
    shared_fp_hex   = ctx$shared_fp_hex,
    req_mask_shards = ctx$req_mask_shards,
    null_a          = ctx$null_args
  )
}

#' Checkpointed Parallel Multi-Species RF-ESM Study Orchestrator
#'
#' Runs the end-to-end composable `fastesm` pipeline across any number of species
#' in a region-agnostic, checkpointed, resumable workflow: occurrence cleaning
#' and conditional thinning -> accessible area `M` -> multi-replicate PA
#' sampling -> predictor screening -> adaptive CV -> bivariate RF-ESM fitting
#' -> pooled OOF evaluation & two-stage retention filter -> unified chunked
#' streaming projection + `Shape` novelty -> shared bit-packed `esm_cube` v1
#' assembly + automatic 65-element ODMAP v1.0 protocol export.
#'
#' @param occurrences Occurrence `data.frame` (columns `species`, `x`/`lon`,
#'   `y`/`lat`) or an `"esm_occurrences"` object from [esm_clean_occurrences()].
#' @param env_baseline `terra::SpatRaster` of baseline environmental predictors.
#' @param scenarios Named list of `terra::SpatRaster` stacks for all scenarios
#'   to project (must include `baseline`, or `env_baseline` is automatically
#'   prepended under the name `baseline`).
#' @param out_dir Output directory where checkpoints, bit-packed shards,
#'   merged `esm_cube`, summary CSVs, and ODMAP tables are written.
#' @param baseline Character name of baseline scenario (default `"Current"`).
#' @param clean_args Optional list of arguments forwarded to
#'   [esm_clean_occurrences()] (used if `occurrences` is a raw `data.frame`).
#' @param accessible_args Optional list of arguments forwarded to
#'   [esm_accessible_area()] (set `NULL` to sample across full raster extent).
#' @param pa_args Optional list of arguments forwarded to [esm_sample_pseudoabs()].
#' @param varselect_args Optional list of arguments forwarded to
#'   [esm_select_predictors()].
#' @param folds_args Optional list of arguments forwarded to [esm_make_folds()].
#' @param fit_args Optional list of arguments forwarded to [esm_fit()].
#' @param eval_args Optional list of arguments forwarded to [esm_evaluate()].
#' @param filter_args Optional list of arguments forwarded to
#'   [esm_filter_models()].
#' @param project_args Optional list of arguments forwarded to [esm_project()].
#' @param study_meta Optional named list of narrative metadata overrides for
#'   [esm_extract_odmap()].
#' @param n_workers Integer number of load-balanced parallel species workers
#'   (`parallel::makeCluster`, default `1L`). When `n_workers > 1L`, internal
#'   `n_threads` per worker is automatically pinned to `1L` to prevent nested
#'   thread oversubscription.
#' @param resume Logical; if `TRUE` (default), skips species with valid existing
#'   checkpoints and shards under `out_dir`. The runner hashes the ordered
#'   inputs, all raster cells, settings, seed and software versions. It publishes
#'   each checkpoint after verifying the range and optional mask files.
#'   Stale, incomplete or unverifiable outputs stop a resume without replacing
#'   them. Use a fresh directory to preserve all evidence when refitting.
#'   Check `provenance$complete` and `provenance$failed_species` for worker errors.
#' @param temp_dir Optional scratch directory for `terra::terraOptions(tempdir)`
#'   (recommended on an internal SSD for large rasters).
#' @param seed Deterministic base integer seed (each taxon `i` uses
#'   `seed + i * 1000L`, default `1L`).
#' @param .batch_control Internal admission settings supplied by [esm_batch_run()].
#' @param null_args Optional named list of arguments forwarded to
#'   [esm_null_test()] per species after model fitting (default `NULL`, which
#'   leaves checkpoints, fingerprints, and return slots identical to v1.1.0).
#'
#' @return An object of class `"esm_study"` containing `$species_results`,
#'   `$eval_summary`, `$var_contrib`, `$src_summary`, `$cube` (an `"esm_cube"`
#'   handle if >=1 taxon passed and projected), `$odmap` (65-row ODMAP v1.0
#'   `data.frame`), `$out_dir`, `$provenance`, and optional `$null_summary`
#'   when `null_args` is supplied.
#' @references
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming
#' limitations of modelling rare species by using ensembles of small models.
#' *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#'
#' Zurell, D., Franklin, J., König, C., Bouchet, P. J., Dormann, C. F., Elith,
#' J., Fandos, G., Feng, X., Guillera-Arroita, G., Guisan, A., Lahoz-Monfort,
#' J. J., Leitão, P. J., Park, D. S., Peterson, A. T., Rapacciuolo, G.,
#' Schmatz, D. R., Schröder, B., Serra-Diaz, J. M., Thuiller, W., Yates, K. L.,
#' Zimmermann, N. E. & Merow, C. (2020). A standard protocol for reporting
#' species distribution models. *Ecography*, 43(9), 1261-1277.
#' <https://doi.org/10.1111/ecog.04960>.
#' @export
esm_run_study <- function(occurrences,
                          env_baseline,
                          scenarios,
                          out_dir,
                          baseline = "Current",
                          clean_args = list(),
                          accessible_args = list(method = "convex_hull_buffer", buffer_m = 50000),
                          pa_args = list(method = "random", pa_ratio = 10, n_replicates = 1L),
                          varselect_args = list(method = "vif_only", cor_max = 0.7, vif_max = 10),
                          folds_args = list(method = "spatial_block", k = 5L),
                          fit_args = list(backend = "ranger", class_balance = "downsampled", num_trees = 500L),
                          eval_args = list(threshold_source = "oof", threshold_method = "optimal_composite"),
                          filter_args = list(min_auc = 0.7, min_tss = 0.4, min_cbi = 0.3),
                          project_args = list(scale = 1.0, chunk_cells = 100000L),
                          study_meta = list(),
                          n_workers = 1L,
                          resume = TRUE,
                          temp_dir = NULL,
                          seed = 1L,
                          null_args = NULL,
                          .batch_control = NULL) {
  if (!is.null(.batch_control)) {
    fit_args$.batch_fit <- TRUE
    fit_args$n_workers <- varselect_args$n_workers <- 1L
    project_args$rf_budget_mb <- .batch_control$worker_budget_mb / 2
  }
  if (!inherits(env_baseline, "SpatRaster")) {
    stop("`env_baseline` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  if (!is.list(scenarios) || length(scenarios) == 0L) {
    stop("`scenarios` must be a non-empty named list of `SpatRaster`s.", call. = FALSE)
  }
  if (!(baseline %in% names(scenarios))) {
    scenarios <- c(stats::setNames(list(env_baseline), baseline), scenarios)
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ckpt_dir  <- file.path(out_dir, "checkpoints")
  shard_dir <- file.path(out_dir, "shards")
  cube_dir  <- file.path(out_dir, "cube")
  dir.create(ckpt_dir,  recursive = TRUE, showWarnings = FALSE)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)

  # Stage 1: Clean occurrences once across all species
  occ_clean <- if (inherits(occurrences, "esm_occurrences")) {
    occurrences
  } else {
    do.call(esm_clean_occurrences, c(list(occ = occurrences, env_raster = env_baseline, seed = seed), clean_args))
  }

  sp_list <- sort(unique(as.character(occ_clean$data$species)))
  if (length(sp_list) == 0L) stop("No valid species remain after occurrence cleaning.", call. = FALSE)
  sp_safe_map <- stats::setNames(.fesm_safe_artifact_ids(sp_list, "species"), sp_list)
  if (anyDuplicated(tolower(sp_safe_map))) stop("Case-insensitive checkpoint name collision.")
  if (isTRUE(resume)) {
    legacy <- list.files(shard_dir, pattern = "[.]shard$")
    missing <- sp_safe_map[!file.exists(file.path(ckpt_dir, paste0(sp_safe_map, ".rds")))]
    for (id in missing) {
      if (any(startsWith(legacy, paste0(id, "__")))) {
        stop("Legacy shards with missing checkpoint for ", id, ". Use a fresh out_dir.")
      }
    }
  }
  .fesm_safe_artifact_ids(names(scenarios), "scenario")

  # Compute shared study-wide valid_cells grid_meta ONCE on baseline raster so all shards align!
  r_b <- scenarios[[baseline]]
  nr_tot <- terra::nrow(r_b)
  nc_tot <- terra::ncol(r_b)
  c_cells <- if (!is.null(project_args$chunk_cells)) as.integer(project_args$chunk_cells) else 100000L
  r_step <- max(1L, as.integer(floor(c_cells / nc_tot)))
  vc_chunks <- list()
  terra::readStart(r_b)
  on.exit(try(terra::readStop(r_b), silent = TRUE), add = TRUE)
  for (r0 in seq(1L, nr_tot, by = r_step)) {
    nrows_c <- min(r_step, nr_tot - r0 + 1L)
    vals_df <- terra::readValues(r_b, row = r0, nrows = nrows_c, dataframe = TRUE)
    ok_c <- stats::complete.cases(vals_df)
    if (any(ok_c)) {
      vc_chunks[[length(vc_chunks) + 1L]] <- (r0 - 1L) * nc_tot + which(ok_c)
    }
  }
  terra::readStop(r_b)
  valid_cells <- if (length(vc_chunks) > 0L) unlist(vc_chunks, use.names = FALSE) else integer(0)
  ext_v <- as.vector(terra::ext(r_b))
  ar_info <- .fesm_raster_cell_areas_km2(r_b, valid_cells = valid_cells, context = "Baseline scenario SpatRaster")
  grid_meta <- list(
    nrow               = nr_tot,
    ncol               = nc_tot,
    ext                = ext_v,
    crs                = terra::crs(r_b),
    valid_cells        = valid_cells,
    cell_area_km2      = ar_info$mean_km2,
    cell_area_vec_km2  = ar_info$vec,
    mean_cell_area_km2 = ar_info$mean_km2,
    area_mode          = ar_info$area_mode
  )

  # Build versioned computation fingerprint components (B3)
  base_raster_sig <- .study_raster_hash(env_baseline)
  scen_sigs <- lapply(scenarios, .study_raster_hash)

  # Digest reporting masks explicitly (handles both SpatRaster and logical vector masks)
  # and reuse pre-resolved logical masks across all species so workers never re-extract SpatRasters!
  prj_args_clean <- project_args
  prj_args_exec  <- project_args
  masks_sig <- NULL
  if (!is.null(project_args$reporting_masks)) {
    masks_resolved <- lapply(names(project_args$reporting_masks), function(mn) {
      m <- project_args$reporting_masks[[mn]]
      if (inherits(m, "SpatRaster")) {
        v <- terra::extract(m, valid_cells)[, 1L]
        !is.na(v) & (v != 0)
      } else {
        ml <- as.logical(m); ml[is.na(ml)] <- FALSE; ml
      }
    })
    names(masks_resolved) <- names(project_args$reporting_masks)
    masks_sig <- lapply(masks_resolved, .study_hash)
    prj_args_clean$reporting_masks <- NULL
    prj_args_exec$reporting_masks  <- masks_resolved
  }

  study_shared_fp <- list(
    checkpoint_schema_version = 1L,
    versions                  = .study_versions(fit_args),
    seed                      = seed,
    clean_args                = clean_args,
    species_order             = sp_list,
    occurrence_order          = .study_hash(if (inherits(occurrences, "esm_occurrences")) {
      occurrences$data
    } else occurrences),
    baseline                  = baseline,
    base_raster_sig           = base_raster_sig,
    scenarios_sig             = scen_sigs,
    valid_cells_sig           = .study_hash(list(valid_cells, grid_meta$area_mode)),
    masks_sig                 = masks_sig,
    accessible_args           = accessible_args,
    pa_args                   = pa_args,
    varselect_args            = varselect_args,
    folds_args                = folds_args,
    fit_args                  = fit_args,
    eval_args                 = eval_args,
    filter_args               = filter_args,
    project_args              = prj_args_clean
  )
  if (!is.null(null_args)) {
    if (!is.list(null_args)) stop("`null_args` must be a named list or NULL.", call. = FALSE)
    study_shared_fp$null_args <- null_args
  }
  study_shared_hex <- .study_hash(.study_settings(study_shared_fp))
  save_nov_mask_req <- isTRUE(project_args$save_novelty_mask)

  # Single-pass scenario extraction on master -> read-only SharedMmapMatrix when >= 32 MB
  n_workers <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
  use_parallel <- n_workers > 1L && length(sp_list) > 1L

  sp_indices <- seq_along(sp_list)
  occ_split <- lapply(sp_list, function(sp) occ_clean$data[occ_clean$data$species == sp, , drop = FALSE])
  n_pres_vec <- vapply(occ_split, nrow, integer(1))

  # Freeze original sp_idx / sp_seed / occ_sub BEFORE LPT sorting (A12 / A13)
  sp_tasks <- lapply(sp_indices, function(i) {
    list(
      sp_idx       = as.integer(i),
      sp_name      = sp_list[i],
      sp_safe_name = unname(sp_safe_map[sp_list[i]]),
      occ_sub      = occ_split[[i]],
      n_pres       = n_pres_vec[i]
    )
  })

  # Extract all scenarios ONCE on master (zero redundant per-species raster I/O!)
  # Never forward caller-supplied `temp_dir` (terra scratch) to SharedMmapMatrix (strictly tempdir()).
  if (!is.null(.batch_control)) {
    current <- host_memory_info_cpp()
    .batch_control$staging_gb <- .batch_stage(
      current, .batch_control$max_commit_gb, length(valid_cells), length(scenarios),
      length(Reduce(intersect, lapply(scenarios, names)))
    )
    .batch_control$initial_gb <- max(.batch_control$initial_gb, current$committed_gb)
  }
  study_scenarios <- .fesm_study_extract_scenarios(
    scenarios   = scenarios,
    valid_cells = valid_cells,
    grid_meta   = grid_meta,
    chunk_cells = c_cells
  )
  scen_bundle <- study_scenarios$bundle
  cl <- NULL
  on.exit({
    if (!is.null(scen_bundle)) {
      b_rel <- scen_bundle
      cl_rel <- cl
      scen_bundle <- NULL
      cl <- NULL
      .fesm_mmap_bundle_release(b_rel, cl = cl_rel, stop_cluster = !is.null(cl_rel))
    } else if (!is.null(cl)) {
      cl_rel <- cl
      cl <- NULL
      tryCatch(parallel::stopCluster(cl_rel), error = function(e) {
        warning(sprintf("Failed to stop PSOCK cluster: %s", conditionMessage(e)), call. = FALSE)
      })
    }
  }, add = TRUE)

  if (use_parallel || !is.null(.batch_control)) {
    r_base_pack <- if (use_parallel) terra::wrap(env_baseline) else env_baseline
    worker_ctx <- list(
      r_base_pack       = r_base_pack,
      study_scenarios   = study_scenarios,
      valid_cells       = valid_cells,
      ckpt_dir          = ckpt_dir,
      shard_dir         = shard_dir,
      baseline          = baseline,
      accessible_args   = accessible_args,
      pa_args           = pa_args,
      varselect_args    = varselect_args,
      folds_args        = folds_args,
      fit_args          = fit_args,
      eval_args         = eval_args,
      filter_args       = filter_args,
      project_args_exec = prj_args_exec,
      resume            = resume,
      seed              = seed,
      temp_dir          = temp_dir,
      shared_fp_hex     = study_shared_hex,
      req_mask_shards   = save_nov_mask_req,
      null_args         = null_args
    )
  }
  if (!is.null(.batch_control)) {
    schedule <- .batch_schedule(sp_tasks, worker_ctx, .batch_control)
    sp_results <- schedule$results
    n_workers <- schedule$record$effective_workers
    b_rel <- scen_bundle
    scen_bundle <- NULL
    .fesm_mmap_bundle_release(b_rel, cl = NULL, stop_cluster = FALSE)
  } else if (use_parallel) {
    cl <- parallel::makeCluster(min(n_workers, length(sp_list)))
    .fesm_init_psock_cluster(cl, temp_dir = temp_dir, init_terra = TRUE)
    parallel::clusterCall(cl, .fesm_worker_cache_set, key = "study_ctx", value = worker_ctx)
    # Longest Processing Time (LPT) first by descending n_pres; restore original sp_list order after!
    lpt_ord <- order(-n_pres_vec, sp_indices)
    sp_runs_lpt <- parallel::parLapplyLB(cl, sp_tasks[lpt_ord], .fesm_study_worker_exec)
    sp_results <- vector("list", length(sp_list))
    sp_results[lpt_ord] <- sp_runs_lpt

    # Explicit worker unmap barrier, owned-cluster shutdown, and post-shutdown unlink verification
    b_rel <- scen_bundle
    cl_rel <- cl
    scen_bundle <- NULL
    cl <- NULL
    .fesm_mmap_bundle_release(b_rel, cl = cl_rel, stop_cluster = TRUE)
  } else {
    sp_results <- lapply(sp_tasks, function(tk) {
      .fesm_study_run_one_species(
        sp_idx = tk$sp_idx, sp_name = tk$sp_name, sp_safe_name = tk$sp_safe_name, occ_sub = tk$occ_sub,
        r_base_obj = env_baseline, scen_objs = study_scenarios,
        valid_cells_vec = valid_cells, ckpt_d = ckpt_dir, shard_d = shard_dir,
        base_nm = baseline, acc_a = accessible_args, pa_a = pa_args,
        vs_a = varselect_args, fld_a = folds_args, fit_a = fit_args,
        ev_a = eval_args, flt_a = filter_args, prj_a = prj_args_exec,
        do_resume = resume, base_seed = seed, force_1thread = FALSE, tmp_d = temp_dir,
        shared_fp_hex = study_shared_hex, req_mask_shards = save_nov_mask_req,
        null_a = null_args
      )
    })
    b_rel <- scen_bundle
    scen_bundle <- NULL
    .fesm_mmap_bundle_release(b_rel, cl = NULL, stop_cluster = FALSE)
  }
  names(sp_results) <- sp_list

  # Reject legacy/mismatched/incomplete checkpoints cleanly without overwriting (B3)
  bad_ckpts <- Filter(function(x) is.list(x) && identical(x$status, "checkpoint_mismatch"), sp_results)
  if (length(bad_ckpts) > 0L) {
    stop(paste(vapply(bad_ckpts, `[[`, character(1), "error"), collapse = "\n"), call. = FALSE)
  }

  eval_list <- Filter(Negate(is.null), lapply(sp_results, `[[`, "eval"))
  vc_list   <- Filter(Negate(is.null), lapply(sp_results, `[[`, "var_contrib"))
  src_list  <- Filter(Negate(is.null), lapply(sp_results, `[[`, "src_summary"))
  sh_list   <- Filter(Negate(is.null), lapply(sp_results, `[[`, "shard_table"))

  eval_summary <- if (length(eval_list) > 0L) do.call(rbind, eval_list) else data.frame()
  var_contrib  <- if (length(vc_list) > 0L)   do.call(rbind, vc_list)   else data.frame()
  src_summary  <- if (length(src_list) > 0L)  do.call(rbind, src_list)  else data.frame()
  shard_table  <- if (length(sh_list) > 0L)   do.call(rbind, sh_list)   else NULL

  if (nrow(eval_summary) > 0L) utils::write.csv(eval_summary, file.path(out_dir, "eval_summary.csv"), row.names = FALSE)
  if (nrow(var_contrib) > 0L)  utils::write.csv(var_contrib,  file.path(out_dir, "var_contrib.csv"),  row.names = FALSE)
  if (nrow(src_summary) > 0L)  utils::write.csv(src_summary,  file.path(out_dir, "src_summary.csv"),  row.names = FALSE)

  cube_obj <- NULL
  if (!is.null(shard_table) && nrow(shard_table) > 0L) {
    sp_pass <- unique(as.character(shard_table$species))
    sp_meta <- eval_summary[match(sp_pass, eval_summary$species), , drop = FALSE]
    rownames(sp_meta) <- NULL
    cube_obj <- esm_cube_merge(
      cube_dir     = cube_dir,
      shard_table  = shard_table,
      grid_meta    = grid_meta,
      species_meta = sp_meta,
      src_summary  = src_summary
    )
  }

  failed <- !vapply(sp_results, function(x) identical(x$status, "ok"), logical(1))
  prov <- list(
    stage             = "run_study",
    complete          = !any(failed),
    failed_species    = sp_list[failed],
    clean_occurrences = occ_clean$provenance,
    grid_meta         = grid_meta,
    n_species_input   = length(sp_list),
    n_species_passed  = sum(vapply(sp_results, function(x) isTRUE(x$passed), logical(1))),
    n_workers         = n_workers,
    baseline          = baseline,
    scenarios         = names(scenarios),
    seed              = as.integer(seed)
  )

  if (!is.null(.batch_control)) prov$batch <- schedule$record
  study_obj <- structure(
    list(
      species_results = sp_results,
      eval_summary    = eval_summary,
      var_contrib     = var_contrib,
      src_summary     = src_summary,
      cube            = cube_obj,
      odmap           = NULL,
      out_dir         = normalizePath(out_dir, winslash = "/", mustWork = FALSE),
      provenance      = prov
    ),
    class = "esm_study"
  )

  odmap_df <- esm_extract_odmap(study_obj, study_meta = study_meta)
  study_obj$odmap <- odmap_df
  esm_export_odmap(odmap_df, file.path(out_dir, "odmap_v1.csv"), format = "csv")
  esm_export_odmap(odmap_df, file.path(out_dir, "odmap_v1.md"),  format = "md")

  if (!is.null(null_args)) {
    ns_list <- Filter(Negate(is.null), lapply(sp_results, `[[`, "null_summary"))
    study_obj$null_summary <- if (length(ns_list) > 0L) do.call(rbind, ns_list) else data.frame()
    if (nrow(study_obj$null_summary) > 0L) {
      utils::write.csv(study_obj$null_summary, file.path(out_dir, "null_summary.csv"), row.names = FALSE)
    }
  }

  study_obj
}

#' @export
print.esm_study <- function(x, ...) {
  cat(sprintf("<esm_study> %d species (%d passed & projected into esm_cube)\n",
              x$provenance$n_species_input, x$provenance$n_species_passed))
  cat(sprintf("  Output dir: %s\n", x$out_dir))
  if (!is.null(x$cube)) {
    cat(sprintf("  Cube      : %d cells x %d species | %d regime(s) x %d scenario(s)\n",
                x$cube$n_valid_cells, x$cube$n_species, length(x$cube$regimes), length(x$cube$scenarios)))
  }
  invisible(x)
}
