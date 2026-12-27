# Top-level species worker for esm_null_study() — ZERO parent-frame closure capture!
.fesm_null_study_run_one <- function(task, method_use, n_rep_use, dots_base, ckpt_root, do_resume,
                                     pool_store = NULL, msr_store = NULL, force_1thread = FALSE) {
  sp <- task$species
  ckpt_fp <- if (!is.null(ckpt_root)) file.path(ckpt_root, "checkpoints", paste0(task$safe_id, ".rds")) else NULL
  ds_cur <- task$inp$dataset

  ma_use <- task$method_args
  if (!is.null(task$msr_key) && !is.null(msr_store) && is.null(ma_use$basis)) {
    ma_use$basis <- msr_store[[task$msr_key]]
  }

  pool_use <- NULL
  if (!is.null(task$pool_id) && !is.null(pool_store)) {
    p_raw <- pool_store[[task$pool_id]]
    if (inherits(p_raw, "fesm_mmap_null_pool")) {
      uc <- .fesm_worker_cache$null_study_unpacked
      if (!is.list(uc)) uc <- list()
      if (!is.null(uc[[task$pool_id]])) {
        pool_use <- uc[[task$pool_id]]
      } else {
        pool_use <- .fesm_mmap_pool_unpack(p_raw)
        uc[[task$pool_id]] <- pool_use
        .fesm_worker_cache$null_study_unpacked <- uc
      }
    } else {
      pool_use <- p_raw
    }
  }

  fp_cur <- .fesm_digest_hex(list(
    schema       = "null_study_v3",
    validation   = task$inp$precomputed_folds$validation,
    species      = sp,
    method       = method_use,
    n_rep        = n_rep_use,
    support_key  = task$support_key,
    sp_seed      = task$sp_seed,
    vars         = task$vars,
    dots_base    = .fesm_study_fp_obj(dots_base),
    method_args  = .fesm_study_fp_obj(ma_use),
    dataset      = list(
      y        = ds_cur$y,
      env      = ds_cur$env_data[, intersect(task$vars, names(ds_cur$env_data)), drop = FALSE],
      coords   = ds_cur$coords[, intersect(c("x", "y"), names(ds_cur$coords)), drop = FALSE],
      pa_table = ds_cur$pa_table
    ),
    obs_fit      = .fesm_study_fp_obj(task$inp$obs_fit),
    obs_eval     = .fesm_study_fp_obj(task$inp$obs_eval),
    folds        = .fesm_study_fp_obj(task$inp$folds),
    bias_surface = .fesm_study_fp_obj(task$inp$bias_surface),
    target_group = .fesm_study_fp_obj(task$inp$target_group),
    env_buffer   = .fesm_study_fp_obj(task$inp$env_buffer)
  ))
  if (isTRUE(do_resume) && !is.null(ckpt_fp) && file.exists(ckpt_fp)) {
    cached <- tryCatch(readRDS(ckpt_fp), error = function(e) NULL)
    if (is.list(cached) && identical(cached$fingerprint, fp_cur) && inherits(cached$result, "esm_null_test")) {
      cached$resumed <- TRUE
      return(cached)
    }
  }

  args_call <- dots_base
  args_call$dataset <- task$inp$dataset
  if (!is.null(task$inp$precomputed_folds)) args_call$precomputed_folds <- task$inp$precomputed_folds
  if (!is.null(task$inp$obs_fit))      args_call$obs_fit      <- task$inp$obs_fit
  if (!is.null(task$inp$obs_eval))     args_call$obs_eval     <- task$inp$obs_eval
  if (!is.null(task$inp$folds))        args_call$folds        <- task$inp$folds
  if (!is.null(task$inp$bias_surface)) args_call$bias_surface <- task$inp$bias_surface
  if (!is.null(task$inp$target_group)) args_call$target_group <- task$inp$target_group
  if (!is.null(task$inp$env_buffer))   args_call$env_buffer   <- task$inp$env_buffer
  args_call$vars        <- task$vars
  args_call$method      <- method_use
  args_call$n_rep       <- n_rep_use
  args_call$n_workers   <- 1L
  args_call$seed        <- task$sp_seed
  if (isTRUE(force_1thread)) ma_use$n_threads <- 1L
  args_call$method_args <- ma_use
  if (!is.null(pool_use)) {
    if (!is.null(pool_use$grid)) args_call$env_raster <- pool_use
    else args_call$bg_pool <- pool_use
  }
  res <- do.call(fastesm::esm_null_test, args_call)
  out_sp <- list(species = sp, fingerprint = fp_cur, resumed = FALSE,
                 pool_hit = task$pool_hit, basis_hit = task$basis_hit, result = res)
  if (!is.null(ckpt_fp)) saveRDS(out_sp, ckpt_fp, compress = FALSE)
  out_sp
}

# PSOCK worker entrypoint reading one-time exported pools/bases from .fesm_worker_cache
.fesm_null_study_worker_exec <- function(task) {
  ctx <- .fesm_worker_cache$null_study_ctx
  .fesm_null_study_run_one(
    task          = task,
    method_use    = ctx$method_use,
    n_rep_use     = ctx$n_rep_use,
    dots_base     = ctx$dots_base,
    ckpt_root     = ctx$ckpt_root,
    do_resume     = ctx$do_resume,
    pool_store    = ctx$pool_store,
    msr_store     = ctx$msr_store,
    force_1thread = TRUE
  )
}

#' Multi-Species Batch Null-Model Orchestrator (`esm_null_study`)
#'
#' Runs `esm_null_test()` across a multi-species portfolio with exact
#' support-keyed caching of `esm_null_pool` and MSR eigenbases (`msr_basis`),
#' collision-free tuple-derived deterministic seeds, explicit PSOCK memory
#' budgeting, optional per-species checkpoint/resume, failed-draw rank bounds,
#' and multiplicity-adjusted `signif_vs_null` flags (`megaSDM`-style scaling
#' across all ESM-verse null families).
#'
#' @param species_inputs A named list where each element represents one species
#'   and is a list containing `dataset` (required `"esm_dataset"`), plus
#'   optional `obs_fit`, `obs_eval`, `folds`, `vars`, `env_raster`, `bg_pool`,
#'   `env_buffer`, `bias_surface`, `target_group`, and `method_args`.
#' @param env_raster Optional shared `terra::SpatRaster` used by species that do
#'   not supply their own species-specific `env_raster`.
#' @param bg_pool Optional shared background pool (`data.frame` or
#'   `esm_null_pool`) used by species without a species-specific pool.
#' @param method Null model method forwarded to [esm_null_test()].
#' @param n_rep Number of null replicates per species (default `99L`).
#' @param primary_metric Primary evaluation metric for the multi-species summary
#'   table and multiplicity adjustment: `"AUC"` (default), `"Somers_D"`,
#'   `"CBI"`, `"MaxTSS"`, `"AUC_PR"`, or `"OR10"`.
#' @param p_adjust Multiple-testing correction method passed to
#'   [stats::p.adjust()]: `"BH"` (default), `"holm"`, `"bonferroni"`, or
#'   `"none"`.
#' @param alpha Significance level for `signif_vs_null` after `p_adjust`
#'   (default `0.05`).
#' @param out_dir Optional directory for per-species checkpoint `.rds` files and
#'   `null_study_summary.csv` (enables resumable runs when `resume = TRUE`).
#' @param resume Logical; if `TRUE` (default) and `out_dir` is supplied, resumes
#'   valid fingerprint-matched species checkpoints.
#' @param n_workers Number of parallel PSOCK workers across species (default
#'   `1L`; inner `esm_null_test()` automatically runs with `n_workers = 1L` to
#'   prevent nested oversubscription).
#' @param max_worker_mem_mb Total soft memory budget in MB across the PSOCK
#'   worker pool used to cap `n_workers` based on per-worker payload size
#'   (default `2048`).
#' @param seed Deterministic base integer seed (mixed per species via
#'   collision-free tuple hashing; default `1L`).
#' @param ... Additional arguments forwarded to [esm_null_test()] (e.g.,
#'   `partition_mode`, `fit_args`, `algorithm`, `model_scope`, `user_model`,
#'   `eval_env`, `method_args`, `compute_or10`, `oof_only`).
#'
#' @return An object of class `"esm_null_study"` containing `$summary`
#'   (`data.frame` with per-species observed metric, null mean/SD, `z_score`,
#'   `p_value`, failed-draw rank bounds `p_low` / `p_high`, `p_adj`,
#'   `signif_vs_null`, `cache_hit`), `$species_results` (named list of
#'   `"esm_null_test"` objects), `$cache_stats`, `$provenance`, and
#'   `esmverse_meta_v1`.
#' @references
#' Raes, N. & ter Steege, H. (2007). A null-model for significance testing of
#' presence-only species distribution models. *Ecography*, 30(5), 727-736.
#' <https://doi.org/10.1111/j.2007.0906-7590.05041.x>.
#'
#' Bohl, C. L., Kass, J. M. & Anderson, R. P. (2019). A new null model approach
#' to quantify performance and significance for ecological niche models of
#' species distributions. *Journal of Biogeography*, 46(6), 1101-1111.
#' <https://doi.org/10.1111/jbi.13573>.
#'
#' Kass, J. M., Muscarella, R., Galante, P. J., Bohl, C. L., Pinilla-Buitrago,
#' G. E., Boria, R. A., Soley-Guardia, M. & Anderson, R. P. (2021). ENMeval
#' 2.0: Redesigned for customizable and reproducible modeling of species'
#' niches and distributions. *Methods in Ecology and Evolution*, 12(9),
#' 1602-1608. <https://doi.org/10.1111/2041-210X.13628>.
#'
#' Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate: a
#' practical and powerful approach to multiple testing. *Journal of the Royal
#' Statistical Society Series B: Methodological*, 57(1), 289-300.
#' <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.
#'
#' Shipley, B. R., Bach, R., Do, Y., Strathearn, H., McGuire, J. L. & Dilkina,
#' B. (2022). megaSDM: integrating dispersal and time-step analyses into
#' species distribution models. *Ecography*, 2022(1), e05450.
#' <https://doi.org/10.1111/ecog.05450>. (Multi-species parallel `nullAUC()`
#' workflow precedent.)
#' @export
esm_null_study <- function(species_inputs,
                           env_raster = NULL,
                           bg_pool = NULL,
                           method = "random",
                           n_rep = 99L,
                           primary_metric = c("AUC", "Somers_D", "CBI", "MaxTSS", "AUC_PR", "OR10"),
                           p_adjust = c("BH", "holm", "bonferroni", "none"),
                           alpha = 0.05,
                           out_dir = NULL,
                           resume = TRUE,
                           n_workers = 1L,
                           max_worker_mem_mb = 2048,
                           seed = 1L,
                           ...) {
  if (!is.list(species_inputs) || length(species_inputs) == 0L) {
    stop("`species_inputs` must be a non-empty named list of per-species input lists.", call. = FALSE)
  }
  sp_names <- names(species_inputs)
  if (is.null(sp_names) || any(!nzchar(sp_names)) || anyDuplicated(sp_names)) {
    stop("`species_inputs` must have unique non-empty species names.", call. = FALSE)
  }
  primary_metric <- match.arg(primary_metric)
  p_adjust       <- match.arg(p_adjust)
  n_rep          <- .fesm_validate_int_scalar(n_rep, "n_rep", 1L)
  extra_dots     <- list(...)

  # Canonicalize method alias identically to esm_null_test
  if (is.character(method) && length(method) == 1L && nzchar(method)) {
    if (identical(method, "target_group") || (nchar(method) >= 2L && startsWith("target_group", method))) {
      method <- "visited_sites"
    }
  }

  # Pre-pack shared env_raster / bg_pool ONCE as plain-R esm_null_pool
  # Hash full predictor values + geometry so checkpoint fingerprints never collide on value changes (GC-03)
  shared_pool <- if (!is.null(env_raster)) .fesm_null_pack(env_raster) else if (!is.null(bg_pool)) .fesm_null_pack(bg_pool) else NULL
  shared_sig  <- if (!is.null(shared_pool)) {
    .fesm_digest_hex(list(
      nrow = nrow(shared_pool$data),
      names = names(shared_pool$data),
      grid = if (!is.null(shared_pool$grid)) {
        list(crs = shared_pool$grid$crs, nr = shared_pool$grid$nr, nc = shared_pool$grid$nc,
             xmin = shared_pool$grid$xmin, xmax = shared_pool$grid$xmax,
             ymin = shared_pool$grid$ymin, ymax = shared_pool$grid$ymax)
      } else NULL,
      data = shared_pool$data
    ))
  } else NULL

  # Exact support-keyed cache across species (separate bases for different accessible areas)
  pool_cache <- new.env(parent = emptyenv())
  msr_basis_cache <- new.env(parent = emptyenv())
  pool_store <- list()
  if (!is.null(shared_pool)) pool_store[["__shared__"]] <- shared_pool
  cache_hits <- 0L
  cache_misses <- 0L

  if (!is.null(out_dir)) {
    dir.create(file.path(out_dir, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
  }
  sp_safe <- stats::setNames(.fesm_safe_artifact_ids(sp_names, "species"), sp_names)

  # Resolve per-species support key & pack pools cleanly on master thread
  sp_tasks <- lapply(seq_along(sp_names), function(i) {
    sp <- sp_names[i]
    inp <- species_inputs[[sp]]
    if (!is.list(inp) || !inherits(inp$dataset, "esm_dataset")) {
      stop(sprintf("`species_inputs[['%s']]$dataset` must be an `esm_dataset`.", sp), call. = FALSE)
    }
    ds <- inp$dataset
    if (!is.null(inp$precomputed_folds)) {
      .resolve_folds(ds, inp$folds, inp$precomputed_folds)
      if (!is.null(extra_dots$folds) || !is.null(extra_dots$precomputed_folds)) {
        stop("Cannot supply both shared and species-specific folds.", call. = FALSE)
      }
    }
    vars_sp <- if (!is.null(inp$vars)) inp$vars else if (!is.null(inp$obs_fit) && !is.null(inp$obs_fit$vars)) inp$obs_fit$vars else names(ds$env_data)
    if (inherits(vars_sp, "esm_varselect")) vars_sp <- vars_sp$selected_vars

    has_own_env <- !is.null(inp$env_raster) || !is.null(inp$bg_pool)
    pool_id <- NULL
    if (!has_own_env && !is.null(shared_pool)) {
      pool_use <- shared_pool
      pool_id  <- "__shared__"
      support_key <- .fesm_digest_hex(list("shared", shared_sig, sort(as.character(vars_sp)), method))
      hit <- exists(support_key, envir = pool_cache, inherits = FALSE)
      if (!hit) {
        assign(support_key, pool_use, envir = pool_cache)
        cache_misses <<- cache_misses + 1L
      } else {
        cache_hits <<- cache_hits + 1L
      }
    } else if (has_own_env) {
      src_p <- if (!is.null(inp$env_raster)) inp$env_raster else inp$bg_pool
      pool_use <- .fesm_null_pack(src_p)
      own_sig <- .fesm_digest_hex(list(
        nrow = nrow(pool_use$data),
        nr = if (!is.null(pool_use$grid)) pool_use$grid$nr else 0L,
        nc = if (!is.null(pool_use$grid)) pool_use$grid$nc else 0L,
        crs = if (!is.null(pool_use$grid)) pool_use$grid$crs else "",
        data = pool_use$data[, intersect(c("x", "y", vars_sp), names(pool_use$data)), drop = FALSE]
      ))
      support_key <- .fesm_digest_hex(list("own", own_sig, sort(as.character(vars_sp)), method))
      pool_id <- support_key
      hit <- exists(support_key, envir = pool_cache, inherits = FALSE)
      if (!hit) {
        assign(support_key, pool_use, envir = pool_cache)
        pool_store[[pool_id]] <<- pool_use
        cache_misses <<- cache_misses + 1L
      } else {
        pool_use <- get(support_key, envir = pool_cache, inherits = FALSE)
        cache_hits <<- cache_hits + 1L
      }
    } else {
      pool_use <- NULL
      support_key <- .fesm_digest_hex(list("dataset_only", sp))
      hit <- FALSE
      cache_misses <<- cache_misses + 1L
    }

    # For MSR method, precompute & share basis strictly per exact support_key!
    ma_sp <- if (!is.null(inp$method_args)) inp$method_args else if (!is.null(extra_dots$method_args)) extra_dots$method_args else list()
    basis_hit <- FALSE
    msr_key_use <- NULL
    if (identical(method, "msr") && !is.null(pool_use) && is.null(ma_sp$basis)) {
      # include full graph & adaptive Lanczos parameters in basis cache key!
      msr_key <- .fesm_digest_hex(list(
        support_key,
        engine            = if (is.null(ma_sp$engine)) "auto" else ma_sp$engine,
        graph             = if (is.null(ma_sp$graph)) "auto" else ma_sp$graph,
        style             = if (is.null(ma_sp$style)) "binary" else ma_sp$style,
        knn_k             = if (is.null(ma_sp$knn_k)) 8L else as.integer(ma_sp$knn_k),
        max_dist          = if (is.null(ma_sp$max_dist)) NA_real_ else as.numeric(ma_sp$max_dist),
        is_lonlat         = ma_sp$is_lonlat,
        disc              = if (is.null(ma_sp$disconnected)) "within_component" else ma_sp$disconnected,
        k_mem             = if (is.null(ma_sp$k_mem)) "auto" else ma_sp$k_mem,
        k_max             = if (is.null(ma_sp$k_max)) 300L else as.integer(ma_sp$k_max),
        min_var_explained = if (is.null(ma_sp$min_var_explained)) 0.90 else as.numeric(ma_sp$min_var_explained)
      ))
      msr_key_use <- msr_key
      if (exists(msr_key, envir = msr_basis_cache, inherits = FALSE)) {
        basis_hit <- TRUE
      } else {
        # Precompute reusable basis ONCE for this exact support_key (preserving exact global cell IDs!)
        msr_pre_args <- list(env = .fesm_pool_to_msr_env(pool_use, vars_sp), n_rep = 1L,
                             return_basis = TRUE, return_raster = FALSE,
                             seed = as.integer(seed), n_threads = 1L)
        for (kn in intersect(names(ma_sp), c("engine", "graph", "style", "knn_k", "max_dist",
                                             "disconnected", "island_means", "msr_type", "k_mem",
                                             "k_max", "min_var_explained", "residual_mode",
                                             "marginal", "is_lonlat"))) {
          msr_pre_args[[kn]] <- ma_sp[[kn]]
        }
        # surface MSR truncation / approximation warnings transparently!
        b_out <- do.call(fastnulls::null_msr, msr_pre_args)$basis
        assign(msr_key, b_out, envir = msr_basis_cache)
      }
    }

    sp_seed <- .fesm_tuple_seed(seed, "null_study", sp, i)
    list(
      idx         = as.integer(i),
      species     = sp,
      safe_id     = sp_safe[[sp]],
      n_pres      = as.integer(ds$n_pres),
      inp         = inp,
      vars        = vars_sp,
      pool_id     = pool_id,
      msr_key     = msr_key_use,
      support_key = support_key,
      pool_hit    = hit,
      basis_hit   = basis_hit,
      method_args = ma_sp,
      sp_seed     = sp_seed
    )
  })

  msr_store <- as.list(msr_basis_cache)

  # Memory-budgeted PSOCK worker count based on actual per-worker payload size (GC-03)
  task_mb <- max(vapply(sp_tasks, function(tk) as.numeric(utils::object.size(tk)) / (1024^2), numeric(1)), 0.0)
  pool_mb <- if (length(pool_store) > 0L) max(vapply(pool_store, function(p) as.numeric(utils::object.size(p)) / (1024^2), numeric(1))) else 0.0
  per_worker_mb <- max(10.0, max(task_mb, pool_mb) * 2.0)
  max_w_mem <- max(1L, as.integer(floor(as.numeric(max_worker_mem_mb) / per_worker_mb)))
  eff_workers <- max(1L, min(.fesm_resolve_workers(max(1L, as.integer(n_workers))), length(sp_tasks), max_w_mem))

  if (eff_workers > 1L) {
    packed_pools <- .fesm_mmap_pools_pack(pool_store, temp_dir = tempdir())
    pool_store_tx <- packed_pools$pools
    pool_mmap_bundle <- packed_pools$bundle
    cl <- NULL
    on.exit({
      if (!is.null(pool_mmap_bundle)) {
        b_rel <- pool_mmap_bundle
        cl_rel <- cl
        pool_mmap_bundle <- NULL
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

    cl <- parallel::makeCluster(eff_workers)
    .fesm_init_psock_cluster(cl, init_terra = TRUE)
    worker_ctx <- list(
      pool_store = pool_store_tx,
      msr_store  = msr_store,
      method_use = method,
      n_rep_use  = n_rep,
      dots_base  = extra_dots,
      ckpt_root  = out_dir,
      do_resume  = resume
    )
    parallel::clusterCall(cl, .fesm_worker_cache_set, key = "null_study_ctx", value = worker_ctx)
    # Longest Processing Time (LPT) scheduling by descending n_pres; idx & sp_seed frozen above!
    lpt_ord <- order(-vapply(sp_tasks, `[[`, integer(1), "n_pres"), seq_along(sp_tasks))
    sp_runs_lpt <- parallel::parLapplyLB(cl, sp_tasks[lpt_ord], .fesm_null_study_worker_exec)
    sp_runs <- vector("list", length(sp_names))
    sp_runs[lpt_ord] <- sp_runs_lpt

    b_rel <- pool_mmap_bundle
    cl_rel <- cl
    pool_mmap_bundle <- NULL
    cl <- NULL
    .fesm_mmap_bundle_release(b_rel, cl = cl_rel, stop_cluster = TRUE)
  } else {
    sp_runs <- lapply(sp_tasks, .fesm_null_study_run_one,
                      method_use = method, n_rep_use = n_rep,
                      dots_base = extra_dots, ckpt_root = out_dir,
                      do_resume = resume, pool_store = pool_store,
                      msr_store = msr_store, force_1thread = FALSE)
  }
  names(sp_runs) <- sp_names

  # Build consolidated summary with failed-draw rank bounds & signif_vs_null
  # Emit one row per (species, algorithm) for multi-algorithm esm_multi_fit results so n_val <= B_req always!
  mk_sum_row <- function(sp, alg_lbl, sub_obj, run_entry) {
    s_tab <- sub_obj$summary
    row_m <- s_tab[s_tab$metric == primary_metric, , drop = FALSE]
    if (nrow(row_m) == 0L) row_m <- s_tab[1L, , drop = FALSE]
    ov <- row_m$observed[1L]
    nv_all <- sub_obj$null_dist[[primary_metric]]
    nv <- nv_all[is.finite(nv_all)]
    B_req <- as.integer(row_m$n_requested[1L])
    n_val <- as.integer(length(nv))
    n_fld <- max(0L, as.integer(B_req - n_val))
    k_ext <- if (is.finite(ov) && n_val > 0L) {
      sum(if (primary_metric == "OR10") nv <= ov + 1e-12 else nv >= ov - 1e-12)
    } else NA_integer_
    p_low  <- if (!is.na(k_ext)) (1.0 + k_ext) / (1.0 + B_req) else NA_real_
    p_high <- if (!is.na(k_ext)) (1.0 + k_ext + n_fld) / (1.0 + B_req) else NA_real_

    data.frame(
      species         = sp,
      algorithm       = as.character(alg_lbl)[1L],
      metric          = primary_metric,
      observed        = ov,
      null_mean       = row_m$null_mean[1L],
      null_sd         = row_m$null_sd[1L],
      z_score         = row_m$z_score[1L],
      p_value         = row_m$p_value[1L],
      p_low           = p_low,
      p_high          = p_high,
      n_requested     = B_req,
      n_valid         = n_val,
      n_failed        = n_fld,
      p_direction     = row_m$p_direction[1L],
      pool_cache_hit  = isTRUE(run_entry$pool_hit),
      basis_cache_hit = isTRUE(run_entry$basis_hit),
      resumed         = isTRUE(run_entry$resumed),
      stringsAsFactors = FALSE
    )
  }

  sum_rows <- lapply(sp_names, function(sp) {
    run_entry <- sp_runs[[sp]]
    r_obj <- run_entry$result
    if (!is.null(r_obj$by_algorithm) && length(r_obj$by_algorithm) > 0L) {
      do.call(rbind, lapply(names(r_obj$by_algorithm), function(alg) {
        mk_sum_row(sp, alg, r_obj$by_algorithm[[alg]], run_entry)
      }))
    } else {
      alg_v <- if (!is.null(r_obj$provenance$algorithm)) r_obj$provenance$algorithm else r_obj$provenance$algorithms
      alg_lbl <- if (!is.null(alg_v) && length(alg_v) > 0L) paste(as.character(alg_v), collapse = "+") else "default"
      mk_sum_row(sp, alg_lbl, r_obj, run_entry)
    }
  })
  sum_df <- do.call(rbind, sum_rows)
  rownames(sum_df) <- NULL
  # base primary multiplicity adjustment & signif_vs_null on conservative p_high!
  sum_df$p_adj_valid <- stats::p.adjust(sum_df$p_value, method = p_adjust)
  sum_df$p_adj <- stats::p.adjust(sum_df$p_high, method = p_adjust)
  sum_df$signif_vs_null <- is.finite(sum_df$p_adj) & (sum_df$p_adj <= alpha)

  if (!is.null(out_dir)) {
    utils::write.csv(sum_df, file.path(out_dir, "null_study_summary.csv"), row.names = FALSE)
  }

  sp_res_list <- lapply(sp_runs, `[[`, "result")
  names(sp_res_list) <- sp_names

  pm_study <- NULL
  for (sr in sp_res_list) {
    if (is.list(sr) && !is.null(sr$provenance) && !is.null(sr$provenance$partition_mode)) {
      pm_cand <- as.character(sr$provenance$partition_mode)[1L]
      if (!is.na(pm_cand) && nzchar(pm_cand)) {
        pm_study <- pm_cand
        break
      }
    }
  }
  if (is.null(pm_study) && !is.null(extra_dots$partition_mode)) {
    pm_cand <- as.character(extra_dots$partition_mode)[1L]
    if (!is.na(pm_cand) && nzchar(pm_cand)) pm_study <- pm_cand
  }
  if (is.null(pm_study)) pm_study <- "refit_folds"

  out <- structure(
    list(
      summary         = sum_df,
      species_results = sp_res_list,
      cache_stats     = list(
        pool_hits    = cache_hits,
        pool_misses  = cache_misses,
        n_msr_bases  = length(ls(envir = msr_basis_cache))
      ),
      provenance      = list(
        stage          = "null_study",
        method         = method,
        partition_mode = pm_study,
        primary_metric = primary_metric,
        p_adjust       = p_adjust,
        alpha          = alpha,
        n_species      = length(sp_names),
        n_rep          = n_rep,
        n_workers_used = eff_workers,
        seed           = as.integer(seed)
      )
    ),
    class = "esm_null_study"
  )
  .fesm_attach_meta(
    out,
    function_name  = "esm_null_study",
    engine_used    = paste0("null_study_", method),
    n_threads      = eff_workers,
    seed           = as.integer(seed),
    null_method    = method,
    partition_mode = pm_study,
    parity_ref     = sprintf("esm_null_test(%s); multi-species batch workflow", method)
  )
}

#' @keywords internal
.fesm_study_fp_obj <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.function(x)) {
    return(list(type = "function", formals = names(formals(x)), body = deparse(body(x))))
  }
  if (inherits(x, "SpatRaster")) {
    return(list(
      type = "SpatRaster",
      nr = terra::nrow(x), nc = terra::ncol(x),
      ext = as.vector(terra::ext(x)), crs = terra::crs(x),
      names = names(x), vals = terra::values(x)
    ))
  }
  if (inherits(x, "SpatVector")) {
    return(list(type = "SpatVector", crs = terra::crs(x), crds = terra::crds(x)))
  }
  if (inherits(x, "esm_msr_basis")) {
    return(list(type = "esm_msr_basis", provenance = x$provenance, k_used = x$k_used, n_sites = x$n_sites))
  }
  if (inherits(x, "esm_fit")) {
    return(list(
      type = "esm_fit", algorithm = x$algorithm, vars = x$vars,
      refit_args = x$refit_args, folds = .fesm_study_fp_obj(x$folds),
      pair_weights = x$pair_weights, oof_pred = x$oof_pred
    ))
  }
  if (inherits(x, "esm_multi_fit")) {
    return(list(type = "esm_multi_fit", fits = lapply(x$fits, .fesm_study_fp_obj)))
  }
  if (inherits(x, "esm_ensemble")) {
    ens_f <- if (!is.null(x$fits)) x$fits else x$input_fits
    return(list(
      type = "esm_ensemble", method = x$method, weights = x$weights,
      alg_thresholds = x$alg_thresholds, provenance = x$provenance,
      fits = lapply(ens_f, .fesm_study_fp_obj)
    ))
  }
  if (inherits(x, "esm_folds")) {
    return(list(
      type = "esm_folds", method_used = x$method_used,
      provenance = x$provenance, state_list = x$state_list, calib_list = x$calib_list
    ))
  }
  if (inherits(x, "esm_eval")) {
    return(list(type = "esm_eval", metrics = x$metrics))
  }
  if (is.list(x) && !is.data.frame(x)) {
    return(lapply(x, .fesm_study_fp_obj))
  }
  x
}

#' @export
print.esm_null_study <- function(x, ...) {
  p <- x$provenance
  n_rows <- nrow(x$summary)
  cat(sprintf("<esm_null_study> %d species (%d test row(s)) | method='%s' | metric='%s' | %d/%d signif_vs_null (%s <= %.2f)\n",
              p$n_species, n_rows, p$method, p$primary_metric,
              sum(x$summary$signif_vs_null, na.rm = TRUE), n_rows, p$p_adjust, p$alpha))
  cols <- if ("algorithm" %in% names(x$summary)) {
    c("species", "algorithm", "observed", "null_mean", "z_score", "p_value", "p_adj", "signif_vs_null")
  } else {
    c("species", "observed", "null_mean", "z_score", "p_value", "p_adj", "signif_vs_null")
  }
  print(x$summary[, cols, drop = FALSE], row.names = FALSE)
  invisible(x)
}
