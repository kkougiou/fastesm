# Internal helper: resolve regime definitions against esm_eval thresholds
.resolve_regimes <- function(regimes, eval = NULL, prediction_scale = "probability",
                             include_offset = FALSE) {
  if (is.null(regimes)) {
    if (is.null(eval)) {
      if (prediction_scale != "probability") {
        stop("Supply matching `eval` thresholds or explicit `regimes` for `prediction_scale = '",
             prediction_scale, "'`.", call. = FALSE)
      }
      return(list(Default_Untrunc = list(threshold = 0.5, shape_cutoff = Inf)))
    }
    regimes <- list(
      Opt_Shape100  = list(threshold = "optimal_composite", shape_cutoff = 100),
      Opt_Shape50   = list(threshold = "optimal_composite", shape_cutoff = 50),
      Opt_Untrunc   = list(threshold = "optimal_composite", shape_cutoff = Inf),
      MSSS_Shape100 = list(threshold = "msss",              shape_cutoff = 100)
    )
  }
  out <- vector("list", length(regimes))
  names(out) <- names(regimes)
  for (nm in names(regimes)) {
    rg <- regimes[[nm]]
    thr <- rg$threshold
    if (is.character(thr)) {
      if (is.null(eval) || is.null(eval$thresholds[[thr]])) {
        stop(sprintf("Regime '%s' requested threshold '%s', but `eval` does not provide it.", nm, thr),
             call. = FALSE)
      }
      eval_scale <- eval$provenance$prediction_scale %||% "probability"
      if (!identical(eval_scale, prediction_scale)) {
        stop("Projection and evaluation thresholds have different `prediction_scale` values.",
             call. = FALSE)
      }
      if (prediction_scale == "intensity" &&
          !identical(isTRUE(eval$provenance$include_offset), include_offset)) {
        stop("Projection and evaluation thresholds have different `include_offset` settings.",
             call. = FALSE)
      }
      thr <- as.numeric(eval$thresholds[[thr]])
    } else {
      thr <- as.numeric(thr)
    }
    if (!is.finite(thr)) stop(sprintf("Non-finite threshold for regime '%s'.", nm), call. = FALSE)
    sc <- if (is.null(rg$shape_cutoff)) Inf else as.numeric(rg$shape_cutoff)
    out[[nm]] <- list(threshold = thr, shape_cutoff = sc)
  }
  out
}

# Internal helper: pre-projection unit / range mismatch guardrail on baseline scenario
.check_baseline_ranges <- function(cal_ranges, base_chunk_list, warn_sd = 8.0) {
  if (is.null(cal_ranges) || nrow(cal_ranges) == 0L) return(character(0))
  msgs <- character(0)
  for (i in seq_len(nrow(cal_ranges))) {
    v <- cal_ranges$variable[i]
    vals <- base_chunk_list[[v]]
    if (is.null(vals) || !is.numeric(vals)) next
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0L) next
    cmin <- cal_ranges$min[i]; cmax <- cal_ranges$max[i]
    cmean <- cal_ranges$mean[i]; csd <- cal_ranges$sd[i]
    tmin <- min(vals); tmax <- max(vals); tmean <- mean(vals)

    disjoint <- (tmax < cmin) || (tmin > cmax)
    z_shift <- if (is.finite(csd) && csd > 0) abs(tmean - cmean) / csd else 0
    if (disjoint || z_shift > warn_sd) {
      msg <- sprintf(
        "Potential unit/range mismatch in baseline predictor '%s': calibration [%.3g, %.3g] (mean=%.3g), transfer baseline [%.3g, %.3g] (mean=%.3g).",
        v, cmin, cmax, cmean, tmin, tmax, tmean
      )
      msgs <- c(msgs, msg)
    }
  }
  if (length(msgs) > 0L) {
    warning(paste(msgs, collapse = "\n"), call. = FALSE)
  }
  msgs
}

# Internal helper: sanitize categorical columns & detect unseen factor levels -> NA + Shape = Inf
.sanitize_chunk_env <- function(var_mats_chunk, factor_levels, n_cells, n_scen) {
  unseen_mask <- matrix(FALSE, nrow = n_cells, ncol = n_scen)
  if (length(factor_levels) == 0L) {
    return(list(var_mats = var_mats_chunk, unseen_mask = unseen_mask))
  }
  for (v in names(factor_levels)) {
    if (!(v %in% names(var_mats_chunk))) next
    known <- factor_levels[[v]]
    mat <- var_mats_chunk[[v]]
    ch <- as.character(mat)
    is_unseen <- !is.na(ch) & !(ch %in% known)
    if (any(is_unseen)) {
      ch[is_unseen] <- NA_character_
      unseen_mask <- unseen_mask | matrix(is_unseen, nrow = n_cells, ncol = n_scen)
    }
    var_mats_chunk[[v]] <- matrix(ch, nrow = n_cells, ncol = n_scen, dimnames = dimnames(mat))
  }
  list(var_mats = var_mats_chunk, unseen_mask = unseen_mask)
}

# Internal helper (C5): parse & validate scenarios across var_mats, df_list, SpatRaster, or study_bundle
.proj_parse_scenarios <- function(scenarios, vars, baseline, valid_cells, chunk_cells) {
  if (inherits(scenarios, "fesm_study_scenarios")) {
    miss_v <- setdiff(vars, scenarios$vars)
    if (length(miss_v) > 0L) {
      stop(sprintf("Study scenario bundle missing predictor(s): %s", paste(miss_v, collapse = ", ")),
           call. = FALSE)
    }
    scen_names <- scenarios$scen_names
    if (is.null(baseline)) baseline <- scen_names[1L]
    if (!(baseline %in% scen_names)) {
      stop(sprintf("Baseline scenario '%s' not found in scenarios.", baseline), call. = FALSE)
    }
    grid_meta <- scenarios$grid_meta
    vc <- if (!is.null(valid_cells)) as.integer(valid_cells) else as.integer(grid_meta$valid_cells)
    return(list(
      input_mode  = "study_bundle",
      scen_names  = scen_names,
      n_scen      = length(scen_names),
      baseline    = baseline,
      base_idx    = match(baseline, scen_names),
      valid_cells = vc,
      n_valid     = length(vc),
      grid_meta   = grid_meta
    ))
  }
  first_el <- scenarios[[1L]]
  input_mode <- if (inherits(first_el, "SpatRaster")) {
    "raster"
  } else if (is.data.frame(first_el)) {
    "df_list"
  } else if (is.matrix(first_el)) {
    "var_mats"
  } else {
    stop("`scenarios` must be a named list of `SpatRaster`s, `data.frame`s, or predictor matrices.",
         call. = FALSE)
  }

  grid_meta <- NULL
  if (input_mode == "var_mats") {
    miss_v <- setdiff(vars, names(scenarios))
    if (length(miss_v) > 0L) {
      stop(sprintf("`scenarios` (var_mats) missing predictor(s): %s", paste(miss_v, collapse = ", ")),
           call. = FALSE)
    }
    scen_names <- colnames(scenarios[[vars[1L]]])
    if (is.null(scen_names)) scen_names <- paste0("S", seq_len(ncol(scenarios[[vars[1L]]])))
    n_total_cells <- nrow(scenarios[[vars[1L]]])
    if (is.null(valid_cells)) valid_cells <- seq_len(n_total_cells)
  } else if (input_mode == "df_list") {
    scen_names <- names(scenarios)
    if (is.null(scen_names)) scen_names <- paste0("S", seq_len(length(scenarios)))
    for (sc in seq_along(scen_names)) {
      miss_v <- setdiff(vars, names(scenarios[[sc]]))
      if (length(miss_v) > 0L) {
        stop(sprintf("Scenario '%s' missing predictor(s): %s", scen_names[sc], paste(miss_v, collapse = ", ")),
             call. = FALSE)
      }
    }
    n_total_cells <- nrow(scenarios[[1L]])
    if (is.null(valid_cells)) valid_cells <- seq_len(n_total_cells)
  } else {
    scen_names <- names(scenarios)
    if (is.null(scen_names)) scen_names <- paste0("S", seq_len(length(scenarios)))
    r_tmpl <- scenarios[[1L]]
    for (sc in seq_along(scen_names)) {
      miss_v <- setdiff(vars, names(scenarios[[sc]]))
      if (length(miss_v) > 0L) {
        stop(sprintf("Raster scenario '%s' missing layer(s): %s", scen_names[sc], paste(miss_v, collapse = ", ")),
             call. = FALSE)
      }
      if (!terra::compareGeom(r_tmpl, scenarios[[sc]], lyrs = FALSE, stopOnError = FALSE)) {
        stop(sprintf("Raster scenario '%s' does not match template geometry.", scen_names[sc]), call. = FALSE)
      }
    }
    if (is.null(baseline)) baseline <- scen_names[1L]
    if (!(baseline %in% scen_names)) stop(sprintf("Baseline scenario '%s' not found.", baseline), call. = FALSE)

    r_base <- scenarios[[baseline]][[vars]]
    if (is.null(valid_cells)) {
      nr_tot <- terra::nrow(r_base)
      nc_tot <- terra::ncol(r_base)
      r_step <- max(1L, as.integer(floor(chunk_cells / nc_tot)))
      vc_chunks <- list()
      terra::readStart(r_base)
      on.exit(try(terra::readStop(r_base), silent = TRUE), add = TRUE)
      for (r0 in seq(1L, nr_tot, by = r_step)) {
        nrows_c <- min(r_step, nr_tot - r0 + 1L)
        vals_df <- terra::readValues(r_base, row = r0, nrows = nrows_c, dataframe = TRUE)
        ok_c <- stats::complete.cases(vals_df)
        if (any(ok_c)) {
          base_cell0 <- (r0 - 1L) * nc_tot
          vc_chunks[[length(vc_chunks) + 1L]] <- base_cell0 + which(ok_c)
        }
      }
      terra::readStop(r_base)
      valid_cells <- if (length(vc_chunks) > 0L) unlist(vc_chunks, use.names = FALSE) else integer(0)
    } else {
      if (any(valid_cells > terra::ncell(r_tmpl))) stop("Out-of-grid valid_cells.")
      valid_cells <- as.integer(valid_cells)
    }
    ext_v <- as.vector(terra::ext(r_tmpl))
    ar_info <- .fesm_raster_cell_areas_km2(r_tmpl, valid_cells = valid_cells, context = "Projection template SpatRaster")
    grid_meta <- list(
      nrow               = terra::nrow(r_tmpl),
      ncol               = terra::ncol(r_tmpl),
      ext                = ext_v,
      crs                = terra::crs(r_tmpl),
      valid_cells        = valid_cells,
      cell_area_km2      = ar_info$mean_km2,
      cell_area_vec_km2  = ar_info$vec,
      mean_cell_area_km2 = ar_info$mean_km2,
      area_mode          = ar_info$area_mode
    )
  }

  if (input_mode != "raster" && any(valid_cells > n_total_cells)) stop("Out-of-grid valid_cells.")
  if (is.null(baseline)) baseline <- scen_names[1L]
  if (!(baseline %in% scen_names)) {
    stop(sprintf("Baseline scenario '%s' not found in scenarios.", baseline), call. = FALSE)
  }
  list(
    input_mode  = input_mode,
    scen_names  = scen_names,
    n_scen      = length(scen_names),
    baseline    = baseline,
    base_idx    = match(baseline, scen_names),
    valid_cells = valid_cells,
    n_valid     = length(valid_cells),
    grid_meta   = grid_meta
  )
}

# Internal helper (C5): resolve reporting masks aligned to 1..n_valid
.proj_resolve_masks <- function(reporting_masks, input_mode, valid_cells, n_valid) {
  mask_list <- list(Domain = rep(TRUE, n_valid))
  if (!is.null(reporting_masks)) {
    for (mn in names(reporting_masks)) {
      m <- reporting_masks[[mn]]
      if (inherits(m, "SpatRaster")) {
        if (!(input_mode %in% c("raster", "study_bundle"))) stop("SpatRaster `reporting_masks` require SpatRaster `scenarios`.", call. = FALSE)
        mv <- terra::extract(m, valid_cells)[, 1L]
        mask_list[[mn]] <- !is.na(mv) & (mv != 0)
      } else {
        ml <- as.logical(m)
        if (length(ml) != n_valid) {
          stop(sprintf("Reporting mask '%s' has length %d, expected %d.", mn, length(ml), n_valid),
               call. = FALSE)
        }
        ml[is.na(ml)] <- FALSE
        mask_list[[mn]] <- ml
      }
    }
  }
  mask_list
}

# Internal helper (C5): resolve per-cell km^2 area vector
.proj_resolve_cell_areas <- function(cell_area_km2, grid_meta, n_valid) {
  if (!is.null(cell_area_km2)) {
    if (length(cell_area_km2) == 1L) {
      cell_area_v <- rep(as.numeric(cell_area_km2), n_valid)
    } else if (length(cell_area_km2) == n_valid) {
      cell_area_v <- as.numeric(cell_area_km2)
    } else {
      stop(sprintf("`cell_area_km2` must have length 1 or %d (n_valid), got %d.", n_valid, length(cell_area_km2)),
           call. = FALSE)
    }
  } else if (!is.null(grid_meta) && !is.null(grid_meta$cell_area_vec_km2) && length(grid_meta$cell_area_vec_km2) == n_valid) {
    cell_area_v <- as.numeric(grid_meta$cell_area_vec_km2)
  } else if (!is.null(grid_meta) && !is.null(grid_meta$cell_area_km2) && is.finite(grid_meta$cell_area_km2)) {
    cell_area_v <- rep(as.numeric(grid_meta$cell_area_km2), n_valid)
  } else {
    cell_area_v <- rep(1.0, n_valid)
  }
  cell_area_v[!is.finite(cell_area_v) | cell_area_v < 0] <- 0.0
  cell_area_v
}

# Internal helper (C5): initialize streaming SRC count and km^2 accumulators
.proj_init_src_acc <- function(reg_names, scen_names, mask_names) {
  z <- array(0.0, dim = c(length(reg_names), length(scen_names), length(mask_names)),
             dimnames = list(reg_names, scen_names, mask_names))
  list(
    n_valid = z, n_cur = z, n_fut_full = z, n_fut_nod = z,
    gain = z, loss = z, masked_cur = z, masked_dom = z,
    area_cur = z, area_fut_full = z, area_fut_nod = z, area_gain = z, area_loss = z
  )
}

# Internal helper (C5): assemble exact streaming SRC summary data.frame
.proj_finalize_src_df <- function(acc, species_id, reg_names, scen_names, mask_names) {
  src_rows <- list()
  for (ri in seq_along(reg_names)) {
    for (si in seq_along(scen_names)) {
      for (mi in seq_along(mask_names)) {
        nv  <- acc$n_valid[ri, si, mi];    nc  <- acc$n_cur[ri, si, mi]
        nff <- acc$n_fut_full[ri, si, mi]; nfn <- acc$n_fut_nod[ri, si, mi]
        gn  <- acc$gain[ri, si, mi];       ls  <- acc$loss[ri, si, mi]
        mc  <- acc$masked_cur[ri, si, mi]; md  <- acc$masked_dom[ri, si, mi]
        ac  <- acc$area_cur[ri, si, mi];   aff <- acc$area_fut_full[ri, si, mi]
        afn <- acc$area_fut_nod[ri, si, mi]; ag <- acc$area_gain[ri, si, mi]; al <- acc$area_loss[ri, si, mi]

        src_rows[[length(src_rows) + 1L]] <- data.frame(
          species               = species_id,
          regime                = reg_names[ri],
          scenario              = scen_names[si],
          scale                 = mask_names[mi],
          N_Valid               = nv,
          N_Cur                 = nc,
          N_Fut_FullDisp        = nff,
          N_Fut_NoDisp          = nfn,
          Gain                  = gn,
          Loss                  = ls,
          PercLoss              = if (nc > 0) 100 * ls / nc else NA_real_,
          PercGain              = if (nc > 0) 100 * gn / nc else NA_real_,
          SRC_FullDisp          = if (nc > 0) 100 * (nff - nc) / nc else NA_real_,
          SRC_NoDisp            = if (nc > 0) 100 * (nfn - nc) / nc else NA_real_,
          Area_Cur_km2          = ac,
          Area_Fut_FullDisp_km2 = aff,
          Area_Fut_NoDisp_km2   = afn,
          Gain_km2              = ag,
          Loss_km2              = al,
          PercLoss_km2          = if (ac > 0) 100 * al / ac else NA_real_,
          PercGain_km2          = if (ac > 0) 100 * ag / ac else NA_real_,
          SRC_FullDisp_km2      = if (ac > 0) 100 * (aff - ac) / ac else NA_real_,
          SRC_NoDisp_km2        = if (ac > 0) 100 * (afn - ac) / ac else NA_real_,
          Pct_Masked_In_Cur     = if (nc > 0) 100 * mc / nc else NA_real_,
          Pct_Masked_Domain     = if (nv > 0) 100 * md / nv else NA_real_,
          stringsAsFactors      = FALSE
        )
      }
    }
  }
  do.call(rbind, src_rows)
}

# Internal helper (C5): write finalized bit-packed shards to disk
.proj_write_shards <- function(shards_bin, shards_mask, shard_dir, species_id,
                               sp_safe, reg_names, reg_safe_map, scen_names,
                               sc_safe_map, save_novelty_mask, ranges, masks) {
  st_rows <- list()
  for (rg in reg_names) {
    for (sc in scen_names) {
      p_bin <- file.path(shard_dir, sprintf("%s__%s__%s.shard", sp_safe, reg_safe_map[[rg]], sc_safe_map[[sc]]))
      expected <- ranges[[rg]][[sc]]
      saved <- .publish_shard(shards_bin[[rg]][[sc]], expected, p_bin)
      mask <- list(count = NA_integer_, sha256 = NA_character_)
      p_msk <- NA_character_
      if (isTRUE(save_novelty_mask)) {
        p_msk <- file.path(shard_dir, sprintf("%s__%s__%s.mask.shard", sp_safe, reg_safe_map[[rg]], sc_safe_map[[sc]]))
        mask <- .publish_shard(shards_mask[[rg]][[sc]], masks[[rg]][[sc]], p_msk)
      }
      st_rows[[length(st_rows) + 1L]] <- data.frame(
        species = species_id, regime = rg, scenario = sc,
        shard_path = p_bin, mask_shard_path = p_msk, n_valid = length(expected),
        shard_bytes = length(shards_bin[[rg]][[sc]]),
        shard_count = saved$count, shard_sha256 = saved$sha256,
        mask_count = mask$count, mask_sha256 = mask$sha256, stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, st_rows)
}

#' Unified Row-Chunked Exact Multi-Scenario Projection & Streaming `Shape` Novelty
#'
#' Projects a fitted `"esm_fit"` (any of the seven compiled algorithms) or
#' `"esm_ensemble"` across any number of scenarios (in-memory predictor matrices,
#' scenario `data.frame` lists, or out-of-core `terra::SpatRaster` stacks)
#' through a single unified row-chunked streaming engine. Combines exact C++17
#' OpenMP prediction (`bivrfexact` for `"rf"`, `fastesm` compiled bundles for
#' `"glm"`/`"gam"`/`"ann"`/`"gbm"`/`"maxnet"`/`"sre"`, and consensus
#' combination for `"esm_ensemble"`), baseline-referenced C++17 KD-tree `Shape`
#' novelty (`esm_calc_shape()`), unseen categorical level sanitization,
#' multi-regime binarization, streaming multi-scale `SRC` accounting, and
#' optional bit-packed `esm_cube` shard export.
#'
#' @param fit An `"esm_fit"` object from [esm_fit()] or an `"esm_ensemble"`
#'   object from [esm_ensemble()].
#' @param scenarios Environmental scenario inputs in one of three formats:
#'   1. Named list of predictor matrices (`var_mats`: `n_cells x n_scenarios`
#'      per predictor in `fit$vars`),
#'   2. Named list of scenario `data.frame`s (one per scenario, all same `nrow`),
#'   3. Named list of `terra::SpatRaster` stacks (one per scenario, aligned grid).
#' @param eval Optional `"esm_eval"` object supplying `[0, 1]` binarization
#'   thresholds.
#' @param baseline Character name of the baseline/current scenario (defaults to
#'   the first scenario name).
#' @param regimes Optional named list of binarization regimes, each a list with
#'   `threshold` (numeric on `[0, 1]` or threshold name in `eval$thresholds`)
#'   and `shape_cutoff` (numeric novelty threshold, or `Inf` for untruncated).
#'   Defaults to `Opt_Shape100`, `Opt_Shape50`, `Opt_Untrunc`, `MSSS_Shape100`
#'   when `eval` is provided.
#' @param scale Continuous suitability scale multiplier: `1.0` (default,
#'   canonical `[0, 1]`) or `1000.0` (`biomod2`/`ecospat` scale). Stored `[0, 1]`
#'   thresholds are multiplied by `scale` consistently so binary classifications
#'   are invariant to `scale`.
#' @param mask_baseline Logical; if `FALSE` (default), the baseline scenario is
#'   never novelty-masked regardless of `shape_cutoff`.
#' @param chunk_cells Target number of grid cells per streaming chunk
#'   (default `100000L`).
#' @param valid_cells Optional 1-based integer vector of valid domain cell
#'   indices (for `SpatRaster` alignment across species into a shared
#'   `esm_cube`). If `NULL` on `SpatRaster` input, all cells non-NA in the
#'   baseline raster are used automatically.
#' @param reporting_masks Optional named list of logical vectors (length
#'   `n_valid_cells`) or single-layer `terra::SpatRaster` masks (`TRUE`/`1` =
#'   inside mask) for simultaneous multi-scale streaming `SRC` reporting.
#' @param shard_dir Optional directory path to write per-taxon bit-packed
#'   shards during streaming (requires `species_id`). Each closed file is
#'   checked against the ordered range or novelty decisions before publication.
#'   The shard table records valid cells, byte length, set bits and SHA-256
#'   checksums for verification by [esm_cube_merge()].
#' @param raster_out_dir Optional directory path for bounded-memory chunked
#'   GeoTIFF streaming (`terra::writeStart()`) when `scenarios` is a list of
#'   `terra::SpatRaster` stacks.
#' @param write_suitability Logical; write multi-scenario suitability GeoTIFF
#'   when `raster_out_dir` is supplied (default `TRUE`).
#' @param write_sd Logical; write multi-scenario between-pair/algorithm SD
#'   GeoTIFF when `raster_out_dir` is supplied (default `FALSE`; forces
#'   `return_sd = TRUE`).
#' @param write_shape Logical; write multi-scenario `Shape` novelty GeoTIFF
#'   when `raster_out_dir` is supplied (default `FALSE`).
#' @param overwrite Logical; overwrite existing GeoTIFF files inside
#'   `raster_out_dir` (default `FALSE`).
#' @param wopt Optional list of write options passed to `terra::writeStart()`.
#' @param cell_area_km2 Optional numeric scalar or length-`n_valid` vector of
#'   cell areas in \eqn{\text{km}^2} for area-weighted SRC columns when
#'   `scenarios` is non-raster (`var_mats`/`df_list`). Automatically derived
#'   per cell (`grid_meta$cell_area_vec_km2`) for `SpatRaster` inputs.
#' @param species_id Character species identifier used for shard/raster file
#'   naming and `src_summary$species` (default `"taxon_1"`).
#' @param save_novelty_mask Logical; if `TRUE` and `shard_dir` is set, also
#'   writes per-taxon novelty-mask bit shards (`masked_*.shard`, default `FALSE`).
#' @param return_matrices Logical; if `TRUE` (default when both `shard_dir` and
#'   `raster_out_dir` are `NULL`), retains `$suitability`, `$shape`, and
#'   `$binary` matrices in memory.
#' @param check_ranges Logical; if `TRUE` (default), warns if baseline transfer
#'   predictors show a severe unit/range mismatch against `fit$cal_ranges`.
#' @param engine Execution engine passed to `bivrfexact::predict_biv_esm()`:
#'   `"auto"` (default), `"sparse"`, or `"direct"`.
#' @param agg Ensemble aggregation mode for `"esm_fit"` bundles: `"mean"`
#'   (default; exact weighted ensemble mean), `"committee"` (weighted pair-vote
#'   proportion), or `"median"` (exact C++17 OpenMP weighted median). Pair votes
#'   use the retained pair weights. In contrast, `biomod2::EMca` and
#'   `esm_ensemble(method = "committee")` average binary votes without weights.
#'   For an `esm_ensemble`, its stored method governs aggregation; non-default
#'   `agg` or non-NULL `pair_thresholds` are ignored with a warning.
#' @param pair_thresholds Optional scalar or per-retained-model numeric
#'   threshold vector on the canonical `[0, 1]` scale used when
#'   `agg = "committee"`. These thresholds always use `[0, 1]`, whereas
#'   [bivrfexact::predict_biv_esm()] expects thresholds in its output `scale` units.
#' @param return_sd Logical; if `TRUE`, computes streaming exact weighted
#'   between-pair (or between-algorithm for `"esm_ensemble"`) standard deviation
#'   (`$suitability_sd`, on `scale` units) (default `FALSE`).
#' @param n_threads Integer OpenMP threads for prediction and `Shape` KD-tree
#'   (default `1L`).
#' @param clamp Extrapolation clamping mode for transfer projections:
#'   `"none"` (default; preserves exact `v1.0.x` stored learner semantics, where
#'   `maxnet` honours its stored `algo_args$clamp`), `"univariate"` (clips a
#'   prediction-only copy of continuous predictors to calibration `[min, max]`
#'   from `fit$cal_ranges`, leaving raw transfer values untouched for
#'   `esm_calc_shape()` and `.check_baseline_ranges()`; `rf`/`gbm` are
#'   mathematically unchanged and `sre` is explicitly exempt to prevent
#'   `0 -> 1` boundary flips at `quant = 0`), or `"unconstrained"` (does not
#'   clip inputs and explicitly disables `maxnet`'s internal feature-level
#'   clamping across compiled and native fallback paths).
#'
#' @details
#' **Per-learner clamping semantics (Pinilla-Buitrago et al., 2026):**
#' - `rf`, `gbm`: tree leaves are constant beyond outer split thresholds, so
#'   `clamp = "univariate"` is a mathematical no-op (`Delta = 0`).
#' - `sre`: Surface Range Envelopes are exempt from univariate input clipping
#'   so out-of-range cells cannot land on a `quant = 0` presence extreme and
#'   flip from `0` to `1`.
#' - `glm`, `gam`, `ann`, `mars`, `svm`: `"none"` and `"unconstrained"`
#'   extrapolate freely; `"univariate"` bounds continuous inputs to calibration
#'   `[min, max]`.
#' - `maxnet`: `"none"` retains stored `algo_args$clamp` (default `TRUE`,
#'   feature-level); `"univariate"` clips continuous inputs (which differs from
#'   feature-level clamping on quadratic/product features); `"unconstrained"`
#'   disables both input and internal feature clamping.
#' - **Novelty invariance:** `esm_calc_shape()` and `Opt_Shape100`/`Opt_Shape50`
#'   novelty masks are always computed on unclipped raw transfer predictors and
#'   are strictly identical across all `clamp` modes.
#'
#' @param rf_budget_mb Optional per-worker RF prediction allowance in MiB.
#'   Automatic mean predictions use the adaptive batch predictor. Other RF
#'   settings retain their aggregation rules with exact direct traversal.
#' @param include_offset For a point-process fit, include the numeric
#'   `log_effort_offset` column, matrix or raster layer supplied for the
#'   projection scenarios. Defaults to the fit's setting, which is
#'   `FALSE` by default. Evaluation thresholds must use the same setting.
#' @return An object of class `"esm_projection"` containing `$src_summary`,
#'   `$regimes`, `$scenarios`, `$baseline`, `$scale`, `$grid_meta`,
#'   `$shard_table`, `$rasters`, `$raster_files`, optional `$suitability`,
#'   optional `$suitability_sd`, `$shape`, `$binary`, `$range_warnings`, and
#'   `$provenance`. Non-probability fits require explicit regimes or thresholds
#'   from an evaluation with the same `prediction_scale`.
#' @references
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming
#' limitations of modelling rare species by using ensembles of small models.
#' *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#'
#' Velazco, S. J. E., Rose, M. B., De Marco, P., Regan, H. M. & Franklin, J.
#' (2024). How far can I extrapolate my species distribution model? Exploring
#' shape, a novel method. *Ecography*, 2024(3), e06992.
#' <https://doi.org/10.1111/ecog.06992>.
#'
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#'
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#' @export
esm_project <- function(fit,
                        scenarios,
                        eval = NULL,
                        baseline = NULL,
                        regimes = NULL,
                        scale = 1.0,
                        mask_baseline = FALSE,
                        chunk_cells = 100000L,
                        valid_cells = NULL,
                        reporting_masks = NULL,
                        shard_dir = NULL,
                        raster_out_dir = NULL,
                        write_suitability = TRUE,
                        write_sd = FALSE,
                        write_shape = FALSE,
                        overwrite = FALSE,
                        wopt = list(),
                        cell_area_km2 = NULL,
                        species_id = "taxon_1",
                        save_novelty_mask = FALSE,
                        return_matrices = is.null(shard_dir) && is.null(raster_out_dir),
                        check_ranges = TRUE,
                        engine = c("auto", "sparse", "direct"),
                        agg = c("mean", "committee", "median"),
                        pair_thresholds = NULL,
                        return_sd = FALSE,
                        n_threads = 1L,
                        clamp = c("none", "univariate", "unconstrained"),
                        include_offset = isTRUE(fit$provenance$algo_args$include_offset),
                        rf_budget_mb = NULL) {
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  if (inherits(fit, "esm_fit") && (isTRUE(fit$provenance$oof_only) || is.null(fit$bundle))) {
    stop("`fit` was created with `oof_only = TRUE` and has no compiled full-data bundle for projection.", call. = FALSE)
  }
  if (!is.list(scenarios) || length(scenarios) == 0L) {
    stop("`scenarios` must be a non-empty named list.", call. = FALSE)
  }
  prediction_scale <- .fesm_fit_prediction_scale(fit)
  include_offset <- .fesm_use_ppm_offset(fit, include_offset)
  engine         <- match.arg(engine)
  agg            <- match.arg(agg)
  if (prediction_scale != "probability" && agg == "committee") {
    stop("Committee aggregation requires probability-scale models. Use mean or median.",
         call. = FALSE)
  }
  clamp          <- match.arg(clamp)
  if (identical(clamp, "univariate")) .fesm_validate_clamp_bounds(fit)
  if (inherits(fit, "esm_ensemble") && (agg != "mean" || !is.null(pair_thresholds))) {
    warning("For an esm_ensemble, agg and pair_thresholds are ignored; its stored method governs aggregation.",
            call. = FALSE)
  }
  scale          <- as.numeric(scale)
  chunk_cells    <- max(1L, as.integer(chunk_cells))
  n_threads      <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  vars           <- fit$vars
  read_vars      <- if (include_offset) union(vars, "log_effort_offset") else vars
  shape_vars     <- colnames(fit$cal_env)
  write_rasters  <- !is.null(raster_out_dir) && nzchar(raster_out_dir)
  do_write_suit  <- write_rasters && isTRUE(write_suitability)
  do_write_sd    <- write_rasters && isTRUE(write_sd)
  do_write_shape <- write_rasters && isTRUE(write_shape)
  if (do_write_sd) return_sd <- TRUE

  p_thr_01 <- pair_thresholds
  if (identical(agg, "committee") && is.null(p_thr_01) && inherits(fit, "esm_fit")) {
    if (!is.null(fit$pair_weights) && "thr_msss" %in% names(fit$pair_weights)) {
      pt <- fit$pair_weights$thr_msss[!is.na(fit$pair_weights$retained) & fit$pair_weights$retained]
      if (!is.null(fit$bundle) && length(pt) == fit$bundle$n_models && all(is.finite(pt))) {
        p_thr_01 <- pt
      }
    }
    if (is.null(p_thr_01)) p_thr_01 <- 0.5
  }

  reg_specs <- .resolve_regimes(regimes, eval = eval, prediction_scale = prediction_scale,
                                include_offset = include_offset)
  reg_names <- names(reg_specs)

  if (!is.null(valid_cells) && (!is.numeric(valid_cells) || any(!is.finite(valid_cells)) ||
      any(valid_cells < 1 | valid_cells != floor(valid_cells)) || anyDuplicated(valid_cells))) {
    stop("Use distinct positive integer valid_cells.")
  }
  parsed      <- .proj_parse_scenarios(scenarios, read_vars, baseline, valid_cells, chunk_cells)
  input_mode  <- parsed$input_mode
  scen_names  <- parsed$scen_names
  n_scen      <- parsed$n_scen
  baseline    <- parsed$baseline
  base_idx    <- parsed$base_idx
  valid_cells <- parsed$valid_cells
  n_valid     <- parsed$n_valid
  grid_meta   <- parsed$grid_meta

  if (write_rasters && !(input_mode %in% c("raster", "study_bundle"))) {
    stop("`raster_out_dir` GeoTIFF streaming requires `scenarios` to be a named list of `terra::SpatRaster` stacks.", call. = FALSE)
  }

  mask_list   <- .proj_resolve_masks(reporting_masks, input_mode, valid_cells, n_valid)
  mask_names  <- names(mask_list)
  cell_area_v <- .proj_resolve_cell_areas(cell_area_km2, grid_meta, n_valid)
  acc         <- .proj_init_src_acc(reg_names, scen_names, mask_names)

  # Optional in-memory matrices
  suit_full    <- if (isTRUE(return_matrices)) matrix(NA_real_, nrow = n_valid, ncol = n_scen, dimnames = list(NULL, scen_names)) else NULL
  suit_sd_full <- if (isTRUE(return_matrices) && isTRUE(return_sd)) matrix(NA_real_, nrow = n_valid, ncol = n_scen, dimnames = list(NULL, scen_names)) else NULL
  shape_full   <- if (isTRUE(return_matrices)) matrix(NA_real_, nrow = n_valid, ncol = n_scen, dimnames = list(NULL, scen_names)) else NULL
  bin_full     <- if (isTRUE(return_matrices)) {
    stats::setNames(lapply(reg_names, function(rg) {
      matrix(NA_integer_, nrow = n_valid, ncol = n_scen, dimnames = list(NULL, scen_names))
    }), reg_names)
  } else NULL

  # Optional bit-packed shard buffers
  use_shards   <- !is.null(shard_dir)
  sp_safe_id   <- if (use_shards || write_rasters) .fesm_safe_artifact_ids(species_id, "species_id")[1L] else NULL
  reg_safe_map <- if (use_shards) stats::setNames(.fesm_safe_artifact_ids(reg_names, "regime"), reg_names) else NULL
  sc_safe_map  <- if (use_shards) stats::setNames(.fesm_safe_artifact_ids(scen_names, "scenario"), scen_names) else NULL
  shards_bin   <- list()
  shards_mask  <- list()
  ranges <- masks <- list()
  if (use_shards) {
    seen <- logical(n_valid)
    if (anyDuplicated(scen_names) || anyDuplicated(reg_names)) stop("Duplicated shard keys.")
    stems <- as.vector(outer(reg_safe_map, sc_safe_map, paste, sep = "__"))
    if (save_novelty_mask) stems <- c(stems, paste0(stems, ".mask"))
    if (anyDuplicated(tolower(stems))) stop("Shard filename collision.")
    dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
    for (rg in reg_names) {
      ranges[[rg]] <- stats::setNames(lapply(scen_names, function(sc) raw(n_valid)), scen_names)
      if (isTRUE(save_novelty_mask)) masks[[rg]] <- ranges[[rg]]
      shards_bin[[rg]] <- stats::setNames(lapply(scen_names, function(sc) esm_shard_alloc(n_valid)), scen_names)
      if (isTRUE(save_novelty_mask)) {
        shards_mask[[rg]] <- stats::setNames(lapply(scen_names, function(sc) esm_shard_alloc(n_valid)), scen_names)
      }
    }
  }

  range_checked  <- FALSE
  rf_batch <- NULL
  adaptive <- FALSE
  if (!is.null(rf_budget_mb) && inherits(fit$bundle, "biv_esm_bundle")) {
    adaptive <- engine == "auto" && agg == "mean" && clamp == "none" &&
      is.null(p_thr_01) && !isTRUE(return_sd)
    if (!adaptive) engine <- "direct"
    rf_batch <- list(budget_mb = rf_budget_mb, adaptive = adaptive,
                     fallback = if (!adaptive) "direct traversal for requested settings")
  }
  range_warnings <- character(0)

  process_chunk <- function(vmat_chunk, valid_pos_1based) {
    m <- length(valid_pos_1based)
    if (m == 0L) return(invisible(NULL))
    if (use_shards) {
      if (anyNA(valid_pos_1based) || any(valid_pos_1based < 1 | valid_pos_1based > n_valid) ||
          anyDuplicated(valid_pos_1based) || any(seen[valid_pos_1based])) {
        stop("Invalid or repeated shard offset.")
      }
      seen[valid_pos_1based] <<- TRUE
    }

    if (isTRUE(check_ranges) && !range_checked) {
      base_vals <- stats::setNames(lapply(vars, function(v) vmat_chunk[[v]][, base_idx]), vars)
      if (any(vapply(base_vals, function(x) is.numeric(x) && any(is.finite(x)), logical(1)))) {
        range_warnings <<- .check_baseline_ranges(fit$cal_ranges, base_vals)
        range_checked <<- TRUE
      }
    }

    san <- .sanitize_chunk_env(vmat_chunk[vars], fit$factor_levels, n_cells = m, n_scen = n_scen)
    vmat_clean  <- san$var_mats
    unseen_mask <- san$unseen_mask

    if (adaptive) {
      batch <- bivrfexact::bivrfexact_predict_batch(
        fit$bundle, vmat_clean, budget_mb = rf_budget_mb, workers = 1L, n_threads = n_threads
      )
      pr_obj <- batch$predictions
      rf_batch$max_imos_mb <<- max(rf_batch$max_imos_mb, batch$plan$imos_mem_mb)
      rf_batch$max_chunk <<- max(rf_batch$max_chunk, batch$plan$rf_chunk)
      reasons <- batch$stats$fallback_reason
      rf_batch$fallback <<- unique(c(rf_batch$fallback, reasons[!is.na(reasons)]))
    } else {
      pr_obj <- .fesm_predict_any_chunk(
        fit = fit, env_data = vmat_clean, engine = engine, n_threads = n_threads,
        agg = agg, pair_thresholds = p_thr_01, return_sd = isTRUE(return_sd),
        clamp = clamp
      )
    }
    if (isTRUE(return_sd)) {
      suit_01 <- pr_obj$predictions
      sd_01   <- pr_obj$sd
      if (!is.matrix(sd_01)) sd_01 <- matrix(sd_01, nrow = m, ncol = n_scen)
      colnames(sd_01) <- scen_names
      if (any(unseen_mask)) sd_01[unseen_mask] <- NA_real_
    } else {
      suit_01 <- pr_obj
      sd_01   <- NULL
    }
    if (!is.matrix(suit_01)) suit_01 <- matrix(suit_01, nrow = m, ncol = n_scen)
    colnames(suit_01) <- scen_names
    if (any(unseen_mask)) suit_01[unseen_mask] <- NA_real_
    if (include_offset) {
      offset <- vmat_chunk[["log_effort_offset"]]
      suit_01 <- .fesm_apply_ppm_offset(suit_01, offset)
      if (!is.null(sd_01)) sd_01 <- .fesm_apply_ppm_offset(sd_01, offset, positive = FALSE)
    }

    if (length(shape_vars) > 0L) {
      sh_c <- esm_calc_shape(
        cal_mat = fit$cal_env, proj_mat = vmat_clean[shape_vars],
        n_threads = n_threads, cache_env = fit$shape_cache_env
      )
      if (!is.matrix(sh_c)) sh_c <- matrix(sh_c, nrow = m, ncol = n_scen)
    } else {
      sh_c <- matrix(0.0, nrow = m, ncol = n_scen)
    }
    colnames(sh_c) <- scen_names
    if (any(unseen_mask)) sh_c[unseen_mask] <- Inf

    if (isTRUE(return_matrices)) {
      suit_full[valid_pos_1based, ]  <<- suit_01 * scale
      if (!is.null(sd_01)) suit_sd_full[valid_pos_1based, ] <<- sd_01 * scale
      shape_full[valid_pos_1based, ] <<- sh_c
    }

    offset0 <- valid_pos_1based[1L] - 1L
    is_contiguous <- (m == 1L) || all(diff(valid_pos_1based) == 1L)

    for (ri in seq_along(reg_names)) {
      rg      <- reg_names[ri]
      thr_sc  <- reg_specs[[rg]]$threshold * scale
      cut     <- reg_specs[[rg]]$shape_cutoff
      suit_sc <- suit_01 * scale

      p_base <- suit_sc[, base_idx]
      b0 <- ifelse(is.finite(p_base), as.integer(p_base >= thr_sc), NA_integer_)
      if (isTRUE(mask_baseline) && is.finite(cut)) {
        m0 <- is.finite(p_base) & (!is.finite(sh_c[, base_idx]) | sh_c[, base_idx] > cut)
        b0[m0] <- 0L
      }

      bin_mat_c <- matrix(NA_integer_, nrow = m, ncol = n_scen)
      for (si in seq_len(n_scen)) {
        ps  <- suit_sc[, si]
        shs <- sh_c[, si]
        apply_mask <- is.finite(cut) && (!(si == base_idx) || isTRUE(mask_baseline))
        env_fin <- is.finite(ps) | unseen_mask[, si]
        is_m <- if (apply_mask) (env_fin & (!is.finite(shs) | shs > cut)) | unseen_mask[, si] else unseen_mask[, si]
        bs <- ifelse(is.finite(ps), as.integer(ps >= thr_sc), NA_integer_)
        if (any(is_m)) bs[is_m] <- 0L
        bin_mat_c[, si] <- bs

        if (use_shards) {
          sc_nm <- scen_names[si]
          # Derive the oracle from the source columns, before calling the native packer.
          finite <- is.finite(ps)
          excluded <- unseen_mask[, si]
          if (is.finite(cut) && (si != base_idx || isTRUE(mask_baseline))) {
            excluded <- excluded | (finite & (!is.finite(shs) | shs > cut))
          }
          present <- finite & !excluded & ps >= thr_sc
          ranges[[rg]][[sc_nm]][valid_pos_1based] <<- as.raw(present)
          if (isTRUE(save_novelty_mask)) {
            masks[[rg]][[sc_nm]][valid_pos_1based] <<- as.raw(excluded)
          }
          if (is_contiguous) {
            shards_bin[[rg]][[sc_nm]] <<- esm_shard_fill_chunk(shards_bin[[rg]][[sc_nm]], bs, offset0)
            if (isTRUE(save_novelty_mask)) {
              shards_mask[[rg]][[sc_nm]] <<- esm_shard_fill_chunk(shards_mask[[rg]][[sc_nm]], as.integer(is_m), offset0)
            }
          } else {
            for (ii in seq_len(m)) {
              shards_bin[[rg]][[sc_nm]] <<- esm_shard_fill_chunk(shards_bin[[rg]][[sc_nm]], bs[ii], valid_pos_1based[ii] - 1L)
              if (isTRUE(save_novelty_mask)) {
                shards_mask[[rg]][[sc_nm]] <<- esm_shard_fill_chunk(shards_mask[[rg]][[sc_nm]], as.integer(is_m[ii]), valid_pos_1based[ii] - 1L)
              }
            }
          }
        }

        for (mi in seq_along(mask_names)) {
          in_m <- mask_list[[mi]][valid_pos_1based]
          if (!any(in_m)) next
          b0_m <- b0[in_m]; bs_m <- bs[in_m]; im_m <- is_m[in_m]
          ef_m <- env_fin[in_m]; aw_m <- cell_area_v[valid_pos_1based[in_m]]
          is_cur      <- !is.na(b0_m) & (b0_m == 1L)
          is_fut_full <- !is.na(bs_m) & (bs_m == 1L)
          is_fut_nod  <- is_cur & is_fut_full
          is_gain     <- !is.na(b0_m) & (b0_m == 0L) & is_fut_full
          is_loss     <- is_cur & !is.na(bs_m) & (bs_m == 0L)

          acc$n_valid[ri, si, mi]       <<- acc$n_valid[ri, si, mi]       + sum(ef_m, na.rm = TRUE)
          acc$n_cur[ri, si, mi]         <<- acc$n_cur[ri, si, mi]         + sum(is_cur)
          acc$n_fut_full[ri, si, mi]    <<- acc$n_fut_full[ri, si, mi]    + sum(is_fut_full)
          acc$n_fut_nod[ri, si, mi]     <<- acc$n_fut_nod[ri, si, mi]     + sum(is_fut_nod)
          acc$gain[ri, si, mi]          <<- acc$gain[ri, si, mi]          + sum(is_gain)
          acc$loss[ri, si, mi]          <<- acc$loss[ri, si, mi]          + sum(is_loss)
          acc$masked_cur[ri, si, mi]    <<- acc$masked_cur[ri, si, mi]    + sum(is_cur & !is.na(im_m) & im_m)
          acc$masked_dom[ri, si, mi]    <<- acc$masked_dom[ri, si, mi]    + sum(im_m, na.rm = TRUE)
          acc$area_cur[ri, si, mi]      <<- acc$area_cur[ri, si, mi]      + sum(aw_m[is_cur])
          acc$area_fut_full[ri, si, mi] <<- acc$area_fut_full[ri, si, mi] + sum(aw_m[is_fut_full])
          acc$area_fut_nod[ri, si, mi]  <<- acc$area_fut_nod[ri, si, mi]  + sum(aw_m[is_fut_nod])
          acc$area_gain[ri, si, mi]     <<- acc$area_gain[ri, si, mi]     + sum(aw_m[is_gain])
          acc$area_loss[ri, si, mi]     <<- acc$area_loss[ri, si, mi]     + sum(aw_m[is_loss])
        }
      }
      if (isTRUE(return_matrices)) bin_full[[rg]][valid_pos_1based, ] <<- bin_mat_c
    }
    invisible(list(suit = suit_01 * scale, sd = if (!is.null(sd_01)) sd_01 * scale else NULL, shape = sh_c))
  }

  out_rasters  <- NULL
  raster_files <- NULL

  if (input_mode %in% c("var_mats", "df_list")) {
    if (n_valid > 0L) {
      for (st in seq(1L, n_valid, by = chunk_cells)) {
        en <- min(n_valid, st + chunk_cells - 1L)
        pos <- st:en
        raw_rows <- valid_cells[pos]
        vmat_c <- stats::setNames(lapply(read_vars, function(v) {
          if (input_mode == "var_mats") {
            sub <- scenarios[[v]][raw_rows, , drop = FALSE]
            colnames(sub) <- scen_names
            sub
          } else {
            is_cat <- v %in% names(fit$factor_levels)
            mat <- do.call(cbind, lapply(seq_len(n_scen), function(si) {
              col <- scenarios[[si]][[v]][raw_rows]
              if (is_cat) as.character(col) else as.numeric(col)
            }))
            colnames(mat) <- scen_names
            mat
          }
        }), read_vars)
        process_chunk(vmat_c, pos)
      }
    }
  } else if (input_mode == "study_bundle") {
    r_suit_out <- NULL; open_suit <- FALSE; f_suit <- NULL
    r_sd_out   <- NULL; open_sd   <- FALSE; f_sd   <- NULL
    r_shape_out <- NULL; open_shape <- FALSE; f_shape <- NULL
    if (write_rasters) {
      dir.create(raster_out_dir, recursive = TRUE, showWarnings = FALSE)
      ext_v <- grid_meta$ext
      r_base1 <- terra::rast(
        nrows = grid_meta$nrow, ncols = grid_meta$ncol,
        xmin = ext_v[1L], xmax = ext_v[2L], ymin = ext_v[3L], ymax = ext_v[4L],
        crs = grid_meta$crs
      )
      if (do_write_suit) {
        f_suit <- file.path(raster_out_dir, sprintf("%s__suitability.tif", sp_safe_id))
        r_suit_out <- terra::rast(r_base1, nlyrs = n_scen); names(r_suit_out) <- scen_names
        terra::writeStart(r_suit_out, filename = f_suit, overwrite = overwrite, wopt = wopt)
        open_suit <- TRUE
        on.exit(if (open_suit) try(terra::writeStop(r_suit_out), silent = TRUE), add = TRUE)
      }
      if (do_write_sd) {
        f_sd <- file.path(raster_out_dir, sprintf("%s__suitability_sd.tif", sp_safe_id))
        r_sd_out <- terra::rast(r_base1, nlyrs = n_scen); names(r_sd_out) <- scen_names
        terra::writeStart(r_sd_out, filename = f_sd, overwrite = overwrite, wopt = wopt)
        open_sd <- TRUE
        on.exit(if (open_sd) try(terra::writeStop(r_sd_out), silent = TRUE), add = TRUE)
      }
      if (do_write_shape) {
        f_shape <- file.path(raster_out_dir, sprintf("%s__shape.tif", sp_safe_id))
        r_shape_out <- terra::rast(r_base1, nlyrs = n_scen); names(r_shape_out) <- scen_names
        terra::writeStart(r_shape_out, filename = f_shape, overwrite = overwrite, wopt = wopt)
        open_shape <- TRUE
        on.exit(if (open_shape) try(terra::writeStop(r_shape_out), silent = TRUE), add = TRUE)
      }
    }

    nr_tot <- grid_meta$nrow; nc_tot <- grid_meta$ncol
    r_step <- max(1L, as.integer(floor(chunk_cells / nc_tot)))
    vc_sorted <- n_valid > 0L && isFALSE(is.unsorted(valid_cells, strictly = FALSE))
    for (r0 in seq(1L, nr_tot, by = r_step)) {
      nrows_c <- min(r_step, nr_tot - r0 + 1L)
      n_blk_cells <- nrows_c * nc_tot
      c_start <- (r0 - 1L) * nc_tot + 1L
      c_end   <- (r0 + nrows_c - 1L) * nc_tot
      if (n_valid == 0L) {
        pos <- integer(0)
      } else if (vc_sorted) {
        lo_i <- findInterval(c_start - 1L, valid_cells) + 1L
        hi_i <- findInterval(c_end, valid_cells)
        pos <- if (lo_i <= hi_i) lo_i:hi_i else integer(0)
      } else {
        pos <- which(valid_cells >= c_start & valid_cells <= c_end)
      }
      if (length(pos) == 0L) {
        if (write_rasters) {
          na_blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen)
          if (do_write_suit)  terra::writeValues(r_suit_out,  na_blk, start = r0, nrows = nrows_c)
          if (do_write_sd)    terra::writeValues(r_sd_out,    na_blk, start = r0, nrows = nrows_c)
          if (do_write_shape) terra::writeValues(r_shape_out, na_blk, start = r0, nrows = nrows_c)
        }
        next
      }
      if (vc_sorted) {
        vmat_c <- .fesm_mmap_bundle_slice_block(scenarios$bundle, read_vars, pos[1L], pos[length(pos)], scen_names)
      } else {
        vmat_c <- stats::setNames(lapply(read_vars, function(v) {
          item <- scenarios$bundle$items[[v]]
          if (inherits(item, "fesm_mmap_matrix")) {
            xp <- .fesm_mmap_open_matrix(item)
            sub <- mmap_matrix_read_rows_cpp(xp, as.integer(pos))
          } else {
            sub <- item[pos, , drop = FALSE]
          }
          colnames(sub) <- scen_names
          sub
        }), read_vars)
      }
      chk_res <- process_chunk(vmat_c, pos)

      if (write_rasters) {
        rel_idx <- valid_cells[pos] - c_start + 1L
        if (do_write_suit)  { blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen); blk[rel_idx, ] <- chk_res$suit;  terra::writeValues(r_suit_out,  blk, start = r0, nrows = nrows_c) }
        if (do_write_sd)    { blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen); blk[rel_idx, ] <- chk_res$sd;    terra::writeValues(r_sd_out,    blk, start = r0, nrows = nrows_c) }
        if (do_write_shape) { blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen); blk[rel_idx, ] <- chk_res$shape; terra::writeValues(r_shape_out, blk, start = r0, nrows = nrows_c) }
      }
    }

    if (write_rasters) {
      out_rasters <- list(); raster_files <- list()
      if (open_suit)  { terra::writeStop(r_suit_out);  open_suit  <- FALSE; out_rasters$suitability    <- terra::rast(f_suit);  raster_files$suitability    <- normalizePath(f_suit,  winslash = "/", mustWork = FALSE) }
      if (open_sd)    { terra::writeStop(r_sd_out);    open_sd    <- FALSE; out_rasters$suitability_sd <- terra::rast(f_sd);    raster_files$suitability_sd <- normalizePath(f_sd,    winslash = "/", mustWork = FALSE) }
      if (open_shape) { terra::writeStop(r_shape_out); open_shape <- FALSE; out_rasters$shape          <- terra::rast(f_shape); raster_files$shape          <- normalizePath(f_shape, winslash = "/", mustWork = FALSE) }
    }
  } else {
    r_subs <- stats::setNames(lapply(scen_names, function(sc) scenarios[[sc]][[read_vars]]), scen_names)
    for (sc in scen_names) terra::readStart(r_subs[[sc]])
    on.exit({ for (sc in scen_names) try(terra::readStop(r_subs[[sc]]), silent = TRUE) }, add = TRUE)

    r_suit_out <- NULL; open_suit <- FALSE; f_suit <- NULL
    r_sd_out   <- NULL; open_sd   <- FALSE; f_sd   <- NULL
    r_shape_out <- NULL; open_shape <- FALSE; f_shape <- NULL
    if (write_rasters) {
      dir.create(raster_out_dir, recursive = TRUE, showWarnings = FALSE)
      r_base1 <- scenarios[[1L]][[1L]]
      if (do_write_suit) {
        f_suit <- file.path(raster_out_dir, sprintf("%s__suitability.tif", sp_safe_id))
        r_suit_out <- terra::rast(r_base1, nlyrs = n_scen); names(r_suit_out) <- scen_names
        terra::writeStart(r_suit_out, filename = f_suit, overwrite = overwrite, wopt = wopt)
        open_suit <- TRUE
        on.exit(if (open_suit) try(terra::writeStop(r_suit_out), silent = TRUE), add = TRUE)
      }
      if (do_write_sd) {
        f_sd <- file.path(raster_out_dir, sprintf("%s__suitability_sd.tif", sp_safe_id))
        r_sd_out <- terra::rast(r_base1, nlyrs = n_scen); names(r_sd_out) <- scen_names
        terra::writeStart(r_sd_out, filename = f_sd, overwrite = overwrite, wopt = wopt)
        open_sd <- TRUE
        on.exit(if (open_sd) try(terra::writeStop(r_sd_out), silent = TRUE), add = TRUE)
      }
      if (do_write_shape) {
        f_shape <- file.path(raster_out_dir, sprintf("%s__shape.tif", sp_safe_id))
        r_shape_out <- terra::rast(r_base1, nlyrs = n_scen); names(r_shape_out) <- scen_names
        terra::writeStart(r_shape_out, filename = f_shape, overwrite = overwrite, wopt = wopt)
        open_shape <- TRUE
        on.exit(if (open_shape) try(terra::writeStop(r_shape_out), silent = TRUE), add = TRUE)
      }
    }

    nr_tot <- grid_meta$nrow; nc_tot <- grid_meta$ncol
    r_step <- max(1L, as.integer(floor(chunk_cells / nc_tot)))
    vc_sorted <- n_valid > 0L && isFALSE(is.unsorted(valid_cells, strictly = FALSE))
    for (r0 in seq(1L, nr_tot, by = r_step)) {
      nrows_c <- min(r_step, nr_tot - r0 + 1L)
      n_blk_cells <- nrows_c * nc_tot
      c_start <- (r0 - 1L) * nc_tot + 1L
      c_end   <- (r0 + nrows_c - 1L) * nc_tot
      if (n_valid == 0L) {
        pos <- integer(0)
      } else if (vc_sorted) {
        lo_i <- findInterval(c_start - 1L, valid_cells) + 1L
        hi_i <- findInterval(c_end, valid_cells)
        pos <- if (lo_i <= hi_i) lo_i:hi_i else integer(0)
      } else {
        pos <- which(valid_cells >= c_start & valid_cells <= c_end)
      }
      if (length(pos) == 0L) {
        if (write_rasters) {
          na_blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen)
          if (do_write_suit)  terra::writeValues(r_suit_out,  na_blk, start = r0, nrows = nrows_c)
          if (do_write_sd)    terra::writeValues(r_sd_out,    na_blk, start = r0, nrows = nrows_c)
          if (do_write_shape) terra::writeValues(r_shape_out, na_blk, start = r0, nrows = nrows_c)
        }
        next
      }
      rel_idx <- valid_cells[pos] - c_start + 1L
      df_c_list <- lapply(scen_names, function(sc) {
        terra::readValues(r_subs[[sc]], row = r0, nrows = nrows_c, dataframe = TRUE)[rel_idx, read_vars, drop = FALSE]
      })
      vmat_c <- stats::setNames(lapply(read_vars, function(v) {
        is_cat <- v %in% names(fit$factor_levels)
        mat <- do.call(cbind, lapply(seq_len(n_scen), function(si) {
          col <- df_c_list[[si]][[v]]
          if (is_cat) as.character(col) else as.numeric(col)
        }))
        colnames(mat) <- scen_names
        mat
      }), read_vars)
      chk_res <- process_chunk(vmat_c, pos)

      if (write_rasters) {
        if (do_write_suit)  { blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen); blk[rel_idx, ] <- chk_res$suit;  terra::writeValues(r_suit_out,  blk, start = r0, nrows = nrows_c) }
        if (do_write_sd)    { blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen); blk[rel_idx, ] <- chk_res$sd;    terra::writeValues(r_sd_out,    blk, start = r0, nrows = nrows_c) }
        if (do_write_shape) { blk <- matrix(NA_real_, nrow = n_blk_cells, ncol = n_scen); blk[rel_idx, ] <- chk_res$shape; terra::writeValues(r_shape_out, blk, start = r0, nrows = nrows_c) }
      }
    }

    if (write_rasters) {
      out_rasters <- list(); raster_files <- list()
      if (open_suit)  { terra::writeStop(r_suit_out);  open_suit  <- FALSE; out_rasters$suitability    <- terra::rast(f_suit);  raster_files$suitability    <- normalizePath(f_suit,  winslash = "/", mustWork = FALSE) }
      if (open_sd)    { terra::writeStop(r_sd_out);    open_sd    <- FALSE; out_rasters$suitability_sd <- terra::rast(f_sd);    raster_files$suitability_sd <- normalizePath(f_sd,    winslash = "/", mustWork = FALSE) }
      if (open_shape) { terra::writeStop(r_shape_out); open_shape <- FALSE; out_rasters$shape          <- terra::rast(f_shape); raster_files$shape          <- normalizePath(f_shape, winslash = "/", mustWork = FALSE) }
    }
    for (sc in scen_names) terra::readStop(r_subs[[sc]])
  }

  shard_table <- if (use_shards) {
    if (!all(seen)) stop("Incomplete valid_cells coverage before shard publication.")
    .proj_write_shards(shards_bin, shards_mask, shard_dir, species_id, sp_safe_id,
                       reg_names, reg_safe_map, scen_names, sc_safe_map, save_novelty_mask,
                       ranges, masks)
  } else NULL

  src_summary <- .proj_finalize_src_df(acc, species_id, reg_names, scen_names, mask_names)

  prov <- list(
    stage           = "project_esm",
    upstream        = list(fit = fit$provenance, eval = if (!is.null(eval)) eval$provenance else NULL),
    prediction_scale = prediction_scale,
    input_mode      = if (identical(input_mode, "study_bundle")) "raster" else input_mode,
    baseline        = baseline,
    scenarios       = scen_names,
    n_scenarios     = n_scen,
    n_valid_cells   = n_valid,
    regimes         = reg_specs,
    scale           = scale,
    mask_baseline   = isTRUE(mask_baseline),
    chunk_cells     = chunk_cells,
    engine          = engine,
    agg             = agg,
    clamp           = clamp,
    return_sd       = isTRUE(return_sd),
    raster_out_dir  = if (write_rasters) normalizePath(raster_out_dir, winslash = "/", mustWork = FALSE) else NULL,
    n_threads       = n_threads,
    reporting_masks = mask_names,
    range_warnings  = range_warnings
  )
  if (!is.null(rf_batch)) prov$rf_batch <- rf_batch
  if (prediction_scale == "intensity") prov$include_offset <- include_offset

  out_proj <- structure(
    list(
      src_summary    = src_summary,
      regimes        = reg_specs,
      scenarios      = scen_names,
      baseline       = baseline,
      scale          = scale,
      grid_meta      = grid_meta,
      shard_table    = shard_table,
      rasters        = out_rasters,
      raster_files   = raster_files,
      prediction_scale = prediction_scale,
      suitability    = suit_full,
      suitability_sd = suit_sd_full,
      shape          = shape_full,
      binary         = bin_full,
      range_warnings = range_warnings,
      provenance     = prov
    ),
    class = "esm_projection"
  )
  .fesm_attach_meta(
    out_proj,
    function_name = "esm_project",
    algorithm     = if (inherits(fit, "esm_ensemble")) fit$algorithms else fit$algorithm,
    engine_used   = engine,
    n_threads     = as.integer(n_threads),
    seed          = NA_integer_,
    weighting     = if (!is.null(fit$provenance$weighting)) fit$provenance$weighting else NA_character_,
    parity_ref    = .fesm_parity_ver(c("bivrfexact", "flexsdm")),
    extra         = list(agg = agg, clamp = clamp, n_scenarios = as.integer(n_scen), scale = scale)
  )
}

#' @export
print.esm_projection <- function(x, ...) {
  cat(sprintf("<esm_projection> %d valid cells x %d scenario(s) | baseline='%s' | scale=%g\n",
              x$provenance$n_valid_cells, length(x$scenarios), x$baseline, x$scale))
  cat(sprintf("  Regimes (%d): %s\n", length(x$regimes), paste(names(x$regimes), collapse = ", ")))
  invisible(x)
}
