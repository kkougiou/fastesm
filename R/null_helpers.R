# Plain-R environmental pools can be serialised and reused by PSOCK workers.
.fesm_null_pack <- function(input) {
  if (inherits(input, "esm_null_pool")) {
    if (!identical(input$version, 1L) || !is.data.frame(input$data)) {
      stop("Unsupported or malformed pre-packed null pool.", call. = FALSE)
    }
    return(input)
  }
  grid <- NULL
  if (inherits(input, "SpatRaster")) {
    extent <- as.vector(terra::ext(input))
    resolution <- terra::res(input)
    n_cells_tot <- as.integer(terra::ncell(input))
    values <- as.data.frame(input, na.rm = FALSE)
    # Drop only pure-ocean all-NA cells (preserving per-variable finite support per A12)
    # and eliminate duplicate grid$vals storage!
    any_present <- if (ncol(values) > 0L) {
      Reduce(`|`, lapply(values, function(col) !is.na(col)))
    } else {
      rep(TRUE, n_cells_tot)
    }
    keep_cells <- which(any_present)
    coordinates <- terra::xyFromCell(input, keep_cells)
    data <- data.frame(
      x = coordinates[, 1L],
      y = coordinates[, 2L],
      values[keep_cells, , drop = FALSE],
      check.names = FALSE
    )
    rownames(data) <- NULL
    grid <- list(
      nr = as.integer(terra::nrow(input)), nc = as.integer(terra::ncol(input)),
      xmin = unname(extent["xmin"]), xmax = unname(extent["xmax"]),
      ymin = unname(extent["ymin"]), ymax = unname(extent["ymax"]),
      rx = resolution[1L], ry = resolution[2L], is_lonlat = isTRUE(terra::is.lonlat(input)),
      crs = terra::crs(input), n_cells = n_cells_tot, cell_ids = keep_cells
    )
  } else {
    if (!is.data.frame(input) || !all(c("x", "y") %in% names(input))) {
      stop("`bg_pool` must contain x, y and predictor columns, or be an esm_null_pool.", call. = FALSE)
    }
    data <- input
  }
  if (anyDuplicated(names(data))) stop("Null pool column names must be unique.", call. = FALSE)
  structure(list(version = 1L, data = data, grid = grid), class = "esm_null_pool")
}

# Helper to slice grid$vals safely whether compact (valid-only) or legacy full-grid
.fesm_grid_vals_slice <- function(grid_info, cells_u, vars) {
  if (isTRUE(grid_info$vals_compact)) {
    pos <- match(cells_u, grid_info$valid_i)
    return(grid_info$vals[pos, vars, drop = FALSE])
  }
  grid_info$vals[cells_u, vars, drop = FALSE]
}

# Helper to convert a possibly compacted esm_null_pool into an env input with exact global grid cells for fastnulls::null_msr
.fesm_pool_to_msr_env <- function(pool, vars, env_raster_raw = NULL) {
  if (inherits(env_raster_raw, "SpatRaster")) {
    return(env_raster_raw[[vars]])
  }
  gi <- pool$grid
  if (!is.null(gi) && !is.null(gi$cell_ids) && !is.null(gi$n_cells) &&
      nrow(pool$data) < as.integer(gi$n_cells)) {
    tmpl <- terra::rast(nrows = gi$nr, ncols = gi$nc, xmin = gi$xmin, xmax = gi$xmax,
                        ymin = gi$ymin, ymax = gi$ymax, crs = gi$crs)
    n_tot <- as.integer(gi$n_cells)
    cids  <- as.integer(gi$cell_ids)
    lyrs <- lapply(vars, function(v) {
      rl <- terra::rast(tmpl)
      v_full <- rep(NA_real_, n_tot)
      v_full[cids] <- as.numeric(pool$data[[v]])
      terra::values(rl) <- v_full
      names(rl) <- v
      rl
    })
    return(terra::rast(lyrs))
  }
  p_sub <- pool
  p_sub$data <- pool$data[, c("x", "y", vars), drop = FALSE]
  p_sub
}

.fesm_null_select_pool <- function(pool, vars, n_pres) {
  if (!all(c("x", "y", vars) %in% names(pool$data))) {
    stop("Null pool is missing required coordinates or predictors.", call. = FALSE)
  }
  selected <- pool$data[, c("x", "y", vars), drop = FALSE]
  valid <- stats::complete.cases(selected)
  for (name in names(selected)) if (is.numeric(selected[[name]])) {
    valid <- valid & is.finite(selected[[name]])
  }
  if (sum(valid) < n_pres + 2L) stop("Null pool has too few complete rows for null draws.", call. = FALSE)
  pool_rows <- which(valid)
  grid <- pool$grid
  row_ids <- if (!is.null(grid) && !is.null(grid$cell_ids)) {
    as.integer(grid$cell_ids[pool_rows])
  } else {
    pool_rows
  }
  if (!is.null(grid)) {
    n_cells_tot <- if (!is.null(grid$n_cells)) as.integer(grid$n_cells) else as.integer(grid$nr) * as.integer(grid$nc)
    valid_l <- logical(n_cells_tot)
    valid_l[row_ids] <- TRUE
    grid$vals <- selected[pool_rows, vars, drop = FALSE]
    rownames(grid$vals) <- NULL
    grid$vals_compact <- TRUE
    grid$valid_l <- valid_l
    grid$valid_i <- row_ids
  }
  list(data = selected[pool_rows, , drop = FALSE],
       full_data = pool$data[pool_rows, , drop = FALSE],
       row_ids = row_ids, pool_rows = pool_rows, grid = grid)
}

.fesm_null_bias <- function(bias_surface, pool, selected, n_pres) {
  if (inherits(bias_surface, "sampbias")) {
    if (!requireNamespace("sampbias", quietly = TRUE)) {
      stop("Package 'sampbias' is required for a sampbias `bias_surface`.", call. = FALSE)
    }
    bias_surface <- tryCatch(sampbias::project_bias(bias_surface), error = function(error) {
      stop("Could not project sampbias `bias_surface`: ", conditionMessage(error), call. = FALSE)
    })
    # The joint projection is identified explicitly; never average unrelated maps.
    if (terra::nlyr(bias_surface) != 1L) {
      layer_names <- names(bias_surface)
      candidates <- which(!tolower(layer_names) %in% c("total_percentage", "occurrences"))
      terms <- lengths(strsplit(layer_names[candidates], "+", fixed = TRUE))
      joint <- candidates[terms == max(terms)]
      if (length(joint) != 1L) stop("sampbias projection has no unique joint sampling-rate layer; supply that SpatRaster layer as `bias_surface`.", call. = FALSE)
      bias_surface <- bias_surface[[joint]]
    }
  }
  if (inherits(bias_surface, "SpatRaster")) {
    if (terra::nlyr(bias_surface) != 1L) stop("`bias_surface` must have one sampling-weight layer.", call. = FALSE)
    if (!is.null(pool$grid)) {
      grid <- pool$grid
      template <- terra::rast(nrows = grid$nr, ncols = grid$nc, xmin = grid$xmin,
        xmax = grid$xmax, ymin = grid$ymin, ymax = grid$ymax, crs = grid$crs)
      if (!isTRUE(terra::compareGeom(template, bias_surface, stopOnError = FALSE))) {
        stop("`bias_surface` must align exactly with the environmental raster.", call. = FALSE)
      }
      weights <- as.numeric(.fesm_extract_env(bias_surface, selected$row_ids)[, 1L])
    } else {
      weights <- terra::extract(bias_surface, as.matrix(selected$data[, c("x", "y")]))[, 1L]
    }
  } else if (is.numeric(bias_surface)) {
    n_cells_grid <- if (!is.null(pool$grid) && !is.null(pool$grid$n_cells)) as.integer(pool$grid$n_cells) else NA_integer_
    if (!is.na(n_cells_grid) && length(bias_surface) == n_cells_grid) {
      weights <- bias_surface[selected$row_ids]
    } else if (length(bias_surface) == nrow(pool$data)) {
      pr <- if (!is.null(selected$pool_rows)) selected$pool_rows else selected$row_ids
      weights <- bias_surface[pr]
    } else if (length(bias_surface) == nrow(selected$data)) {
      weights <- bias_surface
    } else stop("Numeric `bias_surface` must align with all pool rows or its valid rows.", call. = FALSE)
  } else stop("`bias_surface` must be numeric, a SpatRaster, or a sampbias object.", call. = FALSE)
  if (any(!is.finite(weights)) || any(weights < 0)) {
    stop("`bias_surface` weights must be finite and non-negative on valid pool rows.", call. = FALSE)
  }
  if (sum(weights > 0) < n_pres) stop("`bias_surface` has insufficient positive weights for n_pres draws.", call. = FALSE)
  weights / max(weights)
}

.fesm_null_settings <- function(obs_fit, algorithm, fit_args, default_args) {
  if (is.null(obs_fit)) {
    if (!is.null(algorithm)) fit_args$algorithm <- algorithm
    if (is.null(fit_args$algorithm)) fit_args$algorithm <- "rf"
    return(list(members = list(fit_args), ensemble = NULL))
  }
  if (inherits(obs_fit, "esm_fit")) {
    if (!is.null(algorithm) && !identical(algorithm, obs_fit$algorithm)) {
      stop("`algorithm` must match the supplied observed fit.", call. = FALSE)
    }
    overrides <- if (default_args) list() else fit_args
    return(list(members = list(utils::modifyList(obs_fit$refit_args, overrides)), ensemble = NULL))
  }
  if (!inherits(obs_fit, "esm_ensemble")) stop("`obs_fit` must be an esm_fit, esm_multi_fit or esm_ensemble.", call. = FALSE)
  if (!is.null(algorithm)) stop("Do not override `algorithm` for an observed consensus ensemble.", call. = FALSE)
  fits <- obs_fit$input_fits
  if (is.null(fits)) fits <- obs_fit$fits
  members <- lapply(fits, function(fit) utils::modifyList(fit$refit_args,
    if (default_args) list() else fit_args))
  fields <- c("method", "weighting", "threshold_method", "min_weight", "zero_weight_policy")
  list(members = members, ensemble = obs_fit$provenance[fields])
}

.fesm_null_fit <- function(dataset, folds, vars, settings, seed, oof_only = FALSE) {
  fits <- lapply(settings$members, function(arguments) {
    arguments$dataset <- dataset
    arguments$folds <- folds
    arguments$vars <- vars
    if (isTRUE(settings$defer_firth)) arguments$training_cache <- .fesm_firth_defer()
    arguments$n_threads <- if (identical(arguments$algorithm, "firth_glm") &&
      (arguments$training_backend %||% "auto") %in% c("auto", "native")) arguments$n_threads %||% 1L else 1L
    arguments$n_workers <- 1L
    arguments$seed <- seed
    arguments$oof_only <- isTRUE(oof_only)
    do.call(esm_fit, arguments)
  })
  if (is.null(settings$ensemble)) return(fits[[1L]])
  if (is.null(names(fits))) names(fits) <- vapply(fits, function(fit) fit$algorithm, character(1))
  do.call(esm_ensemble, c(list(multi_fit = fits), settings$ensemble))
}

# OR10 needs training predictions from the same CV fits. Saved esm_fit objects
# retain OOF predictions but not CV models, so reconstruct those deterministic
# fits without fitting or compiling another full-data model.
.fesm_null_fold_predictions <- function(object, eval_env_data = NULL) {
  if (inherits(object, "esm_ensemble")) {
    ens_fits <- if (!is.null(object$fits)) object$fits else object$input_fits
    if (length(ens_fits) == 0L) return(list())
    members <- lapply(ens_fits, .fesm_null_fold_predictions, eval_env_data = eval_env_data)
    non_empty <- vapply(members, function(m) length(m) > 0L, logical(1))
    if (!any(non_empty)) return(list())
    # Align over keys present in >= 1 member without letting a single empty member wipe out all splits (GC-05)
    mem_ok <- members[non_empty]
    w_all <- if (!is.null(object$weights)) object$weights[non_empty] else rep(1.0, sum(non_empty))
    thr_all <- if (!is.null(object$alg_thresholds)) object$alg_thresholds[non_empty] else rep(0.5, sum(non_empty))
    keys <- Reduce(intersect, lapply(mem_ok, names))
    if (length(keys) == 0L) {
      # Fallback: union of keys, combining available members per split
      keys <- unique(unlist(lapply(mem_ok, names), use.names = FALSE))
    }
    output <- lapply(keys, function(key) {
      has_k <- vapply(mem_ok, function(m) !is.null(m[[key]]), logical(1))
      sub_m <- mem_ok[has_k]
      record <- sub_m[[1L]][[key]]
      for (member in sub_m) if (!identical(member[[key]]$train, record$train) ||
                                !identical(member[[key]]$test, record$test)) {
        stop("Consensus CV memberships do not align.", call. = FALSE)
      }
      for (field in c("train_pred", "test_pred")) record[[field]] <- .fesm_combine_consensus(
        lapply(sub_m, function(member) member[[key]][[field]]), object$method,
        w_all[has_k], thr_all[has_k])
      record
    })
    names(output) <- keys
    return(output)
  }
  settings <- object$refit_args
  agg_mode <- if (!is.null(settings$agg)) settings$agg else if (!is.null(object$provenance$agg)) object$provenance$agg else "weighted_mean"
  states <- object$folds$state_list
  if (is.null(states)) states <- lapply(object$folds$calib_list, function(value) {
    state <- matrix(as.integer(value), nrow(value), ncol(value))
    attr(state, "row_idx") <- attr(value, "row_idx")
    state
  })
  combine_rows <- function(pred_mat, w_pair, thr_pair, agg_mode) {
    n_q <- nrow(pred_mat)
    combined <- rep(NA_real_, n_q)
    for (qi in seq_len(n_q)) {
      rp <- pred_mat[qi, ]
      ok_p <- is.finite(rp) & is.finite(w_pair) & (w_pair > 0)
      if (!any(ok_p)) next
      rv <- rp[ok_p]; wv <- w_pair[ok_p]; ws <- sum(wv)
      if (identical(agg_mode, "committee")) {
        iv <- as.numeric(rv >= thr_pair[ok_p])
        combined[qi] <- sum(iv * wv) / ws
      } else if (identical(agg_mode, "median")) {
        ord <- order(rv); cs <- cumsum(wv[ord]); hw <- 0.5 * ws
        kh <- which(cs >= hw - 1e-14 * max(1.0, hw))[1L]
        if (abs(cs[kh] - hw) <= 1e-14 * max(1.0, hw) && kh < length(ord)) {
          combined[qi] <- 0.5 * (rv[ord[kh]] + rv[ord[kh + 1L]])
        } else {
          combined[qi] <- rv[ord[kh]]
        }
      } else {
        combined[qi] <- sum(rv * wv) / ws
      }
    }
    combined
  }

  # Fast path: reuse cached per-split per-pair predictions from esm_fit() when available (0.0 ULP, eliminates 2nd CV refit!)
  sp_cache <- object$.fesm_split_cache
  can_use_cache <- !is.null(sp_cache) && is.list(sp_cache$by_rep) && length(sp_cache$by_rep) == length(states)
  if (can_use_cache && !is.null(eval_env_data)) {
    req_sig <- .fesm_digest_hex(eval_env_data[, object$vars, drop = FALSE])
    can_use_cache <- !is.null(sp_cache$eval_env_sig) && identical(sp_cache$eval_env_sig, req_sig)
  }

  records <- list()
  for (replicate in seq_along(states)) {
    state <- states[[replicate]]
    rows <- attr(state, "row_idx")
    if (is.null(rows)) rows <- which(object$pa_table[, replicate])
    pairs <- object$pair_weights[object$pair_weights$replicate == names(object$folds$calib_list)[replicate] &
                                  object$pair_weights$retained, , drop = FALSE]
    if (!nrow(pairs) || sum(pairs$weight) <= 0) next
    w_pair <- as.numeric(pairs$weight)
    if (identical(agg_mode, "mean") || identical(agg_mode, "unweighted_mean")) w_pair <- rep(1.0, nrow(pairs))
    thr_pair <- if ("threshold" %in% names(pairs) && all(is.finite(pairs$threshold))) as.numeric(pairs$threshold) else rep(0.5, nrow(pairs))
    sc_r <- if (can_use_cache) sp_cache$by_rep[[replicate]] else NULL

    for (split in seq_len(ncol(state))) {
      train <- rows[state[, split] == 1L]
      test <- rows[state[, split] == 0L]
      if (!length(test) || length(unique(object$y[train])) != 2L) next

      if (!is.null(sc_r) && !is.null(sc_r$tr_pres_preds[[split]])) {
        te_src <- if (is.null(eval_env_data)) sc_r$te_preds[[split]] else sc_r$eval_te_preds[[split]]
        if (!is.null(te_src)) {
          p_ids <- as.integer(pairs$pair_id)
          m_tp <- sc_r$tr_pres_preds[[split]][, p_ids, drop = FALSE]
          m_te <- te_src[, p_ids, drop = FALSE]
          tr_pred_full <- rep(NA_real_, length(train))
          tr_pred_full[object$y[train] == 1L] <- combine_rows(m_tp, w_pair, thr_pair, agg_mode)
          te_pred <- combine_rows(m_te, w_pair, thr_pair, agg_mode)
          records[[paste(replicate, split, sep = ":")]] <- list(
            replicate = replicate, split = split, train = train, test = test,
            train_pred = tr_pred_full, test_pred = te_pred
          )
          next
        }
      }

      predictions <- matrix(NA_real_, length(train) + length(test), nrow(pairs))
      for (pair in seq_len(nrow(pairs))) {
        variables <- c(pairs$var1[pair], pairs$var2[pair])
        x <- object$cal_data[train, variables, drop = FALSE]
        query <- if (is.null(eval_env_data)) {
          object$cal_data[c(train, test), variables, drop = FALSE]
        } else {
          rbind(
            object$cal_data[train, variables, drop = FALSE],
            eval_env_data[test, variables, drop = FALSE]
          )
        }
        model_seed <- .fesm_tuple_seed(object$provenance$seed, "biv_cv", replicate, pairs$pair_id[pair], split)
        p_col <- tryCatch({
          if (object$algorithm == "rf") {
            model <- NULL
            if (!identical(object$provenance$training_backend, "reference")) {
              q_finite <- all(vapply(query, is.numeric, TRUE)) && all(is.finite(as.matrix(query)))
              native <- .fesm_native_pair(
                algorithm = "rf", x = x, y = object$y[train], args = settings$algo_args,
                balance = settings$class_balance, seed = model_seed, threads = 1L,
                raw = FALSE, backend = settings$backend, trees = settings$cv_num_trees,
                mtry = settings$mtry, minimum = settings$min_node_size,
                fraction = settings$sample_fraction, order_map = NULL,
                query = if (q_finite) query else NULL, is_cv = q_finite
              )
              model <- native$model
            }
            if (!is.null(model)) {
              if (!is.null(model$direct_probability)) model$direct_probability else .fastesm_pred_rf(model, query, n_threads = 1L)
            } else {
              model <- .fastesm_fit_rf(x, object$y[train], backend = settings$backend,
                class_balance = settings$class_balance, num_trees = settings$cv_num_trees,
                mtry = settings$mtry, min_node_size = settings$min_node_size,
                sample_fraction = settings$sample_fraction, n_threads = 1L, seed = model_seed,
                oob_error = FALSE, compute_importance = FALSE)
              .fastesm_pred_rf(model, query, n_threads = 1L)
            }
          } else {
            model <- .fesm_fit_biv_nonrf(object$algorithm, x, object$y[train],
              class_balance = settings$class_balance, algo_args = settings$algo_args, seed = model_seed,
              keep_raw_model = FALSE)
            .fesm_pred_biv_nonrf(model, query)
          }
        }, error = function(e) rep(NA_real_, nrow(query)))
        predictions[, pair] <- as.numeric(p_col)
      }
      combined <- combine_rows(predictions, w_pair, thr_pair, agg_mode)
      records[[paste(replicate, split, sep = ":")]] <- list(replicate = replicate,
        split = split, train = train, test = test, train_pred = combined[seq_along(train)],
        test_pred = combined[length(train) + seq_along(test)])
    }
  }
  records
}

.fesm_null_or10 <- function(object) {
  records <- .fesm_null_fold_predictions(object)
  rates <- vapply(records, function(record) {
    train <- record$train_pred[object$y[record$train] == 1L]
    test <- record$test_pred[object$y[record$test] == 1L]
    train <- train[is.finite(train)]
    test <- test[is.finite(test)]
    if (!length(train) || !length(test)) return(NA_real_)
    threshold <- stats::quantile(train, 0.1, names = FALSE, type = 7L)
    mean(test < threshold)
  }, numeric(1))
  if (any(is.finite(rates))) mean(rates[is.finite(rates)]) else NA_real_
}
.fesm_null_target_group <- function(target_group, tg_weight, pool, selected, n_pres, enforce_min = TRUE) {
  if (is.null(target_group)) {
    stop("`method = 'visited_sites'` (alias `'target_group'`) requires `target_group` coordinates.", call. = FALSE)
  }
  if (inherits(target_group, "SpatVector")) {
    cr <- terra::crds(target_group)
    if (is.null(cr) || nrow(cr) < 1L) stop("`target_group` SpatVector contains no coordinates.", call. = FALSE)
    tg_df <- data.frame(x = as.numeric(cr[, 1L]), y = as.numeric(cr[, 2L]), stringsAsFactors = FALSE)
  } else {
    df_in <- as.data.frame(target_group)
    xc <- intersect(c("x", "lon", "longitude"), names(df_in))[1L]
    yc <- intersect(c("y", "lat", "latitude"), names(df_in))[1L]
    if (is.na(xc) || is.na(yc)) {
      num_c <- names(df_in)[vapply(df_in, is.numeric, logical(1))]
      if (length(num_c) < 2L) stop("`target_group` must contain 2 numeric coordinate columns (`x`/`y` or `lon`/`lat`).", call. = FALSE)
      xc <- num_c[1L]; yc <- num_c[2L]
    }
    tg_df <- data.frame(x = as.numeric(df_in[[xc]]), y = as.numeric(df_in[[yc]]), stringsAsFactors = FALSE)
  }
  ok <- is.finite(tg_df$x) & is.finite(tg_df$y)
  tg_df <- tg_df[ok, , drop = FALSE]
  if (nrow(tg_df) < 1L) stop("`target_group` contains no finite coordinates.", call. = FALSE)

  n_pool <- nrow(selected$data)
  visit_counts <- integer(n_pool)
  if (!is.null(pool$grid)) {
    gi <- pool$grid
    col_i <- floor((tg_df$x - gi$xmin) / gi$rx) + 1L
    row_i <- floor((gi$ymax - tg_df$y) / gi$ry) + 1L
    in_g <- is.finite(col_i) & is.finite(row_i) &
      col_i >= 1L & col_i <= gi$nc & row_i >= 1L & row_i <= gi$nr
    if (any(in_g)) {
      cells <- (row_i[in_g] - 1L) * gi$nc + col_i[in_g]
      pos <- match(cells, selected$row_ids)
      pos <- pos[!is.na(pos)]
      if (length(pos) > 0L) visit_counts <- tabulate(pos, nbins = n_pool)
    }
  } else {
    key_fn <- function(xv, yv) paste(sprintf("%a", as.numeric(xv)), sprintf("%a", as.numeric(yv)), sep = ":")
    p_keys <- key_fn(selected$data$x, selected$data$y)
    t_keys <- key_fn(tg_df$x, tg_df$y)
    pos <- match(t_keys, p_keys)
    # snap missed survey stations to nearest table-pool record within tolerance
    miss <- which(is.na(pos))
    snap_dists <- rep(0.0, length(pos))
    if (length(miss) > 0L && n_pool <= 100000L) {
      px <- selected$data$x; py <- selected$data$y
      # Estimate characteristic half-spacing from up to 200 sampled pool sites
      s_idx <- unique(as.integer(round(seq(1, n_pool, length.out = min(200L, n_pool)))))
      nn_est <- if (length(s_idx) >= 2L) {
        vapply(s_idx, function(ii) {
          dd <- (px[s_idx] - px[ii])^2 + (py[s_idx] - py[ii])^2
          dd[s_idx == ii] <- Inf
          sqrt(min(dd))
        }, numeric(1))
      } else 0.0
      snap_tol <- max(1e-9, 0.5 * stats::median(nn_est[is.finite(nn_est)], na.rm = TRUE))
      tol2 <- snap_tol * snap_tol
      for (mi in miss) {
        d2 <- (px - tg_df$x[mi])^2 + (py - tg_df$y[mi])^2
        bi <- which.min(d2)
        if (length(bi) == 1L && is.finite(d2[bi]) && d2[bi] <= tol2) {
          pos[mi] <- bi
          snap_dists[mi] <- sqrt(d2[bi])
        } else {
          snap_dists[mi] <- NA_real_
        }
      }
    }
    pos <- pos[!is.na(pos)]
    if (length(pos) > 0L) visit_counts <- tabulate(pos, nbins = n_pool)
  }

  elig_idx <- which(visit_counts > 0L)
  if (isTRUE(enforce_min) && length(elig_idx) < n_pres) {
    stop(sprintf(
      "`target_group` has only %d unique visited site(s) inside accessible area `M`, fewer than `n_pres` = %d.",
      length(elig_idx), as.integer(n_pres)
    ), call. = FALSE)
  }
  weights <- numeric(n_pool)
  if (length(elig_idx) > 0L) {
    weights[elig_idx] <- if (identical(tg_weight, "visit_frequency")) {
      as.numeric(visit_counts[elig_idx])
    } else {
      1.0
    }
  }
  list(
    elig_idx         = elig_idx,
    elig_prob        = if (identical(tg_weight, "visit_frequency") && length(elig_idx) > 0L) weights[elig_idx] else NULL,
    weights          = weights,
    visit_counts     = visit_counts,
    n_unique_visited = length(elig_idx),
    n_total_hits     = sum(visit_counts)
  )
}

# Empirical draws preserve the original background memberships.
.fesm_null_empirical_payload <- function(dataset, folds, settings, vars, method,
                                         bias_surface, pool, selected_pool,
                                         target_group = NULL, tg_weight = "unique_sites") {
  if (!inherits(folds, "esm_folds")) stop("empirical_folds requires exact observed folds.", call. = FALSE)
  background_rows <- which(dataset$y == 0L)
  if (!length(background_rows)) stop("Empirical null sampling needs partitioned background records.", call. = FALSE)
  bias <- rep(1, nrow(dataset$env_data))
  if (method == "bias_matched") {
    available <- .fesm_null_bias(bias_surface, pool, selected_pool, dataset$n_pres)
    key <- function(data) paste(sprintf("%a", data$x), sprintf("%a", data$y), sep = ":")
    pool_keys <- key(selected_pool$data)
    if (anyDuplicated(pool_keys)) stop("Bias pool coordinates must be unique for empirical_folds.", call. = FALSE)
    position <- match(key(dataset$coords[background_rows, , drop = FALSE]), pool_keys)
    if (anyNA(position)) stop("Bias pool does not cover all empirical background records.", call. = FALSE)
    bias[background_rows] <- available[position]
  } else if (method == "visited_sites") {
    tg_info <- .fesm_null_target_group(target_group, tg_weight, pool, selected_pool, dataset$n_pres, enforce_min = FALSE)
    bias[] <- 0.0
    if (!is.null(pool$grid)) {
      gi <- pool$grid
      xy_bg <- dataset$coords[background_rows, , drop = FALSE]
      col_i <- floor((xy_bg$x - gi$xmin) / gi$rx) + 1L
      row_i <- floor((gi$ymax - xy_bg$y) / gi$ry) + 1L
      in_g <- is.finite(col_i) & is.finite(row_i) &
        col_i >= 1L & col_i <= gi$nc & row_i >= 1L & row_i <= gi$nr
      pos <- rep(NA_integer_, length(background_rows))
      if (any(in_g)) {
        cells <- (row_i[in_g] - 1L) * gi$nc + col_i[in_g]
        pos[in_g] <- match(cells, selected_pool$row_ids)
      }
      ok_p <- !is.na(pos)
      bias[background_rows[ok_p]] <- tg_info$weights[pos[ok_p]]
    } else {
      key <- function(data) paste(sprintf("%a", as.numeric(data$x)), sprintf("%a", as.numeric(data$y)), sep = ":")
      pool_keys <- key(selected_pool$data)
      position <- match(key(dataset$coords[background_rows, , drop = FALSE]), pool_keys)
      ok_p <- !is.na(position)
      bias[background_rows[ok_p]] <- tg_info$weights[position[ok_p]]
    }
  }
  plans <- lapply(seq_len(folds$n_replicates), function(replicate) {
    state <- .fesm_fold_state_mat(folds, replicate)
    rows <- attr(state, "row_idx")
    if (is.null(rows)) rows <- which(dataset$pa_table[, replicate])
    if (length(rows) != nrow(state) || any(!state %in% c(-1L, 0L, 1L))) stop("Malformed empirical fold memberships.", call. = FALSE)
    presence <- which(dataset$y[rows] == 1L)
    background <- which(dataset$y[rows] == 0L)
    pattern <- apply(state, 1L, paste, collapse = ":")
    groups <- lapply(unique(pattern[presence]), function(value) {
      target <- presence[pattern[presence] == value]
      candidates <- background[pattern[background] == value]
      if (method %in% c("random", "bias_matched") && sum(bias[rows[candidates]] > 0) < length(target)) {
        stop("An empirical fold-role stratum has insufficient positive background records for its presence count.", call. = FALSE)
      }
      if (method == "visited_sites") {
        n_avail <- sum(bias[rows[candidates]] > 0)
        if (n_avail < length(target)) {
          stop(sprintf(
            "Insufficient visited target-group background records in PA replicate %d, fold-role stratum '%s' (available = %d, required = %d).",
            replicate, value, as.integer(n_avail), length(target)
          ), call. = FALSE)
        }
      }
      list(target = match(target, presence), candidates = rows[candidates])
    })
    list(rows = rows, state = state, presence = presence, background = background, groups = groups)
  })
  list(data = dataset$env_data[, vars, drop = FALSE], coords = dataset$coords,
       y = dataset$y, plans = plans, bias = bias, tg_weight = tg_weight,
       folds = folds, settings = settings, vars = vars, background = background_rows)
}

.fesm_null_empirical_dataset <- function(empirical, method, structured = NULL) {
  # Keep empirical row identities shared across PA replicates. This preserves
  # the observed estimator's pooled OOF weighting and consensus thresholds.
  blocks <- list(list(data = empirical$data,
    coords = empirical$coords[, c("x", "y"), drop = FALSE], y = empirical$y))
  states <- vector("list", length(empirical$plans))
  offset <- nrow(empirical$data)
  for (replicate in seq_along(empirical$plans)) {
    plan <- empirical$plans[[replicate]]
    presence_rows <- plan$rows[plan$presence]
    if (is.null(structured)) {
      draw <- integer(length(presence_rows))
      for (group in plan$groups) {
        if (method == "visited_sites") {
          cand_pos <- group$candidates[empirical$bias[group$candidates] > 0]
          probabilities <- if (identical(empirical$tg_weight, "visit_frequency")) empirical$bias[cand_pos] else NULL
          selected <- sample.int(length(cand_pos), length(group$target),
            replace = FALSE, prob = probabilities)
          draw[group$target] <- cand_pos[selected]
        } else {
          probabilities <- if (method == "bias_matched") empirical$bias[group$candidates] else NULL
          selected <- sample.int(length(group$candidates), length(group$target),
            replace = FALSE, prob = probabilities)
          draw[group$target] <- group$candidates[selected]
        }
      }
      null_state <- plan$state[plan$presence, , drop = FALSE]
      null_coords <- empirical$coords[draw, c("x", "y"), drop = FALSE]
    } else if (identical(method, "distance_matched")) {
      # enforce exact observed per-stratum presence counts & n_pres in EVERY PA replicate!
      # Keep fauxcurrence draws already in the required strata and nearest-neighbor repair any surplus/deficit.
      position <- match(structured$rows, plan$rows)
      if (anyNA(position)) {
        stop(sprintf("`fauxcurrence` under `empirical_folds`: %d drawn presence(s) fell outside PA replicate %d rows.",
                     sum(is.na(position)), replicate), call. = FALSE)
      }
      draw <- integer(length(presence_rows))
      used_rows <- integer(0)
      unassigned_pts <- structured$rows
      # First pass: place fauxcurrence points into their matching stratum up to stratum target count
      stratum_fill <- vector("list", length(plan$groups))
      leftover_pts <- integer(0)
      for (pt in unassigned_pts) {
        placed <- FALSE
        for (gi in seq_along(plan$groups)) {
          grp <- plan$groups[[gi]]
          if (pt %in% grp$candidates && !(pt %in% used_rows) &&
              length(stratum_fill[[gi]]) < length(grp$target)) {
            stratum_fill[[gi]] <- c(stratum_fill[[gi]], pt)
            used_rows <- c(used_rows, pt)
            placed <- TRUE
            break
          }
        }
        if (!placed) leftover_pts <- c(leftover_pts, pt)
      }
      # Second pass: nearest-neighbor repair inside each underfilled stratum without replacement
      li <- 1L
      for (gi in seq_along(plan$groups)) {
        grp <- plan$groups[[gi]]
        need <- length(grp$target) - length(stratum_fill[[gi]])
        if (need > 0L) {
          avail <- setdiff(grp$candidates, used_rows)
          if (length(avail) < need) {
            stop(sprintf("`fauxcurrence` under `empirical_folds`: insufficient candidates in PA replicate %d stratum %d (avail=%d, need=%d).",
                         replicate, gi, length(avail), need), call. = FALSE)
          }
          ax <- empirical$coords$x[avail]; ay <- empirical$coords$y[avail]
          for (kk in seq_len(need)) {
            ref_pt <- if (li <= length(leftover_pts)) leftover_pts[li] else avail[1L]
            li <- li + 1L
            d2 <- (ax - empirical$coords$x[ref_pt])^2 + (ay - empirical$coords$y[ref_pt])^2
            bi <- which.min(d2)
            pick <- avail[bi]
            stratum_fill[[gi]] <- c(stratum_fill[[gi]], pick)
            used_rows <- c(used_rows, pick)
            avail <- avail[-bi]; ax <- ax[-bi]; ay <- ay[-bi]
          }
        }
        draw[grp$target] <- stratum_fill[[gi]]
      }
      null_state <- plan$state[plan$presence, , drop = FALSE]
      null_coords <- empirical$coords[draw, c("x", "y"), drop = FALSE]
    } else {
      position <- match(structured$rows, plan$rows)
      keep <- !is.na(position)
      draw <- structured$rows[keep]
      null_state <- plan$state[position[keep], , drop = FALSE]
      null_coords <- structured$coords[keep, c("x", "y"), drop = FALSE]
    }
    null_state[null_state != 1L] <- -1L
    observed_state <- plan$state
    observed_presence <- observed_state[plan$presence, , drop = FALSE]
    observed_presence[observed_presence != 0L] <- -1L
    observed_state[plan$presence, ] <- observed_presence
    state <- rbind(observed_state, null_state)
    attr(state, "row_idx") <- c(plan$rows, offset + seq_along(draw))
    offset <- offset + length(draw)
    blocks[[replicate + 1L]] <- list(data = empirical$data[draw, , drop = FALSE],
      coords = null_coords, y = rep(1L, length(draw)))
    states[[replicate]] <- state
  }
  names(states) <- names(empirical$folds$calib_list)
  pa_table <- matrix(FALSE, offset, length(states), dimnames = list(NULL, names(states)))
  for (replicate in seq_along(states)) {
    pa_table[attr(states[[replicate]], "row_idx"), replicate] <- TRUE
  }
  folds <- empirical$folds
  folds$state_list <- states
  folds$calib_list <- lapply(states, function(state) {
    calibration <- state == 1L
    attr(calibration, "row_idx") <- attr(state, "row_idx")
    calibration
  })
  dataset <- structure(list(
    env_data = do.call(rbind, lapply(blocks, function(block) block$data)),
    coords = do.call(rbind, lapply(blocks, function(block) block$coords)),
    y = unlist(lapply(blocks, function(block) block$y), use.names = FALSE),
    pa_table = pa_table, n_replicates = length(states),
    n_pres = sum(vapply(blocks, function(block) sum(block$y == 1L), integer(1))),
    n_pa_per_rep = length(empirical$plans[[1L]]$background),
    provenance = list(stage = "empirical_null", method = method)), class = "esm_dataset")
  list(dataset = dataset, folds = folds)
}
.fesm_null_fold_metrics <- function(object, eval_env_data = NULL) {
  records <- .fesm_null_fold_predictions(object, eval_env_data = eval_env_data)
  metrics <- lapply(records, function(record) {
    observed <- object$y[record$test]
    prediction <- record$test_pred
    valid <- is.finite(prediction) & !is.na(observed)
    observed <- observed[valid]
    prediction <- prediction[valid]
    if (length(unique(observed)) != 2L) return(rep(NA_real_, 6L))
    auc <- .fastesm_auc(observed, prediction)
    ranking <- order(prediction, decreasing = TRUE)
    predicted <- prediction[ranking]
    positives <- cumsum(observed[ranking] == 1L)
    ends <- which(c(diff(predicted) != 0, TRUE))
    recall <- positives[ends] / sum(observed == 1L)
    precision <- positives[ends] / ends
    auc_pr <- sum(diff(c(0, recall)) * precision)
    training <- record$train_pred[object$y[record$train] == 1L]
    training <- training[is.finite(training)]
    omission <- if (length(training)) mean(prediction[observed == 1L] <
      stats::quantile(training, 0.1, type = 7L, names = FALSE)) else NA_real_
    c(auc, 2 * auc - 1, auc_pr, .fastesm_max_tss(observed, prediction)$max_tss,
      .fastesm_cbi(prediction[observed == 1L], prediction[observed == 0L])$cbi, omission)
  })
  metric_names <- c("AUC", "Somers_D", "AUC_PR", "MaxTSS", "CBI", "OR10")
  if (!length(metrics)) return(stats::setNames(rep(NA_real_, 6L), metric_names))
  values <- do.call(rbind, metrics)
  stats::setNames(vapply(seq_len(ncol(values)), function(column) {
    finite <- values[, column][is.finite(values[, column])]
    if (length(finite)) mean(finite) else NA_real_
  }, numeric(1)), metric_names)
}

.fesm_null_empirical_worker <- function(rep_i, payload, rep_seed) {
  empirical <- payload$empirical
  structured <- NULL
  retained <- 1
  kl_final_val <- NA_real_
  binned_divergence <- NA_real_
  faux_stopped_by <- NA_character_
  record_fauxcurrence <- function(result) {
    if (identical(payload$method, "distance_matched")) {
      result$kl_final <- kl_final_val
      result$binned_divergence <- binned_divergence
      result$faux_stopped_by <- faux_stopped_by
    }
    result
  }
  if (payload$method %in% c("shift_rotate", "torus", "distance_matched")) {
    draw_payload <- payload
    draw_payload$partition_mode <- "refit_folds"
    draw_payload$draw_only <- TRUE
    background <- empirical$background
    draw_payload$bg_pool <- data.frame(empirical$coords[background, c("x", "y")],
                                       empirical$data[background, , drop = FALSE])
    draw_payload$use_bg_pool <- TRUE
    grid <- draw_payload$grid_info
    if (payload$method == "distance_matched") {
      # restrict fauxcurrence pool strictly to shared background rows across ALL PA replicates
      shared_bg <- Reduce(intersect, lapply(empirical$plans, function(pl) pl$rows[pl$background]))
      if (length(shared_bg) < payload$n_pres) {
        stop(sprintf("`fauxcurrence` under `empirical_folds` requires >= %d shared background rows across all PA replicates (found %d).",
                     payload$n_pres, length(shared_bg)), call. = FALSE)
      }
      background <- shared_bg
      draw_payload$bg_pool <- data.frame(empirical$coords[background, c("x", "y")],
                                         empirical$data[background, , drop = FALSE])
      draw_payload$grid_info <- NULL
      grid <- NULL
    } else if (!is.null(grid)) {
      xy <- empirical$coords[background, ]
      cells <- floor((grid$ymax - xy$y) / grid$ry) * grid$nc + floor((xy$x - grid$xmin) / grid$rx) + 1L
      if (any(cells < 1L | cells > grid$nr * grid$nc) || anyDuplicated(cells)) stop("Empirical background does not map uniquely onto the spatial null grid.", call. = FALSE)
      grid$valid_l[] <- FALSE
      grid$valid_l[cells] <- TRUE
      new_vi <- sort(cells)
      if (isTRUE(grid$vals_compact)) {
        grid$vals <- grid$vals[match(new_vi, grid$valid_i), , drop = FALSE]
        rownames(grid$vals) <- NULL
      }
      grid$valid_i <- new_vi
      draw_payload$grid_info <- grid
    }
    draw <- .fesm_null_worker(rep_i, draw_payload)
    if (is.data.frame(draw)) return(draw)
    presence <- which(draw$y == 1L)
    source <- draw$coords$cell[presence]
    rows <- if (is.null(grid)) background[source] else background[match(source, cells)]
    if (anyNA(rows)) stop("Structured draw left the empirical background pool.", call. = FALSE)
    structured <- list(rows = rows, coords = draw$coords[presence, , drop = FALSE])
    retained <- draw$provenance$retained_frac
    if (payload$method == "distance_matched" && !is.null(draw$provenance$kl_final)) {
      kl_final_val <- as.numeric(draw$provenance$kl_final)
      binned_divergence <- draw$provenance$binned_divergence
      faux_stopped_by <- draw$provenance$faux_stopped_by
    }
  }
  sampled <- .fesm_null_empirical_dataset(empirical, payload$method, structured)
  if (!is.null(payload$custom_learner)) {
    ev_g <- tryCatch(
      suppressWarnings(.fesm_generic_cv_eval(
        dataset = sampled$dataset, folds = sampled$folds, vars = empirical$vars,
        fit_fn = payload$custom_learner$fit, pred_fn = payload$custom_learner$predict,
        partition_mode = "empirical_folds", compute_or10 = isTRUE(payload$compute_or10),
        seed = rep_seed
      )),
      error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
    )
    if (inherits(ev_g, "fesm_fit_err") || isTRUE(ev_g$n_splits_failed > 0L) ||
        (is.finite(payload$obs_splits_ok) && ev_g$n_splits_ok < payload$obs_splits_ok)) {
      msg_f <- if (inherits(ev_g, "fesm_fit_err")) paste0("empirical_fit_error: ", ev_g$msg) else paste0("partial_cv_split_failure: ", ev_g$fail_reason %||% "incomplete_splits")
      out_f <- data.frame(rep = as.integer(rep_i), AUC = NA_real_, Somers_D = NA_real_,
        OR10 = NA_real_, AUC_PR = NA_real_, MaxTSS = NA_real_, CBI = NA_real_,
        retained_frac = retained, accepted = FALSE,
        fail_reason = msg_f, stringsAsFactors = FALSE)
      return(record_fauxcurrence(out_f))
    }
    metrics <- ev_g$metrics
    out_df <- data.frame(rep = as.integer(rep_i), AUC = unname(metrics["AUC"]),
      Somers_D = unname(metrics["Somers_D"]), OR10 = unname(metrics["OR10"]),
      AUC_PR = unname(metrics["AUC_PR"]), MaxTSS = unname(metrics["MaxTSS"]), CBI = unname(metrics["CBI"]),
      retained_frac = retained, accepted = unname(is.finite(metrics["AUC"])),
      fail_reason = if (is.finite(metrics["AUC"])) NA_character_ else (if (!is.na(ev_g$fail_reason)) ev_g$fail_reason else "empirical_cv_error"),
      stringsAsFactors = FALSE)
    return(record_fauxcurrence(out_df))
  }
  ds_emp <- sampled$dataset
  attr(ds_emp, ".fesm_keep_split_preds") <- TRUE
  fit <- tryCatch(
    suppressWarnings(.fesm_null_fit(ds_emp, sampled$folds, empirical$vars,
                                    empirical$settings, rep_seed,
                                    oof_only = TRUE)),
    error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
  )
  attr(ds_emp, ".fesm_keep_split_preds") <- NULL
  .fesm_after_firth(fit, function(fit) {
    if (inherits(fit, "fesm_fit_err")) {
      out_f <- data.frame(rep = as.integer(rep_i), AUC = NA_real_, Somers_D = NA_real_,
        OR10 = NA_real_, AUC_PR = NA_real_, MaxTSS = NA_real_, CBI = NA_real_,
        retained_frac = retained, accepted = FALSE,
        fail_reason = paste0("empirical_fit_error: ", fit$msg), stringsAsFactors = FALSE)
      return(record_fauxcurrence(out_f))
    }
    metrics <- suppressWarnings(.fesm_null_fold_metrics(fit))
    out_df <- data.frame(rep = as.integer(rep_i), AUC = unname(metrics["AUC"]),
      Somers_D = unname(metrics["Somers_D"]), OR10 = unname(metrics["OR10"]),
      AUC_PR = unname(metrics["AUC_PR"]), MaxTSS = unname(metrics["MaxTSS"]), CBI = unname(metrics["CBI"]),
      retained_frac = retained, accepted = unname(is.finite(metrics["AUC"])),
      fail_reason = if (is.finite(metrics["AUC"])) NA_character_ else "empirical_cv_error",
      stringsAsFactors = FALSE)
    record_fauxcurrence(out_df)
  })
}

# =============================================================================
# Predictor-field null preparation and worker
# Fixed coords, y, pa_table; coherent surrogate X* over M; eval_env contract.
# =============================================================================
.fesm_null_predictor_prepare <- function(dataset, vars, method, pool, selected_pool,
                                         env_raster_raw, n_rep, method_args, seed, n_threads = 1L) {
  coords <- dataset$coords
  n_obs <- nrow(coords)
  obs_x <- as.numeric(coords$x)
  obs_y <- as.numeric(coords$y)
  nt_prep <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  if (method == "msr") {
    # Map every dataset observation strictly onto valid cells of M (repeated sites -> identical cell!)
    if (!is.null(pool$grid)) {
      gi <- pool$grid
      col_i <- floor((obs_x - gi$xmin) / gi$rx) + 1L
      row_i <- floor((gi$ymax - obs_y) / gi$ry) + 1L
      in_g <- is.finite(col_i) & is.finite(row_i) &
        col_i >= 1L & col_i <= gi$nc & row_i >= 1L & row_i <= gi$nr
      if (!all(in_g)) {
        stop(sprintf("`method = 'msr'`: %d dataset observation(s) fall outside the declared accessible area `M`.",
                     sum(!in_g)), call. = FALSE)
      }
      cells <- (row_i - 1L) * gi$nc + col_i
      obs_pos <- match(cells, selected_pool$row_ids)
      if (anyNA(obs_pos)) {
        stop(sprintf("`method = 'msr'`: %d dataset observation(s) land on NA/invalid cells outside `M`.",
                     sum(is.na(obs_pos))), call. = FALSE)
      }
    } else {
      key_fn <- function(xv, yv) paste(sprintf("%a", as.numeric(xv)), sprintf("%a", as.numeric(yv)), sep = ":")
      obs_pos <- match(key_fn(obs_x, obs_y), key_fn(selected_pool$data$x, selected_pool$data$y))
      if (anyNA(obs_pos)) {
        stop(sprintf("`method = 'msr'`: %d dataset observation(s) do not match valid rows of the supplied background pool `M`.",
                     sum(is.na(obs_pos))), call. = FALSE)
      }
    }

    msr_env <- .fesm_pool_to_msr_env(pool, vars, env_raster_raw = env_raster_raw)
    has_rows_arg <- "rows" %in% names(formals(fastnulls::null_msr))
    msr_call <- list(env = msr_env, n_rep = as.integer(n_rep), return_basis = FALSE,
                     return_raster = FALSE, seed = as.integer(seed), n_threads = nt_prep)
    if (has_rows_arg) msr_call$rows <- as.integer(obs_pos)
    for (kn in intersect(names(method_args), c("engine", "graph", "style", "knn_k", "max_dist",
                                               "disconnected", "island_means", "msr_type", "k_mem",
                                               "k_max", "min_var_explained", "residual_mode",
                                               "marginal", "basis", "is_lonlat", "n_threads"))) {
      msr_call[[kn]] <- if (kn == "n_threads") .fesm_resolve_threads(max(1L, as.integer(method_args[[kn]]))) else method_args[[kn]]
    }
    # do NOT suppressWarnings() — let truncation, non-convergence, and support warnings surface!
    msr_out <- do.call(fastnulls::null_msr, msr_call)
    x_reps <- lapply(seq_len(n_rep), function(r) {
      mat_r <- if (has_rows_arg) msr_out$replicates[[r]][, vars, drop = FALSE] else msr_out$replicates[[r]][obs_pos, vars, drop = FALSE]
      df_r <- as.data.frame(mat_r)
      colnames(df_r) <- vars
      rownames(df_r) <- NULL
      df_r
    })
    return(list(x_reps = x_reps, diagnostics = msr_out$diagnostics, provenance = msr_out$provenance))
  }

  # method == "nlm_variogram"
  r_obj <- if (inherits(env_raster_raw, "SpatRaster")) {
    env_raster_raw[[vars]]
  } else if (!is.null(pool$grid)) {
    gi <- pool$grid
    tmpl <- terra::rast(nrows = gi$nr, ncols = gi$nc, xmin = gi$xmin, xmax = gi$xmax,
                        ymin = gi$ymin, ymax = gi$ymax, crs = gi$crs)
    n_tot <- if (!is.null(gi$n_cells)) as.integer(gi$n_cells) else as.integer(gi$nr) * as.integer(gi$nc)
    cids  <- if (!is.null(gi$cell_ids) && nrow(pool$data) < n_tot) as.integer(gi$cell_ids) else NULL
    lyrs <- lapply(vars, function(v) {
      rl <- terra::rast(tmpl)
      if (!is.null(cids)) {
        v_full <- rep(NA_real_, n_tot)
        v_full[cids] <- as.numeric(pool$data[[v]])
        terra::values(rl) <- v_full
      } else {
        terra::values(rl) <- as.numeric(pool$data[[v]])
      }
      names(rl) <- v; rl
    })
    terra::rast(lyrs)
  } else {
    stop("`method = 'nlm_variogram'` requires a gridded `env_raster` (`SpatRaster` or raster-backed `esm_null_pool`).",
         call. = FALSE)
  }

  obs_cells <- terra::cellFromXY(r_obj[[1L]], cbind(obs_x, obs_y))
  if (anyNA(obs_cells)) {
    stop(sprintf("`method = 'nlm_variogram'`: %d dataset observation(s) fall outside `env_raster`.",
                 sum(is.na(obs_cells))), call. = FALSE)
  }
  chk_v <- as.matrix(.fesm_extract_env(r_obj, obs_cells))
  if (any(!is.finite(chk_v))) {
    stop("`method = 'nlm_variogram'`: dataset observations land on NA cells of `env_raster`.", call. = FALSE)
  }

  nlm_call <- list(template = r_obj, type = "variogram_match", n_rep = as.integer(n_rep),
                   return_diagnostics = TRUE, seed = as.integer(seed), n_threads = nt_prep)
  for (kn in intersect(names(method_args), c("cov_model", "kappa", "cor_matrix", "trend",
                                             "marginal", "infeasible_action", "max_pad_factor",
                                             "max_pad_cells", "n_threads"))) {
    nlm_call[[kn]] <- if (kn == "n_threads") .fesm_resolve_threads(max(1L, as.integer(method_args[[kn]]))) else method_args[[kn]]
  }
  # preserve strict spec default infeasible_action = "error" and surface all NLMR warnings!
  sim_out <- do.call(fastnulls::null_landscape, nlm_call)
  x_reps <- lapply(seq_len(n_rep), function(r) {
    df_r <- .fesm_extract_env(sim_out$rasters[[r]][[vars]], obs_cells)
    df_r <- as.data.frame(df_r[, vars, drop = FALSE])
    colnames(df_r) <- vars
    rownames(df_r) <- NULL
    df_r
  })
  list(x_reps = x_reps, diagnostics = sim_out$spectral_admissibility, provenance = sim_out$provenance)
}

# Score ESM / esm_ensemble pairs trained on X* directly on observed X_obs (for eval_env = "observed_transfer")
# Uses exact .fesm_null_fit() pair weights & cached split predictions (eliminates 2nd CV refit, 0.0 ULP!)
.fesm_null_esm_transfer_metrics <- function(ds_null, obs_folds, vars, model_settings, base_env, rep_seed) {
  attr(ds_null, ".fesm_keep_split_preds") <- TRUE
  attr(ds_null, ".fesm_eval_env_data")    <- base_env
  fit_n <- .fesm_null_fit(ds_null, obs_folds, vars, model_settings, rep_seed, oof_only = TRUE)
  attr(ds_null, ".fesm_keep_split_preds") <- NULL
  attr(ds_null, ".fesm_eval_env_data")    <- NULL
  .fesm_after_firth(fit_n, function(fit_n) {
    if (inherits(fit_n, "fesm_fit_err")) return(fit_n)
    .fesm_null_fold_metrics(fit_n, eval_env_data = base_env)
  })
}

#' @keywords internal
.fesm_null_fold_downgraded <- function(folds, reference_method) {
  if (identical(reference_method, "stratified_kfold")) return(FALSE)
  replicate_methods <- folds$provenance$rep_methods_used %||% folds$method_used
  identical(folds$method_used, "stratified_kfold") ||
    "stratified_kfold" %in% replicate_methods
}

.fesm_null_predictor_worker <- function(rep_i, payload) {
  if (!is.null(payload$rng_kind)) {
    do.call(RNGkind, as.list(payload$rng_kind))
  }
  rep_seed <- as.integer(payload$base_seed) + as.integer(rep_i) * 1009L

  .fesm_with_seed(rep_seed, {
    vars <- payload$vars
    fail_row <- function(reason) {
      data.frame(
        rep = as.integer(rep_i), AUC = NA_real_, Somers_D = NA_real_,
        OR10 = NA_real_, AUC_PR = NA_real_, MaxTSS = NA_real_, CBI = NA_real_,
        retained_frac = 1.0, accepted = FALSE, fail_reason = as.character(reason),
        stringsAsFactors = FALSE
      )
    }

    # Strictly preserve coords, y, pa_table, n_pres, n_pa_per_rep, n_replicates!
    ds_null <- payload$base_dataset
    x_rep_cur <- if (!is.null(payload$x_null_rep_single)) payload$x_null_rep_single else payload$x_null_reps[[rep_i]]
    ds_null$env_data[, vars] <- x_rep_cur[, vars, drop = FALSE]
    ds_null$provenance <- list(stage = "predictor_null_draw", method = payload$method,
                               eval_env = payload$eval_env)

    if (identical(payload$partition_mode, "empirical_folds")) {
      f_use <- payload$obs_folds
    } else if (!is.null(payload$fold_builder)) {
      f_use <- tryCatch(.null_rebuild_folds(payload, ds_null, rep_seed), error = function(e) NULL)
      if (is.null(f_use) || !inherits(f_use, "esm_folds")) return(fail_row("fold_builder_error"))
    } else {
      fs <- payload$fold_spec
      f_use <- tryCatch(
        suppressWarnings(fastesm::esm_make_folds(
          dataset         = ds_null,
          method          = fs$method,
          k               = min(fs$k, max(2L, ds_null$n_pres)),
          num_grids       = if (!is.null(fs$num_grids)) fs$num_grids else 15L,
          min_res_mult    = if (!is.null(fs$min_res_mult)) fs$min_res_mult else 2,
          max_res_mult    = if (!is.null(fs$max_res_mult)) fs$max_res_mult else 20,
          band_axis       = fs$band_axis,
          n_splits        = fs$n_splits,
          train_prop      = fs$train_prop,
          pred_coords     = fs$pred_coords,
          maxp            = fs$maxp,
          is_lonlat       = fs$is_lonlat,
          env_vars        = fs$env_vars,
          buffer_m        = if (!is.null(fs$buffer_m)) fs$buffer_m else 0,
          strat_var       = fs$strat_var,
          env_block_scope = if (!is.null(fs$env_block_scope)) fs$env_block_scope else "presences",
          n_threads       = 1L,
          seed            = rep_seed
        )),
        error = function(e) NULL
      )
      if (is.null(f_use)) return(fail_row("cv_error"))
    }
    if (identical(payload$partition_mode, "refit_folds") &&
        .fesm_null_fold_downgraded(f_use, payload$fold_spec$method)) {
      return(fail_row("cv_fallback_rejected"))
    }

    eval_te_env <- if (identical(payload$partition_mode, "empirical_folds") &&
                       identical(payload$eval_env, "observed_transfer")) {
      payload$base_env
    } else NULL

    if (!is.null(payload$custom_learner)) {
      ev_g <- tryCatch(
        suppressWarnings(.fesm_generic_cv_eval(
          dataset = ds_null, folds = f_use, vars = vars,
          fit_fn = payload$custom_learner$fit, pred_fn = payload$custom_learner$predict,
          partition_mode = payload$partition_mode, compute_or10 = isTRUE(payload$compute_or10),
          eval_env_data = eval_te_env, seed = rep_seed
        )),
        error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
      )
      if (inherits(ev_g, "fesm_fit_err")) return(fail_row(paste0("fit_error: ", ev_g$msg)))
      if (isTRUE(ev_g$n_splits_failed > 0L) ||
          (identical(payload$partition_mode, "empirical_folds") && is.finite(payload$obs_splits_ok) &&
           ev_g$n_splits_ok < payload$obs_splits_ok)) {
        return(fail_row(paste0("partial_cv_split_failure: ", ev_g$fail_reason %||% "incomplete_splits")))
      }
      m <- ev_g$metrics
      return(data.frame(
        rep = as.integer(rep_i), AUC = unname(m["AUC"]), Somers_D = unname(m["Somers_D"]),
        OR10 = unname(m["OR10"]), AUC_PR = unname(m["AUC_PR"]),
        MaxTSS = unname(m["MaxTSS"]), CBI = unname(m["CBI"]),
        retained_frac = 1.0, accepted = unname(is.finite(m["AUC"])),
        fail_reason = if (is.finite(m["AUC"])) NA_character_ else (if (!is.na(ev_g$fail_reason)) ev_g$fail_reason else "predictor_null_cv_error"),
        stringsAsFactors = FALSE
      ))
    }

    # Standard ESM / ensemble scoring on fixed coords & y with surrogate predictors X*
    if (!is.null(eval_te_env)) {
      m <- tryCatch(
        suppressWarnings(.fesm_null_esm_transfer_metrics(ds_null, f_use, vars, payload$model_settings, eval_te_env, rep_seed)),
        error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
      )
      return(.fesm_after_firth(m, function(m) {
        if (inherits(m, "fesm_fit_err")) return(fail_row(paste0("fit_error: ", m$msg)))
        return(data.frame(
          rep = as.integer(rep_i), AUC = unname(m["AUC"]), Somers_D = unname(m["Somers_D"]),
          OR10 = unname(m["OR10"]), AUC_PR = unname(m["AUC_PR"]),
          MaxTSS = unname(m["MaxTSS"]), CBI = unname(m["CBI"]),
          retained_frac = 1.0, accepted = unname(is.finite(m["AUC"])),
          fail_reason = if (is.finite(m["AUC"])) NA_character_ else "predictor_transfer_cv_error",
          stringsAsFactors = FALSE
        ))
      }))
    }

    need_split_cache <- isTRUE(payload$compute_or10) || identical(payload$partition_mode, "empirical_folds")
    if (need_split_cache) attr(ds_null, ".fesm_keep_split_preds") <- TRUE
    fit_n <- tryCatch(
      suppressWarnings(.fesm_null_fit(ds_null, f_use, vars, payload$model_settings, rep_seed,
                                      oof_only = TRUE)),
      error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
    )
    if (need_split_cache) attr(ds_null, ".fesm_keep_split_preds") <- NULL
    .fesm_after_firth(fit_n, function(fit_n) {
      if (inherits(fit_n, "fesm_fit_err")) return(fail_row(paste0("fit_error: ", fit_n$msg)))

      if (identical(payload$partition_mode, "empirical_folds")) {
        m <- suppressWarnings(.fesm_null_fold_metrics(fit_n))
        return(data.frame(
          rep = as.integer(rep_i), AUC = unname(m["AUC"]), Somers_D = unname(m["Somers_D"]),
          OR10 = unname(m["OR10"]), AUC_PR = unname(m["AUC_PR"]),
          MaxTSS = unname(m["MaxTSS"]), CBI = unname(m["CBI"]),
          retained_frac = 1.0, accepted = unname(is.finite(m["AUC"])),
          fail_reason = if (is.finite(m["AUC"])) NA_character_ else "empirical_cv_error",
          stringsAsFactors = FALSE
        ))
      }
      ev_n <- tryCatch(
        suppressWarnings(fastesm::esm_evaluate(fit_n, sfbi_method = "none")),
        error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_eval_err")
      )
      if (inherits(ev_n, "fesm_eval_err")) return(fail_row(paste0("eval_error: ", ev_n$msg)))
      m <- ev_n$metrics
      auc_v <- m$AUC[1L]
      auc_ok <- is.finite(auc_v)
      or10_val <- if (auc_ok && isTRUE(payload$compute_or10)) suppressWarnings(.fesm_null_or10(fit_n)) else NA_real_
      data.frame(
        rep           = as.integer(rep_i),
        AUC           = if (auc_ok) auc_v else NA_real_,
        Somers_D      = if (auc_ok) (2 * auc_v - 1) else NA_real_,
        OR10          = if (auc_ok) or10_val else NA_real_,
        AUC_PR        = if (auc_ok) m$AUC_PR[1L] else NA_real_,
        MaxTSS        = if (auc_ok) m$MaxTSS[1L] else NA_real_,
        CBI           = if (auc_ok) m$CBI[1L] else NA_real_,
        retained_frac = 1.0,
        accepted      = auc_ok,
        fail_reason   = if (auc_ok) NA_character_ else "non_finite_auc",
        stringsAsFactors = FALSE
      )
    })
  })
}
