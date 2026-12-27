# Package-scope PSOCK worker wrapper reading one-time exported payload from .fesm_worker_cache
#' @keywords internal
.fesm_null_worker_run_cached <- function(task) {
  pl <- .fesm_worker_cache$null_payload
  if (is.list(task)) {
    pl$x_null_rep_single <- task$x_rep
    .fesm_null_predictor_worker(task$rep_i, pl)
  } else {
    .fesm_null_worker(task, pl)
  }
}

# Unified parity_ref mapping across single- and multi-algorithm esm_null_test() paths
.fesm_null_parity_ref <- function(method) {
  switch(
    as.character(method)[1L],
    distance_matched = "Osborne et al. (2022)",
    visited_sites    = "SDMPlay Type 1 (Guillaumot et al., 2021)",
    msr              = "Wagner & Dray (2015)",
    nlm_variogram    = "Cressie (1985) WLS + circulant GRF (adapted from Beale et al., 2008; motivation: Fourcade et al., 2018)",
    torus            = "Lotwick & Silverman (1982); Harms et al. (2001)",
    shift_rotate     = "Ridder et al. (2024)",
    bias_matched     = "Phillips et al. (2009); Barber et al. (2022)",
    .fesm_parity_ver("ENMeval")
  )
}

.fesm_null_pooled_metrics <- function(fit) {
  observed <- as.integer(fit$y)
  scores <- as.numeric(fit$oof_ens)
  observed_rows <- is.finite(scores) & !is.na(observed)
  observed <- observed[observed_rows]
  scores <- scores[observed_rows]
  presence <- observed == 1L
  background <- observed == 0L
  if (!any(presence) || !any(background)) {
    stop("OOF predictions lack finite presences or pseudo-absences for evaluation.", call. = FALSE)
  }
  auc <- .fastesm_auc(observed, scores)
  list(
    AUC = auc,
    Somers_D = 2 * auc - 1,
    AUC_PR = .fesm_average_precision(observed, scores),
    MaxTSS = .fastesm_max_tss(observed, scores)$max_tss,
    CBI = .fastesm_cbi(scores[presence], scores[background])$cbi
  )
}

# Package-scope PSOCK worker for esm_null_test() — ZERO closure capture of SpatRaster / obs_fit!
#' @keywords internal
.fesm_null_worker <- function(rep_i, payload) {
  # Propagate master RNGkind() for bit-identical 1-worker vs multi-worker PSOCK reproducibility!
  if (!is.null(payload$rng_kind)) {
    do.call(RNGkind, as.list(payload$rng_kind))
  }
  rep_seed <- as.integer(payload$base_seed) + as.integer(rep_i) * 1009L

  .fesm_with_seed(rep_seed, {
    method          <- payload$method
    base_coords     <- payload$base_coords
    base_env        <- payload$base_env
    pres_xy         <- payload$pres_xy
    pa_xy_all       <- payload$pa_xy_all
    bg_pool         <- payload$bg_pool
    use_bg_pool     <- payload$use_bg_pool
    grid_info       <- payload$grid_info
    has_env_buffer  <- payload$has_env_buffer
    min_retain      <- payload$min_retain
    max_attempts    <- payload$max_attempts
    vars            <- payload$vars
    n_pres          <- payload$n_pres
    if (identical(payload$partition_mode, "empirical_folds")) {
      return(.fesm_null_empirical_worker(rep_i, payload, rep_seed))
    }
    n_pa_rep        <- payload$n_pa_rep
    n_pa_replicates <- payload$n_pa_replicates
    fold_spec       <- payload$fold_spec
    fit_args        <- payload$fit_args

    pa_sampler_called <- FALSE
    fold_builder_called <- FALSE
    binned_divergence <- NA_real_
    faux_stopped_by <- NA_character_
    record_callbacks <- function(result) {
      if (identical(method, "distance_matched")) {
        result$binned_divergence <- binned_divergence
        result$faux_stopped_by <- faux_stopped_by
      }
      if (!is.null(payload$pa_sampler)) result$pa_sampler_called <- pa_sampler_called
      if (!is.null(payload$fold_builder)) result$fold_builder_called <- fold_builder_called
      result
    }
    fail_row <- function(ret_frac, reason, kl_val = NA_real_) {
      out_r <- data.frame(
        rep           = as.integer(rep_i),
        AUC           = NA_real_,
        Somers_D      = NA_real_,
        OR10          = NA_real_,
        AUC_PR        = NA_real_,
        MaxTSS        = NA_real_,
        CBI           = NA_real_,
        retained_frac = as.numeric(ret_frac),
        accepted      = FALSE,
        fail_reason   = as.character(reason),
        stringsAsFactors = FALSE
      )
      if (identical(method, "distance_matched")) out_r$kl_final <- as.numeric(kl_val)
      record_callbacks(out_r)
    }

    xy_to_cell <- function(xv, yv, gi) {
      col_i <- floor((xv - gi$xmin) / gi$rx) + 1L
      row_i <- floor((gi$ymax - yv) / gi$ry) + 1L
      ok <- is.finite(col_i) & is.finite(row_i) &
        col_i >= 1L & col_i <= gi$nc & row_i >= 1L & row_i <= gi$nr
      out <- rep(NA_integer_, length(xv))
      out[ok] <- (row_i[ok] - 1L) * gi$nc + col_i[ok]
      out
    }

    cell_to_xy <- function(cells, gi) {
      r0 <- ((cells - 1L) %/% gi$nc)
      c0 <- ((cells - 1L) %% gi$nc)
      cbind(
        x = gi$xmin + (c0 + 0.5) * gi$rx,
        y = gi$ymax - (r0 + 0.5) * gi$ry
      )
    }

    retained_frac <- 1.0
    kl_final_val  <- NA_real_
    ds_custom <- NULL
    if (method == "distance_matched") {
      fc <- payload$faux_cfg
      if (use_bg_pool) {
        pool_x <- as.numeric(bg_pool$x)
        pool_y <- as.numeric(bg_pool$y)
        pool_env <- bg_pool[, vars, drop = FALSE]
        pool_cells_map <- seq_len(nrow(bg_pool))
      } else if (!is.null(grid_info)) {
        xy_g <- cell_to_xy(grid_info$valid_i, grid_info)
        pool_x <- as.numeric(xy_g[, 1L])
        pool_y <- as.numeric(xy_g[, 2L])
        pool_env <- .fesm_grid_vals_slice(grid_info, grid_info$valid_i, vars)
        pool_cells_map <- grid_info$valid_i
      } else {
        pool_x <- as.numeric(base_coords$x)
        pool_y <- as.numeric(base_coords$y)
        pool_env <- base_env[, vars, drop = FALSE]
        pool_cells_map <- seq_len(nrow(base_env))
      }
      n_tot <- length(pool_x)
      obs_x_use <- as.numeric(pres_xy[, 1L])
      obs_y_use <- as.numeric(pres_xy[, 2L])
      if (length(obs_x_use) < 4L) return(fail_row(0.0, "distance_matched_min_pres"))

      raw_f <- tryCatch(
        fastnulls::null_distance_matched(
          coords         = data.frame(x = obs_x_use, y = obs_y_use),
          bg_coords      = data.frame(x = pool_x, y = pool_y),
          mode           = "intra",
          variant        = if (fc$variant_code == 0L) "osborne" else "rare_endemic",
          divergence     = c("kl", "jsd", "wasserstein")[fc$div_code + 1L],
          optimizer      = if (fc$opt_code == 0L) "greedy" else "metropolis",
          n_rep          = 1L,
          n_bins         = if (fc$n_bins == 0L) NULL else fc$n_bins,
          patience       = fc$patience,
          max_iter       = fc$max_iter,
          kl_tol         = fc$kl_tol,
          dedup_cells    = fc$dedup_cells,
          inter_weight   = 1.0,
          is_lonlat      = fc$is_lonlat,
          earth_radius_m = fc$earth_radius_m,
          seed           = as.integer(rep_seed),
          n_threads      = 1L
        ),
        error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_faux_err")
      )
      if (inherits(raw_f, "fesm_faux_err")) return(fail_row(0.0, paste0("distance_matched_error: ", raw_f$msg)))
      p_idx <- as.integer(raw_f$replicates[[1L]]$cell)
      kl_final_val <- as.numeric(raw_f$diagnostics$kl_final[1L])
      binned_divergence <- as.numeric(raw_f$diagnostics$binned_divergence[1L] %||% NA_real_)
      faux_stopped_by <- as.character(raw_f$diagnostics$stopped_by[1L])
      n_p_use <- length(p_idx)
      rem <- setdiff(seq_len(n_tot), unique(p_idx))
      if (length(rem) < 2L) return(fail_row(retained_frac, "insufficient_pa_pool", kl_final_val))
      eff_pa <- min(n_pa_rep, length(rem))
      if (!is.null(payload$pa_sampler) && use_bg_pool) {
        pool_src <- if (!is.null(payload$bg_pool_full)) payload$bg_pool_full else bg_pool
        pa_sampler_called <- TRUE
        pa_out <- tryCatch(
          payload$pa_sampler(
            pres_rows = p_idx, pool_rows = rem, pool_data = pool_src,
            n_pa_rep = eff_pa, n_pa_replicates = n_pa_replicates,
            vars = vars, seed = rep_seed
          ),
          error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_cb_err")
        )
        if (inherits(pa_out, "fesm_cb_err")) return(fail_row(retained_frac, paste0("pa_sampler_error: ", pa_out$msg), kl_final_val))
        if (inherits(pa_out, "esm_dataset")) {
          if (!all(vars %in% names(pa_out$env_data))) return(fail_row(retained_frac, "pa_sampler_missing_vars", kl_final_val))
          ds_custom <- pa_out
          n_pres_eff <- as.integer(pa_out$n_pres)
        } else if (is.list(pa_out) && length(pa_out) == n_pa_replicates) {
          r_list <- lapply(pa_out, as.integer)
          u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
          rows_u <- c(p_idx, u_pa)
          c_df <- data.frame(x = pool_x[rows_u], y = pool_y[rows_u], cell = pool_cells_map[rows_u], stringsAsFactors = FALSE)
          e_df <- pool_env[rows_u, vars, drop = FALSE]; rownames(e_df) <- NULL
          y_v <- c(rep(1L, n_p_use), rep(0L, length(u_pa)))
          pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                           dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
          pa_tab[seq_len(n_p_use), ] <- TRUE
          for (r in seq_len(n_pa_replicates)) pa_tab[n_p_use + match(r_list[[r]], u_pa), r] <- TRUE
          n_pres_eff <- n_p_use
        } else {
          return(fail_row(retained_frac, "pa_sampler_invalid_return", kl_final_val))
        }
      } else {
        r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem, size = eff_pa, replace = FALSE))
        u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
        rows_u <- c(p_idx, u_pa)
        c_df <- data.frame(x = pool_x[rows_u], y = pool_y[rows_u], cell = pool_cells_map[rows_u], stringsAsFactors = FALSE)
        e_df <- pool_env[rows_u, vars, drop = FALSE]; rownames(e_df) <- NULL
        y_v <- c(rep(1L, n_p_use), rep(0L, length(u_pa)))
        pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                         dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
        pa_tab[seq_len(n_p_use), ] <- TRUE
        for (r in seq_len(n_pa_replicates)) pa_tab[n_p_use + match(r_list[[r]], u_pa), r] <- TRUE
        n_pres_eff <- n_p_use
      }

    } else if (method == "visited_sites") {
      pool_env <- if (use_bg_pool) bg_pool[, vars, drop = FALSE] else base_env[, vars, drop = FALSE]
      pool_x   <- if (use_bg_pool) bg_pool$x else base_coords$x
      pool_y   <- if (use_bg_pool) bg_pool$y else base_coords$y
      n_tot    <- nrow(pool_env)
      elig_idx <- payload$tg_elig_idx
      sel_k    <- sample.int(length(elig_idx), size = n_pres, replace = FALSE, prob = payload$tg_elig_prob)
      p_idx    <- elig_idx[sel_k]
      rem      <- setdiff(seq_len(n_tot), p_idx)
      if (length(rem) < 2L) return(fail_row(retained_frac, "insufficient_pa_pool"))
      eff_pa   <- min(n_pa_rep, length(rem))
      if (!is.null(payload$pa_sampler) && use_bg_pool) {
        pool_src <- if (!is.null(payload$bg_pool_full)) payload$bg_pool_full else bg_pool
        pa_sampler_called <- TRUE
        pa_out <- tryCatch(
          payload$pa_sampler(
            pres_rows = p_idx, pool_rows = rem, pool_data = pool_src,
            n_pa_rep = eff_pa, n_pa_replicates = n_pa_replicates,
            vars = vars, seed = rep_seed
          ),
          error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_cb_err")
        )
        if (inherits(pa_out, "fesm_cb_err")) return(fail_row(retained_frac, paste0("pa_sampler_error: ", pa_out$msg)))
        if (inherits(pa_out, "esm_dataset")) {
          if (!all(vars %in% names(pa_out$env_data))) return(fail_row(retained_frac, "pa_sampler_missing_vars"))
          ds_custom <- pa_out
          n_pres_eff <- as.integer(pa_out$n_pres)
        } else if (is.list(pa_out) && length(pa_out) == n_pa_replicates) {
          r_list <- lapply(pa_out, as.integer)
          u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
          rows_u <- c(p_idx, u_pa)
          c_df <- data.frame(x = pool_x[rows_u], y = pool_y[rows_u], cell = rows_u, stringsAsFactors = FALSE)
          e_df <- pool_env[rows_u, vars, drop = FALSE]; rownames(e_df) <- NULL
          y_v <- c(rep(1L, n_pres), rep(0L, length(u_pa)))
          pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                           dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
          pa_tab[seq_len(n_pres), ] <- TRUE
          for (r in seq_len(n_pa_replicates)) pa_tab[n_pres + match(r_list[[r]], u_pa), r] <- TRUE
          n_pres_eff <- n_pres
        } else {
          return(fail_row(retained_frac, "pa_sampler_invalid_return"))
        }
      } else {
        r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem, size = eff_pa, replace = FALSE))
        u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
        rows_u <- c(p_idx, u_pa)
        c_df <- data.frame(x = pool_x[rows_u], y = pool_y[rows_u], cell = rows_u, stringsAsFactors = FALSE)
        e_df <- pool_env[rows_u, vars, drop = FALSE]; rownames(e_df) <- NULL
        y_v <- c(rep(1L, n_pres), rep(0L, length(u_pa)))
        pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                         dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
        pa_tab[seq_len(n_pres), ] <- TRUE
        for (r in seq_len(n_pa_replicates)) pa_tab[n_pres + match(r_list[[r]], u_pa), r] <- TRUE
        n_pres_eff <- n_pres
      }

    } else if (method == "torus") {
      p_cells0 <- xy_to_cell(pres_xy[, 1L], pres_xy[, 2L], grid_info)
      ok0 <- !is.na(p_cells0)
      if (!any(ok0)) return(fail_row(0.0, "outside_raster"))
      u_p0 <- unique(p_cells0[ok0])
      n_p0_u <- length(u_p0)
      p_r0 <- ((u_p0 - 1L) %/% grid_info$nc)
      p_c0 <- ((u_p0 - 1L) %% grid_info$nc)

      n_grid_cells <- as.numeric(grid_info$nr) * as.numeric(grid_info$nc)
      if (!is.finite(n_grid_cells) || n_grid_cells <= 1) {
        return(fail_row(0.0, "degenerate_grid"))
      }

      accepted_cells <- NULL
      best_frac <- 0.0
      for (att in seq_len(max_attempts)) {
        k_shift <- if (n_grid_cells - 1 <= .Machine$integer.max) {
          sample.int(as.integer(n_grid_cells - 1), 1L)
        } else {
          floor(stats::runif(1L, 0, n_grid_cells - 1)) + 1
        }
        dr <- as.integer(k_shift %/% grid_info$nc)
        dc <- as.integer(k_shift %% grid_info$nc)
        nr_i <- (p_r0 + dr) %% grid_info$nr
        nc_i <- (p_c0 + dc) %% grid_info$nc
        sh_cells <- nr_i * grid_info$nc + nc_i + 1L
        valid_hit <- grid_info$valid_l[sh_cells]
        u_hit <- unique(sh_cells[valid_hit])
        # Strict post-deduplication retention ratio!
        frac <- length(u_hit) / n_p0_u
        if (frac > best_frac) best_frac <- frac
        if (frac >= min_retain && length(u_hit) >= 2L) {
          accepted_cells <- u_hit
          retained_frac <- frac
          break
        }
      }
      if (is.null(accepted_cells)) return(fail_row(best_frac, "min_retain_unmet"))

      p_cells <- accepted_cells
      n_p_use <- length(p_cells)
      rem_cells <- setdiff(grid_info$valid_i, p_cells)
      if (length(rem_cells) < 2L) return(fail_row(retained_frac, "insufficient_pa_pool"))
      eff_pa <- min(n_pa_rep, length(rem_cells))
      r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem_cells, size = eff_pa, replace = FALSE))
      u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
      cells_u <- c(p_cells, u_pa)
      xy_u <- cell_to_xy(cells_u, grid_info)
      c_df <- data.frame(x = xy_u[, 1L], y = xy_u[, 2L], cell = cells_u, stringsAsFactors = FALSE)
      e_df <- .fesm_grid_vals_slice(grid_info, cells_u, vars)
      rownames(e_df) <- NULL
      y_v <- c(rep(1L, n_p_use), rep(0L, length(u_pa)))
      pa_tab <- matrix(FALSE, nrow = length(cells_u), ncol = n_pa_replicates,
                       dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
      pa_tab[seq_len(n_p_use), ] <- TRUE
      for (r in seq_len(n_pa_replicates)) pa_tab[n_p_use + match(r_list[[r]], u_pa), r] <- TRUE
      n_pres_eff <- n_p_use

    } else if (method == "shift_rotate") {
      # Rigid random rotation + translation preserving EXACT continuous inter-point geometry!
      cx <- mean(pres_xy[, 1L]); cy <- mean(pres_xy[, 2L])
      x_scale <- if (!is.null(grid_info) && isTRUE(grid_info$is_lonlat)) max(0.05, cos(cy * pi / 180.0)) else 1.0
      dx0 <- (pres_xy[, 1L] - cx) * x_scale
      dy0 <-  pres_xy[, 2L] - cy

      if (!is.null(grid_info)) {
        p_cells0 <- xy_to_cell(pres_xy[, 1L], pres_xy[, 2L], grid_info)
        n_p0_u <- max(1L, length(unique(p_cells0[!is.na(p_cells0)])))
        if (has_env_buffer && nrow(pa_xy_all) >= 2L) {
          pa_dx0 <- (pa_xy_all[, 1L] - cx) * x_scale
          pa_dy0 <-  pa_xy_all[, 2L] - cy
        } else {
          pa_dx0 <- NULL; pa_dy0 <- NULL
        }

        acc_p_cells <- NULL
        acc_p_xy <- NULL
        acc_pa_pool <- NULL
        best_frac <- 0.0
        for (att in seq_len(max_attempts)) {
          theta <- stats::runif(1L, 0.0, 2.0 * pi)
          ct <- cos(theta); st <- sin(theta)
          tgt_cell <- sample(grid_info$valid_i, 1L)
          tgt_xy <- cell_to_xy(tgt_cell, grid_info)
          rx_p <- tgt_xy[1L, 1L] + (dx0 * ct - dy0 * st) / x_scale
          ry_p <- tgt_xy[1L, 2L] + (dx0 * st + dy0 * ct)
          sh_cells <- xy_to_cell(rx_p, ry_p, grid_info)
          valid_hit <- !is.na(sh_cells) & grid_info$valid_l[ifelse(is.na(sh_cells), 1L, sh_cells)]
          if (!any(valid_hit)) next
          # Enforce strict post-deduplication retention while keeping exact continuous rotated coords!
          v_idx <- which(valid_hit)
          v_cells <- sh_cells[v_idx]
          keep_u <- !duplicated(v_cells)
          u_cells <- v_cells[keep_u]
          frac <- length(u_cells) / n_p0_u
          if (frac > best_frac) best_frac <- frac
          if (frac >= min_retain && length(u_cells) >= 2L) {
            acc_p_cells <- u_cells
            acc_p_xy <- cbind(x = rx_p[v_idx[keep_u]], y = ry_p[v_idx[keep_u]])
            retained_frac <- frac
            if (!is.null(pa_dx0)) {
              rx_a <- tgt_xy[1L, 1L] + (pa_dx0 * ct - pa_dy0 * st) / x_scale
              ry_a <- tgt_xy[1L, 2L] + (pa_dx0 * st + pa_dy0 * ct)
              pa_cells <- xy_to_cell(rx_a, ry_a, grid_info)
              pa_ok <- !is.na(pa_cells) & grid_info$valid_l[ifelse(is.na(pa_cells), 1L, pa_cells)]
              acc_pa_pool <- unique(pa_cells[pa_ok])
            }
            break
          }
        }
        if (is.null(acc_p_cells)) return(fail_row(best_frac, "min_retain_unmet"))

        p_cells <- acc_p_cells
        n_p_use <- length(p_cells)
        rem_cells <- if (has_env_buffer && length(acc_pa_pool) >= min(n_pa_rep, 10L)) {
          setdiff(acc_pa_pool, p_cells)
        } else {
          setdiff(grid_info$valid_i, p_cells)
        }
        if (length(rem_cells) < 2L) rem_cells <- setdiff(grid_info$valid_i, p_cells)
        if (length(rem_cells) < 2L) return(fail_row(retained_frac, "insufficient_pa_pool"))
        eff_pa <- min(n_pa_rep, length(rem_cells))
        r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem_cells, size = eff_pa, replace = FALSE))
        u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
        cells_u <- c(p_cells, u_pa)
        pa_xy_u <- cell_to_xy(u_pa, grid_info)
        # Keep exact continuous rotated presence coordinates + raster-extracted env values!
        c_df <- data.frame(
          x    = c(acc_p_xy[, 1L], pa_xy_u[, 1L]),
          y    = c(acc_p_xy[, 2L], pa_xy_u[, 2L]),
          cell = cells_u,
          stringsAsFactors = FALSE
        )
        e_df <- .fesm_grid_vals_slice(grid_info, cells_u, vars)
        rownames(e_df) <- NULL
        y_v <- c(rep(1L, n_p_use), rep(0L, length(u_pa)))
        pa_tab <- matrix(FALSE, nrow = length(cells_u), ncol = n_pa_replicates,
                         dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
        pa_tab[seq_len(n_p_use), ] <- TRUE
        for (r in seq_len(n_pa_replicates)) pa_tab[n_p_use + match(r_list[[r]], u_pa), r] <- TRUE
        n_pres_eff <- n_p_use
      } else {
        pool_xy <- if (use_bg_pool) as.matrix(bg_pool[, c("x", "y")]) else as.matrix(base_coords[, c("x", "y")])
        pool_env <- if (use_bg_pool) bg_pool[, vars, drop = FALSE] else base_env
        n_tot <- nrow(pool_xy)
        xr <- range(pool_xy[, 1L]); yr <- range(pool_xy[, 2L])
        acc_idx <- NULL
        acc_p_xy <- NULL
        best_frac <- 0.0
        for (att in seq_len(max_attempts)) {
          theta <- stats::runif(1L, 0.0, 2.0 * pi)
          ct <- cos(theta); st <- sin(theta)
          tgt_i <- sample.int(n_tot, 1L)
          rx_p <- pool_xy[tgt_i, 1L] + dx0 * ct - dy0 * st
          ry_p <- pool_xy[tgt_i, 2L] + dx0 * st + dy0 * ct
          in_box <- rx_p >= xr[1L] & rx_p <= xr[2L] & ry_p >= yr[1L] & ry_p <= yr[2L]
          k_in <- which(in_box)
          if (length(k_in) < 2L) next
          snapped <- vapply(k_in, function(ii) {
            which.min((pool_xy[, 1L] - rx_p[ii])^2 + (pool_xy[, 2L] - ry_p[ii])^2)
          }, integer(1))
          keep_u <- !duplicated(snapped)
          u_idx <- snapped[keep_u]
          frac <- length(u_idx) / nrow(pres_xy)
          if (frac > best_frac) best_frac <- frac
          if (frac >= min_retain && length(u_idx) >= 2L) {
            acc_idx <- u_idx
            acc_p_xy <- cbind(x = rx_p[k_in[keep_u]], y = ry_p[k_in[keep_u]])
            retained_frac <- frac
            break
          }
        }
        if (is.null(acc_idx)) return(fail_row(best_frac, "min_retain_unmet"))

        p_idx <- acc_idx
        n_p_use <- length(p_idx)
        rem <- setdiff(seq_len(n_tot), p_idx)
        if (length(rem) < 2L) return(fail_row(retained_frac, "insufficient_pa_pool"))
        eff_pa <- min(n_pa_rep, length(rem))
        r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem, size = eff_pa, replace = FALSE))
        u_pa <- sort(unique(unlist(r_list, use.names = FALSE)))
        rows_u <- c(p_idx, u_pa)
        c_df <- data.frame(
          x    = c(acc_p_xy[, 1L], pool_xy[u_pa, 1L]),
          y    = c(acc_p_xy[, 2L], pool_xy[u_pa, 2L]),
          cell = rows_u,
          stringsAsFactors = FALSE
        )
        e_df <- pool_env[rows_u, vars, drop = FALSE]
        rownames(e_df) <- NULL
        y_v <- c(rep(1L, n_p_use), rep(0L, length(u_pa)))
        pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                         dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
        pa_tab[seq_len(n_p_use), ] <- TRUE
        for (r in seq_len(n_pa_replicates)) pa_tab[n_p_use + match(r_list[[r]], u_pa), r] <- TRUE
        n_pres_eff <- n_p_use
      }

    } else if (use_bg_pool) {
      n_tot <- nrow(bg_pool)
      p_idx <- sample.int(n_tot, size = n_pres, replace = FALSE, prob = if (method == "bias_matched") payload$bias_weights else NULL)
      rem   <- setdiff(seq_len(n_tot), p_idx)
      eff_pa <- min(n_pa_rep, length(rem))
      if (!is.null(payload$pa_sampler)) {
        pool_src <- if (!is.null(payload$bg_pool_full)) payload$bg_pool_full else bg_pool
        pa_sampler_called <- TRUE
        pa_out <- tryCatch(
          payload$pa_sampler(
            pres_rows       = p_idx,
            pool_rows       = rem,
            pool_data       = pool_src,
            n_pa_rep        = eff_pa,
            n_pa_replicates = n_pa_replicates,
            vars            = vars,
            seed            = rep_seed
          ),
          error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_cb_err")
        )
        if (inherits(pa_out, "fesm_cb_err")) {
          return(fail_row(retained_frac, paste0("pa_sampler_error: ", pa_out$msg)))
        }
        if (inherits(pa_out, "esm_dataset")) {
          if (!all(vars %in% names(pa_out$env_data))) {
            return(fail_row(retained_frac, "pa_sampler_missing_vars"))
          }
          ds_custom  <- pa_out
          n_pres_eff <- as.integer(pa_out$n_pres)
        } else if (is.list(pa_out) && length(pa_out) == n_pa_replicates) {
          r_list <- lapply(pa_out, as.integer)
          u_pa   <- sort(unique(unlist(r_list, use.names = FALSE)))
          rows_u <- c(p_idx, u_pa)
          c_df   <- data.frame(x = bg_pool$x[rows_u], y = bg_pool$y[rows_u], cell = rows_u, stringsAsFactors = FALSE)
          e_df   <- bg_pool[rows_u, vars, drop = FALSE]
          rownames(e_df) <- NULL
          y_v    <- c(rep(1L, n_pres), rep(0L, length(u_pa)))
          pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                           dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
          pa_tab[seq_len(n_pres), ] <- TRUE
          for (r in seq_len(n_pa_replicates)) pa_tab[n_pres + match(r_list[[r]], u_pa), r] <- TRUE
          n_pres_eff <- n_pres
        } else {
          return(fail_row(retained_frac, "pa_sampler_invalid_return"))
        }
      } else {
        r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem, size = eff_pa, replace = FALSE))
        u_pa   <- sort(unique(unlist(r_list, use.names = FALSE)))
        rows_u <- c(p_idx, u_pa)
        c_df   <- data.frame(x = bg_pool$x[rows_u], y = bg_pool$y[rows_u], cell = rows_u, stringsAsFactors = FALSE)
        e_df   <- bg_pool[rows_u, vars, drop = FALSE]
        rownames(e_df) <- NULL
        y_v    <- c(rep(1L, n_pres), rep(0L, length(u_pa)))
        pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                         dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
        pa_tab[seq_len(n_pres), ] <- TRUE
        for (r in seq_len(n_pa_replicates)) pa_tab[n_pres + match(r_list[[r]], u_pa), r] <- TRUE
        n_pres_eff <- n_pres
      }
    } else {
      n_tot <- nrow(base_env)
      p_idx <- sample.int(n_tot, size = n_pres, replace = FALSE, prob = if (method == "bias_matched") payload$bias_weights else NULL)
      rem   <- setdiff(seq_len(n_tot), p_idx)
      eff_pa <- min(n_pa_rep, length(rem))
      r_list <- lapply(seq_len(n_pa_replicates), function(r) sample(rem, size = eff_pa, replace = FALSE))
      u_pa   <- sort(unique(unlist(r_list, use.names = FALSE)))
      rows_u <- c(p_idx, u_pa)
      c_df   <- base_coords[rows_u, , drop = FALSE]
      rownames(c_df) <- NULL
      e_df   <- base_env[rows_u, vars, drop = FALSE]
      rownames(e_df) <- NULL
      y_v    <- c(rep(1L, n_pres), rep(0L, length(u_pa)))
      pa_tab <- matrix(FALSE, nrow = length(rows_u), ncol = n_pa_replicates,
                       dimnames = list(NULL, paste0("PA", seq_len(n_pa_replicates))))
      pa_tab[seq_len(n_pres), ] <- TRUE
      for (r in seq_len(n_pa_replicates)) pa_tab[n_pres + match(r_list[[r]], u_pa), r] <- TRUE
      n_pres_eff <- n_pres
    }

    ds_null <- if (!is.null(ds_custom)) {
      ds_custom
    } else {
      structure(
        list(
          coords          = c_df,
          env_data        = e_df,
          y               = y_v,
          pa_table        = pa_tab,
          n_pres          = n_pres_eff,
          n_pa_per_rep    = eff_pa,
          n_replicates    = n_pa_replicates,
          accessible_area = NULL,
          provenance      = list(stage = "null_draw", method = method,
                                 n_pres = n_pres_eff, n_pa_per_rep = eff_pa,
                                 n_replicates = n_pa_replicates, retained_frac = retained_frac,
                                 kl_final = kl_final_val)
        ),
        class = "esm_dataset"
      )
    }

    if (isTRUE(payload$draw_only)) {
      if (identical(method, "distance_matched")) {
        ds_null$provenance$kl_final <- kl_final_val
        ds_null$provenance$binned_divergence <- binned_divergence
        ds_null$provenance$faux_stopped_by <- faux_stopped_by
      }
      return(ds_null)
    }

    # Preserve FULL CV specification without silently falling back to random CV!
    if (!is.null(payload$fold_builder)) {
      fold_builder_called <- TRUE
      f_use <- tryCatch(
        .null_rebuild_folds(payload, ds_null, rep_seed),
        error = function(e) NULL
      )
      if (is.null(f_use) || !inherits(f_use, "esm_folds")) {
        return(fail_row(retained_frac, "fold_builder_error", kl_final_val))
      }
    } else {
      f_use <- tryCatch(
        suppressWarnings(fastesm::esm_make_folds(
          dataset         = ds_null,
          method          = fold_spec$method,
          k               = min(fold_spec$k, max(2L, n_pres_eff)),
          num_grids       = if (!is.null(fold_spec$num_grids)) fold_spec$num_grids else 15L,
          min_res_mult    = if (!is.null(fold_spec$min_res_mult)) fold_spec$min_res_mult else 2,
          max_res_mult    = if (!is.null(fold_spec$max_res_mult)) fold_spec$max_res_mult else 20,
          band_axis       = fold_spec$band_axis,
          n_splits        = fold_spec$n_splits,
          train_prop      = fold_spec$train_prop,
          pred_coords     = fold_spec$pred_coords,
          maxp            = fold_spec$maxp,
          is_lonlat       = fold_spec$is_lonlat,
          env_vars        = fold_spec$env_vars,
          buffer_m        = if (!is.null(fold_spec$buffer_m)) fold_spec$buffer_m else 0,
          strat_var       = fold_spec$strat_var,
          env_block_scope = if (!is.null(fold_spec$env_block_scope)) fold_spec$env_block_scope else "presences",
          n_threads       = 1L,
          seed            = rep_seed
        )),
        error = function(e) NULL
      )
      if (is.null(f_use)) return(fail_row(retained_frac, "cv_error", kl_final_val))
    }
    if (.fesm_null_fold_downgraded(f_use, fold_spec$method)) {
      return(fail_row(retained_frac, "cv_fallback_rejected", kl_final_val))
    }

    if (!is.null(payload$custom_learner)) {
      ev_g <- tryCatch(
        suppressWarnings(.fesm_generic_cv_eval(
          dataset = ds_null, folds = f_use, vars = vars,
          fit_fn = payload$custom_learner$fit, pred_fn = payload$custom_learner$predict,
          partition_mode = "refit_folds", compute_or10 = isTRUE(payload$compute_or10),
          seed = rep_seed
        )),
        error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
      )
      if (inherits(ev_g, "fesm_fit_err")) {
        return(fail_row(retained_frac, paste0("fit_error: ", ev_g$msg), kl_final_val))
      }
      # reject partial CV split failures so null replicates never mix split denominators!
      if (isTRUE(ev_g$n_splits_failed > 0L) || isTRUE(ev_g$n_splits_ok < ev_g$n_splits_attempted)) {
        return(fail_row(retained_frac, paste0("partial_cv_split_failure: ", ev_g$fail_reason %||% "learner_error"), kl_final_val))
      }
      mg <- ev_g$metrics
      out_row <- data.frame(
        rep           = as.integer(rep_i),
        AUC           = unname(mg["AUC"]),
        Somers_D      = unname(mg["Somers_D"]),
        OR10          = unname(mg["OR10"]),
        AUC_PR        = unname(mg["AUC_PR"]),
        MaxTSS        = unname(mg["MaxTSS"]),
        CBI           = unname(mg["CBI"]),
        retained_frac = retained_frac,
        accepted      = unname(is.finite(mg["AUC"])),
        fail_reason   = if (is.finite(mg["AUC"])) NA_character_ else (if (!is.na(ev_g$fail_reason)) ev_g$fail_reason else "cv_error"),
        stringsAsFactors = FALSE
      )
      if (identical(method, "distance_matched")) out_row$kl_final <- kl_final_val
      return(record_callbacks(out_row))
    }

    need_split_cache <- isTRUE(payload$compute_or10)
    if (need_split_cache) attr(ds_null, ".fesm_keep_split_preds") <- TRUE
    fit_n <- tryCatch(
      suppressWarnings(.fesm_null_fit(ds_null, f_use, vars, payload$model_settings, rep_seed,
                                      oof_only = TRUE)),
      error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err")
    )
    if (need_split_cache) attr(ds_null, ".fesm_keep_split_preds") <- NULL
    .fesm_after_firth(fit_n, function(fit_n) {
      if (inherits(fit_n, "fesm_fit_err")) {
        return(fail_row(retained_frac, paste0("fit_error: ", fit_n$msg), kl_final_val))
      }
      ev_n <- tryCatch(
        suppressWarnings(.fesm_null_pooled_metrics(fit_n)),
        error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_eval_err")
      )
      if (inherits(ev_n, "fesm_eval_err")) {
        return(fail_row(retained_frac, paste0("eval_error: ", ev_n$msg), kl_final_val))
      }
      m <- ev_n
      auc_v <- m$AUC
      auc_ok <- is.finite(auc_v)
      or10_val <- if (auc_ok && isTRUE(payload$compute_or10)) suppressWarnings(.fesm_null_or10(fit_n)) else NA_real_
      out_row <- data.frame(
        rep           = as.integer(rep_i),
        AUC           = if (auc_ok) auc_v else NA_real_,
        Somers_D      = if (auc_ok) m$Somers_D else NA_real_,
        OR10          = if (auc_ok) or10_val else NA_real_,
        AUC_PR        = if (auc_ok) m$AUC_PR[1L] else NA_real_,
        MaxTSS        = if (auc_ok) m$MaxTSS[1L] else NA_real_,
        CBI           = if (auc_ok) m$CBI[1L] else NA_real_,
        retained_frac = retained_frac,
        accepted      = auc_ok,
        fail_reason   = if (auc_ok) NA_character_ else "non_finite_auc",
        stringsAsFactors = FALSE
      )
      if (identical(method, "distance_matched")) out_row$kl_final <- kl_final_val
      record_callbacks(out_row)
    })
  })
}

#' Multi-Algorithm ESM Null-Model Tests with Reusable Background Pools
#'
#' Compares observed ESM performance with four randomisation families across all
#' nine algorithms and consensus ensembles. Null draws use the observed presence
#' count, predictor set, accessible calibration pool and cross-validation design:
#' \itemize{
#'   \item `"random"`: Raes & ter Steege (2007) random presence draws without
#'     replacement from the calibration pool or `bg_pool`.
#'   \item `"shift_rotate"`: Ridder et al. (2024) `ShiftandRotate` spatially
#'     structured environmental null preserving exact continuous rigid
#'     inter-point occurrence geometry and predictor covariance while decoupling
#'     species--environment alignment via random rigid rotation
#'     \eqn{\theta \in [0, 2\pi)} and translation. Automatically executes the
#'     broader-raster window shift-and-rotate when `env_buffer` is supplied, and
#'     runs constrained rigid occurrence shift-and-rotate inside `M`
#'     (`env_raster` / `bg_pool`) otherwise.
#'   \item `"torus"`: 2D toroidal grid shift across `env_raster`. The periodic
#'     occurrence pattern is preserved before masking. Accepted draws with
#'     `retained_frac < 1` have lost occurrence cells to the mask.
#'   \item `"bias_matched"`: weighted presence draws without replacement from
#'     the calibration pool, using an accessibility or target-group bias surface.
#'   \item `"distance_matched"`: Osborne et al. (2022) distance-matched spatially
#'     structured occurrence null constrained inside accessible area `M` via
#'     compiled C++17 (`fastnulls::null_distance_matched()`), appending `kl_final`,
#'     `binned_divergence`, and `faux_stopped_by` to
#'     `$null_dist`.
#'   \item `"visited_sites"` (canonical alias `"target_group"`): SDMPlay Type 1
#'     presence draws restricted to visited target-group sites inside `M`
#'     (`tg_weight = "unique_sites"` or `"visit_frequency"`).
#'   \item `"msr"`: predictor-field Moran Spectral Randomization (`fastnulls::null_msr()`)
#'     keeping observation coordinates, `y`, and `pa_table` strictly fixed while
#'     generating coherent spatial surrogate predictor fields \eqn{X^*} over `M`.
#'   \item `"nlm_variogram"`: predictor-field variogram-matched neutral landscapes
#'     (`fastnulls::null_landscape(..., type = "variogram_match")`) keeping coordinates,
#'     `y`, and `pa_table` strictly fixed.
#' }
#'
#' @param dataset An `"esm_dataset"` object.
#' @param obs_eval Optional `"esm_eval"` object for the observed species (if
#'   `NULL`, automatically fits and evaluates the observed dataset using `vars`,
#'   `folds`, and `fit_args`). For a finite CBI in `"refit_folds"` mode, use
#'   pooled out-of-fold pseudo-absences with `boyce_window = 0.1` and
#'   `boyce_steps = 101L` to match the null evaluation.
#' @param vars Optional predictor vector or `"esm_varselect"` object (defaults to
#'   all predictors in `dataset$env_data`).
#' @param folds Optional `"esm_folds"` object for the observed fit and to inherit
#'   full CV specification (`method`, `k`, `band_axis`, `n_splits`, `train_prop`,
#'   `env_vars`, `maxp`, `is_lonlat`) for null replicates without silently
#'   degrading to random CV.
#' @param n_rep Number of null replicates (default `99L`).
#' @param method Null model type: `"random"` (default), `"shift_rotate"`,
#'   `"torus"`, `"bias_matched"`, `"distance_matched"`, `"visited_sites"`
#'   (canonical alias `"target_group"`, preserving legacy `method = "t"` ->
#'   `"torus"`), `"msr"`, or `"nlm_variogram"`.
#' @param bg_pool Optional `data.frame` containing `x`, `y`, and all `vars`
#'   representing the full background pool inside accessible area `M` from which
#'   null presences and pseudo-absences are drawn. Also accepts the plain-R
#'   `esm_null_pool` returned by `return_pool = TRUE`.
#' @param env_raster Optional `terra::SpatRaster` covering the study/calibration
#'   area `M`, or a raster-backed `esm_null_pool` (required for `method = "torus"` and recommended for
#'   `method = "shift_rotate"`). Values are pre-extracted into plain matrices
#'   before PSOCK dispatch so multi-worker execution is completely pointer-safe.
#' @param env_buffer Optional broader `terra::SpatRaster` extending beyond `M`
#'   for `method = "shift_rotate"` (enables the Ridder et al. 2024 broader-raster
#'   window shift-and-rotate).
#' @param min_retain Strict minimum fraction of unique presence cells that must
#'   land on valid non-NA cells (after deduplication) before a shifted/rotated
#'   null draw is accepted (default `0.90`). Replicates failing to meet
#'   `min_retain` within `max_attempts` are recorded as `NA` (`accepted = FALSE`).
#'   The function neither accepts degraded draws nor substitutes random points.
#' @param max_attempts Maximum rigid placement attempts per replicate before
#'   marking a draw failed (default `500L`).
#' @param fit_args Named list of arguments forwarded to [esm_fit()] (e.g.,
#'   `list(num_trees = 200L, cv_num_trees = 100L, weighting = "somers_d")`).
#'   Numeric Firth fits with `oof_only = TRUE` batch eligible null draws by
#'   default. Set `fit_args = list(training_backend = "reference")` to opt out.
#' @param n_workers Number of parallel PSOCK worker processes (default `1L`).
#'   Workers always run single-threaded (`n_threads = 1L`) and inherit master
#'   `RNGkind()` for bit-identical 1-vs-multi-worker reproducibility.
#' @param seed Deterministic base integer seed (default `1L`).
#'
#' @param obs_fit Optional observed `esm_fit`, `esm_multi_fit`, or `esm_ensemble`.
#'   Inherits predictors, exact folds, algorithm settings, backend, class balance
#'   and weighting rules. Explicit `fit_args` override inherited fitting settings.
#'   Consensus retention and weights are recomputed by the same rules for each
#'   null replicate. A multi-fit returns one result per algorithm in `by_algorithm`.
#' @param algorithm Optional algorithm name. Defaults to the observed fit's
#'   algorithm, or `"rf"` without a fit. Selects members of an observed multi-fit.
#' @param bias_surface For `"bias_matched"`, a non-negative finite numeric weight
#'   vector aligned to all pool rows or valid rows, an exactly aligned single-layer
#'   `SpatRaster`, or a `sampbias` object. The optional `sampbias::project_bias()`
#'   adapter uses the unique layer combining all bias factors. Projection errors
#'   are reported; an explicit joint sampling-rate raster can also be supplied.
#'   At least `n_pres` positive weights are required. Table coordinates used with
#'   a bias raster must already be in that raster's coordinate reference system.
#' @param partition_mode `"refit_folds"` (default) regenerates the observed fold
#'   design for each null dataset. `"empirical_folds"` retains exact empirical
#'   held-out records and samples from their already partitioned background,
#'   following the ENMeval null-model evaluation design. It does not assign new
#'   raster cells to inferred spatial partitions.
#' @param return_pool Logical; return the reusable plain-R environmental pool.
#' @param oof_only Logical; if `TRUE`, skips full-data fits and projection bundle
#'   compilation inside null replicates (retaining exact `cv_num_trees` and
#'   bit-identical OOF metrics; default `FALSE`).
#' @param compute_or10 Logical; if `FALSE` in `"refit_folds"` mode, skips the
#'   secondary CV refit pass required only for `OR10` and sets `OR10 = NA_real_`
#'   (default `TRUE`).
#' @param pa_sampler Optional plain-R callback
#'   `function(pres_rows, pool_rows, pool_data, n_pa_rep, n_pa_replicates, vars, seed)`
#'   replaying the exact observed pseudo-absence sampling and dataset assembly
#'   (receiving all columns of `bg_pool`, including auxiliary stratification
#'   covariates not in `vars`). May return either a list of `n_pa_replicates`
#'   integer pool-row vectors or a complete `"esm_dataset"` object. Supported
#'   in `"refit_folds"` mode for `"distance_matched"`, `"visited_sites"`, and
#'   `"random"` or `"bias_matched"` with an explicit pool.
#' @param precomputed_folds Validated observed folds from [esm_make_folds()].
#'   Mutually exclusive with `folds`. In refit mode the builder must return
#'   fresh folds for each null dataset using the supplied replicate seed.
#' @param fold_builder Optional plain-R callback `function(dataset, seed)`
#'   returning an `"esm_folds"` object in `"refit_folds"` mode. It builds the
#'   observed folds when these are absent, and the folds for each null draw.
#'   For a spatial or environmental reference, null draws that fall back to
#'   random stratified folds are rejected.
#' @param min_valid_frac Minimum fraction of requested replicates required to
#'   report `p_value_valid` in `$summary` (default `0.95`, e.g., `>= 190/199`).
#'   `$summary$p_value_strict` always requires `n_valid == n_requested`.
#' @param target_group For `method = "visited_sites"` (alias `"target_group"`),
#'   a `data.frame`, `matrix`, or `terra::SpatVector` of visited target-group
#'   occurrences inside accessible area `M`.
#' @param tg_weight Weighting law for `method = "visited_sites"`:
#'   `"unique_sites"` (default; uniform without-replacement draws over unique
#'   visited cells inside `M`, SDMPlay Type 1 parity) or `"visit_frequency"`
#'   (without-replacement draws weighted by site visit frequency).
#' @param method_args Optional named list of method-specific parameters (e.g.,
#'   `variant`, `divergence`, `optimizer`, `n_bins`, `patience`, `max_iter`,
#'   `dedup_cells` for `method = "distance_matched"`, or `engine`, `graph`,
#'   `disconnected`, `basis` for `method = "msr"`, or `cov_model`, `trend`,
#'   `marginal` for `method = "nlm_variogram"`).
#' @param user_model Optional custom modeling callback list
#'   `list(fit = function(x_train, y_train, seed) ..., predict = function(model, x_new) ..., name = "custom")`
#'   evaluated identically across observed and null models via the generic
#'   per-fold prediction engine (supports all 6 metrics including `OR10`;
#'   determinism depends on caller-supplied code).
#' @param model_scope `"esm"` (default; bivariate Ensemble of Small Models /
#'   consensus ensemble) or `"full_sdm"` (multivariate model fitted on all `vars`
#'   simultaneously across any of the 9 supported learners `rf`, `glm`, `gam`,
#'   `ann`, `gbm`, `maxnet`, `sre`, `mars`, `svm`).
#' @param eval_env For predictor-field nulls (`method = "msr"` or
#'   `"nlm_variogram"`) under `partition_mode = "empirical_folds"`:
#'   `"null_field"` (default; evaluates held-out folds on the coherent surrogate
#'   field \eqn{X^*}) or `"observed_transfer"` (evaluates on observed \eqn{X},
#'   recording transfer recorded metadata).
#'
#' @details In empirical mode, random and bias-matched draws preserve presence
#'   counts within complete train/test/excluded membership patterns. Insufficient
#'   background support is an error. Structured draws retain their geometry and
#'   inherit memberships from the sampled background records; failed placements
#'   retain the usual `min_retain` failure record. Empirical presence rows are
#'   used for held-out scoring only, and shared background rows keep their roles.
#'   Background records sampled as null presences remain in the shared background.
#'
#'   The four original refit-mode metrics retain pooled OOF evaluation. Empirical
#'   mode reports means of finite replicate/fold scores for both observed and null
#'   models. `Somers_D` is `2 * AUC - 1`. `OR10` averages held-out presence omission
#'   across replicate/fold fits, each using its own type-7 10th-percentile training
#'   presence threshold and the strict comparison `prediction < threshold`.
#'   Saved fits do not retain CV models, so these training predictions are
#'   reconstructed with the original deterministic seeds. Supplying only
#'   `obs_eval` leaves observed OR10 unavailable; supply `obs_fit` for that metric.
#'   Empirical mode requires the observed fit, or fits it in this call.
#'
#'   OR10 uses the lower-tail Monte Carlo p-value
#'   `(sum(null <= observed + 1e-12) + 1) / (N + 1)`; discrimination metrics use
#'   the upper tail. `N` is the number of finite null scores for that metric.
#'   These are randomisation p-values, distinct from ENMeval's normal-theory
#'   z-score p-values. Original designs are credited to Raes and ter Steege,
#'   Merckx and colleagues, Guillaumot and colleagues (`SDMPlay`), Bohl and
#'   colleagues, Kass and colleagues, Bahn and McGill, Osborne and colleagues,
#'   Wagner and Dray, Beale and colleagues, and Ridder and colleagues.
#'
#' @return An object of class `"esm_null_test"` with `$observed` (named numeric
#'   vector), `$null_dist` (`data.frame` of `n_rep` null metrics), `$summary`
#'   (`data.frame` with `metric`, `observed`, `null_mean`, `null_sd`, `null_q05`, `null_q95`,
#'   `z_score`, one-tailed Monte Carlo `p_value`, and `p_direction`), optional
#'   `$pool`, and `$provenance`. Multi-fit results also contain `by_algorithm`
#'   and an `algorithm` column in the stacked distribution and summary tables.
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
#' Guillaumot, C., Martin, A., Eléaume, M., Danis, B. & Saucède, T. (2021).
#' *SDMPlay: Species Distribution Modelling Playground*. CRAN R package (Type 1
#' visited-sites null model). <https://CRAN.R-project.org/package=SDMPlay>.
#'
#' Merckx, B., Steyaert, M., Vanreusel, A., Vincx, M. & Vanaverbeke, J. (2011).
#' Null models reveal preferential sampling, spatial autocorrelation and
#' overfitting in habitat suitability modelling. *Ecological Modelling*,
#' 222(3), 588-597. <https://doi.org/10.1016/j.ecolmodel.2010.11.016>.
#'
#' Lotwick, H. W. & Silverman, B. W. (1982). Methods for analysing spatial
#' processes of several types of points. *Journal of the Royal Statistical
#' Society Series B: Statistical Methodology*, 44(3), 406-413.
#' <https://doi.org/10.1111/j.2517-6161.1982.tb01221.x>. (Toroidal shift null
#' model.)
#'
#' Harms, K. E., Condit, R., Hubbell, S. P. & Foster, R. B. (2001). Habitat
#' associations of trees and shrubs in a 50-ha neotropical forest plot.
#' *Journal of Ecology*, 89(6), 947-959.
#' <https://doi.org/10.1111/j.1365-2745.2001.00615.x>. (Toroidal-translation
#' test.)
#'
#' Ridder, G. I., Hardy, O. J. & Ovaskainen, O. (2024). Generating spatially
#' realistic environmental null models with the shift-&-rotate approach helps
#' evaluate false positives in species distribution modelling.
#' *Methods in Ecology and Evolution*, 15(12), 2331-2342.
#' <https://doi.org/10.1111/2041-210X.14443>.
#' @export
esm_null_test <- function(dataset,
                          obs_eval = NULL,
                          vars = NULL,
                          folds = NULL,
                          n_rep = 99L,
                          method = c("random", "shift_rotate", "torus", "bias_matched",
                                     "distance_matched", "visited_sites", "msr", "nlm_variogram"),
                          bg_pool = NULL,
                          env_raster = NULL,
                          env_buffer = NULL,
                          min_retain = 0.90,
                          max_attempts = 500L,
                          fit_args = list(num_trees = 200L, cv_num_trees = 100L),
                          n_workers = 1L,
                          seed = 1L,
                          obs_fit = NULL,
                          algorithm = NULL,
                          bias_surface = NULL,
                          partition_mode = c("refit_folds", "empirical_folds"),
                          return_pool = FALSE,
                          oof_only = FALSE,
                          compute_or10 = TRUE,
                          pa_sampler = NULL,
                          fold_builder = NULL,
                          min_valid_frac = 0.95,
                          target_group = NULL,
                          tg_weight = c("unique_sites", "visit_frequency"),
                          method_args = list(),
                          user_model = NULL,
                          model_scope = c("esm", "full_sdm"),
                          eval_env = c("null_field", "observed_transfer"),
                          precomputed_folds = NULL) {
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  }
  # Preserve legacy method = "t" -> "torus" while supporting "target_group" alias / genuine prefix
  if (is.character(method) && length(method) == 1L && nzchar(method)) {
    if (identical(method, "target_group") || (nchar(method) >= 2L && startsWith("target_group", method))) {
      method <- "visited_sites"
    }
  }
  method <- match.arg(method)
  tg_weight <- match.arg(tg_weight)
  scope_supplied <- !missing(model_scope)
  model_scope <- match.arg(model_scope)
  eval_env <- match.arg(eval_env)
  if (!is.list(method_args)) stop("`method_args` must be a named list.", call. = FALSE)
  if (!is.null(user_model) && scope_supplied && model_scope != "esm") {
    stop("Specify either `user_model` or `model_scope = 'full_sdm'`, not both.", call. = FALSE)
  }
  if (!is.null(user_model) && !is.null(obs_fit)) {
    stop("Do not supply bivariate `obs_fit` alongside `user_model`; observed performance is computed identically via `user_model`.", call. = FALSE)
  }
  if (model_scope == "full_sdm" && !is.null(obs_fit) &&
      (inherits(obs_fit, "esm_fit") || inherits(obs_fit, "esm_ensemble") || inherits(obs_fit, "esm_multi_fit"))) {
    stop("Bivariate `obs_fit` is incompatible with `model_scope = 'full_sdm'`; omit `obs_fit` so observed and null multivariate full-SDM models are fitted identically.", call. = FALSE)
  }
  if (!is.logical(oof_only) || length(oof_only) != 1L || is.na(oof_only)) {
    stop("`oof_only` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(compute_or10) || length(compute_or10) != 1L || is.na(compute_or10)) {
    stop("`compute_or10` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(pa_sampler) && !is.function(pa_sampler)) {
    stop("`pa_sampler` must be a function or NULL.", call. = FALSE)
  }
  if (!is.null(fold_builder) && !is.function(fold_builder)) {
    stop("`fold_builder` must be a function or NULL.", call. = FALSE)
  }
  if (!is.numeric(min_valid_frac) || length(min_valid_frac) != 1L ||
      !is.finite(min_valid_frac) || min_valid_frac <= 0 || min_valid_frac > 1) {
    stop("`min_valid_frac` must be a single numeric value in (0, 1].", call. = FALSE)
  }
  default_fit_args <- missing(fit_args)
  validated <- !is.null(precomputed_folds)
  folds <- .resolve_folds(dataset, folds, precomputed_folds)
  if (inherits(obs_fit, "esm_multi_fit")) {
    selected <- if (is.null(algorithm)) names(obs_fit$fits) else algorithm
    if (!all(selected %in% names(obs_fit$fits))) stop("Requested algorithm is absent from obs_fit.", call. = FALSE)
    results <- lapply(selected, function(name) esm_null_test(dataset, obs_eval = if (is.null(obs_eval)) NULL else obs_eval[[name]],
      vars = vars, folds = if (!validated) folds, precomputed_folds = precomputed_folds,
      n_rep = n_rep, method = method, bg_pool = bg_pool,
      env_raster = env_raster, env_buffer = env_buffer, min_retain = min_retain,
      max_attempts = max_attempts, fit_args = if (default_fit_args) list() else fit_args,
      n_workers = n_workers, seed = seed, obs_fit = obs_fit$fits[[name]],
      bias_surface = bias_surface, partition_mode = partition_mode, return_pool = return_pool,
      oof_only = oof_only, compute_or10 = compute_or10, pa_sampler = pa_sampler,
      fold_builder = fold_builder, min_valid_frac = min_valid_frac,
      target_group = target_group, tg_weight = tg_weight, method_args = method_args,
      user_model = user_model, model_scope = model_scope, eval_env = eval_env))
    names(results) <- selected
    if (length(results) == 1L) return(results[[1L]])
    stack <- function(field) do.call(rbind, lapply(selected, function(name) {
      value <- results[[name]][[field]]; value$algorithm <- name; value
    }))
    return(.fesm_attach_meta(
      structure(list(by_algorithm = results, null_dist = stack("null_dist"),
        summary = stack("summary"), pool = if (return_pool) results[[1L]]$pool else NULL,
        provenance = list(method = method, partition_mode = match.arg(partition_mode),
                          algorithms = selected, n_rep = n_rep)), class = "esm_null_test"),
      function_name  = "esm_null_test",
      algorithm      = selected,
      engine_used    = "multi_algorithm_null",
      n_threads      = as.integer(n_workers),
      seed           = as.integer(seed),
      null_method    = method,
      partition_mode = match.arg(partition_mode),
      parity_ref     = .fesm_null_parity_ref(method)
    ))
  }
  settings <- .fesm_null_settings(obs_fit, algorithm, fit_args, default_fit_args)
  algorithms <- vapply(settings$members, function(value) value$algorithm, character(1))
  custom_learner <- NULL
  if (!is.null(user_model)) {
    custom_learner <- .fesm_validate_user_model(user_model)
    algorithms <- custom_learner$name
  } else if (model_scope == "full_sdm") {
    alg_sdm <- if (!is.null(algorithm)) algorithm[1L] else if (!is.null(fit_args$algorithm)) fit_args$algorithm[1L] else "rf"
    custom_learner <- .fesm_make_full_sdm_learner(alg_sdm, if (default_fit_args) list() else fit_args)
    algorithms <- alg_sdm
  } else {
    if (any(!algorithms %in% .fesm_supported_algorithms())) stop("Unsupported null-model algorithm.", call. = FALSE)
    for (value in algorithms) .fesm_check_algo_pkg(value)
  }
  if (!is.null(obs_fit)) {
    if (!identical(as.integer(dataset$y), as.integer(obs_fit$y))) stop("Observed fit responses do not match dataset.", call. = FALSE)
    if (!isTRUE(all.equal(dataset$env_data[, obs_fit$vars, drop = FALSE],
                           obs_fit$cal_data[, obs_fit$vars, drop = FALSE],
                           tolerance = 0, check.attributes = FALSE)) ||
        !identical(unname(dataset$pa_table), unname(obs_fit$pa_table))) {
      stop("Observed fit predictors or pseudo-absence memberships do not match dataset.", call. = FALSE)
    }
    coordinate_reference <- if (inherits(obs_fit, "esm_ensemble")) obs_fit$fits[[1L]] else obs_fit
    if (!isTRUE(all.equal(dataset$coords[, c("x", "y"), drop = FALSE],
                           coordinate_reference$cal_coords[, c("x", "y"), drop = FALSE],
                           tolerance = 0, check.attributes = FALSE))) {
      stop("Observed fit coordinates do not match dataset.", call. = FALSE)
    }
    if (inherits(vars, "esm_varselect")) vars <- vars$selected_vars
    if (!is.null(vars) && !identical(as.character(vars), obs_fit$vars)) {
      stop("Supplied vars must match the observed fit predictors and order.", call. = FALSE)
    }
    if (is.null(vars)) vars <- obs_fit$vars
    if (validated && !identical(folds$validation, obs_fit$folds$validation)) {
      stop("Precomputed design differs from the observed fit.", call. = FALSE)
    }
    if (is.null(folds)) {
      folds <- obs_fit$folds
    } else if (!identical(lapply(seq_len(folds$n_replicates), function(r) .fesm_fold_state_mat(folds, r)),
                           lapply(seq_len(obs_fit$folds$n_replicates), function(r) .fesm_fold_state_mat(obs_fit$folds, r)))) {
      stop("Supplied folds must retain the observed fit memberships.", call. = FALSE)
    }
  }
  partition_mode <- match.arg(partition_mode)
  is_pred_null <- method %in% c("msr", "nlm_variogram")
  explicit_pool <- !is.null(bg_pool) || !is.null(env_raster) || !is.null(env_buffer)
  if (!is.null(pa_sampler)) {
    supported <- method %in% c("distance_matched", "visited_sites") ||
      (method %in% c("random", "bias_matched") && (!is.null(bg_pool) || !is.null(env_raster)))
    if (partition_mode != "refit_folds" || !supported) {
      stop("`pa_sampler` requires a supported occurrence null in `refit_folds` mode and an explicit pool for random or bias-matched draws.",
           call. = FALSE)
    }
  }
  if (!is.null(fold_builder) && partition_mode != "refit_folds") {
    stop("`fold_builder` requires `partition_mode = 'refit_folds'`.", call. = FALSE)
  }
  if (!is.null(fold_builder) && !is.null(obs_eval) && is.null(folds)) {
    stop("Supply matching observed `folds` when using both `obs_eval` and `fold_builder`.", call. = FALSE)
  }
  if (!is.logical(return_pool) || length(return_pool) != 1L || is.na(return_pool)) stop("return_pool must be TRUE or FALSE.", call. = FALSE)
  # Preserve caller's .Random.seed across PSOCK cluster setup (makeCluster draws a random port!)
  has_seed0 <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed0) old_seed0 <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has_seed0) {
      assign(".Random.seed", old_seed0, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  n_rep <- max(1L, as.integer(n_rep))
  n_workers <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
  min_retain <- min(1.0, max(0.1, as.numeric(min_retain)))
  max_attempts <- max(10L, as.integer(max_attempts))

  if (inherits(vars, "esm_varselect")) vars <- vars$selected_vars
  if (is.null(vars)) vars <- names(dataset$env_data)
  vars <- intersect(as.character(vars), names(dataset$env_data))
  if (length(vars) < 2L) stop("At least 2 predictors are required.", call. = FALSE)

  n_pres <- as.integer(dataset$n_pres)
  env_raster_raw <- env_raster
  pool_input <- if (method == "shift_rotate" && !is.null(env_buffer)) env_buffer else
    if (method %in% c("shift_rotate", "torus", "msr", "nlm_variogram") && !is.null(env_raster)) env_raster else
    if (!is.null(bg_pool)) bg_pool else if (!is.null(env_raster)) env_raster else
      data.frame(dataset$coords[, c("x", "y")], dataset$env_data, check.names = FALSE)
  pool <- .fesm_null_pack(pool_input)
  selected_pool <- .fesm_null_select_pool(pool, vars, n_pres)
  bias_weights <- if (method == "bias_matched") .fesm_null_bias(bias_surface, pool, selected_pool, n_pres) else NULL
  tg_info <- if (method == "visited_sites") {
    .fesm_null_target_group(target_group, tg_weight, pool, selected_pool, n_pres,
                            enforce_min = identical(partition_mode, "refit_folds"))
  } else NULL
  faux_cfg <- if (method == "distance_matched") {
    fc_var <- match.arg(if (is.null(method_args$variant)) "osborne" else method_args$variant, c("osborne", "rare_endemic"))
    fc_div <- match.arg(if (is.null(method_args$divergence)) "kl" else method_args$divergence, c("kl", "jsd", "wasserstein"))
    fc_opt <- match.arg(if (is.null(method_args$optimizer)) "greedy" else method_args$optimizer, c("greedy", "metropolis"))
    if (fc_var == "osborne" && (fc_div != "kl" || fc_opt != "greedy")) {
      stop("`method_args$variant = 'osborne'` requires `divergence = 'kl'` and `optimizer = 'greedy'`.", call. = FALSE)
    }
    if (n_pres < 4L) stop("`method = 'distance_matched'` requires at least 4 presences.", call. = FALSE)
    list(
      variant_code   = if (fc_var == "osborne") 0L else 1L,
      div_code       = switch(fc_div, kl = 0L, jsd = 1L, wasserstein = 2L),
      opt_code       = if (fc_opt == "greedy") 0L else 1L,
      n_bins         = if (is.null(method_args$n_bins)) (if (fc_var == "osborne") 20L else 0L) else max(2L, as.integer(method_args$n_bins)),
      patience       = if (is.null(method_args$patience)) 10000L else max(1L, as.integer(method_args$patience)),
      max_iter       = if (is.null(method_args$max_iter)) 200000L else max(1L, as.integer(method_args$max_iter)),
      kl_tol         = if (is.null(method_args$kl_tol)) 0.0 else as.numeric(method_args$kl_tol),
      dedup_cells    = isTRUE(if (is.null(method_args$dedup_cells)) TRUE else method_args$dedup_cells),
      is_lonlat      = if (!is.null(method_args$is_lonlat)) isTRUE(method_args$is_lonlat) else isTRUE(!is.null(pool$grid) && pool$grid$is_lonlat),
      earth_radius_m = if (is.null(method_args$earth_radius_m)) 6378137.0 else as.numeric(method_args$earth_radius_m)
    )
  } else NULL
  if (explicit_pool) bg_pool <- selected_pool$data
  if (is.null(env_raster) && !is.null(pool$grid)) env_raster <- pool

  observed_fold_builder_used <- !is.null(fold_builder) && is.null(folds)
  if (observed_fold_builder_used) {
    folds <- fold_builder(dataset, as.integer(seed))
    if (!inherits(folds, "esm_folds")) {
      stop("`fold_builder` must return an `esm_folds` object for the observed dataset.", call. = FALSE)
    }
  }
  # Preserve complete CV specification from `folds` (GC-04)
  fp <- if (!is.null(folds) && inherits(folds, "esm_folds")) folds$provenance else NULL
  fold_spec <- list(
    method          = if (!is.null(folds) && inherits(folds, "esm_folds")) folds$method_used else "stratified_kfold",
    k               = if (!is.null(fp) && !is.null(fp$k_requested)) max(2L, as.integer(fp$k_requested))
                      else if (!is.null(folds) && inherits(folds, "esm_folds")) max(2L, as.integer(folds$n_splits)) else 5L,
    num_grids       = if (!is.null(fp) && !is.null(fp$num_grids) && is.finite(fp$num_grids)) as.integer(fp$num_grids) else 15L,
    min_res_mult    = if (!is.null(fp) && !is.null(fp$min_res_mult) && is.finite(fp$min_res_mult)) as.numeric(fp$min_res_mult) else 2,
    max_res_mult    = if (!is.null(fp) && !is.null(fp$max_res_mult) && is.finite(fp$max_res_mult)) as.numeric(fp$max_res_mult) else 20,
    n_splits        = if (!is.null(folds) && inherits(folds, "esm_folds")) max(2L, as.integer(folds$n_splits)) else 10L,
    band_axis       = if (!is.null(fp) && !is.null(fp$band_axis)) fp$band_axis else "lon",
    train_prop      = if (!is.null(fp) && is.finite(fp$train_prop)) as.numeric(fp$train_prop) else 0.7,
    env_vars        = if (!is.null(fp)) fp$env_vars else NULL,
    buffer_m        = if (!is.null(fp) && !is.null(fp$buffer_m) && is.finite(fp$buffer_m)) as.numeric(fp$buffer_m) else 0,
    strat_var       = if (!is.null(fp)) fp$strat_var else NULL,
    env_block_scope = if (!is.null(fp) && !is.null(fp$env_block_scope)) fp$env_block_scope else "presences",
    maxp            = if (!is.null(fp) && is.finite(fp$maxp)) as.numeric(fp$maxp) else 0.5,
    is_lonlat       = if (!is.null(fp)) fp$is_lonlat else NULL,
    pred_coords     = if (!is.null(fp)) fp$pred_coords else NULL
  )

  metric_cols <- c("AUC", "Somers_D", "AUC_PR", "MaxTSS", "CBI", "OR10")
  # Fit observed model if obs_eval was not supplied (or always via custom_learner when user_model / full_sdm!)
  if (!is.null(custom_learner)) {
    if (is.null(folds)) {
      folds <- esm_make_folds(
        dataset, method = fold_spec$method, k = fold_spec$k,
        num_grids = fold_spec$num_grids, min_res_mult = fold_spec$min_res_mult,
        max_res_mult = fold_spec$max_res_mult,
        band_axis = fold_spec$band_axis, n_splits = fold_spec$n_splits,
        train_prop = fold_spec$train_prop, pred_coords = fold_spec$pred_coords,
        maxp = fold_spec$maxp, is_lonlat = fold_spec$is_lonlat,
        env_vars = fold_spec$env_vars, buffer_m = fold_spec$buffer_m,
        strat_var = fold_spec$strat_var, env_block_scope = fold_spec$env_block_scope,
        seed = seed
      )
      fold_spec$method <- folds$method_used
    }
    obs_gen <- .fesm_generic_cv_eval(
      dataset = dataset, folds = folds, vars = vars,
      fit_fn = custom_learner$fit, pred_fn = custom_learner$predict,
      partition_mode = partition_mode, compute_or10 = isTRUE(compute_or10),
      seed = as.integer(seed)
    )
    if (isTRUE(obs_gen$n_splits_failed > 0L)) {
      warning(sprintf("Observed `custom_learner`/`full_sdm` fit failed on %d of %d CV split(s) (%s).",
                      obs_gen$n_splits_failed, obs_gen$n_splits_attempted, obs_gen$fail_reason), call. = FALSE)
    }
    obs_vec <- obs_gen$metrics
    obs_splits_ok <- as.integer(obs_gen$n_splits_ok)
  } else {
    obs_splits_ok <- NA_integer_
    if (is.null(obs_eval)) {
      if (is.null(folds)) {
        folds <- esm_make_folds(
          dataset, method = fold_spec$method, k = fold_spec$k,
          num_grids = fold_spec$num_grids, min_res_mult = fold_spec$min_res_mult,
          max_res_mult = fold_spec$max_res_mult,
          band_axis = fold_spec$band_axis, n_splits = fold_spec$n_splits,
          train_prop = fold_spec$train_prop, pred_coords = fold_spec$pred_coords,
          maxp = fold_spec$maxp, is_lonlat = fold_spec$is_lonlat,
          env_vars = fold_spec$env_vars, buffer_m = fold_spec$buffer_m,
          strat_var = fold_spec$strat_var, env_block_scope = fold_spec$env_block_scope,
          seed = seed
        )
        fold_spec$method <- folds$method_used
      }
      if (is.null(obs_fit)) {
        need_obs_splits <- isTRUE(compute_or10) || identical(partition_mode, "empirical_folds")
        ds_obs <- dataset
        if (need_obs_splits) attr(ds_obs, ".fesm_keep_split_preds") <- TRUE
        obs_fit <- .fesm_null_fit(ds_obs, folds, vars, settings, as.integer(seed), oof_only = TRUE)
        if (need_obs_splits) attr(ds_obs, ".fesm_keep_split_preds") <- NULL
      }
      obs_eval <- esm_evaluate(obs_fit, sfbi_method = "none")
    }
    if (!inherits(obs_eval, "esm_eval")) {
      stop("`obs_eval` must be an `esm_eval` object or NULL.", call. = FALSE)
    }
    if (partition_mode == "empirical_folds") {
      if (is.null(obs_fit)) stop("empirical_folds requires obs_fit or fitting the observed model in this call.", call. = FALSE)
      obs_vec <- .fesm_null_fold_metrics(obs_fit)
    } else {
      if (isTRUE(is.finite(obs_eval$metrics$CBI[[1L]]))) {
        cbi <- obs_eval$provenance
        if (!identical(cbi$bg_source, "oof_pseudoabs") ||
            !isTRUE(cbi$boyce_window == 0.1) || !isTRUE(cbi$boyce_steps == 101L)) {
          stop("Observed CBI must use pooled out-of-fold pseudo-absences, boyce_window = 0.1 and boyce_steps = 101 to match the null evaluation.",
               call. = FALSE)
        }
      }
      obs_vec <- vapply(metric_cols, function(mc) {
        if (mc == "OR10") return(if (!isTRUE(compute_or10) || is.null(obs_fit)) NA_real_ else .fesm_null_or10(obs_fit))
        if (mc == "Somers_D") return(2 * obs_eval$metrics$AUC[1L] - 1)
        as.numeric(obs_eval$metrics[[mc]][1L])
      }, numeric(1))
    }
  }

  n_pres <- as.integer(dataset$n_pres)
  n_pa_rep <- as.integer(dataset$n_pa_per_rep)
  n_pa_replicates <- as.integer(dataset$n_replicates)

  pack_raster <- function(r_obj, v_names) {
    grid <- .fesm_null_select_pool(.fesm_null_pack(r_obj), v_names, n_pres)$grid
    if (is.null(grid)) stop("This spatial null requires a raster-backed pool.", call. = FALSE)
    if (method == "shift_rotate" && grid$is_lonlat) warning(
      "`method = 'shift_rotate'` on geographic lon/lat raster uses cosine-latitude aspect correction; projected metric rasters are recommended for exact rigid geometry.", call. = FALSE)
    grid
  }

  grid_info <- NULL
  has_env_buffer <- FALSE
  if (method == "torus") {
    if (is.null(env_raster)) {
      stop("`method = 'torus'` requires `env_raster` (a `terra::SpatRaster`).", call. = FALSE)
    }
    grid_info <- pack_raster(env_raster, vars)
  } else if (method == "shift_rotate") {
    if (!is.null(env_buffer)) {
      grid_info <- pack_raster(env_buffer, vars)
      has_env_buffer <- TRUE
    } else if (!is.null(env_raster)) {
      grid_info <- pack_raster(env_raster, vars)
    }
  }

  base_coords <- dataset$coords
  base_env    <- dataset$env_data[, vars, drop = FALSE]
  pres_idx0   <- which(dataset$y == 1L)
  pres_xy     <- as.matrix(dataset$coords[pres_idx0, c("x", "y"), drop = FALSE])
  pa_xy_all   <- as.matrix(dataset$coords[dataset$y == 0L, c("x", "y"), drop = FALSE])

  use_bg_pool <- !is.null(bg_pool)
  if (use_bg_pool) {
    if (!is.data.frame(bg_pool) || !all(c("x", "y", vars) %in% names(bg_pool))) {
      stop("`bg_pool` must be a data.frame containing `x`, `y`, and all `vars`.", call. = FALSE)
    }
    bg_pool <- bg_pool[stats::complete.cases(bg_pool[, c("x", "y", vars), drop = FALSE]), , drop = FALSE]
    if (nrow(bg_pool) < n_pres + 2L) stop("`bg_pool` has too few complete rows for null draws.", call. = FALSE)
  }

  pred_prep <- NULL
  if (is_pred_null) {
    pred_prep <- .fesm_null_predictor_prepare(
      dataset = dataset, vars = vars, method = method,
      pool = pool, selected_pool = selected_pool,
      env_raster_raw = env_raster_raw, n_rep = n_rep,
      method_args = method_args, seed = as.integer(seed)
    )
    worker_payload <- list(
      method         = method,
      base_dataset   = dataset,
      base_env       = base_env,
      x_null_reps    = pred_prep$x_reps,
      vars           = vars,
      obs_folds      = folds,
      fold_spec      = fold_spec,
      model_settings = settings,
      custom_learner = custom_learner,
      obs_splits_ok  = obs_splits_ok,
      partition_mode = partition_mode,
      eval_env       = eval_env,
      oof_only       = isTRUE(oof_only),
      compute_or10   = isTRUE(compute_or10),
      fold_builder   = fold_builder,
      base_seed      = as.integer(seed),
      rng_kind       = RNGkind()
    )
    worker_fn <- .fesm_null_predictor_worker
  } else {
    # Plain-R PSOCK-safe payload (zero external pointers, zero closure captures!)
    worker_payload <- list(
      method          = method,
      base_coords     = base_coords,
      base_env        = base_env,
      pres_xy         = pres_xy,
      pa_xy_all       = pa_xy_all,
      bg_pool         = bg_pool,
      bg_pool_full    = if (use_bg_pool && !is.null(pa_sampler)) selected_pool$full_data else NULL,
      use_bg_pool     = use_bg_pool,
      grid_info       = grid_info,
      has_env_buffer  = has_env_buffer,
      min_retain      = min_retain,
      max_attempts    = max_attempts,
      vars            = vars,
      n_pres          = n_pres,
      n_pa_rep        = n_pa_rep,
      n_pa_replicates = n_pa_replicates,
      fold_spec       = fold_spec,
      fit_args        = fit_args,
      model_settings  = settings,
      custom_learner  = custom_learner,
      obs_splits_ok   = obs_splits_ok,
      bias_weights    = bias_weights,
      tg_elig_idx     = if (!is.null(tg_info)) tg_info$elig_idx else NULL,
      tg_elig_prob    = if (!is.null(tg_info)) tg_info$elig_prob else NULL,
      faux_cfg        = faux_cfg,
      partition_mode  = partition_mode,
      oof_only        = isTRUE(oof_only),
      compute_or10    = isTRUE(compute_or10),
      pa_sampler      = pa_sampler,
      fold_builder    = fold_builder,
      empirical       = if (partition_mode == "empirical_folds") .fesm_null_empirical_payload(dataset, folds, settings, vars, method, bias_surface, pool, selected_pool, target_group = target_group, tg_weight = tg_weight) else NULL,
      base_seed       = as.integer(seed),
      rng_kind        = RNGkind()
    )
    worker_fn <- .fesm_null_worker
  }
  worker_payload$validate_folds <- validated
  batch_firth <- isTRUE(oof_only) && is.null(custom_learner) && is.null(settings$ensemble) &&
    length(settings$members) == 1L && identical(settings$members[[1L]]$algorithm, "firth_glm") &&
    (settings$members[[1L]]$training_backend %||% "auto") %in% c("auto", "native")
  if (batch_firth) {
    if (n_workers > 1L && (settings$members[[1L]]$n_threads %||% 1L) > 1L) {
      stop("Use either parallel null workers or native Firth threads, not both.", call. = FALSE)
    }
    worker_payload$model_settings$defer_firth <- TRUE
    if (!is.null(worker_payload$empirical)) worker_payload$empirical$settings$defer_firth <- TRUE
    # Bound simultaneous draw frames and their split caches, including large PA banks.
    cells <- sum(dataset$pa_table) * max(1, choose(length(vars), 2L))
    width <- max(1L, min(12L, ceiling(n_rep / n_workers), floor(2e6 / max(1, cells))))
    groups <- split(seq_len(n_rep), ceiling(seq_len(n_rep) / width))
  }

  if (n_workers > 1L && n_rep > 1L) {
    cl <- parallel::makeCluster(min(n_workers, n_rep))
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    .fesm_init_psock_cluster(cl)
    if (is_pred_null) {
      x_reps_list <- worker_payload$x_null_reps
      payload_bc <- worker_payload
      payload_bc$x_null_reps <- NULL
      parallel::clusterCall(cl, .fesm_worker_cache_set, key = "null_payload", value = payload_bc)
      tasks <- lapply(seq_len(n_rep), function(i) list(rep_i = as.integer(i), x_rep = x_reps_list[[i]]))
      if (!batch_firth) res_list <- parallel::parLapplyLB(cl, tasks, .fesm_null_worker_run_cached)
    } else {
      parallel::clusterCall(cl, .fesm_worker_cache_set, key = "null_payload", value = worker_payload)
      tasks <- seq_len(n_rep)
      if (!batch_firth) res_list <- parallel::parLapplyLB(cl, tasks, .fesm_null_worker_run_cached)
    }
    if (batch_firth) {
      batches <- parallel::parLapplyLB(cl, lapply(groups, function(idx) tasks[idx]), .fesm_null_firth_cached)
    }
  } else if (batch_firth) {
    batches <- lapply(groups, .fesm_null_firth_group, worker = worker_fn, payload = worker_payload)
  } else {
    res_list <- lapply(seq_len(n_rep), worker_fn, payload = worker_payload)
  }
  if (batch_firth) {
    res_list <- unlist(batches, recursive = FALSE, use.names = FALSE)
    batch_info <- lapply(res_list, attr, which = "firth_batch")
    batch_tasks <- lapply(res_list, attr, which = "training_tasks")
    res_list <- lapply(res_list, function(row) {
      attr(row, "firth_batch") <- attr(row, "training_tasks") <- NULL
      row
    })
  }
  null_df <- do.call(rbind, res_list)

  n_accepted <- sum(isTRUE_v <- !is.na(null_df$accepted) & null_df$accepted)
  n_failed <- n_rep - n_accepted
  if (n_failed > 0L) {
    warning(sprintf(
      "%d of %d null replicate(s) failed strict retention/CV criteria and were recorded as NA (reasons: %s).",
      n_failed, n_rep, paste(unique(stats::na.omit(null_df$fail_reason)), collapse = ", ")
    ), call. = FALSE)
  }

  min_valid_n <- as.integer(ceiling(min_valid_frac * n_rep))
  sum_rows <- lapply(metric_cols, function(mc) {
    nv <- null_df[[mc]]
    nv <- nv[is.finite(nv)]
    n_req <- as.integer(n_rep)
    n_val <- as.integer(length(nv))
    n_fld <- as.integer(n_req - n_val)
    ov <- obs_vec[[mc]]
    nm <- if (n_val > 0L) mean(nv) else NA_real_
    ns <- if (n_val > 1L) stats::sd(nv) else NA_real_
    nq <- if (n_val > 0L) as.numeric(stats::quantile(nv, probs = 0.95, names = FALSE)) else NA_real_
    zv <- if (is.finite(ov) && is.finite(nm) && is.finite(ns) && ns > 0) (ov - nm) / ns else NA_real_
    pv <- if (is.finite(ov) && n_val > 0L) (sum(if (mc == "OR10") nv <= ov + 1e-12 else nv >= ov - 1e-12) + 1.0) / (n_val + 1.0) else NA_real_
    pv_strict <- if (n_val == n_req) pv else NA_real_
    pv_valid  <- if (n_val >= min_valid_n) pv else NA_real_
    data.frame(
      metric         = mc,
      observed       = ov,
      null_mean      = nm,
      null_sd        = ns,
      null_q95       = nq,
      null_q05       = if (n_val > 0L) as.numeric(stats::quantile(nv, 0.05, names = FALSE)) else NA_real_,
      z_score        = zv,
      p_value        = pv,
      p_value_strict = pv_strict,
      p_value_valid  = pv_valid,
      n_requested    = n_req,
      n_valid        = n_val,
      n_failed       = n_fld,
      p_direction    = if (mc == "OR10") "lower" else "upper",
      stringsAsFactors = FALSE
    )
  })
  sum_df <- do.call(rbind, sum_rows)
  fail_tbl <- if (n_failed > 0L) as.list(table(stats::na.omit(null_df$fail_reason))) else list()

  null_pool_label <- if (method == "shift_rotate") {
    if (has_env_buffer) "shift_rotate_buffer" else if (!is.null(grid_info)) "shift_rotate_M" else "shift_rotate_pool"
  } else if (method == "torus") {
    "torus_raster"
  } else if (method == "distance_matched") {
    "distance_matched_M"
  } else if (method == "visited_sites") {
    paste0("visited_sites_", tg_weight)
  } else if (method == "msr") {
    paste0("predictor_msr_", eval_env)
  } else if (method == "nlm_variogram") {
    paste0("predictor_nlm_variogram_", eval_env)
  } else if (use_bg_pool) {
    "bg_pool"
  } else {
    "label_shuffle"
  }

  prov_out <- list(
    stage              = "null_test",
    algorithm          = if (length(algorithms) == 1L) unname(algorithms) else algorithms,
    partition_mode     = partition_mode,
    or10_aggregation   = "mean_replicate_fold_omission",
    method             = method,
    null_pool          = null_pool_label,
    has_env_buffer     = has_env_buffer,
    min_retain         = min_retain,
    max_attempts       = max_attempts,
    n_rep              = n_rep,
    n_accepted         = as.integer(n_accepted),
    n_failed           = as.integer(n_failed),
    fail_reasons       = fail_tbl,
    oof_only           = isTRUE(oof_only),
    compute_or10       = isTRUE(compute_or10),
    has_pa_sampler     = !is.null(pa_sampler),
    has_fold_builder   = !is.null(fold_builder),
    min_valid_frac     = min_valid_frac,
    min_valid_n        = min_valid_n,
    mean_retained_frac = if (n_accepted > 0L) mean(null_df$retained_frac[isTRUE_v], na.rm = TRUE) else mean(null_df$retained_frac, na.rm = TRUE),
    n_workers          = n_workers,
    fold_method        = fold_spec$method,
    fold_spec          = fold_spec,
    seed               = as.integer(seed)
  )
  # Preserve exact v1.1.0 provenance slot set for legacy v1.1.0 calls; attach v1.2.0 metadata on new modes!
  if (batch_firth) {
    prov_out$firth_batch <- data.frame(rep = seq_len(n_rep),
      draws = vapply(batch_info, function(x) x$draws %||% 0L, 1L),
      cv_tasks = vapply(batch_info, function(x) x$cv_tasks %||% 0L, 1L))
    prov_out$training_tasks <- batch_tasks
  }
  if (validated) prov_out$fold_validation <- folds$validation
  if (!is.null(pa_sampler)) prov_out$n_pa_sampler_calls <- as.integer(sum(null_df$pa_sampler_called))
  if (!is.null(fold_builder)) {
    prov_out$observed_fold_builder_used <- observed_fold_builder_used
    prov_out$n_null_fold_builder_calls <- if (is_pred_null) n_rep else as.integer(sum(null_df$fold_builder_called))
  }
  is_v120_mode <- method %in% c("distance_matched", "visited_sites", "msr", "nlm_variogram") ||
    model_scope != "esm" || !is.null(user_model)
  if (is_v120_mode) {
    prov_out$null_family <- if (is_pred_null) "predictor" else "presence"
    prov_out$model_scope <- if (!is.null(user_model)) "user_model" else model_scope
    if (is_pred_null) {
      prov_out$eval_env <- eval_env
      prov_out$predictor_diagnostics <- pred_prep$diagnostics
      # expose realized MSR engine directly in provenance so esmverse_cite() resolves Dray2012 accurately!
      if (!is.null(pred_prep$provenance$engine)) {
        prov_out$msr_engine <- pred_prep$provenance$engine
        prov_out$engine     <- pred_prep$provenance$engine
      }
    }
    if (!is.null(user_model)) prov_out$user_model_name <- custom_learner$name
  }

  out_null <- structure(
    list(
      pool       = if (return_pool) pool else NULL,
      observed   = obs_vec,
      null_dist  = null_df,
      summary    = sum_df,
      provenance = prov_out
    ),
    class = "esm_null_test"
  )
  .fesm_attach_meta(
    out_null,
    function_name  = "esm_null_test",
    algorithm      = algorithms,
    engine_used    = paste0("null_", method),
    n_threads      = as.integer(n_workers),
    seed           = as.integer(seed),
    null_method    = method,
    partition_mode = partition_mode,
    parity_ref     = .fesm_null_parity_ref(method)
  )
}

#' @export
print.esm_null_test <- function(x, ...) {
  if (!is.null(x$by_algorithm)) {
    cat(sprintf("<esm_null_test> %d algorithms | partition_mode='%s'\n", length(x$by_algorithm), x$provenance$partition_mode))
    for (name in names(x$by_algorithm)) { cat(name, "\n"); print(x$by_algorithm[[name]]) }
    return(invisible(x))
  }
  cat(sprintf("<esm_null_test> method='%s' | pool='%s' | n_rep=%d | mean_retain=%.1f%%\n",
              x$provenance$method, x$provenance$null_pool, x$provenance$n_rep,
              100 * x$provenance$mean_retained_frac))
  cat(sprintf("  partition_mode=%s | algorithm=%s\n", x$provenance$partition_mode, paste(x$provenance$algorithm, collapse = ", ")))
  if (!is.null(x$provenance$predictor_diagnostics)) {
    pd <- x$provenance$predictor_diagnostics
    if (!is.null(pd$residual_share)) {
      cat(sprintf("  predictor_null (%s): max resid_share=%.2f | max |delta I|=%.3f | max |cor_err|=%.2e\n",
                  x$provenance$msr_engine %||% x$provenance$method,
                  max(pd$residual_share, na.rm = TRUE),
                  max(abs(pd$delta_moran), na.rm = TRUE),
                  as.numeric(pd$max_cor_err %||% NA_real_)))
    } else if (!is.null(pd$projected)) {
      cat(sprintf("  predictor_null (nlm_variogram): cor_projected=%s | feasible=%s\n",
                  isTRUE(pd$projected), isTRUE(pd$feasible)))
    }
  }
  for (i in seq_len(nrow(x$summary))) {
    r <- x$summary[i, ]
    p_str <- if (is.finite(r$p_value_valid)) {
      sprintf("p_valid=%.4f (%d/%d valid)", r$p_value_valid, r$n_valid, r$n_requested)
    } else {
      sprintf("p_valid=NA [raw_diag=%.4f; %d/%d valid < floor]", r$p_value, r$n_valid, r$n_requested)
    }
    cat(sprintf("  %-6s: obs=%.3f | null=%.3f +/- %.3f (q95=%.3f) | z=%.2f | %s\n",
                r$metric, r$observed, r$null_mean, r$null_sd, r$null_q95, r$z_score, p_str))
  }
  invisible(x)
}

#' True Nested Forward Feature Selection & Outer Independent RF-ESM Validation
#'
#' Eliminates feature-selection, weighting, and threshold-selection optimism by
#' performing collinearity/VIF screening, RF Forward Feature Selection
#' (`esm_select_predictors(..., method = "ffs")`), bivariate ensemble weighting,
#' and binarisation threshold selection **strictly inside each outer
#' cross-validation training split**. Evaluates continuous outer out-of-fold
#' predictions (`$nested_eval`), independently thresholded outer binary
#' predictions with per-observation unit total weight across repeated PA
#' appearances (`$outer_binary_eval`), predictor selection stability across
#' outer folds (`$var_stability`), and compiles the separate full-data RF-ESM
#' (`$final_fit`) and deployment threshold (`$deployment_threshold`) for
#' projection.
#'
#' @param dataset An `"esm_dataset"` object.
#' @param vars Candidate predictor names (defaults to all predictors in
#'   `dataset$env_data`).
#' @param outer_folds Optional outer `"esm_folds"` object (defaults to 5-fold
#'   `spatial_block`).
#' @param inner_k Number of inner folds used inside each outer training split
#'   for FFS scoring and in-fold weighting/thresholding (default `3L`).
#' @param inner_cv_method Optional cross-validation strategy for inner FFS and
#'   in-fold model weighting/thresholding. When `NULL` (default), inherits the
#'   outer CV strategy (`outer_folds$method_used`, e.g., `"spatial_block"`,
#'   `"knndm"`, `"env_block"`, `"stratified_kfold"`), falling back to
#'   `"stratified_kfold"` with a warning only when inner spatial/environmental
#'   folds are infeasible on an outer training split.
#' @param cor_max,vif_max,blocks,min_per_block,ffs_metric,ffs_max_vars,ffs_min_gain
#'   Predictor selection settings forwarded to [esm_select_predictors()].
#' @param ffs_num_trees Number of RF trees inside inner FFS (default `150L`).
#' @param final_var_policy How to choose predictors for `$final_fit`:
#'   `"full_ffs"` (default; runs the same FFS pipeline on full data) or
#'   `"stability"` (keeps predictors selected in `>= min_stability` fraction of
#'   outer folds, minimum 2 predictors).
#' @param min_stability Minimum outer-fold selection frequency for
#'   `final_var_policy = "stability"` (default `0.5`).
#' @param threshold_method Threshold selection criterion optimised strictly
#'   inside each outer training split and evaluated on held-out outer folds
#'   (default `"optimal_composite"`).
#' @param fit_args Named list of arguments forwarded to [esm_fit()] (e.g.,
#'   `algorithm`, `algo_args`, `num_trees`, `class_balance`, `weighting`,
#'   `weight_aggregation`, `sample_fraction`, `shape_vars`, `zero_weight_policy`,
#'   `backend`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param seed Deterministic base integer seed (default `1L`).
#'
#' @return An object of class `"esm_nested_fit"` containing `$nested_oof_ens`,
#'   `$nested_eval` (`"esm_eval"` on continuous nested OOF), `$outer_binary_eval`
#'   (list with independently held-out `$metrics`, `$split_thresholds`, `$records`,
#'   and `$provenance`), `$deployment_threshold`, `$var_stability` (`data.frame`),
#'   `$fold_vars` (list of selected predictors per outer split), `$final_fit`
#'   (`"esm_fit"`), and `$provenance`.
#' @references
#' Meyer, H., Reudenbach, C., Hengl, T., Katurji, M. & Nauss, T. (2018).
#' Improving performance of spatio-temporal machine learning models using
#' forward feature selection and target-oriented validation. *Environmental
#' Modelling & Software*, 101, 1-9.
#' <https://doi.org/10.1016/j.envsoft.2017.12.001>.
#'
#' Varma, S. & Simon, R. (2006). Bias in error estimation when using
#' cross-validation for model selection. *BMC Bioinformatics*, 7(1), 91.
#' <https://doi.org/10.1186/1471-2105-7-91>.
#'
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming
#' limitations of modelling rare species by using ensembles of small models.
#' *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#' @export
esm_fit_nested_ffs <- function(dataset,
                               vars = NULL,
                               outer_folds = NULL,
                               inner_k = 3L,
                               inner_cv_method = NULL,
                               cor_max = 0.7,
                               vif_max = 10,
                               blocks = NULL,
                               min_per_block = 0L,
                               ffs_metric = c("auc", "max_tss", "cbi"),
                               ffs_max_vars = NULL,
                               ffs_min_gain = 0.005,
                               ffs_num_trees = 150L,
                               final_var_policy = c("full_ffs", "stability"),
                               min_stability = 0.5,
                               threshold_method = c("optimal_composite", "msss", "equal_ss",
                                                    "max_kappa", "p05", "p10", "min_pres"),
                               fit_args = list(),
                               n_threads = 1L,
                               seed = 1L) {
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  }
  ffs_metric <- match.arg(ffs_metric)
  final_var_policy <- match.arg(final_var_policy)
  threshold_method <- match.arg(threshold_method)
  inner_k <- max(2L, as.integer(inner_k))
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  if (is.null(vars)) vars <- names(dataset$env_data)
  vars <- intersect(as.character(vars), names(dataset$env_data))
  if (length(vars) < 2L) stop("At least 2 candidate predictors are required.", call. = FALSE)

  if (is.null(outer_folds)) {
    outer_folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
  }
  if (!inherits(outer_folds, "esm_folds")) {
    stop("`outer_folds` must be an `esm_folds` object.", call. = FALSE)
  }

  valid_cv_methods <- c("spatial_block", "spatial_block_opt", "spatial_band", "knndm",
                        "spatial_autocor", "env_block", "gradient_strat",
                        "stratified_kfold", "repeated_split", "loo")
  outer_m <- if (!is.null(outer_folds$method_used) && outer_folds$method_used %in% valid_cv_methods) {
    outer_folds$method_used
  } else if (!is.null(outer_folds$method_requested) && outer_folds$method_requested %in% valid_cv_methods) {
    outer_folds$method_requested
  } else {
    "stratified_kfold"
  }
  inner_method_req <- if (is.null(inner_cv_method)) outer_m else match.arg(inner_cv_method, valid_cv_methods)
  outer_prov <- if (is.list(outer_folds$provenance)) outer_folds$provenance else list()
  inner_realized <- character(0)

  n_obs <- nrow(dataset$env_data)
  n_rep <- outer_folds$n_replicates
  oof_sum <- numeric(n_obs)
  oof_cnt <- integer(n_obs)
  fold_vars <- list()
  outer_split_thr <- list()
  outer_records <- list()

  fa_def <- utils::modifyList(
    list(
      algorithm          = "rf",
      backend            = "ranger",
      algo_args          = list(),
      class_balance      = "downsampled",
      weighting          = "somers_d",
      weight_aggregation = "pooled_oof",
      min_weight         = 0,
      zero_weight_policy = "equal_fallback",
      num_trees          = 300L,
      cv_num_trees       = 150L,
      mtry               = 1L,
      min_node_size      = 5L,
      sample_fraction    = NULL,
      shape_vars         = "active",
      keep_raw_models    = FALSE
    ),
    fit_args
  )
  valid_fit_formals <- setdiff(names(formals(esm_fit)), c("dataset", "vars", "folds", "n_threads", "seed"))
  fa_fwd <- fa_def[intersect(names(fa_def), valid_fit_formals)]

  split_counter <- 0L
  for (r in seq_len(n_rep)) {
    cm   <- outer_folds$calib_list[[r]]
    st   <- .fesm_fold_state_mat(outer_folds, r)
    rows <- attr(cm, "row_idx")
    if (is.null(rows)) rows <- which(dataset$pa_table[, r])

    for (s in seq_len(ncol(cm))) {
      tr_local <- which(st[, s] == 1L)
      te_local <- which(st[, s] == 0L)
      if (length(te_local) == 0L) next
      tr_rows <- rows[tr_local]
      te_rows <- rows[te_local]
      y_tr <- dataset$y[tr_rows]
      if (sum(y_tr == 1L) < 2L || sum(y_tr == 0L) < 2L) next

      split_counter <- split_counter + 1L
      s_seed <- .fesm_tuple_seed(seed, "nested_split", r, s)

      pa_sub <- matrix(TRUE, nrow = length(tr_rows), ncol = 1L, dimnames = list(NULL, "PA1"))
      ds_tr <- structure(
        list(
          coords          = dataset$coords[tr_rows, , drop = FALSE],
          env_data        = dataset$env_data[tr_rows, vars, drop = FALSE],
          y               = y_tr,
          pa_table        = pa_sub,
          n_pres          = sum(y_tr == 1L),
          n_pa_per_rep    = sum(y_tr == 0L),
          n_replicates    = 1L,
          accessible_area = dataset$accessible_area,
          provenance      = list(
            stage = "nested_train_subset",
            is_lonlat = if (!is.null(outer_prov$is_lonlat)) outer_prov$is_lonlat else dataset$provenance$is_lonlat
          )
        ),
        class = "esm_dataset"
      )
      rownames(ds_tr$coords) <- NULL
      rownames(ds_tr$env_data) <- NULL

      k_in <- max(2L, min(inner_k, sum(y_tr == 1L), sum(y_tr == 0L)))
      f_in <- tryCatch(
        esm_make_folds(
          ds_tr,
          method      = inner_method_req,
          k           = k_in,
          n_splits    = k_in,
          pred_coords = outer_prov$pred_coords,
          is_lonlat   = outer_prov$is_lonlat,
          buffer_m    = if (!is.null(outer_prov$buffer_m)) outer_prov$buffer_m else 0,
          n_threads   = n_threads,
          seed        = s_seed
        ),
        error = function(e) {
          warning(sprintf(
            "Inner CV method '%s' failed on outer split R%d_S%d (%s); falling back to 'stratified_kfold'.",
            inner_method_req, r, s, conditionMessage(e)
          ), call. = FALSE)
          esm_make_folds(ds_tr, method = "stratified_kfold", k = k_in, seed = s_seed)
        }
      )
      if (!identical(f_in$method_used, inner_method_req)) {
        warning(sprintf(
          "Inner CV method '%s' fell back to '%s' on outer split R%d_S%d.",
          inner_method_req, f_in$method_used, r, s
        ), call. = FALSE)
      }
      inner_realized[[sprintf("R%d_S%d", r, s)]] <- f_in$method_used

      vs_s <- esm_select_predictors(
        data          = ds_tr,
        vars          = vars,
        method        = "ffs",
        cor_max       = cor_max,
        vif_max       = vif_max,
        blocks        = blocks,
        min_per_block = min_per_block,
        folds         = f_in,
        ffs_metric    = ffs_metric,
        ffs_max_vars  = ffs_max_vars,
        ffs_min_gain  = ffs_min_gain,
        class_balance = fa_def$class_balance,
        num_trees     = as.integer(ffs_num_trees),
        n_threads     = n_threads,
        seed          = s_seed
      )
      v_sel <- vs_s$selected_vars
      if (length(v_sel) < 2L) v_sel <- vars[seq_len(min(2L, length(vars)))]
      fold_vars[[sprintf("R%d_S%d", r, s)]] <- v_sel

      fit_s <- suppressWarnings(do.call(esm_fit, c(
        list(dataset = ds_tr, vars = v_sel, folds = f_in, n_threads = n_threads, seed = s_seed),
        fa_fwd
      )))

      # Select threshold strictly inside outer training split (D1: zero outer-fold leakage!)
      ev_tr_s <- tryCatch(
        esm_evaluate(fit_s, threshold_source = "oof", threshold_method = threshold_method, sfbi_method = "none"),
        error = function(e) NULL
      )
      thr_s <- if (!is.null(ev_tr_s) && is.finite(ev_tr_s$thresholds$selected)) {
        as.numeric(ev_tr_s$thresholds$selected)
      } else NA_real_
      split_id <- sprintf("R%d_S%d", r, s)
      outer_split_thr[[split_id]] <- data.frame(
        split            = split_id,
        replicate        = as.integer(r),
        fold             = as.integer(s),
        threshold        = thr_s,
        threshold_method = threshold_method,
        n_train          = length(tr_rows),
        n_test           = length(te_rows),
        stringsAsFactors = FALSE
      )

      te_df <- dataset$env_data[te_rows, v_sel, drop = FALSE]
      pr_te <- if (identical(fit_s$algorithm, "rf")) {
        as.numeric(bivrfexact::predict_biv_esm(
          bundle    = fit_s$bundle,
          env_data  = te_df,
          scale     = 1.0,
          threshold = NULL,
          n_threads = n_threads
        ))
      } else {
        as.numeric(.fesm_predict_biv_bundle(
          bundle    = fit_s$bundle,
          env_data  = te_df,
          scale     = 1.0,
          agg       = "weighted_mean",
          return_sd = FALSE,
          n_threads = n_threads
        ))
      }
      ok_p <- is.finite(pr_te)
      if (any(ok_p)) {
        oof_sum[te_rows[ok_p]] <- oof_sum[te_rows[ok_p]] + pr_te[ok_p]
        oof_cnt[te_rows[ok_p]] <- oof_cnt[te_rows[ok_p]] + 1L
        if (is.finite(thr_s)) {
          outer_records[[length(outer_records) + 1L]] <- data.frame(
            obs_id    = as.integer(te_rows[ok_p]),
            y         = as.integer(dataset$y[te_rows[ok_p]]),
            pred      = as.numeric(pr_te[ok_p]),
            pred_bin  = as.integer(pr_te[ok_p] >= thr_s),
            threshold = thr_s,
            replicate = as.integer(r),
            fold      = as.integer(s),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  nested_oof <- ifelse(oof_cnt > 0L, oof_sum / oof_cnt, NA_real_)

  # D1: Independently evaluated outer binary metrics with per-observation total weight 1
  outer_thr_df <- if (length(outer_split_thr) > 0L) do.call(rbind, outer_split_thr) else data.frame()
  rownames(outer_thr_df) <- NULL
  rec_df <- if (length(outer_records) > 0L) do.call(rbind, outer_records) else data.frame()
  rownames(rec_df) <- NULL
  outer_bin_metrics <- NULL
  if (nrow(rec_df) > 0L) {
    obs_freq <- table(rec_df$obs_id)
    rec_df$obs_weight <- 1.0 / as.numeric(obs_freq[as.character(rec_df$obs_id)])
    w1 <- rec_df$obs_weight[rec_df$y == 1L]
    w0 <- rec_df$obs_weight[rec_df$y == 0L]
    n1_w <- sum(w1); n0_w <- sum(w0); N_w <- n1_w + n0_w
    tp_w <- sum(rec_df$obs_weight[rec_df$y == 1L & rec_df$pred_bin == 1L])
    fn_w <- n1_w - tp_w
    tn_w <- sum(rec_df$obs_weight[rec_df$y == 0L & rec_df$pred_bin == 0L])
    fp_w <- n0_w - tn_w
    sens_o <- if (n1_w > 0) tp_w / n1_w else NA_real_
    spec_o <- if (n0_w > 0) tn_w / n0_w else NA_real_
    tss_o  <- sens_o + spec_o - 1.0
    sor_o  <- if ((2 * tp_w + fp_w + fn_w) > 0) (2 * tp_w) / (2 * tp_w + fp_w + fn_w) else 0.0
    jac_o  <- if ((tp_w + fp_w + fn_w) > 0) tp_w / (tp_w + fp_w + fn_w) else 0.0
    fpb_o  <- 2.0 * jac_o
    po_o   <- if (N_w > 0) (tp_w + tn_w) / N_w else NA_real_
    pe_o   <- if (N_w > 0) ((tp_w + fp_w) * n1_w + (fn_w + tn_w) * n0_w) / (N_w^2) else NA_real_
    kap_o  <- if (!is.finite(pe_o) || pe_o >= 1.0) 0.0 else (po_o - pe_o) / (1.0 - pe_o)
    md_o   <- sqrt(max(0.0, (tp_w + fp_w) * (tp_w + fn_w) * (tn_w + fp_w) * (tn_w + fn_w)))
    mcc_o  <- if (is.finite(md_o) && md_o > 0) (tp_w * tn_w - fp_w * fn_w) / md_o else 0.0
    ccr_o  <- po_o
    ppp_o  <- if ((tp_w + fp_w) > 0) tp_w / (tp_w + fp_w) else 0.0
    npp_o  <- if ((tn_w + fn_w) > 0) tn_w / (tn_w + fn_w) else 0.0
    omi_o  <- if (n1_w > 0) fn_w / n1_w else NA_real_
    th_fin <- outer_thr_df$threshold[is.finite(outer_thr_df$threshold)]
    outer_bin_metrics <- data.frame(
      n_pres_unique     = as.numeric(n1_w),
      n_pa_unique       = as.numeric(n0_w),
      n_outer_splits    = nrow(outer_thr_df),
      TSS               = tss_o,
      Sensitivity       = sens_o,
      Specificity       = spec_o,
      Sorensen          = sor_o,
      Jaccard           = jac_o,
      FPB               = fpb_o,
      Kappa             = kap_o,
      MCC               = mcc_o,
      CCR               = ccr_o,
      PPP               = ppp_o,
      NPP               = npp_o,
      Omission_Rate     = omi_o,
      Threshold_Mean    = if (length(th_fin) > 0L) mean(th_fin) else NA_real_,
      Threshold_Median  = if (length(th_fin) > 0L) stats::median(th_fin) else NA_real_,
      Threshold_SD      = if (length(th_fin) > 1L) stats::sd(th_fin) else NA_real_,
      Threshold_Method  = threshold_method,
      stringsAsFactors  = FALSE
    )
  }
  outer_binary_eval <- list(
    metrics          = outer_bin_metrics,
    split_thresholds = outer_thr_df,
    records          = rec_df,
    provenance       = list(
      prediction_provenance = "outer_nested_oof",
      weight_provenance     = "in_fold_nested",
      threshold_provenance  = "independent_outer_fold",
      threshold_method      = threshold_method,
      observation_weighting = "unit_total_weight_per_observation"
    )
  )

  n_splits <- length(fold_vars)
  sel_counts <- vapply(vars, function(v) sum(vapply(fold_vars, function(fv) v %in% fv, logical(1))), integer(1))
  var_stab <- data.frame(
    variable       = vars,
    n_selected     = as.integer(sel_counts),
    n_outer_splits = as.integer(n_splits),
    selection_freq = if (n_splits > 0L) as.numeric(sel_counts) / as.numeric(n_splits) else 0.0,
    stringsAsFactors = FALSE
  )
  var_stab <- var_stab[order(var_stab$selection_freq, decreasing = TRUE), , drop = FALSE]
  rownames(var_stab) <- NULL

  if (final_var_policy == "stability") {
    final_vars <- var_stab$variable[var_stab$selection_freq >= min_stability]
    if (length(final_vars) < 2L) final_vars <- utils::head(var_stab$variable, 2L)
  } else {
    vs_full <- esm_select_predictors(
      data          = dataset,
      vars          = vars,
      method        = "ffs",
      cor_max       = cor_max,
      vif_max       = vif_max,
      blocks        = blocks,
      min_per_block = min_per_block,
      folds         = outer_folds,
      ffs_metric    = ffs_metric,
      ffs_max_vars  = ffs_max_vars,
      ffs_min_gain  = ffs_min_gain,
      class_balance = fa_def$class_balance,
      num_trees     = as.integer(ffs_num_trees),
      n_threads     = n_threads,
      seed          = seed
    )
    final_vars <- vs_full$selected_vars
    if (length(final_vars) < 2L) final_vars <- utils::head(var_stab$variable, 2L)
  }

  final_fit <- suppressWarnings(do.call(esm_fit, c(
    list(dataset = dataset, vars = final_vars, folds = outer_folds, n_threads = n_threads, seed = seed),
    fa_fwd
  )))

  nested_proxy <- final_fit
  nested_proxy$oof_ens <- nested_oof
  nested_proxy$oof_by_rep <- NULL
  nested_proxy$provenance$nested_oof_predictions <- TRUE
  nested_eval <- esm_evaluate(nested_proxy, threshold_source = "oof", threshold_method = threshold_method)

  # Separate deployment threshold computed on full-data final_fit (distinct from outer evaluation)
  deploy_eval <- esm_evaluate(final_fit, threshold_source = "oof", threshold_method = threshold_method)
  deployment_threshold <- list(
    selected         = deploy_eval$thresholds$selected,
    threshold_method = threshold_method,
    thresholds       = deploy_eval$thresholds,
    provenance       = list(
      source = "final_fit_pooled_oof",
      note   = "Separate from outer_binary_eval thresholds; intended for deployment projection of final_fit."
    )
  )

  structure(
    list(
      nested_oof_ens       = nested_oof,
      nested_eval          = nested_eval,
      outer_binary_eval    = outer_binary_eval,
      deployment_threshold = deployment_threshold,
      var_stability        = var_stab,
      fold_vars            = fold_vars,
      final_vars           = final_vars,
      final_fit            = final_fit,
      provenance           = list(
        stage                     = "fit_nested_ffs",
        n_outer_splits            = n_splits,
        inner_k                   = inner_k,
        outer_cv_method           = outer_m,
        inner_cv_method_requested = inner_method_req,
        inner_cv_methods_realized = inner_realized,
        algorithm                 = fa_def$algorithm,
        ffs_metric                = ffs_metric,
        threshold_method          = threshold_method,
        final_var_policy          = final_var_policy,
        prediction_provenance     = "outer_nested_oof",
        weight_provenance         = "in_fold_nested",
        threshold_provenance      = "independent_outer_fold",
        seed                      = as.integer(seed)
      )
    ),
    class = "esm_nested_fit"
  )
}

#' @export
print.esm_nested_fit <- function(x, ...) {
  m <- x$nested_eval$metrics
  ob <- x$outer_binary_eval$metrics
  cat(sprintf("<esm_nested_fit> %d outer splits | Nested OOF AUC=%.3f | AUC_PR=%.3f | CBI=%.3f | SFBI=%.3f\n",
              x$provenance$n_outer_splits, m$AUC, m$AUC_PR, m$CBI, m$SFBI))
  if (!is.null(ob) && nrow(ob) > 0L) {
    cat(sprintf("  Outer independent binary (%s): TSS=%.3f | Sens=%.3f | Spec=%.3f | Sorensen=%.3f | Deploy thr=%.3f\n",
                ob$Threshold_Method[1L], ob$TSS[1L], ob$Sensitivity[1L], ob$Specificity[1L],
                ob$Sorensen[1L], x$deployment_threshold$selected))
  }
  cat("  Final vars:", paste(x$final_vars, collapse = ", "), "\n")
  invisible(x)
}
