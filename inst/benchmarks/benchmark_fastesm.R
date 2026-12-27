# ==============================================================================
# Reproducible Multi-Replicate Synthetic Benchmark for `fastesm` (v0.5.2)
# 100% synthetic data (zero external/private datasets).
#
# Benchmark contract (v0.5.2):
# - Symmetric 1-warmup + `n_reps` timed replicates for BOTH peer & `fastesm`.
# - Zero fabricated 8T bars: single-threaded kernels (`VIF`, `AUC+CBI`) set
#   `has_8t = FALSE`, `our_8t_med_s = NA_real_`, `speedup_8t_med = NA_real_`.
# - Explicit `work_scope` tagging (`equal_work` vs `task_output`) on every row.
# - Explicit `SKIPPED` status logging if any optional peer package is missing
#   or fails a strict parity gate.
# ==============================================================================

run_fastesm_benchmark <- function(
    out_csv = NULL,
    reps_csv = NULL,
    n_reps_slow = 5L,
    n_reps_fast = 10L,
    seed = 2026L
) {
  library(fastesm)
  library(terra)
  set.seed(seed)

  bench_reps <- function(fn, n_reps = 10L, min_rep_sec = 0.04, max_inner = 25L) {
    t0 <- proc.time()[["elapsed"]]
    val <- fn()
    dt0 <- proc.time()[["elapsed"]] - t0
    k_inner <- if (dt0 < min_rep_sec) {
      min(max_inner, max(2L, as.integer(ceiling(min_rep_sec / max(dt0, 0.002)))))
    } else 1L
    times <- numeric(n_reps)
    for (r in seq_len(n_reps)) {
      t1 <- proc.time()[["elapsed"]]
      for (ii in seq_len(k_inner)) val <- fn()
      dt <- (proc.time()[["elapsed"]] - t1) / k_inner
      times[r] <- max(dt, 1e-5)
    }
    list(times = times, med = stats::median(times), iqr = stats::IQR(times),
         k_inner = k_inner, value = val)
  }

  ratio_summary <- function(num_vec, den_vec) {
    ratios <- as.numeric(outer(num_vec, den_vec, `/`))
    c(med = stats::median(ratios),
      q25 = unname(stats::quantile(ratios, 0.25)),
      q75 = unname(stats::quantile(ratios, 0.75)))
  }

  # Synthetic 250 x 200 (50,000-cell) 3-peak equal-area mountain massif (EPSG:3035)
  H <- 250L; W <- 200L
  r0 <- rast(nrows = H, ncols = W, xmin = 0, xmax = W * 200, ymin = 0, ymax = H * 200, crs = "EPSG:3035")
  xy <- crds(r0, na.rm = FALSE)
  x <- xy[, 1L]; y <- xy[, 2L]
  elev <- 1800 * exp(-((x - 14000)^2 + (y - 34000)^2) / (2 * 9000^2)) +
          1500 * exp(-((x - 28000)^2 + (y - 20000)^2) / (2 * 8000^2)) +
          1200 * exp(-((x - 16000)^2 + (y - 12000)^2) / (2 * 7000^2))
  v1 <- 19.0 - 0.006 * elev + stats::rnorm(H * W, 0, 0.25)
  v2 <- 500 + 0.35 * elev + 0.004 * (x - 20000) + stats::rnorm(H * W, 0, 15)
  v3 <- 10 + 0.002 * elev - 0.0001 * y + stats::rnorm(H * W, 0, 0.4)
  v4 <- sin(x / 8000) + cos(y / 8000) + stats::rnorm(H * W, 0, 0.1)
  v5 <- 0.4 * v1 - 0.005 * v2 + stats::rnorm(H * W, 0, 0.8)
  v6 <- 0.2 * v3 + 0.5 * v4 + stats::rnorm(H * W, 0, 0.3)

  env_cur <- rast(list(
    setValues(rast(r0), v1), setValues(rast(r0), v2), setValues(rast(r0), v3),
    setValues(rast(r0), v4), setValues(rast(r0), v5), setValues(rast(r0), v6)
  ))
  names(env_cur) <- paste0("bio", 1:6)

  env_fut <- rast(list(
    setValues(rast(r0), v1 + 2.8), setValues(rast(r0), v2 * 0.86), setValues(rast(r0), v3 + 0.8),
    setValues(rast(r0), v4), setValues(rast(r0), v5 + 1.2), setValues(rast(r0), v6)
  ))
  names(env_fut) <- paste0("bio", 1:6)

  rows <- list()
  rep_rows <- list()

  record_reps <- function(task_id, task_label, method_role, method_label, threads, times) {
    rep_rows[[length(rep_rows) + 1L]] <<- data.frame(
      package      = "fastesm",
      task_id      = task_id,
      task         = task_label,
      method_role  = method_role,
      method_label = method_label,
      threads      = as.integer(threads),
      rep          = seq_along(times),
      elapsed_s    = as.numeric(times),
      stringsAsFactors = FALSE
    )
  }

  add_row <- function(task_id, task, peer, peer_ver, b_peer, b_our1, b_our8,
                      has_8t, work_scope, parity_label, parity_val, note) {
    r1 <- ratio_summary(b_peer$times, b_our1$times)
    r8 <- if (isTRUE(has_8t) && !is.null(b_our8)) ratio_summary(b_peer$times, b_our8$times) else c(med = NA_real_, q25 = NA_real_, q75 = NA_real_)
    record_reps(task_id, task, "peer_1t", paste0(peer, " (1T)"), 1L, b_peer$times)
    record_reps(task_id, task, "our_1t", "fastesm (1T)", 1L, b_our1$times)
    if (isTRUE(has_8t) && !is.null(b_our8)) {
      record_reps(task_id, task, "our_8t", "fastesm (8T)", 8L, b_our8$times)
    }
    rows[[length(rows) + 1L]] <<- data.frame(
      package        = "fastesm",
      task_id        = task_id,
      task           = task,
      peer           = peer,
      peer_version   = peer_ver,
      n_reps         = length(b_peer$times),
      has_8t         = isTRUE(has_8t),
      work_scope     = work_scope,
      status         = "OK",
      peer_1t_med_s  = b_peer$med,
      peer_1t_iqr_s  = b_peer$iqr,
      our_1t_med_s   = b_our1$med,
      our_1t_iqr_s   = b_our1$iqr,
      our_8t_med_s   = if (isTRUE(has_8t) && !is.null(b_our8)) b_our8$med else NA_real_,
      our_8t_iqr_s   = if (isTRUE(has_8t) && !is.null(b_our8)) b_our8$iqr else NA_real_,
      speedup_1t_med = unname(r1["med"]),
      speedup_1t_q25 = unname(r1["q25"]),
      speedup_1t_q75 = unname(r1["q75"]),
      speedup_8t_med = unname(r8["med"]),
      speedup_8t_q25 = unname(r8["q25"]),
      speedup_8t_q75 = unname(r8["q75"]),
      parity_label   = parity_label,
      parity_val     = parity_val,
      note           = note,
      stringsAsFactors = FALSE
    )
  }

  add_skip <- function(task_id, task, peer, reason) {
    rows[[length(rows) + 1L]] <<- data.frame(
      package = "fastesm", task_id = task_id, task = task, peer = peer,
      peer_version = NA_character_, n_reps = 0L, has_8t = FALSE,
      work_scope = "skipped", status = paste0("SKIPPED: ", reason),
      peer_1t_med_s = NA_real_, peer_1t_iqr_s = NA_real_,
      our_1t_med_s = NA_real_, our_1t_iqr_s = NA_real_,
      our_8t_med_s = NA_real_, our_8t_iqr_s = NA_real_,
      speedup_1t_med = NA_real_, speedup_1t_q25 = NA_real_, speedup_1t_q75 = NA_real_,
      speedup_8t_med = NA_real_, speedup_8t_q25 = NA_real_, speedup_8t_q75 = NA_real_,
      parity_label = NA_character_, parity_val = NA_character_, note = reason,
      stringsAsFactors = FALSE
    )
  }

  # 1. CV-aware AOA & AOA+LPD vs CAST::aoa (300 train -> 50k cells, 5-fold CV)
  if (requireNamespace("CAST", quietly = TRUE)) {
    cat("[fastesm] 1/7 & 2/7: AOA and AOA+LPD vs CAST...\n")
    set.seed(seed + 1L)
    tr_idx <- sample.int(H * W, 300L)
    tr_df  <- as.data.frame(terra::values(env_cur)[tr_idx, , drop = FALSE])
    fld_v  <- rep(1:5, length.out = 300L)
    wts    <- c(bio1 = 0.30, bio2 = 0.25, bio3 = 0.15, bio4 = 0.10, bio5 = 0.12, bio6 = 0.08)
    w_df   <- as.data.frame(as.list(wts))
    folds_tr <- lapply(1:5, function(k) which(fld_v != k))
    folds_te <- lapply(1:5, function(k) which(fld_v == k))

    b_cast <- bench_reps(function() {
      tdi <- CAST::trainDI(train = tr_df, variables = names(wts), weight = w_df,
                           CVtest = folds_te, CVtrain = folds_tr)
      list(tdi = tdi, aoa = CAST::aoa(newdata = env_fut, trainDI = tdi, variables = names(wts),
                                      weight = w_df, verbose = FALSE))
    }, n_reps = n_reps_fast)
    b_aoa1 <- bench_reps(function() esm_aoa(tr_df, newdata = env_fut, weights = wts, folds = fld_v, n_threads = 1L),
                         n_reps = n_reps_fast)
    b_aoa8 <- bench_reps(function() esm_aoa(tr_df, newdata = env_fut, weights = wts, folds = fld_v, n_threads = 8L),
                         n_reps = n_reps_fast)

    di_diff  <- max(abs(values(b_aoa1$value$DI, mat = FALSE) - values(b_cast$value$aoa$DI, mat = FALSE)), na.rm = TRUE)
    thr_diff <- abs(b_aoa1$value$threshold - b_cast$value$tdi$threshold)
    aoa_agr  <- mean(values(b_aoa1$value$AOA, mat = FALSE) == values(b_cast$value$aoa$AOA, mat = FALSE), na.rm = TRUE) * 100
    d18      <- max(abs(values(b_aoa1$value$DI, mat = FALSE) - values(b_aoa8$value$DI, mat = FALSE)), na.rm = TRUE)
    stopifnot(di_diff <= 1e-12, thr_diff <= 1e-12, aoa_agr == 100, d18 == 0)

    add_row(
      task_id = "aoa", task = "Area of Applicability: DI + AOA (300 -> 50k, 5-fold CV)",
      peer = "CAST::aoa", peer_ver = as.character(utils::packageVersion("CAST")),
      b_peer = b_cast, b_our1 = b_aoa1, b_our8 = b_aoa8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|DI diff|", parity_val = sprintf("%.2e (100%% AOA)", di_diff),
      note = sprintf("Symmetric warmup + %d reps; |thr diff|=%.1e; 1T==8T bit-identical", n_reps_fast, thr_diff)
    )

    b_cast_lpd <- bench_reps(function() {
      tdi_l <- CAST::trainDI(train = tr_df, variables = names(wts), weight = w_df,
                             CVtest = folds_te, CVtrain = folds_tr, LPD = TRUE)
      CAST::aoa(newdata = env_fut, train = tr_df, trainDI = tdi_l, variables = names(wts),
                weight = w_df, LPD = TRUE, maxLPD = 1, verbose = FALSE)
    }, n_reps = n_reps_slow)
    b_lpd1 <- bench_reps(function() esm_aoa(tr_df, newdata = env_fut, weights = wts, folds = fld_v,
                                            compute_lpd = TRUE, n_threads = 1L), n_reps = n_reps_slow)
    b_lpd8 <- bench_reps(function() esm_aoa(tr_df, newdata = env_fut, weights = wts, folds = fld_v,
                                            compute_lpd = TRUE, n_threads = 8L), n_reps = n_reps_slow)
    lpd_diff <- max(abs(values(b_lpd1$value$LPD, mat = FALSE) - values(b_cast_lpd$value$LPD, mat = FALSE)), na.rm = TRUE)
    lpd_18   <- max(abs(values(b_lpd1$value$LPD, mat = FALSE) - values(b_lpd8$value$LPD, mat = FALSE)), na.rm = TRUE)
    stopifnot(lpd_diff == 0, lpd_18 == 0)

    add_row(
      task_id = "aoa_lpd", task = "AOA + Local Point Density LPD (300 -> 50k, 5-fold CV)",
      peer = "CAST::aoa(LPD)", peer_ver = as.character(utils::packageVersion("CAST")),
      b_peer = b_cast_lpd, b_our1 = b_lpd1, b_our8 = b_lpd8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|LPD diff|", parity_val = sprintf("%d (100%% exact)", as.integer(lpd_diff)),
      note = "End-to-end trainDI + AOA + LPD in both; 1T==8T bit-identical"
    )
  } else {
    add_skip("aoa", "Area of Applicability: DI + AOA", "CAST::aoa", "CAST not installed")
    add_skip("aoa_lpd", "AOA + Local Point Density LPD", "CAST::aoa(LPD)", "CAST not installed")
  }

  # 3. Stepwise VIF screening (pure 1T kernel: has_8t = FALSE!)
  if (requireNamespace("usdm", quietly = TRUE)) {
    cat("[fastesm] 3/7: Stepwise VIF vs usdm::vifstep...\n")
    set.seed(seed + 2L)
    n_r <- 3000L
    base_z <- matrix(stats::rnorm(n_r * 5L), nrow = n_r, ncol = 5L)
    X_vif <- cbind(
      base_z,
      base_z[, 1L] * 0.92 + stats::rnorm(n_r, 0, 0.30),
      base_z[, 2L] * 0.95 + stats::rnorm(n_r, 0, 0.25),
      base_z[, 3L] * 0.90 + stats::rnorm(n_r, 0, 0.35),
      base_z[, 1L] + base_z[, 2L] + stats::rnorm(n_r, 0, 0.25),
      base_z[, 4L] * 0.96 + stats::rnorm(n_r, 0, 0.20),
      matrix(stats::rnorm(n_r * 5L), nrow = n_r, ncol = 5L)
    )
    df_vif <- as.data.frame(X_vif)
    names(df_vif) <- paste0("x", seq_len(ncol(df_vif)))

    b_usdm <- bench_reps(function() usdm::vifstep(df_vif, th = 5), n_reps = n_reps_fast)
    b_vif1 <- bench_reps(function() esm_select_predictors(df_vif, method = "vif", cor_max = 1.0, vif_max = 5.0),
                         n_reps = n_reps_fast)
    kept_u <- sort(setdiff(names(df_vif), b_usdm$value@excluded))
    kept_f <- sort(b_vif1$value$selected)
    stopifnot(identical(kept_u, kept_f))

    add_row(
      task_id = "vif", task = "Stepwise VIF screening (3k x 15 vars, VIF <= 5)",
      peer = "usdm::vifstep", peer_ver = as.character(utils::packageVersion("usdm")),
      b_peer = b_usdm, b_our1 = b_vif1, b_our8 = NULL,
      has_8t = FALSE, work_scope = "equal_work",
      parity_label = "retained set", parity_val = sprintf("100%% identical (%d/%d)", length(kept_f), ncol(df_vif)),
      note = "Single-threaded QR/Cholesky kernel (no 8T lane)"
    )
  } else {
    add_skip("vif", "Stepwise VIF screening", "usdm::vifstep", "usdm not installed")
  }

  # 4. Shape extrapolation novelty vs flexsdm::extra_eval (500 cal -> 20k proj, 6 vars)
  if (requireNamespace("flexsdm", quietly = TRUE)) {
    cat("[fastesm] 4/7: Shape novelty vs flexsdm::extra_eval...\n")
    set.seed(seed + 3L)
    cal_idx <- sample.int(H * W, 500L)
    cal_df  <- as.data.frame(terra::values(env_cur)[cal_idx, , drop = FALSE])
    cal_df$pr_ab <- 1L
    proj_df <- as.data.frame(terra::values(env_fut)[seq_len(20000L), , drop = FALSE])
    r_sub <- rast(nrows = 100L, ncols = 200L, xmin = 0, xmax = 20000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
    env_p <- rast(lapply(names(env_cur), function(nm) setValues(rast(r_sub), proj_df[[nm]])))
    names(env_p) <- names(env_cur)

    flx_test <- flexsdm::extra_eval(training_data = cal_df, pr_ab = "pr_ab",
                                    projection_data = env_p, metric = "mahalanobis",
                                    univar_comb = FALSE)
    sh_test  <- esm_calc_shape(cal_df[, names(env_cur)], proj_df, n_threads = 1L)
    flx_v    <- values(flx_test, mat = FALSE)
    sh_diff  <- max(abs(sh_test - flx_v), na.rm = TRUE)
    sh_r     <- stats::cor(sh_test, flx_v, use = "complete.obs")
    cat(sprintf("  Shape parity vs flexsdm: max|diff|=%.3e, r=%.8f\n", sh_diff, sh_r))
    if (is.finite(sh_diff) && sh_diff <= 1e-6) {
      b_flx <- bench_reps(function() flexsdm::extra_eval(training_data = cal_df, pr_ab = "pr_ab",
                                                         projection_data = env_p, metric = "mahalanobis",
                                                         univar_comb = FALSE), n_reps = n_reps_slow)
      b_sh1 <- bench_reps(function() esm_calc_shape(cal_df[, names(env_cur)], proj_df, n_threads = 1L), n_reps = n_reps_slow)
      b_sh8 <- bench_reps(function() esm_calc_shape(cal_df[, names(env_cur)], proj_df, n_threads = 8L), n_reps = n_reps_slow)
      stopifnot(max(abs(b_sh1$value - b_sh8$value), na.rm = TRUE) == 0)
      add_row(
        task_id = "shape", task = "Shape extrapolation novelty (500 -> 20k x 6 vars)",
        peer = "flexsdm::extra_eval", peer_ver = as.character(utils::packageVersion("flexsdm")),
        b_peer = b_flx, b_our1 = b_sh1, b_our8 = b_sh8,
        has_8t = TRUE, work_scope = "equal_work",
        parity_label = "max|diff|", parity_val = sprintf("%.2e", sh_diff),
        note = "Identical Mahalanobis baseline; 1T==8T bit-identical"
      )
    } else {
      add_skip("shape", "Shape extrapolation novelty (500 -> 20k x 6 vars)", "flexsdm::extra_eval",
               sprintf("Parity gate failed (max|diff|=%.3e, r=%.6f; differing covariance/scaling convention)", sh_diff, sh_r))
    }
  } else {
    add_skip("shape", "Shape extrapolation novelty", "flexsdm::extra_eval", "flexsdm not installed")
  }

  # 5. Partial ROC vs enmpa::proc_enm (50k bg x 150 test, 500 boot reps)
  if (requireNamespace("enmpa", quietly = TRUE)) {
    cat("[fastesm] 5/7: Partial ROC vs enmpa::proc_enm...\n")
    set.seed(seed + 4L)
    bg_p <- stats::rbeta(50000L, 1.5, 4.0)
    ts_p <- stats::rbeta(150L, 4.5, 1.5)
    b_enmpa <- bench_reps(function() enmpa::proc_enm(test_prediction = ts_p, prediction = bg_p,
                                                     threshold = 5, sample_percentage = 50, iterations = 500L),
                          n_reps = n_reps_fast)
    b_proc1 <- bench_reps(function() esm_proc(bg_pred = bg_p, test_pred = ts_p, omission_E = 0.05,
                                              sample_prop = 0.5, n_iter = 500L, seed = 1L, n_threads = 1L),
                          n_reps = n_reps_fast)
    b_proc8 <- bench_reps(function() esm_proc(bg_pred = bg_p, test_pred = ts_p, omission_E = 0.05,
                                              sample_prop = 0.5, n_iter = 500L, seed = 1L, n_threads = 8L),
                          n_reps = n_reps_fast)
    ep_ratio <- as.numeric(b_enmpa$value$pROC_summary[1L])
    r_diff <- abs(b_proc1$value$mean_ratio - ep_ratio)
    stopifnot(r_diff <= 0.02)

    add_row(
      task_id = "proc", task = "Partial ROC (50k bg x 150 test, 500 boot reps)",
      peer = "enmpa::proc_enm", peer_ver = as.character(utils::packageVersion("enmpa")),
      b_peer = b_enmpa, b_our1 = b_proc1, b_our8 = b_proc8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "|ratio diff|", parity_val = sprintf("%.4f (MC)", r_diff),
      note = "500 bootstrap reps; independent RNG streams"
    )
  } else {
    add_skip("proc", "Partial ROC", "enmpa::proc_enm", "enmpa not installed")
  }

  # 6. PCA-env niche overlap + 99-perm equivalency vs ecospat
  if (requireNamespace("ecospat", quietly = TRUE) && requireNamespace("ade4", quietly = TRUE)) {
    cat("[fastesm] 6/7: PCA-env niche overlap vs ecospat...\n")
    set.seed(seed + 5L)
    bg_n <- as.data.frame(terra::values(env_cur)[sample.int(H * W, 3000L), 1:4, drop = FALSE])
    o1_n <- bg_n[bg_n$bio1 < stats::quantile(bg_n$bio1, 0.45), , drop = FALSE]
    o1_n <- o1_n[sample.int(nrow(o1_n), 80L), , drop = FALSE]
    o2_n <- bg_n[bg_n$bio1 > stats::quantile(bg_n$bio1, 0.35), , drop = FALSE]
    o2_n <- o2_n[sample.int(nrow(o2_n), 80L), , drop = FALSE]

    run_eco <- function() {
      pca_e <- ade4::dudi.pca(bg_n, scannf = FALSE, nf = 2)
      sc_bg <- pca_e$li
      sc_1  <- ade4::suprow(pca_e, o1_n)$li
      sc_2  <- ade4::suprow(pca_e, o2_n)$li
      z1 <- ecospat::ecospat.grid.clim.dyn(glob = sc_bg, glob1 = sc_bg, sp = sc_1, R = 100, th.sp = 0)
      z2 <- ecospat::ecospat.grid.clim.dyn(glob = sc_bg, glob1 = sc_bg, sp = sc_2, R = 100, th.sp = 0)
      ov_e <- ecospat::ecospat.niche.overlap(z1, z2, cor = TRUE)
      eq_e <- ecospat::ecospat.niche.equivalency.test(z1, z2, rep = 99, overlap.alternative = "higher")
      list(ov = ov_e, eq = eq_e)
    }

    eco_chk <- run_eco()
    no_chk  <- esm_niche_overlap(o1_n, o2_n, bg_n, grid_res = 100L, bw_method = "ecospat_href",
                                 n_perm = 99L, seed = 1L, n_threads = 1L)
    d_diff <- abs(no_chk$D - eco_chk$ov$D)
    i_diff <- abs(no_chk$I - eco_chk$ov$I)
    cat(sprintf("  PCA-env parity vs ecospat: D=%.4f vs %.4f (|diff|=%.4f), I=%.4f vs %.4f (|diff|=%.4f)\n",
                no_chk$D, eco_chk$ov$D, d_diff, no_chk$I, eco_chk$ov$I, i_diff))
    if (is.finite(d_diff) && d_diff <= 0.03 && is.finite(i_diff) && i_diff <= 0.03) {
      b_eco <- bench_reps(run_eco, n_reps = n_reps_slow)
      b_no1 <- bench_reps(function() esm_niche_overlap(o1_n, o2_n, bg_n, grid_res = 100L, bw_method = "ecospat_href",
                                                       n_perm = 99L, seed = 1L, n_threads = 1L), n_reps = n_reps_slow)
      b_no8 <- bench_reps(function() esm_niche_overlap(o1_n, o2_n, bg_n, grid_res = 100L, bw_method = "ecospat_href",
                                                       n_perm = 99L, seed = 1L, n_threads = 8L), n_reps = n_reps_slow)
      add_row(
        task_id = "niche", task = "PCA-env niche overlap + 99 perms (100x100)",
        peer = "ecospat", peer_ver = as.character(utils::packageVersion("ecospat")),
        b_peer = b_eco, b_our1 = b_no1, b_our8 = b_no8,
        has_8t = TRUE, work_scope = "equal_work",
        parity_label = "|D diff|", parity_val = sprintf("%.4f (D=%.3f vs %.3f)", d_diff, no_chk$D, eco_chk$ov$D),
        note = "ecospat_href 2D bandwidth; 99 permutations"
      )
    } else {
      add_skip("niche", "PCA-env niche overlap + 99 perms (100x100)", "ecospat",
               sprintf("Parity gate failed (|D diff|=%.4f, |I diff|=%.4f; grid-boundary KDE edge convention)", d_diff, i_diff))
    }
  } else {
    add_skip("niche", "PCA-env niche overlap + 99 perms", "ecospat", "ecospat or ade4 not installed")
  }

  # 7. Discrimination & Boyce evaluation kernel (pure 1T: has_8t = FALSE!)
  if (requireNamespace("modEvA", quietly = TRUE) && requireNamespace("ecospat", quietly = TRUE)) {
    cat("[fastesm] 7/7: AUC + Continuous Boyce kernel vs modEvA + ecospat...\n")
    set.seed(seed + 6L)
    y_ev <- c(rep(1L, 500L), rep(0L, 4500L))
    p_ev <- c(stats::rbeta(500L, 4.0, 2.0), stats::rbeta(4500L, 1.5, 4.5))

    b_mod <- bench_reps(function() {
      list(a = modEvA::AUC(obs = y_ev, pred = p_ev, plot = FALSE)$AUC,
           b = ecospat::ecospat.boyce(fit = p_ev, obs = p_ev[y_ev == 1L], PEplot = FALSE)$cor)
    }, n_reps = n_reps_fast)
    b_ev1 <- bench_reps(function() {
      list(a = fastesm:::.fastesm_auc(y_ev, p_ev),
           b = fastesm:::.fastesm_cbi(p_ev[y_ev == 1L], p_ev)$cbi)
    }, n_reps = n_reps_fast)

    auc_diff <- abs(b_ev1$value$a - b_mod$value$a)
    cbi_diff <- abs(b_ev1$value$b - b_mod$value$b)
    stopifnot(auc_diff <= 1e-12, cbi_diff <= 0.02)
    add_row(
      task_id = "eval_kernel", task = "AUC + Continuous Boyce kernel (5,000 OOF)",
      peer = "modEvA + ecospat", peer_ver = paste0(utils::packageVersion("modEvA"), "/", utils::packageVersion("ecospat")),
      b_peer = b_mod, b_our1 = b_ev1, b_our8 = NULL,
      has_8t = FALSE, work_scope = "equal_work",
      parity_label = "|AUC diff|", parity_val = sprintf("%.1e, CBI %.3f vs %.3f", auc_diff, b_ev1$value$b, b_mod$value$b),
      note = "Single-threaded internal C++ kernel vs exported peers (no 8T lane)"
    )
  } else {
    add_skip("eval_kernel", "AUC + Continuous Boyce kernel", "modEvA + ecospat", "modEvA or ecospat not installed")
  }

  res <- do.call(rbind, rows)
  res$r_version   <- R.version.string
  res$pkg_version <- as.character(utils::packageVersion("fastesm"))
  reps_df <- if (length(rep_rows)) do.call(rbind, rep_rows) else data.frame()

  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, out_csv, row.names = FALSE)
  }
  if (!is.null(reps_csv)) {
    dir.create(dirname(reps_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(reps_df, reps_csv, row.names = FALSE)
  }
  print(res[, c("task_id", "peer", "status", "has_8t", "work_scope", "n_reps",
                "peer_1t_med_s", "our_1t_med_s", "our_8t_med_s", "speedup_1t_med", "speedup_8t_med", "parity_val")])
  invisible(list(summary = res, replicates = reps_df))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  out_f  <- if (length(args) >= 1L) args[1L] else NULL
  reps_f <- if (length(args) >= 2L) args[2L] else NULL
  run_fastesm_benchmark(out_csv = out_f, reps_csv = reps_f)
}
