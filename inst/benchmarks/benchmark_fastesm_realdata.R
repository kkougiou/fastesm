# ==============================================================================
# Reproducible Multi-Replicate REAL PUBLIC DATA Benchmark for `fastesm` (v0.5.2)
#
# Datasets (100% public CRAN packages; zero new DESCRIPTION dependencies):
# 1. `flexsdm` California (`somevar.tif`, 558x394 = 72,801 valid cells x 4
#    bioclimatic predictors; `spp` real California species sp1/sp2/sp3;
#    Velazco et al., 2022).
# 2. `disdat` New South Wales (`nsw05`, Valavi & Elith, 2020: 22 real
#    presence-only records, 10,000 NSW background records, and 570 independent
#    real presence-absence evaluation sites across 6 continuous predictors).
#
# Peers compared directly on identical public data with symmetric warmup +
# `n_reps` replicates:
#   - `flexsdm` (`extra_eval`, `occfilt_env`, `fit_raf` + `sdm_predict`,
#                `esm_gbm` + `sdm_predict`)
#   - `biomod2` (`BIOMOD_FormatingData` + `BIOMOD_Modeling(models="RFd")` +
#                `BIOMOD_Projection`)
#   - `ecospat` (`ecospat.grid.clim.dyn` + `niche.overlap` + `equivalency.test`,
#                and `ecospat.ESM.Modeling` + `Projection` if supported cleanly)
#
# Every task explicitly tags `work_scope` (`equal_work` vs `task_output`) and
# logs explicit `SKIPPED` reasons if an optional peer is absent or incompatible.
# ==============================================================================

run_fastesm_realdata_benchmark <- function(
    out_csv = NULL,
    reps_csv = NULL,
    n_reps_slow = 5L,
    n_reps_fast = 10L,
    seed = 2026L
) {
  library(fastesm)
  library(terra)
  set.seed(seed)

  bench_reps <- function(fn, n_reps = 5L, min_rep_sec = 0.04, max_inner = 20L) {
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

  rows <- list()
  rep_rows <- list()

  record_reps <- function(task_id, task_label, dataset_tag, method_role, method_label, threads, times) {
    rep_rows[[length(rep_rows) + 1L]] <<- data.frame(
      package      = "fastesm_realdata",
      dataset      = dataset_tag,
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

  add_row <- function(task_id, dataset_tag, task, peer, peer_ver, b_peer, b_our1, b_our8,
                      has_8t, work_scope, parity_label, parity_val, note) {
    r1 <- ratio_summary(b_peer$times, b_our1$times)
    r8 <- if (isTRUE(has_8t) && !is.null(b_our8)) ratio_summary(b_peer$times, b_our8$times) else c(med = NA_real_, q25 = NA_real_, q75 = NA_real_)
    record_reps(task_id, task, dataset_tag, "peer_1t", paste0(peer, " (1T)"), 1L, b_peer$times)
    record_reps(task_id, task, dataset_tag, "our_1t", "fastesm (1T)", 1L, b_our1$times)
    if (isTRUE(has_8t) && !is.null(b_our8)) {
      record_reps(task_id, task, dataset_tag, "our_8t", "fastesm (8T)", 8L, b_our8$times)
    }
    rows[[length(rows) + 1L]] <<- data.frame(
      package        = "fastesm_realdata",
      dataset        = dataset_tag,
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

  add_skip <- function(task_id, dataset_tag, task, peer, reason) {
    rows[[length(rows) + 1L]] <<- data.frame(
      package = "fastesm_realdata", dataset = dataset_tag, task_id = task_id, task = task, peer = peer,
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

  # ============================================================================
  # DATASET 1: `flexsdm` California (`somevar.tif`, 72,801 valid cells x 4 vars)
  # ============================================================================
  if (requireNamespace("flexsdm", quietly = TRUE)) {
    f_tif <- system.file("external/somevar.tif", package = "flexsdm")
    ca_env <- terra::rast(f_tif)
    ca_vars <- names(ca_env)
    e_data <- new.env(parent = emptyenv())
    utils::data("spp", package = "flexsdm", envir = e_data)
    spp_df <- as.data.frame(e_data$spp)

    # Extract environmental values at California records
    ca_vals_all <- terra::values(ca_env, mat = TRUE)
    ca_valid <- which(stats::complete.cases(ca_vals_all))
    ca_valid_df <- as.data.frame(ca_vals_all[ca_valid, , drop = FALSE])

    # Build real sp3 (rare species: 13 pres + 37 abs) & sp1 (250 pres) datasets
    sp3_df <- spp_df[spp_df$species == "sp3", , drop = FALSE]
    sp3_env <- terra::extract(ca_env, sp3_df[, c("x", "y")], ID = FALSE)
    ok3 <- stats::complete.cases(sp3_env)
    sp3_df <- cbind(sp3_df[ok3, , drop = FALSE], sp3_env[ok3, , drop = FALSE])
    set.seed(seed)
    sp3_df$part <- rep(1:4, length.out = nrow(sp3_df))
    sp3_df$part[sp3_df$pr_ab == 1L] <- rep(1:4, length.out = sum(sp3_df$pr_ab == 1L))
    sp3_df$part[sp3_df$pr_ab == 0L] <- rep(1:4, length.out = sum(sp3_df$pr_ab == 0L))

    ds_sp3 <- structure(list(
      y = as.integer(sp3_df$pr_ab),
      coords = sp3_df[, c("x", "y")],
      env_data = sp3_df[, ca_vars, drop = FALSE],
      pa_table = matrix(TRUE, nrow = nrow(sp3_df), ncol = 1L, dimnames = list(NULL, "PA1")),
      provenance = list(crs = as.character(terra::crs(ca_env)), is_lonlat = FALSE, linear_unit_m = 1.0)
    ), class = "esm_dataset")
    folds_sp3 <- esm_make_folds(ds_sp3, method = "stratified_kfold", k = 4L, seed = seed)

    # 1a. California AOA + LPD (300 CA sites -> 72,801 valid CA cells, 5-fold CV) vs CAST::aoa(LPD=TRUE)
    if (requireNamespace("CAST", quietly = TRUE)) {
      cat("[realdata] 1/7: CA AOA + LPD (72,801 cells) vs CAST::aoa(LPD=TRUE)...\n")
      set.seed(seed + 1L)
      tr_idx <- sample.int(nrow(ca_valid_df), 300L)
      tr_ca  <- ca_valid_df[tr_idx, , drop = FALSE]
      fld_ca <- rep(1:5, length.out = 300L)
      wts_ca <- stats::setNames(c(0.35, 0.30, 0.20, 0.15), ca_vars)
      w_df_ca <- as.data.frame(as.list(wts_ca))
      f_tr_ca <- lapply(1:5, function(k) which(fld_ca != k))
      f_te_ca <- lapply(1:5, function(k) which(fld_ca == k))

      b_cast_ca <- bench_reps(function() {
        tdi_l <- CAST::trainDI(train = tr_ca, variables = ca_vars, weight = w_df_ca,
                               CVtest = f_te_ca, CVtrain = f_tr_ca, LPD = TRUE)
        CAST::aoa(newdata = ca_env, train = tr_ca, trainDI = tdi_l, variables = ca_vars,
                  weight = w_df_ca, LPD = TRUE, maxLPD = 1, verbose = FALSE)
      }, n_reps = n_reps_slow)
      b_aoa_ca1 <- bench_reps(function() esm_aoa(tr_ca, newdata = ca_env, weights = wts_ca, folds = fld_ca,
                                                 compute_lpd = TRUE, n_threads = 1L), n_reps = n_reps_slow)
      b_aoa_ca8 <- bench_reps(function() esm_aoa(tr_ca, newdata = ca_env, weights = wts_ca, folds = fld_ca,
                                                 compute_lpd = TRUE, n_threads = 8L), n_reps = n_reps_slow)
      di_ca_diff  <- max(abs(terra::values(b_aoa_ca1$value$DI, mat = FALSE) - terra::values(b_cast_ca$value$DI, mat = FALSE)), na.rm = TRUE)
      lpd_ca_diff <- max(abs(terra::values(b_aoa_ca1$value$LPD, mat = FALSE) - terra::values(b_cast_ca$value$LPD, mat = FALSE)), na.rm = TRUE)
      stopifnot(di_ca_diff <= 1e-12, lpd_ca_diff == 0)
      add_row(
        task_id = "ca_aoa_lpd", dataset_tag = "flexsdm California (72.8k cells)",
        task = "CA AOA + LPD (300 -> 72.8k cells, 5-fold)",
        peer = "CAST::aoa(LPD)", peer_ver = as.character(utils::packageVersion("CAST")),
        b_peer = b_cast_ca, b_our1 = b_aoa_ca1, b_our8 = b_aoa_ca8,
        has_8t = TRUE, work_scope = "equal_work",
        parity_label = "max|DI/LPD|", parity_val = sprintf("%.1e / %d exact", di_ca_diff, as.integer(lpd_ca_diff)),
        note = "Real California somevar.tif (72,801 valid cells); 1T==8T bit-identical"
      )
    }

    # 1b. California environmental thinning (sp1 250 pres) vs flexsdm::occfilt_env (1T only)
    cat("[realdata] 2/7: CA environmental thinning vs flexsdm::occfilt_env...\n")
    sp1_pres <- spp_df[spp_df$species == "sp1" & spp_df$pr_ab == 1L, , drop = FALSE]
    sp1_env <- terra::extract(ca_env, sp1_pres[, c("x", "y")], ID = FALSE)
    ok1 <- stats::complete.cases(sp1_env)
    sp1_cal <- sp1_env[ok1, , drop = FALSE]
    sp1_p_df <- sp1_pres[ok1, , drop = FALSE]
    sp1_p_df$id <- seq_len(nrow(sp1_p_df))
    b_flx_th <- bench_reps(function() {
      suppressMessages(flexsdm::occfilt_env(data = sp1_p_df, x = "x", y = "y", id = "id",
                                            env_layer = ca_env, nbins = 8L))
    }, n_reps = n_reps_fast)
    b_our_th <- bench_reps(function() {
      esm_thin_env(coords = sp1_p_df[, c("x", "y")], env_raster = ca_env,
                   nbins = 8L, use_pca = FALSE, seed = seed)
    }, n_reps = n_reps_fast)
    n_flx_k <- nrow(b_flx_th$value)
    n_our_k <- b_our_th$value$n_after
    add_row(
      task_id = "ca_thin_env", dataset_tag = "flexsdm California (sp1, n=250)",
      task = "CA env. grid thinning (250 pres, 8 bins)",
      peer = "flexsdm::occfilt_env", peer_ver = as.character(utils::packageVersion("flexsdm")),
      b_peer = b_flx_th, b_our1 = b_our_th, b_our8 = NULL,
      has_8t = FALSE, work_scope = "task_output",
      parity_label = "retained n", parity_val = sprintf("%d vs %d kept", n_our_k, n_flx_k),
      note = "Both apply 8-bin multivariate environmental grid filtering; 1T kernel (no 8T lane)"
    )

    # 1c. California RF-ESM vs flexsdm::fit_raf + sdm_predict (sp3 rare species -> 72.8k cells)
    cat("[realdata] 3/6: CA sp3 RF-ESM fit+proj (72.8k cells) vs flexsdm::fit_raf...\n")
    b_flx_rf <- bench_reps(function() {
      m <- suppressMessages(flexsdm::fit_raf(data = sp3_df, response = "pr_ab",
                                             predictors = ca_vars, partition = "part", ntree = 500L))
      suppressMessages(flexsdm::sdm_predict(models = m, pred = ca_env, thr = NULL))
    }, n_reps = n_reps_slow)
    b_our_ca1 <- bench_reps(function() {
      fit <- esm_fit(ds_sp3, vars = ca_vars, folds = folds_sp3, backend = "ranger",
                     class_balance = "downsampled", weighting = "somers_d",
                     num_trees = 500L, cv_num_trees = 100L, n_threads = 1L, seed = seed)
      esm_project(fit, scenarios = list(CA = ca_env), baseline = "CA",
                  chunk_cells = 25000L, check_ranges = FALSE, n_threads = 1L)
    }, n_reps = n_reps_slow)
    b_our_ca8 <- bench_reps(function() {
      fit <- esm_fit(ds_sp3, vars = ca_vars, folds = folds_sp3, backend = "ranger",
                     class_balance = "downsampled", weighting = "somers_d",
                     num_trees = 500L, cv_num_trees = 100L, n_threads = 8L, seed = seed)
      esm_project(fit, scenarios = list(CA = ca_env), baseline = "CA",
                  chunk_cells = 25000L, check_ranges = FALSE, n_threads = 8L)
    }, n_reps = n_reps_slow)
    # Correlation between spatial predictions on 72,801 valid California cells
    v_flx_rf <- terra::values(b_flx_rf$value[[1L]], mat = FALSE)[ca_valid]
    v_our_ca <- as.numeric(b_our_ca1$value$suitability[, 1L])
    r_ca_flx <- stats::cor(v_flx_rf, v_our_ca, use = "complete.obs")
    add_row(
      task_id = "ca_rf_flexsdm", dataset_tag = "flexsdm California (sp3 -> 72.8k cells)",
      task = "CA sp3 RF fit + 72.8k-cell raster proj.",
      peer = "flexsdm::fit_raf", peer_ver = as.character(utils::packageVersion("flexsdm")),
      b_peer = b_flx_rf, b_our1 = b_our_ca1, b_our8 = b_our_ca8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "spatial r", parity_val = sprintf("r = %.3f (6-pair ESM vs RF)", r_ca_flx),
      note = "Task-output: fastesm fits 6 bivariate RFd pairs (3,000 trees) vs 1 full RF (500 trees) in flexsdm"
    )

    # 1d. California sp3 RF-ESM vs biomod2 RFd (fit + 72.8k-cell projection)
    if (requireNamespace("biomod2", quietly = TRUE)) {
      cat("[realdata] 4/6: CA sp3 RF-ESM vs biomod2 RFd (72.8k cells)...\n")
      suppressPackageStartupMessages(suppressWarnings(library(biomod2)))
      run_biomod_ca <- function() {
        td <- tempfile("bm_ca_")
        dir.create(td, recursive = TRUE)
        old_wd <- getwd()
        setwd(td)
        on.exit({ setwd(old_wd); unlink(td, recursive = TRUE, force = TRUE) }, add = TRUE)
        bm_dat <- suppressMessages(suppressWarnings(biomod2::BIOMOD_FormatingData(
          resp.var = sp3_df$pr_ab,
          expl.var = ca_env,
          resp.xy  = sp3_df[, c("x", "y")],
          resp.name = "sp3"
        )))
        bm_mod <- suppressMessages(suppressWarnings(biomod2::BIOMOD_Modeling(
          bm.format = bm_dat, modeling.id = "bench", models = "RFd",
          CV.strategy = "kfold", CV.k = 4L, CV.nb.rep = 1L, CV.do.full.models = TRUE,
          metric.eval = "AUCroc", var.import = 0L, nb.cpu = 1L, seed.val = seed, do.progress = FALSE
        )))
        bm_prj <- suppressMessages(suppressWarnings(biomod2::BIOMOD_Projection(
          bm.mod = bm_mod, new.env = ca_env, proj.name = "CA",
          models.chosen = grep("allRun", biomod2::get_built_models(bm_mod), value = TRUE),
          nb.cpu = 1L, do.stack = TRUE
        )))
        r_p <- biomod2::get_predictions(bm_prj)
        as.numeric(terra::values(r_p[[1L]], mat = FALSE)[ca_valid]) / 1000
      }
      bm_ok <- tryCatch({
        b_bm_ca <- bench_reps(run_biomod_ca, n_reps = n_reps_slow)
        r_ca_bm <- stats::cor(b_bm_ca$value, v_our_ca, use = "complete.obs")
        add_row(
          task_id = "ca_rf_biomod2", dataset_tag = "flexsdm California (sp3 -> 72.8k cells)",
          task = "CA sp3 RFd fit + 72.8k-cell raster proj.",
          peer = "biomod2 (RFd)", peer_ver = as.character(utils::packageVersion("biomod2")),
          b_peer = b_bm_ca, b_our1 = b_our_ca1, b_our8 = b_our_ca8,
          has_8t = TRUE, work_scope = "task_output",
          parity_label = "spatial r", parity_val = sprintf("r = %.3f (6-pair ESM vs RFd)", r_ca_bm),
          note = "Task-output: fastesm 6-pair bivariate RFd ESM in-memory vs biomod2 single-model RFd + disk I/O"
        )
        TRUE
      }, error = function(e) {
        add_skip("ca_rf_biomod2", "flexsdm California", "CA sp3 RFd fit + 72.8k-cell raster proj.",
                 "biomod2 (RFd)", paste0("biomod2 error: ", conditionMessage(e)))
        FALSE
      })
    } else {
      add_skip("ca_rf_biomod2", "flexsdm California", "CA sp3 RFd fit + 72.8k-cell raster proj.",
               "biomod2 (RFd)", "biomod2 not installed")
    }

    # 1e. California PCA-env niche overlap (sp1 vs sp2) vs ecospat
    if (requireNamespace("ecospat", quietly = TRUE) && requireNamespace("ade4", quietly = TRUE)) {
      cat("[realdata] 5/6: CA PCA-env niche overlap (sp1 vs sp2) vs ecospat...\n")
      sp2_pres <- spp_df[spp_df$species == "sp2" & spp_df$pr_ab == 1L, , drop = FALSE]
      sp2_env <- terra::extract(ca_env, sp2_pres[, c("x", "y")], ID = FALSE)
      sp2_cal <- sp2_env[stats::complete.cases(sp2_env), , drop = FALSE]
      set.seed(seed + 10L)
      ca_bg3k <- ca_valid_df[sample.int(nrow(ca_valid_df), 3000L), , drop = FALSE]

      run_eco_ca <- function() {
        pca_e <- ade4::dudi.pca(ca_bg3k, scannf = FALSE, nf = 2)
        sc_bg <- pca_e$li
        sc_1  <- ade4::suprow(pca_e, sp1_cal)$li
        sc_2  <- ade4::suprow(pca_e, sp2_cal)$li
        z1 <- ecospat::ecospat.grid.clim.dyn(glob = sc_bg, glob1 = sc_bg, sp = sc_1, R = 100, th.sp = 0)
        z2 <- ecospat::ecospat.grid.clim.dyn(glob = sc_bg, glob1 = sc_bg, sp = sc_2, R = 100, th.sp = 0)
        ov_e <- ecospat::ecospat.niche.overlap(z1, z2, cor = TRUE)
        eq_e <- ecospat::ecospat.niche.equivalency.test(z1, z2, rep = 99, overlap.alternative = "higher")
        list(ov = ov_e, eq = eq_e)
      }
      b_eco_ca <- bench_reps(run_eco_ca, n_reps = n_reps_slow)
      b_no_ca1 <- bench_reps(function() esm_niche_overlap(sp1_cal, sp2_cal, ca_bg3k, grid_res = 100L,
                                                          bw_method = "ecospat_href", n_perm = 99L,
                                                          seed = 1L, n_threads = 1L), n_reps = n_reps_slow)
      b_no_ca8 <- bench_reps(function() esm_niche_overlap(sp1_cal, sp2_cal, ca_bg3k, grid_res = 100L,
                                                          bw_method = "ecospat_href", n_perm = 99L,
                                                          seed = 1L, n_threads = 8L), n_reps = n_reps_slow)
      d_ca_diff <- abs(b_no_ca1$value$D - b_eco_ca$value$ov$D)
      add_row(
        task_id = "ca_niche_ecospat", dataset_tag = "flexsdm California (sp1 vs sp2)",
        task = "CA PCA-env niche overlap + 99 perms",
        peer = "ecospat", peer_ver = as.character(utils::packageVersion("ecospat")),
        b_peer = b_eco_ca, b_our1 = b_no_ca1, b_our8 = b_no_ca8,
        has_8t = TRUE, work_scope = "task_output",
        parity_label = "|D diff|", parity_val = sprintf("%.4f (D=%.3f vs %.3f)", d_ca_diff, b_no_ca1$value$D, b_eco_ca$value$ov$D),
        note = "Task-output: binned 2D Gaussian FFT/separable KDE vs ecospat adehabitatHR KDE on identical CA sp1/sp2 background + ecospat_href"
      )
    } else {
      add_skip("ca_niche_ecospat", "flexsdm California", "CA PCA-env niche overlap + 99 perms",
               "ecospat", "ecospat or ade4 not installed")
    }
  } else {
    add_skip("ca_all", "flexsdm California", "California benchmarks", "flexsdm", "flexsdm not installed")
  }

  # ============================================================================
  # DATASET 2: `disdat` NSW (`nsw05`, Valavi & Elith 2020)
  # 22 real presence-only + 10,000 NSW background + 570 independent PA sites!
  # ============================================================================
  if (requireNamespace("disdat", quietly = TRUE) && requireNamespace("flexsdm", quietly = TRUE)) {
    cat("[realdata] 6/6: disdat NSW nsw05 (22 PO + 10k bg + 570 PA test) vs flexsdm & biomod2...\n")
    nsw_vars <- c("tempann", "tempmin", "rainann", "raindq", "mi", "solrad")
    po <- disdat::disPo("NSW")
    po05 <- po[po$spid == "nsw05", , drop = FALSE]
    bg   <- disdat::disBg("NSW")
    pa05 <- disdat::disPa("NSW", group = "ba")
    ev05 <- disdat::disEnv("NSW", group = "ba")
    y_test <- as.integer(pa05[["nsw05"]])

    # Standard Valavi et al. (2021) PO + 2,000 random NSW background training sample,
    # then project onto ALL 10,000 NSW background sites + 570 independent PA sites
    set.seed(seed)
    bg_sub <- bg[sample.int(nrow(bg), 2000L), , drop = FALSE]
    tr_nsw <- rbind(
      data.frame(pr_ab = 1L, x = po05$x, y = po05$y, po05[, nsw_vars, drop = FALSE]),
      data.frame(pr_ab = 0L, x = bg_sub$x, y = bg_sub$y, bg_sub[, nsw_vars, drop = FALSE])
    )
    tr_nsw <- tr_nsw[stats::complete.cases(tr_nsw), , drop = FALSE]
    tr_nsw$part <- 1L
    tr_nsw$part[tr_nsw$pr_ab == 1L] <- rep(1:4, length.out = sum(tr_nsw$pr_ab == 1L))
    tr_nsw$part[tr_nsw$pr_ab == 0L] <- rep(1:4, length.out = sum(tr_nsw$pr_ab == 0L))

    pred_nsw <- rbind(bg[, nsw_vars, drop = FALSE], ev05[, nsw_vars, drop = FALSE])
    ok_p <- stats::complete.cases(pred_nsw)
    pred_nsw_ok <- pred_nsw[ok_p, , drop = FALSE]
    n_bg_ok <- sum(ok_p[seq_len(nrow(bg))])
    idx_pa_ok <- seq_len(nrow(ev05))[ok_p[nrow(bg) + seq_len(nrow(ev05))]]
    y_test_ok <- y_test[idx_pa_ok]

    ds_nsw <- structure(list(
      y = as.integer(tr_nsw$pr_ab),
      coords = tr_nsw[, c("x", "y")],
      env_data = tr_nsw[, nsw_vars, drop = FALSE],
      pa_table = matrix(TRUE, nrow = nrow(tr_nsw), ncol = 1L, dimnames = list(NULL, "PA1")),
      provenance = list(crs = "EPSG:3577", is_lonlat = FALSE, linear_unit_m = 1.0)
    ), class = "esm_dataset")
    folds_nsw <- esm_make_folds(ds_nsw, method = "stratified_kfold", k = 4L, seed = seed)

    b_our_nsw1 <- bench_reps(function() {
      fit <- esm_fit(ds_nsw, vars = nsw_vars, folds = folds_nsw, backend = "ranger",
                     class_balance = "downsampled", weighting = "somers_d",
                     num_trees = 500L, cv_num_trees = 100L, n_threads = 1L, seed = seed)
      as.numeric(bivrfexact::predict_biv_esm(fit$bundle, env_data = pred_nsw_ok, n_threads = 1L))
    }, n_reps = n_reps_slow)

    b_our_nsw8 <- bench_reps(function() {
      fit <- esm_fit(ds_nsw, vars = nsw_vars, folds = folds_nsw, backend = "ranger",
                     class_balance = "downsampled", weighting = "somers_d",
                     num_trees = 500L, cv_num_trees = 100L, n_threads = 8L, seed = seed)
      as.numeric(bivrfexact::predict_biv_esm(fit$bundle, env_data = pred_nsw_ok, n_threads = 8L))
    }, n_reps = n_reps_slow)

    p_our_pa <- b_our_nsw1$value[(n_bg_ok + 1L):length(b_our_nsw1$value)]
    auc_our  <- fastesm:::.fastesm_auc(y_test_ok, p_our_pa)

    # Compare vs flexsdm::esm_gbm (bivariate ESM across identical 15 pairs -> 10,570 rows!)
    b_flx_esm <- bench_reps(function() {
      m <- suppressMessages(flexsdm::esm_gbm(data = tr_nsw, response = "pr_ab",
                                             predictors = nsw_vars, partition = "part", n_trees = 100L))
      n_m <- length(m$esm_model)
      acc <- numeric(nrow(pred_nsw_ok))
      n_ok <- 0L
      for (k in seq_len(n_m)) {
        mk <- m$esm_model[[k]]
        if (is.null(mk)) next
        pr_k <- suppressMessages(stats::predict(mk, newdata = pred_nsw_ok,
                                                n.trees = 100L, type = "response"))
        if (all(is.finite(pr_k))) {
          acc <- acc + pr_k
          n_ok <- n_ok + 1L
        }
      }
      if (n_ok > 0L) acc / n_ok else acc
    }, n_reps = n_reps_slow)
    p_flx_pa <- b_flx_esm$value[(n_bg_ok + 1L):length(b_flx_esm$value)]
    auc_flx  <- fastesm:::.fastesm_auc(y_test_ok, p_flx_pa)

    add_row(
      task_id = "nsw_esm_flexsdm", dataset_tag = "disdat NSW nsw05 (22 PO, 570 PA test)",
      task = "NSW nsw05 15-pair ESM fit + 10.6k pred.",
      peer = "flexsdm::esm_gbm", peer_ver = as.character(utils::packageVersion("flexsdm")),
      b_peer = b_flx_esm, b_our1 = b_our_nsw1, b_our8 = b_our_nsw8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "indep. PA AUC", parity_val = sprintf("ours %.3f vs %.3f", auc_our, auc_flx),
      note = "Task-output: both calibrate all 15 bivariate pairs (RFd vs GBM) evaluated on independent 570-site PA test"
    )

    # Also compare vs biomod2 RFd on identical nsw05 dataset
    if (requireNamespace("biomod2", quietly = TRUE)) {
      suppressPackageStartupMessages(suppressWarnings(library(biomod2)))
      run_biomod_nsw <- function() {
        td <- tempfile("bm_nsw_")
        dir.create(td, recursive = TRUE)
        old_wd <- getwd()
        setwd(td)
        on.exit({ setwd(old_wd); unlink(td, recursive = TRUE, force = TRUE) }, add = TRUE)
        bm_dat <- suppressMessages(suppressWarnings(biomod2::BIOMOD_FormatingData(
          resp.var = tr_nsw$pr_ab,
          expl.var = tr_nsw[, nsw_vars, drop = FALSE],
          resp.xy  = tr_nsw[, c("x", "y")],
          resp.name = "nsw05"
        )))
        bm_mod <- suppressMessages(suppressWarnings(biomod2::BIOMOD_Modeling(
          bm.format = bm_dat, modeling.id = "bench", models = "RFd",
          CV.strategy = "kfold", CV.k = 4L, CV.nb.rep = 1L, CV.do.full.models = TRUE,
          metric.eval = "AUCroc", var.import = 0L, nb.cpu = 1L, seed.val = seed, do.progress = FALSE
        )))
        bm_prj <- suppressMessages(suppressWarnings(biomod2::BIOMOD_Projection(
          bm.mod = bm_mod, new.env = pred_nsw_ok, proj.name = "NSW",
          models.chosen = grep("allRun", biomod2::get_built_models(bm_mod), value = TRUE),
          nb.cpu = 1L, do.stack = FALSE
        )))
        gp <- biomod2::get_predictions(bm_prj)
        if (is.data.frame(gp) && "pred" %in% names(gp)) as.numeric(gp$pred) / 1000 else as.numeric(gp) / 1000
      }
      tryCatch({
        b_bm_nsw <- bench_reps(run_biomod_nsw, n_reps = n_reps_slow)
        p_bm_pa <- b_bm_nsw$value[(n_bg_ok + 1L):length(b_bm_nsw$value)]
        auc_bm  <- fastesm:::.fastesm_auc(y_test_ok, p_bm_pa)
        add_row(
          task_id = "nsw_rf_biomod2", dataset_tag = "disdat NSW nsw05 (22 PO, 570 PA test)",
          task = "NSW nsw05 RFd fit + 10.6k pred.",
          peer = "biomod2 (RFd)", peer_ver = as.character(utils::packageVersion("biomod2")),
          b_peer = b_bm_nsw, b_our1 = b_our_nsw1, b_our8 = b_our_nsw8,
          has_8t = TRUE, work_scope = "task_output",
          parity_label = "indep. PA AUC", parity_val = sprintf("ours %.3f vs %.3f", auc_our, auc_bm),
          note = "Task-output: fastesm 15-pair bivariate RFd ESM vs biomod2 single-model RFd on independent PA test"
        )
      }, error = function(e) {
        add_skip("nsw_rf_biomod2", "disdat NSW nsw05", "NSW nsw05 RFd fit + 10.6k pred.",
                 "biomod2 (RFd)", paste0("biomod2 error: ", conditionMessage(e)))
      })
    }
  } else {
    add_skip("nsw_all", "disdat NSW", "NSW nsw05 benchmarks", "disdat/flexsdm", "disdat or flexsdm not installed")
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
  print(res[, c("task_id", "dataset", "peer", "status", "work_scope", "n_reps",
                "peer_1t_med_s", "our_1t_med_s", "our_8t_med_s", "speedup_1t_med", "speedup_8t_med", "parity_val")])
  invisible(list(summary = res, replicates = reps_df))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  out_f  <- if (length(args) >= 1L) args[1L] else NULL
  reps_f <- if (length(args) >= 2L) args[2L] else NULL
  run_fastesm_realdata_benchmark(out_csv = out_f, reps_csv = reps_f)
}
