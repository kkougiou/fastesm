# ==============================================================================
# Reproducible Multi-Replicate Multi-Algorithm ESM Benchmark for `fastesm` (v0.7.0)
#
# Real public CRAN dataset: `flexsdm` California (`somevar.tif`, 72,801 valid
# cells x 4 predictors -> 6 bivariate pairs x 4 climate scenarios; rare species
# `sp2`: 25 presences, 75 absences; Velazco et al., 2022).
#
# Benchmarks all 8 non-RF compiled C++17 engines (`GLM`, `GAM`, `ANN`, `GBM`,
# `MaxEnt`, `SRE`, `MARS`, `SVM`) plus exact Mahalanobis `Shape` (`metric = "mahalanobis"`)
# with symmetric 1-warmup + `n_reps` timed replicates, reporting BOTH `1T` and
# `8T` OpenMP timings and verified `max|diff|` parity vs upstream packages.
# ==============================================================================

run_fastesm_multialgo_benchmark <- function(
    out_csv = NULL,
    reps_csv = NULL,
    n_reps_slow = 5L,
    n_reps_fast = 5L,
    seed = 2026L
) {
  library(fastesm)
  library(terra)
  set.seed(seed)

  if (!requireNamespace("flexsdm", quietly = TRUE)) {
    stop("Package 'flexsdm' is required for the California multi-algorithm benchmark.", call. = FALSE)
  }

  bench_reps <- function(fn, n_reps = 5L, min_rep_sec = 0.2, max_inner = 100L) {
    t0 <- proc.time()[["elapsed"]]
    val <- fn()
    dt0 <- proc.time()[["elapsed"]] - t0
    k_inner <- if (dt0 < min_rep_sec) {
      min(max_inner, max(10L, as.integer(ceiling(min_rep_sec / max(dt0, 0.002)))))
    } else 1L
    times <- numeric(n_reps)
    for (r in seq_len(n_reps)) {
      t1 <- proc.time()[["elapsed"]]
      for (ii in seq_len(k_inner)) val <- fn()
      dt <- (proc.time()[["elapsed"]] - t1) / k_inner
      if (!is.finite(dt) || dt <= 0) stop("Timing below clock resolution; increase inner batching.")
      times[r] <- dt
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

  record_reps <- function(task_id, task_label, method_role, method_label, threads, timing) {
    rep_rows[[length(rep_rows) + 1L]] <<- data.frame(
      package      = "fastesm_multialgo",
      task_id      = task_id,
      task         = task_label,
      method_role  = method_role,
      method_label = method_label,
      threads      = as.integer(threads),
      rep          = seq_along(timing$times),
      elapsed_s    = as.numeric(timing$times),
      inner_calls  = timing$k_inner,
      stringsAsFactors = FALSE
    )
  }

  add_row <- function(task_id, task, peer, peer_ver, b_peer, b_our1, b_our8,
                      work_scope, parity_label, parity_val, note) {
    stopifnot(length(b_peer$times) == length(b_our1$times),
              length(b_peer$times) == length(b_our8$times),
              identical(b_our1$value, b_our8$value))
    r1 <- ratio_summary(b_peer$times, b_our1$times)
    r8 <- ratio_summary(b_peer$times, b_our8$times)
    record_reps(task_id, task, "peer_1t", paste0(peer, " (1T)"), 1L, b_peer)
    record_reps(task_id, task, "our_1t", "fastesm (1T)", 1L, b_our1)
    record_reps(task_id, task, "our_8t", "fastesm (8T)", 8L, b_our8)
    rows[[length(rows) + 1L]] <<- data.frame(
      package        = "fastesm_multialgo",
      task_id        = task_id,
      task           = task,
      peer           = peer,
      peer_version   = peer_ver,
      n_reps         = length(b_peer$times),
      has_8t         = TRUE,
      work_scope     = work_scope,
      status         = "OK",
      peer_1t_med_s  = b_peer$med,
      peer_1t_iqr_s  = b_peer$iqr,
      our_1t_med_s   = b_our1$med,
      our_1t_iqr_s   = b_our1$iqr,
      our_8t_med_s   = b_our8$med,
      our_8t_iqr_s   = b_our8$iqr,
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

  # Load real flexsdm California landscape (72,801 valid cells x 4 vars x 4 scenarios)
  env_ca <- terra::rast(system.file("external/somevar.tif", package = "flexsdm"))
  e_data <- new.env(parent = emptyenv())
  utils::data("spp", package = "flexsdm", envir = e_data)
  sp_df <- e_data$spp[e_data$spp$species == "sp2", , drop = FALSE]
  ext_v <- terra::extract(env_ca, sp_df[, c("x", "y")], ID = FALSE)
  cal <- cbind(sp_df[, c("x", "y", "pr_ab")], ext_v)
  cal <- cal[stats::complete.cases(cal), , drop = FALSE]
  set.seed(seed)
  cal$part <- sample(rep(1:4, length.out = nrow(cal)))

  pred_names <- names(env_ca)
  vals_cur <- terra::values(env_ca, mat = TRUE)
  valid_idx <- which(stats::complete.cases(vals_cur))
  N <- length(valid_idx)
  S <- 4L
  scens_r <- list(
    cur = env_ca,
    f1  = env_ca + c(0.5, -0.2, 0.3, -0.1),
    f2  = env_ca + c(1.0, -0.4, 0.6, -0.2),
    f3  = env_ca + c(1.5, -0.6, 0.9, -0.3)
  )
  var_mats <- stats::setNames(lapply(pred_names, function(vn) {
    m <- matrix(NA_real_, nrow = N, ncol = S, dimnames = list(NULL, names(scens_r)))
    for (s in seq_len(S)) m[, s] <- terra::values(scens_r[[s]][[vn]], mat = FALSE)[valid_idx]
    m
  }), pred_names)
  df_scens <- lapply(seq_len(S), function(s) as.data.frame(lapply(var_mats, function(m) m[, s])))

  ds_ca <- structure(list(
    y        = as.integer(cal$pr_ab),
    coords   = cal[, c("x", "y")],
    env_data = cal[, pred_names, drop = FALSE],
    pa_table = matrix(TRUE, nrow = nrow(cal), ncol = 1L, dimnames = list(NULL, "PA1")),
    provenance = list(stage = "sample_pseudoabs", crs = terra::crs(env_ca), is_lonlat = terra::is.lonlat(env_ca))
  ), class = "esm_dataset")
  folds_ca <- esm_make_folds(ds_ca, method = "stratified_kfold", k = 4L, seed = seed)
  flx_ver <- as.character(utils::packageVersion("flexsdm"))

  # Helper for parity check against raw fitted models on the 4-scenario landscape
  check_native_parity <- function(fit_obj, pred_fn) {
    raw_mods <- fit_obj$raw_models$models
    w <- fit_obj$raw_models$weights
    w <- w / sum(w)
    ref <- matrix(0, nrow = N, ncol = S)
    for (s in seq_len(S)) {
      for (k in seq_along(raw_mods)) {
        ref[, s] <- ref[, s] + w[k] * pred_fn(raw_mods[[k]], df_scens[[s]], fit_obj$bundle$var1[k], fit_obj$bundle$var2[k])
      }
    }
    ours <- fastesm:::.fesm_predict_biv_bundle(fit_obj$bundle, var_mats, n_threads = 1L)
    ours8 <- fastesm:::.fesm_predict_biv_bundle(fit_obj$bundle, var_mats, n_threads = 8L)
    stopifnot(identical(ours, ours8))
    max(abs(ours - ref))
  }

  # 1. GLM ESM (6 pairs x 4 scenarios = 291k cells) vs flexsdm::sdm_predict(esm_glm)
  cat("[multialgo] 1/9: Bivariate GLM ESM (72.8k x 4 scens x 6 pairs) vs flexsdm::esm_glm...\n")
  fit_glm <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca, algorithm = "glm",
                     algo_args = list(poly = 2L, inter = TRUE), class_balance = "none",
                     weighting = "equal", seed = seed)
  flx_glm <- suppressMessages(suppressWarnings(
    flexsdm::esm_glm(data = cal, response = "pr_ab", predictors = pred_names, partition = "part", poly = 2, inter_order = 1)
  ))
  # Check exact parity vs stats::glm
  pairs_ca <- utils::combn(pred_names, 2L, simplify = FALSE)
  r_glms <- lapply(pairs_ca, function(pv) {
    fml <- stats::as.formula(sprintf("pr_ab ~ %s + %s + I(%s^2) + I(%s^2) + %s:%s", pv[1], pv[2], pv[1], pv[2], pv[1], pv[2]))
    suppressWarnings(stats::glm(fml, data = cal, family = stats::binomial(), control = stats::glm.control(epsilon = 1e-12, maxit = 50)))
  })
  ref_glm <- matrix(0, nrow = N, ncol = S)
  for (s in seq_len(S)) for (k in seq_along(r_glms)) ref_glm[, s] <- ref_glm[, s] + (1 / 6) * stats::predict(r_glms[[k]], newdata = df_scens[[s]], type = "response")
  b_our_g1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_glm$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
  b_our_g8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_glm$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
  err_glm <- max(abs(b_our_g1$value - ref_glm))
  stopifnot(err_glm <= 1e-10, identical(b_our_g1$value, b_our_g8$value))
  b_flx_g <- bench_reps(function() {
    lapply(scens_r, function(r) suppressMessages(flexsdm::sdm_predict(models = flx_glm, pred = r)))
  }, n_reps = n_reps_slow)
  add_row("ma_glm", "GLM ESM 4-scen proj. (72.8k x 6 pairs)", "flexsdm::esm_glm", flx_ver,
          b_flx_g, b_our_g1, b_our_g8, "task_output", "max|diff| vs glm", sprintf("%.2e", err_glm),
          "Compiled C++17 bivariate GLM bundle vs flexsdm::sdm_predict(esm_glm) on 4 CA scenarios")

  # 2. GAM ESM (mgcv cr, k=4) vs flexsdm::sdm_predict(esm_gam)
  cat("[multialgo] 2/9: Bivariate GAM ESM (72.8k x 4 scens x 6 pairs) vs flexsdm::esm_gam...\n")
  fit_gam <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca, algorithm = "gam",
                     algo_args = list(k = 4L, bs = "cr"), class_balance = "equal_weight",
                     weighting = "equal", keep_raw_models = TRUE, seed = seed)
  err_gam <- check_native_parity(fit_gam, function(m, df, v1, v2) as.numeric(stats::predict(m, newdata = df, type = "response")))
  stopifnot(err_gam <= 1e-11)
  flx_gam <- suppressMessages(suppressWarnings(
    flexsdm::esm_gam(data = cal, response = "pr_ab", predictors = pred_names, partition = "part", k = 4)
  ))
  b_our_m1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_gam$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
  b_our_m8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_gam$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
  b_flx_m  <- bench_reps(function() {
    lapply(scens_r, function(r) suppressMessages(flexsdm::sdm_predict(models = flx_gam, pred = r)))
  }, n_reps = n_reps_slow)
  add_row("ma_gam", "GAM ESM 4-scen proj. (72.8k x 6 pairs)", "flexsdm::esm_gam", flx_ver,
          b_flx_m, b_our_m1, b_our_m8, "task_output", "max|diff| vs mgcv", sprintf("%.2e", err_gam),
          "Compiled piecewise-cubic 1D smooths vs flexsdm::sdm_predict(esm_gam) on 4 CA scenarios")

  # 3. ANN ESM (nnet size=5) vs flexsdm::sdm_predict(esm_net)
  cat("[multialgo] 3/9: Bivariate ANN ESM (72.8k x 4 scens x 6 pairs) vs flexsdm::esm_net...\n")
  fit_ann <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca, algorithm = "ann",
                     algo_args = list(size = 5L, decay = 0.01), class_balance = "equal_weight",
                     weighting = "equal", keep_raw_models = TRUE, seed = seed)
  err_ann <- check_native_parity(fit_ann, function(m, df, v1, v2) as.numeric(stats::predict(m, newdata = df, type = "raw")))
  stopifnot(err_ann <= 1e-12)
  flx_ann <- suppressMessages(suppressWarnings(
    flexsdm::esm_net(data = cal, response = "pr_ab", predictors = pred_names, partition = "part", size = 5, decay = 0.01)
  ))
  b_our_a1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_ann$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
  b_our_a8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_ann$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
  b_flx_a  <- bench_reps(function() {
    lapply(scens_r, function(r) suppressMessages(flexsdm::sdm_predict(models = flx_ann, pred = r)))
  }, n_reps = n_reps_slow)
  add_row("ma_ann", "ANN ESM 4-scen proj. (72.8k x 6 pairs)", "flexsdm::esm_net", flx_ver,
          b_flx_a, b_our_a1, b_our_a8, "task_output", "max|diff| vs nnet", sprintf("%.2e", err_ann),
          "Compiled C++17 nnet forward pass (+-15 sigmoid) vs flexsdm::sdm_predict(esm_net)")

  # 4. GBM ESM (gbm 200 trees, 2D IMOS) vs flexsdm::sdm_predict(esm_gbm)
  if (requireNamespace("gbm", quietly = TRUE)) {
    cat("[multialgo] 4/9: Bivariate GBM ESM 2D-IMOS (72.8k x 4 scens x 6 pairs) vs flexsdm::esm_gbm...\n")
    fit_gbm <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca, algorithm = "gbm",
                       algo_args = list(n_trees = 200L, interaction_depth = 3L, shrinkage = 0.05),
                       class_balance = "equal_weight", weighting = "equal", keep_raw_models = TRUE, seed = seed)
    err_gbm <- check_native_parity(fit_gbm, function(m, df, v1, v2) as.numeric(suppressMessages(stats::predict(m, newdata = df, n.trees = 200L, type = "response"))))
    stopifnot(err_gbm <= 1e-12)
    flx_gbm <- suppressMessages(suppressWarnings(
      flexsdm::esm_gbm(data = cal, response = "pr_ab", predictors = pred_names, partition = "part",
                       n_trees = 200, n_minobsinnode = 5, shrinkage = 0.05)
    ))
    b_our_b1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_gbm$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
    b_our_b8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_gbm$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
    b_flx_b  <- bench_reps(function() {
      lapply(scens_r, function(r) suppressMessages(flexsdm::sdm_predict(models = flx_gbm, pred = r)))
    }, n_reps = n_reps_slow)
    add_row("ma_gbm", "GBM ESM 4-scen proj. (200 trees, 2D IMOS)", "flexsdm::esm_gbm", flx_ver,
            b_flx_b, b_our_b1, b_our_b8, "task_output", "max|diff| vs gbm", sprintf("%.2e", err_gbm),
            "Exact 2D IMOS prefix-sum lookup across 200 trees vs flexsdm::sdm_predict(esm_gbm)")
  }

  # 5. MaxEnt ESM (maxnet lqhp cloglog) vs flexsdm::sdm_predict(esm_max)
  if (requireNamespace("maxnet", quietly = TRUE)) {
    cat("[multialgo] 5/9: Bivariate MaxEnt ESM (72.8k x 4 scens x 6 pairs) vs flexsdm::esm_max...\n")
    fit_max <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca, algorithm = "maxnet",
                       algo_args = list(classes = "lqhp", clamp = TRUE, pred_type = "cloglog"),
                       weighting = "equal", keep_raw_models = TRUE, seed = seed)
    err_max <- check_native_parity(fit_max, function(m, df, v1, v2) as.numeric(stats::predict(m, newdata = df[, c(v1, v2)], clamp = TRUE, type = "cloglog")))
    stopifnot(err_max <= 1e-12)
    flx_max <- suppressMessages(suppressWarnings(
      flexsdm::esm_max(data = cal, response = "pr_ab", predictors = pred_names, partition = "part", classes = "lqhp")
    ))
    b_our_x1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_max$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
    b_our_x8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_max$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
    b_flx_x  <- bench_reps(function() {
      lapply(scens_r, function(r) suppressMessages(flexsdm::sdm_predict(models = flx_max, pred = r)))
    }, n_reps = n_reps_slow)
    add_row("ma_maxnet", "MaxEnt ESM 4-scen proj. (72.8k x 6 pairs)", "flexsdm::esm_max", flx_ver,
            b_flx_x, b_our_x1, b_our_x8, "task_output", "max|diff| vs maxnet", sprintf("%.2e", err_max),
            "Compiled C++17 clamped maxnet evaluator vs flexsdm::sdm_predict(esm_max)")
  }

  # 6. SRE ESM (6 pairs x 4 scenarios) vs biomod2::bm_SRE
  if (requireNamespace("biomod2", quietly = TRUE)) {
    cat("[multialgo] 6/9: Bivariate SRE ESM (72.8k x 4 scens x 6 pairs) vs biomod2::bm_SRE...\n")
    suppressPackageStartupMessages(suppressWarnings(library(biomod2)))
    fit_sre <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca, algorithm = "sre",
                       algo_args = list(quant = 0.025), weighting = "equal", seed = seed)
    b_bm_sre <- bench_reps(function() {
      acc <- matrix(0, nrow = N, ncol = S)
      for (s in seq_len(S)) {
        for (k in seq_along(pairs_ca)) {
          pv <- pairs_ca[[k]]
          pr_k <- biomod2::bm_SRE(
            resp.var = data.frame(sp = cal$pr_ab),
            expl.var = cal[, pv, drop = FALSE],
            new.env  = df_scens[[s]][, pv, drop = FALSE],
            quant    = 0.025
          )
          acc[, s] <- acc[, s] + (1 / 6) * as.numeric(pr_k[, 1L])
        }
      }
      acc
    }, n_reps = n_reps_slow)
    b_our_s1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_sre$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
    b_our_s8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(fit_sre$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
    err_sre <- max(abs(b_our_s1$value - b_bm_sre$value))
    stopifnot(err_sre <= 1e-12, identical(b_our_s1$value, b_our_s8$value))
    add_row("ma_sre", "SRE ESM 4-scen proj. (72.8k x 6 pairs)", "biomod2::bm_SRE",
            as.character(utils::packageVersion("biomod2")),
            b_bm_sre, b_our_s1, b_our_s8, "equal_work", "max|diff| vs bm_SRE", sprintf("%.2e", err_sre),
            "Equal-work 6-pair quantile envelope across 4 CA scenarios; 1T==8T bit-identical")
  }

  # 7. Exact Mahalanobis Shape (flexsdm_exact) vs flexsdm::extra_eval(metric = "mahalanobis")
  cat("[multialgo] 7/9: Exact Mahalanobis Shape (72.8k CA cells) vs flexsdm::extra_eval...\n")
  cal_tr_m <- cal[, c("pr_ab", pred_names), drop = FALSE]
  cal_num  <- as.matrix(cal[, pred_names, drop = FALSE])
  proj_num <- as.matrix(df_scens[[4L]])
  b_flx_sh <- bench_reps(function() {
    flexsdm::extra_eval(training_data = cal_tr_m, pr_ab = "pr_ab",
                        projection_data = df_scens[[4L]], metric = "mahalanobis")
  }, n_reps = n_reps_slow)
  b_our_sh1 <- bench_reps(function() esm_calc_shape(cal_num, proj_num, metric = "mahalanobis", n_threads = 1L), n_reps = n_reps_slow)
  b_our_sh8 <- bench_reps(function() esm_calc_shape(cal_num, proj_num, metric = "mahalanobis", n_threads = 8L), n_reps = n_reps_slow)
  err_sh <- max(abs(b_our_sh1$value - b_flx_sh$value$extrapolation))
  stopifnot(err_sh <= 1e-11, identical(b_our_sh1$value, b_our_sh8$value))
  add_row("ma_shape_mahal", "Shape Mahalanobis (72.8k CA cells)", "flexsdm::extra_eval", flx_ver,
          b_flx_sh, b_our_sh1, b_our_sh8, "equal_work", "max|Shape diff|", sprintf("%.2e", err_sh),
          "Cholesky-whitened C++17 KD-tree Mahalanobis Shape matching flexsdm::extra_eval")

  # 8-9. Equal-work projection of identical retained fitted MARS/SVM models.
  for (algorithm in c("mars", "svm")) {
    upstream <- if (algorithm == "mars") "earth" else "kernlab"
    if (!requireNamespace(upstream, quietly = TRUE)) next
    cat(sprintf("[multialgo] %d/9: %s matched fitted-model projection...\n",
                if (algorithm == "mars") 8L else 9L, toupper(algorithm)))
    settings <- if (algorithm == "mars") list(degree = 1L, nprune = 8L) else
      list(C = 1, sigma = 0.5, scaled = TRUE)
    fitted <- esm_fit(ds_ca, vars = pred_names, folds = folds_ca,
      algorithm = algorithm, algo_args = settings, class_balance = "equal_weight",
      weighting = "equal", keep_raw_models = TRUE, seed = seed)
    native_project <- function() {
      models <- fitted$raw_models$models
      weights <- fitted$raw_models$weights / sum(fitted$raw_models$weights)
      result <- matrix(0, nrow = N, ncol = S)
      for (scenario in seq_len(S)) for (pair in seq_along(models)) {
        data <- df_scens[[scenario]][, c(fitted$bundle$var1[pair], fitted$bundle$var2[pair]), drop = FALSE]
        prediction <- if (algorithm == "mars") {
          as.numeric(stats::predict(models[[pair]], newdata = data, type = "response"))
        } else {
          as.numeric(getExportedValue("kernlab", "predict")(
            models[[pair]], newdata = data, type = "probabilities")[, "1"])
        }
        result[, scenario] <- result[, scenario] + weights[pair] * prediction
      }
      result
    }
    peer <- bench_reps(native_project, n_reps = n_reps_slow)
    our1 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(
      fitted$bundle, var_mats, n_threads = 1L), n_reps = n_reps_slow)
    our8 <- bench_reps(function() fastesm:::.fesm_predict_biv_bundle(
      fitted$bundle, var_mats, n_threads = 8L), n_reps = n_reps_slow)
    discrepancy <- max(abs(peer$value - our1$value))
    stopifnot(discrepancy <= 1e-10, identical(our1$value, our8$value))
    add_row(paste0("ma_", algorithm),
      sprintf("%s ESM 4-scen proj. (72.8k x 6 pairs)", toupper(algorithm)),
      paste0(upstream, "::predict"), as.character(utils::packageVersion(upstream)),
      peer, our1, our8, "equal_work", paste0("max|diff| vs ", upstream),
      sprintf("%.2e", discrepancy),
      "Identical fitted models, predictor matrices and weighted aggregation; fitting/extraction excluded")
  }

  res <- do.call(rbind, rows)
  res$r_version   <- R.version.string
  res$pkg_version <- as.character(utils::packageVersion("fastesm"))
  reps_df <- do.call(rbind, rep_rows)

  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, out_csv, row.names = FALSE)
  }
  if (!is.null(reps_csv)) {
    dir.create(dirname(reps_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(reps_df, reps_csv, row.names = FALSE)
  }
  print(res[, c("task_id", "peer", "work_scope", "n_reps", "peer_1t_med_s", "our_1t_med_s", "our_8t_med_s",
                "speedup_1t_med", "speedup_8t_med", "parity_val")])
  invisible(list(summary = res, replicates = reps_df))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  out_f  <- if (length(args) >= 1L) args[1L] else NULL
  reps_f <- if (length(args) >= 2L) args[2L] else NULL
  run_fastesm_multialgo_benchmark(out_csv = out_f, reps_csv = reps_f)
}
