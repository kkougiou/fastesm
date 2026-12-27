skip_on_cran()

test_that("universal clamping preserves Shape novelty and obeys per-learner truth table", {
  set.seed(202602)
  n <- 90L
  env <- data.frame(
    bio1  = stats::rnorm(n, 0, 1),
    bio12 = stats::rnorm(n, 0, 1),
    bio15 = stats::rnorm(n, 0, 1)
  )
  y <- as.integer(stats::rbinom(n, 1L, stats::plogis(1.2 * env$bio1 - 0.9 * env$bio12)))
  if (sum(y == 1L) < 12L) y[seq_len(12L)] <- 1L
  ds <- structure(
    list(
      y = y,
      coords = data.frame(x = stats::runif(n, 0, 10000), y = stats::runif(n, 0, 10000)),
      env_data = env,
      pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
      provenance = list(stage = "sample_pseudoabs", is_lonlat = FALSE)
    ),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 11L)

  # Transfer grid deliberately pushes bio1 & bio12 far outside calibration range
  cur_df <- env[1:30, , drop = FALSE]
  fut_df <- cur_df
  fut_df$bio1  <- fut_df$bio1 + 4.5
  fut_df$bio12 <- fut_df$bio12 - 4.0
  scens <- list(cur = cur_df, fut = fut_df)

  # Manual calibration-clipped copy for exact numerical verification
  fut_clipped <- fut_df
  for (v in names(env)) {
    rng <- range(env[[v]], finite = TRUE)
    fut_clipped[[v]] <- pmin(pmax(fut_clipped[[v]], rng[1L]), rng[2L])
  }
  scens_clipped <- list(cur = cur_df, fut = fut_clipped)

  # 1. GLM: genuine clamping change + exact match to manual clip + B1 Shape invariance
  fit_glm <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 11L)
  ev_glm  <- esm_evaluate(fit_glm)
  p_none  <- esm_project(fit_glm, scens, eval = ev_glm, baseline = "cur", clamp = "none")
  p_univ  <- esm_project(fit_glm, scens, eval = ev_glm, baseline = "cur", clamp = "univariate")
  p_unc   <- esm_project(fit_glm, scens, eval = ev_glm, baseline = "cur", clamp = "unconstrained")
  p_man   <- esm_project(fit_glm, scens_clipped, eval = ev_glm, baseline = "cur", clamp = "none")

  # B1: Shape and novelty-masked regimes MUST be bit-identical across clamp modes!
  expect_identical(p_none$shape, p_univ$shape)
  expect_identical(p_none$shape, p_unc$shape)
  expect_true(max(p_univ$shape[, "fut"], na.rm = TRUE) > 100)
  expect_identical(
    p_none$binary$Opt_Shape100[, "fut"] == 0L & p_none$shape[, "fut"] > 100,
    p_univ$binary$Opt_Shape100[, "fut"] == 0L & p_univ$shape[, "fut"] > 100
  )

  # B2: GLM matches manual clip to <= 1e-12 and diverges genuinely from unclamped
  expect_lte(max(abs(p_univ$suitability[, "fut"] - p_man$suitability[, "fut"])), 1e-12)
  expect_gt(max(abs(p_univ$suitability[, "fut"] - p_none$suitability[, "fut"])), 1e-3)
  expect_identical(p_none$suitability, p_unc$suitability)

  # B2: RF is mathematically unchanged by univariate input clamping (Delta == 0)
  fit_rf <- esm_fit(ds, folds = folds, algorithm = "rf", num_trees = 60L, cv_num_trees = 30L, seed = 11L)
  pr_rf_none <- esm_project(fit_rf, scens, baseline = "cur", clamp = "none")
  pr_rf_univ <- esm_project(fit_rf, scens, baseline = "cur", clamp = "univariate")
  expect_identical(pr_rf_none$suitability, pr_rf_univ$suitability)
  expect_identical(pr_rf_none$shape, pr_rf_univ$shape)

  # B2: SRE with quant = 0 is exempt from input clipping so strictly out-of-range cells never flip 0 -> 1
  # Ensure a presence sits at the calibration extreme, then query strictly beyond cal_max on all predictors
  fit_sre <- esm_fit(ds, folds = folds, algorithm = "sre", algo_args = list(quant = 0), seed = 11L)
  fut_extreme <- cur_df[1:5, , drop = FALSE]
  for (v in names(env)) fut_extreme[[v]] <- max(env[[v]]) + 5.0
  scens_ext <- list(cur = cur_df[1:5, , drop = FALSE], fut = fut_extreme)
  pr_sre_none <- esm_project(fit_sre, scens_ext, baseline = "cur", clamp = "none")
  pr_sre_univ <- esm_project(fit_sre, scens_ext, baseline = "cur", clamp = "univariate")
  expect_identical(pr_sre_none$suitability, pr_sre_univ$suitability)
  expect_true(all(pr_sre_univ$suitability[, "fut"] == 0))

  # B2/B3: MaxNet "unconstrained" overrides stored feature clamping (compiled + explainability)
  skip_if_not_installed("maxnet")
  fit_mx <- esm_fit(ds, folds = folds, algorithm = "maxnet",
                    algo_args = list(classes = "lq", regmult = 1.0, clamp = TRUE), seed = 11L)
  pr_mx_none <- esm_project(fit_mx, scens, baseline = "cur", clamp = "none")
  pr_mx_univ <- esm_project(fit_mx, scens, baseline = "cur", clamp = "univariate")
  pr_mx_unc  <- esm_project(fit_mx, scens, baseline = "cur", clamp = "unconstrained")
  expect_identical(pr_mx_none$shape, pr_mx_unc$shape)
  expect_gt(max(abs(pr_mx_unc$suitability[, "fut"] - pr_mx_none$suitability[, "fut"])), 1e-4)

  # B3: esm_shapley honors clamp = "unconstrained" on maxnet
  sh_none <- esm_shapley(fit_mx, background = cur_df, newdata = fut_df[1:5, ], clamp = "none")
  sh_unc  <- esm_shapley(fit_mx, background = cur_df, newdata = fut_df[1:5, ], clamp = "unconstrained")
  expect_equal(sh_none$metadata$clamp, "none")
  expect_equal(sh_unc$metadata$clamp, "unconstrained")
  expect_gt(max(abs(sh_unc$pred - sh_none$pred)), 1e-4)

  # 1T == 2T determinism on CRAN; 4T on maintainer/CI runs
  p_u1 <- esm_project(fit_glm, scens, baseline = "cur", clamp = "univariate", n_threads = 1L)
  p_u2 <- esm_project(fit_glm, scens, baseline = "cur", clamp = "univariate", n_threads = 2L)
  expect_identical(p_u1$suitability, p_u2$suitability)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    p_u4 <- esm_project(fit_glm, scens, baseline = "cur", clamp = "univariate", n_threads = 4L)
    expect_identical(p_u1$suitability, p_u4$suitability)
  }

  # B4: Ensemble clamping validates bounds and propagates per-learner semantics
  mf <- esm_fit_multi(ds, algorithms = c("glm", "sre"), folds = folds, seed = 11L)
  ens <- esm_ensemble(mf, method = "mean")
  pe_none <- esm_project(ens, scens, baseline = "cur", clamp = "none")
  pe_univ <- esm_project(ens, scens, baseline = "cur", clamp = "univariate")
  expect_identical(pe_none$shape, pe_univ$shape)
  expect_gt(max(abs(pe_univ$suitability[, "fut"] - pe_none$suitability[, "fut"])), 1e-4)
})

test_that("esm_eval_strip non-analog curves, compare_clamp, densities and constant-column guard", {
  skip_if_not_installed("ggplot2")
  set.seed(202603)
  n <- 70L
  env <- data.frame(bio1 = stats::rnorm(n), bio12 = stats::rnorm(n))
  y <- as.integer(stats::rbinom(n, 1L, stats::plogis(1.0 * env$bio1 - 0.8 * env$bio12)))
  if (sum(y == 1L) < 10L) y[seq_len(10L)] <- 1L
  ds <- structure(
    list(y = y, coords = data.frame(x = seq_len(n), y = rep(1:7, 10)),
         env_data = env, pa_table = matrix(TRUE, n, 1L),
         provenance = list(is_lonlat = FALSE)),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  fit_glm <- esm_fit(ds, folds = folds, algorithm = "glm", seed = 1L)

  # Transfer with constant bio12 column (B5 bw > 0 guard!)
  tr_df <- data.frame(bio1 = env$bio1 + 3.0, bio12 = rep(0.5, n))
  st <- esm_eval_strip(fit_glm, transfer_env = tr_df, compare_clamp = TRUE,
                       show_density = TRUE, curve_type = "marginal", n_grid = 25L)
  expect_s3_class(st, "esm_eval_strip")
  expect_true(all(c("unconstrained", "univariate") %in% as.character(st$data$clamp_mode)))
  expect_false(is.null(st$density_data))
  expect_true(all(is.finite(st$density_data$density_scaled)))
  expect_gt(max(st$data$value[st$data$variable == "bio1"]), max(env$bio1))

  # Conditional Type 2 curve
  st2 <- esm_eval_strip(fit_glm, transfer_env = tr_df, compare_clamp = TRUE,
                        show_density = TRUE, curve_type = "conditional", n_grid = 15L)
  expect_true(all(is.finite(st2$data$suitability)))

  # B5: extreme sentinel warning
  tr_bad <- tr_df
  tr_bad$bio1[1L] <- -9999
  expect_warning(
    esm_eval_strip(fit_glm, transfer_env = tr_bad, n_grid = 10L),
    "sentinel"
  )
})
