skip_on_cran()

test_that("esm_evaluate appends calibration metrics with exact analytic parity and PA/PO provenance", {
  set.seed(202603)
  n <- 100L
  env <- data.frame(
    bio1  = stats::rnorm(n),
    bio12 = stats::rnorm(n),
    bio15 = stats::rnorm(n)
  )
  y <- as.integer(stats::rbinom(n, 1L, stats::plogis(1.4 * env$bio1 - 1.1 * env$bio12)))
  if (sum(y == 1L) < 15L) y[seq_len(15L)] <- 1L
  # 2 PA replicates with shared presences + overlapping PAs
  pa1 <- rep(TRUE, n); pa1[which(y == 0L)[1:10]] <- FALSE
  pa2 <- rep(TRUE, n); pa2[which(y == 0L)[11:20]] <- FALSE
  pa_tab <- cbind(PA1 = pa1, PA2 = pa2)
  ds_rep2 <- structure(
    list(y = y, coords = data.frame(x = stats::runif(n, 0, 10000), y = stats::runif(n, 0, 10000)),
         env_data = env, pa_table = pa_tab,
         provenance = list(stage = "sample_pseudoabs", is_lonlat = FALSE)),
    class = "esm_dataset"
  )
  ds_rep1 <- structure(
    list(y = y, coords = ds_rep2$coords, env_data = env,
         pa_table = matrix(TRUE, n, 1L, dimnames = list(NULL, "PA1")),
         provenance = list(stage = "true_pa_survey", is_lonlat = FALSE)),
    class = "esm_dataset"
  )

  f1 <- esm_make_folds(ds_rep1, method = "stratified_kfold", k = 4L, seed = 7L)
  fit1 <- esm_fit(ds_rep1, folds = f1, algorithm = "glm", seed = 7L)
  ev1 <- esm_evaluate(fit1, eval_design = "pa")

  # C2: New columns strictly appended after v1.0.x columns
  m <- ev1$metrics
  expect_identical(tail(names(m), 6L), c("W_TPR_TNR", "Se_star", "MAE", "cal_slope", "cal_intercept", "CRPS_ens"))
  expect_equal(ev1$provenance$eval_design_resolved, "pa")

  # C3: Exact analytical verification of W_TPR_TNR, MAE, cal_slope, cal_intercept
  w_abs <- m$n_pa_unique / (m$n_pres + m$n_pa_unique)
  expect_equal(m$W_TPR_TNR, w_abs * m$Sensitivity + (1 - w_abs) * m$Specificity, tolerance = 1e-12)
  ok <- is.finite(fit1$oof_ens) & !is.na(fit1$y)
  expect_equal(m$MAE, mean(abs(fit1$oof_ens[ok] - fit1$y[ok])), tolerance = 1e-12)
  lp <- stats::qlogis(pmin(pmax(fit1$oof_ens[ok], 1e-6), 1 - 1e-6))
  cf <- stats::coef(stats::glm(fit1$y[ok] ~ lp, family = stats::binomial()))
  expect_equal(m$cal_intercept, unname(cf[1L]), tolerance = 1e-10)
  expect_equal(m$cal_slope, unname(cf[2L]), tolerance = 1e-10)
  expect_true(is.finite(m$Se_star) && m$Se_star >= 0 && m$Se_star <= 1)

  # C1: Single-replicate fit (m == 1) MUST return NA_real_ for CRPS_ens (never Brier fallback!)
  expect_true(is.na(m$CRPS_ens))
  expect_equal(ev1$provenance$crps_source, "none_single_member")

  # C1: Replicate-level fit (m == 2) computes exact empirical ensemble CRPS
  f2 <- esm_make_folds(ds_rep2, method = "stratified_kfold", k = 4L, seed = 7L)
  fit2 <- esm_fit(ds_rep2, folds = f2, algorithm = "glm", seed = 7L)
  ev2 <- esm_evaluate(fit2)
  expect_equal(ev2$provenance$eval_design_resolved, "po")
  expect_true(is.finite(ev2$metrics$CRPS_ens))
  expect_equal(ev2$provenance$crps_source, "pa_replicates")

  # C1: Multi-algorithm esm_ensemble computes exact pairwise empirical CRPS matching double sum
  mf <- esm_fit_multi(ds_rep1, algorithms = c("glm", "sre"), folds = f1, seed = 7L)
  ens <- esm_ensemble(mf, method = "mean")
  ev_ens <- esm_evaluate(ens, eval_design = "pa")
  expect_equal(ev_ens$provenance$crps_source, "ensemble_algorithms")
  pA <- ens$fits[[1L]]$oof_ens[ok]; pB <- ens$fits[[2L]]$oof_ens[ok]; yv <- ens$y[ok]
  crps_ref <- mean(0.5 * (abs(pA - yv) + abs(pB - yv)) - 0.25 * abs(pA - pB))
  expect_equal(ev_ens$metrics$CRPS_ens, crps_ref, tolerance = 1e-12)

  # C4/C5: Explicit PO warning and two-tier provenance split
  expect_warning(ev_po <- esm_evaluate(fit1, eval_design = "po"), "eval_design = 'po'")
  expect_true("Brier" %in% ev_po$provenance$metric_validity$pa_only_calibration)
  expect_true("Sorensen" %in% ev_po$provenance$metric_validity$prevalence_sensitive_threshold)
  expect_false("Sorensen" %in% ev_po$provenance$metric_validity$pa_only_calibration)
})

test_that("esm_make_folds gradient_strat (with ties & buffer_m) and env_block_scope work cleanly", {
  set.seed(202603)
  n <- 90L
  # Integer elevation with heavy ties
  elev <- rep(seq(500, 2000, by = 250), length.out = n)
  env <- data.frame(elev = elev, bio12 = stats::rnorm(n))
  y <- as.integer(rep(c(1L, 0L, 0L), length.out = n))
  ds <- structure(
    list(y = y, coords = data.frame(x = stats::runif(n, 0, 5000), y = stats::runif(n, 0, 5000)),
         env_data = env, pa_table = matrix(TRUE, n, 1L),
         provenance = list(is_lonlat = FALSE)),
    class = "esm_dataset"
  )

  fg <- esm_make_folds(ds, method = "gradient_strat", k = 5L, strat_var = "elev",
                       buffer_m = 200, seed = 1L)
  expect_equal(fg$method_used, "gradient_strat")
  expect_equal(fg$n_splits, 5L)
  st <- fg$state_list[[1L]]
  # Every fold holds out >= 1 presence and retains >= 1 training presence & PA
  for (s in seq_len(ncol(st))) {
    expect_gte(sum(st[, s] == 0L & y == 1L), 1L)
    expect_gte(sum(st[, s] == 1L & y == 1L), 1L)
    expect_gte(sum(st[, s] == 1L & y == 0L), 1L)
  }

  # env_block_scope = "presences" (v1.0.x default) vs "all" (joint P+PA clustering)
  fe_p <- esm_make_folds(ds, method = "env_block", k = 4L, seed = 1L)
  fe_p2 <- esm_make_folds(ds, method = "env_block", k = 4L, env_block_scope = "presences", seed = 1L)
  expect_identical(fe_p$state_list, fe_p2$state_list)

  fe_all <- esm_make_folds(ds, method = "env_block", k = 4L, env_block_scope = "all", seed = 1L)
  expect_equal(fe_all$n_splits, 4L)
  st_a <- fe_all$state_list[[1L]]
  for (s in seq_len(ncol(st_a))) {
    expect_gte(sum(st_a[, s] == 0L & y == 1L), 1L)
    expect_gte(sum(st_a[, s] == 1L & y == 1L), 1L)
  }
})
