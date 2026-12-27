test_that("esm_fit(oof_only = TRUE) is bit-identical to full fit on OOF metrics and blocks projection", {
  set.seed(20261205L)
  n_p <- 18L; n_a <- 54L; n_tot <- n_p + n_a
  env <- data.frame(
    v1 = c(rnorm(n_p, 1.0, 0.7), rnorm(n_a, -0.3, 1.0)),
    v2 = c(rnorm(n_p, -0.8, 0.8), rnorm(n_a, 0.2, 1.0)),
    v3 = rnorm(n_tot)
  )
  ds <- structure(list(
    y = c(rep(1L, n_p), rep(0L, n_a)),
    coords = data.frame(x = runif(n_tot, 0, 100), y = runif(n_tot, 0, 100)),
    env_data = env,
    pa_table = matrix(TRUE, nrow = n_tot, ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = n_p, n_pa_per_rep = n_a, n_replicates = 1L,
    provenance = list(stage = "sample_pseudoabs", method = "random", n_pa_per_rep = n_a, n_replicates = 1L, seed = 1L)
  ), class = "esm_dataset")
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 7L)

  fit_full <- esm_fit(ds, folds = folds, algorithm = "rf", backend = "ranger",
                      num_trees = 100L, cv_num_trees = 60L, seed = 11L, oof_only = FALSE)
  fit_oof  <- esm_fit(ds, folds = folds, algorithm = "rf", backend = "ranger",
                      num_trees = 100L, cv_num_trees = 60L, seed = 11L, oof_only = TRUE)

  expect_null(fit_oof$bundle)
  expect_true(isTRUE(fit_oof$provenance$oof_only))
  expect_identical(fit_oof$oof_ens, fit_full$oof_ens)
  expect_identical(fit_oof$pair_weights$weight, fit_full$pair_weights$weight)
  expect_identical(fit_oof$pair_weights$retained, fit_full$pair_weights$retained)

  ev_full <- esm_evaluate(fit_full, threshold_source = "oof")
  ev_oof  <- esm_evaluate(fit_oof, threshold_source = "oof")
  expect_identical(ev_oof$metrics$AUC, ev_full$metrics$AUC)
  expect_identical(ev_oof$metrics$MaxTSS, ev_full$metrics$MaxTSS)
  expect_identical(ev_oof$metrics$CBI, ev_full$metrics$CBI)
  expect_identical(ev_oof$metrics$AUC_PR, ev_full$metrics$AUC_PR)

  expect_error(
    esm_project(fit_oof, scenarios = list(S1 = env), baseline = "S1"),
    "oof_only = TRUE"
  )
})

test_that("esm_null_test replays pa_sampler + auxiliary columns, fold_builder, oof_only, and strict/valid p-values", {
  skip_on_cran()
  set.seed(20261206L)
  n_pool <- 240L
  bg_pool <- data.frame(
    x = runif(n_pool, 0, 100),
    y = runif(n_pool, 0, 100),
    v1 = rnorm(n_pool),
    v2 = rnorm(n_pool),
    aux_clim = rnorm(n_pool)
  )
  p_rows <- order(bg_pool$v1, decreasing = TRUE)[1:16]
  pa_rows <- setdiff(seq_len(n_pool), p_rows)[1:48]
  rows0 <- c(p_rows, pa_rows)
  ds <- structure(list(
    y = c(rep(1L, length(p_rows)), rep(0L, length(pa_rows))),
    coords = bg_pool[rows0, c("x", "y"), drop = FALSE],
    env_data = bg_pool[rows0, c("v1", "v2"), drop = FALSE],
    pa_table = matrix(TRUE, nrow = length(rows0), ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = length(p_rows), n_pa_per_rep = length(pa_rows), n_replicates = 1L,
    provenance = list(stage = "sample_pseudoabs", method = "custom", n_pa_per_rep = length(pa_rows), n_replicates = 1L, seed = 1L)
  ), class = "esm_dataset")

  fb <- function(d, s) esm_make_folds(d, method = "stratified_kfold", k = 3L, seed = s)
  folds <- fb(ds, 19L)
  obs_fit <- esm_fit(ds, vars = c("v1", "v2"), folds = folds, algorithm = "rf",
                     num_trees = 80L, cv_num_trees = 40L, seed = 23L)
  obs_ev  <- esm_evaluate(obs_fit, threshold_source = "oof")

  # Custom PA sampler verifying access to auxiliary column `aux_clim` not in `vars`
  my_pa <- function(pres_rows, pool_rows, pool_data, n_pa_rep, n_pa_replicates, vars, seed) {
    stopifnot("aux_clim" %in% names(pool_data))
    set.seed(seed)
    ord <- pool_rows[order(pool_data$aux_clim[pool_rows])]
    picks <- ord[round(seq(1, length(ord), length.out = n_pa_rep))]
    idx_all <- c(pres_rows, picks)
    structure(list(
      y = c(rep(1L, length(pres_rows)), rep(0L, length(picks))),
      coords = pool_data[idx_all, c("x", "y"), drop = FALSE],
      env_data = pool_data[idx_all, vars, drop = FALSE],
      pa_table = matrix(TRUE, nrow = length(idx_all), ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = length(pres_rows), n_pa_per_rep = length(picks), n_replicates = 1L,
      provenance = list(stage = "custom_pa", method = "strat_aux")
    ), class = "esm_dataset")
  }

  nt_full <- esm_null_test(
    dataset = ds, obs_eval = obs_ev, obs_fit = obs_fit, vars = c("v1", "v2"), folds = folds,
    n_rep = 5L, method = "random", bg_pool = bg_pool,
    partition_mode = "refit_folds", oof_only = FALSE, compute_or10 = FALSE,
    pa_sampler = my_pa, fold_builder = fb, n_workers = 1L, seed = 31L
  )
  nt_oof <- esm_null_test(
    dataset = ds, obs_eval = obs_ev, obs_fit = obs_fit, vars = c("v1", "v2"), folds = folds,
    n_rep = 5L, method = "random", bg_pool = bg_pool,
    partition_mode = "refit_folds", oof_only = TRUE, compute_or10 = FALSE,
    pa_sampler = my_pa, fold_builder = fb, n_workers = 1L, seed = 31L
  )

  # C06: observe callback use and reject branches that previously ignored it.
  expect_true(all(nt_oof$null_dist$pa_sampler_called))
  expect_identical(nt_oof$provenance$n_pa_sampler_calls, 5L)
  expect_identical(nt_oof$provenance$n_null_fold_builder_calls, 5L)
  for (unsupported in c("random", "torus", "shift_rotate")) {
    expect_error(
      esm_null_test(ds, method = unsupported, pa_sampler = my_pa, n_rep = 1L),
      "pa_sampler.*supported occurrence null"
    )
  }

  mismatched <- esm_evaluate(obs_fit, boyce_window = 0.2, sfbi_method = "none")
  expect_true(is.finite(mismatched$metrics$CBI))
  expect_error(
    esm_null_test(ds, obs_eval = mismatched, obs_fit = obs_fit, bg_pool = bg_pool, n_rep = 1L),
    "Observed CBI must use pooled out-of-fold pseudo-absences"
  )

  spatial_reference <- folds
  spatial_reference$method_used <- "spatial_block"
  downgrade <- suppressWarnings(esm_null_test(
    ds, obs_fit = obs_fit, folds = spatial_reference, bg_pool = bg_pool,
    fold_builder = fb, n_rep = 1L, compute_or10 = FALSE
  ))
  expect_identical(downgrade$null_dist$fail_reason, "cv_fallback_rejected")

  expect_identical(nt_oof$null_dist$AUC, nt_full$null_dist$AUC)
  expect_identical(nt_oof$null_dist$MaxTSS, nt_full$null_dist$MaxTSS)
  expect_identical(nt_oof$summary$p_value, nt_full$summary$p_value)
  expect_true(all(c("n_requested", "n_valid", "n_failed", "p_value_strict", "p_value_valid") %in% names(nt_oof$summary)))
  auc_row <- nt_oof$summary[nt_oof$summary$metric == "AUC", ]
  expect_equal(auc_row$n_requested, 5L)
  expect_equal(auc_row$n_valid, 5L)
  expect_equal(auc_row$n_failed, 0L)
  expect_identical(auc_row$p_value_strict, auc_row$p_value)
  expect_identical(auc_row$p_value_valid, auc_row$p_value)
  expect_true(all(is.na(nt_oof$null_dist$OR10)))

  # Intentional failure in 1 of 5 replicates -> p_value_strict = NA, p_value_valid = NA (< 95%)
  bad_fb <- function(d, s) {
    if (s == 31L + 3L * 1009L) stop("forced_spatial_block_failure")
    esm_make_folds(d, method = "stratified_kfold", k = 3L, seed = s)
  }
  nt_fail <- suppressWarnings(esm_null_test(
    dataset = ds, obs_eval = obs_ev, obs_fit = obs_fit, vars = c("v1", "v2"), folds = folds,
    n_rep = 5L, method = "random", bg_pool = bg_pool,
    partition_mode = "refit_folds", oof_only = TRUE, compute_or10 = FALSE,
    fold_builder = bad_fb, min_valid_frac = 0.95, n_workers = 1L, seed = 31L
  ))
  auc_f <- nt_fail$summary[nt_fail$summary$metric == "AUC", ]
  expect_equal(auc_f$n_requested, 5L)
  expect_equal(auc_f$n_valid, 4L)
  expect_equal(auc_f$n_failed, 1L)
  expect_true(is.na(auc_f$p_value_strict))
  expect_true(is.na(auc_f$p_value_valid))
  expect_equal(auc_f$p_value, (1 + sum(nt_fail$null_dist$AUC >= auc_f$observed, na.rm = TRUE)) / 5)
  expect_equal(nt_fail$provenance$fail_reasons[["fold_builder_error"]], 1L)
})
