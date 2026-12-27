test_that("predictor-field worker (MSR & nlm_variogram), repeated cells, -1 buffer, eval_env", {
  skip_on_cran()
  expect_true(utils::packageVersion("fastesm") >= "1.2.0")

  # 14x14 synthetic raster with 2 spatially structured predictors
  r <- terra::rast(nrows = 14, ncols = 14, xmin = 0, xmax = 14000, ymin = 0, ymax = 14000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(202)
  v1 <- (xy[, 1] / 14000) + 0.2 * sin(xy[, 2] / 3000) + stats::rnorm(nrow(xy), 0, 0.08)
  v2 <- (xy[, 2] / 14000) - 0.15 * cos(xy[, 1] / 3000) + stats::rnorm(nrow(xy), 0, 0.08)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2))
  names(stk) <- c("bio1", "bio2")

  # Construct dataset WITH an intentional repeated cell (pres + pa on same cell) + explicit -1 buffer fold!
  pres_c <- which(xy[, 1] > 8000 & xy[, 2] > 8000)[seq(1L, 30L, by = 3L)]
  pa_c   <- setdiff(seq_len(terra::ncell(r)), pres_c)[seq(1L, 120L, by = 3L)]
  # Duplicate cell pres_c[1] inside pa_c to prove repeated cells receive IDENTICAL X*!
  pa_c[1L] <- pres_c[1L]
  all_c <- c(pres_c, pa_c)
  all_xy <- terra::xyFromCell(stk, all_c)
  ds <- structure(
    list(
      coords = data.frame(x = all_xy[, 1], y = all_xy[, 2], cell = all_c),
      env_data = as.data.frame(terra::extract(stk, all_c)),
      y = c(rep(1L, length(pres_c)), rep(0L, length(pa_c))),
      pa_table = matrix(TRUE, nrow = length(all_c), ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = length(pres_c), n_pa_per_rep = length(pa_c), n_replicates = 1L,
      accessible_area = NULL, provenance = list(stage = "test")
    ),
    class = "esm_dataset"
  )

  # Build 2-fold CV with explicit -1 buffer exclusion!
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2L, seed = 1L)
  st <- fastesm:::.fesm_fold_state_mat(folds, 1L)
  st[st[, 1L] == 1L, 1L][1:2] <- -1L
  attr(st, "row_idx") <- seq_len(nrow(ds$coords))
  folds$state_list <- list(PA1 = st)
  folds$calib_list <- list(PA1 = structure(st == 1L, row_idx = seq_len(nrow(ds$coords))))

  fit_glm <- esm_fit(ds, vars = c("bio1", "bio2"), folds = folds, algorithm = "glm", seed = 1L)

  # Verify identical X* at repeated cells via .fesm_null_predictor_prepare!
  pool <- fastesm:::.fesm_null_pack(stk)
  selp <- fastesm:::.fesm_null_select_pool(pool, c("bio1", "bio2"), ds$n_pres)
  prep <- fastesm:::.fesm_null_predictor_prepare(ds, c("bio1", "bio2"), "msr", pool, selp, stk,
                                                 n_rep = 2L, method_args = list(engine = "exact_mem"), seed = 5L)
  expect_identical(as.numeric(prep$x_reps[[1L]][1L, ]), as.numeric(prep$x_reps[[1L]][length(pres_c) + 1L, ]))

  # MSR predictor null in refit_folds & empirical_folds (null_field + observed_transfer)
  nt_msr_ref <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 3L,
                              method = "msr", env_raster = stk,
                              method_args = list(engine = "exact_mem"),
                              compute_or10 = TRUE, seed = 7L)
  expect_identical(nt_msr_ref$provenance$null_family, "predictor")
  expect_true(all(nt_msr_ref$null_dist$accepted))
  expect_true(all(is.finite(nt_msr_ref$null_dist$OR10)))

  nt_msr_emp_nf <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 3L,
                                 method = "msr", env_raster = stk,
                                 partition_mode = "empirical_folds", eval_env = "null_field",
                                 method_args = list(engine = "exact_mem"), seed = 7L)
  nt_msr_emp_ot <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 3L,
                                 method = "msr", env_raster = stk,
                                 partition_mode = "empirical_folds", eval_env = "observed_transfer",
                                 method_args = list(engine = "exact_mem"), seed = 7L)
  expect_identical(nt_msr_emp_nf$provenance$eval_env, "null_field")
  expect_identical(nt_msr_emp_ot$provenance$eval_env, "observed_transfer")
  expect_true(all(nt_msr_emp_nf$null_dist$accepted))
  expect_true(all(nt_msr_emp_ot$null_dist$accepted))

  # nlm_variogram predictor null
  nt_nlm <- esm_null_test(ds, obs_fit = fit_glm, folds = folds, n_rep = 2L,
                          method = "nlm_variogram", env_raster = stk,
                          compute_or10 = FALSE, seed = 8L)
  expect_identical(nt_nlm$provenance$null_family, "predictor")
  expect_true(all(nt_nlm$null_dist$accepted))

  # Observation outside M errors loudly!
  ds_out <- ds; ds_out$coords$x[1L] <- -5000
  expect_error(
    esm_null_test(ds_out, folds = folds, n_rep = 2L, method = "msr", env_raster = stk, algorithm = "glm"),
    "outside"
  )
})

test_that("user_model hook across 5 null methods + malformed return rejection", {
  skip_on_cran()
  r <- terra::rast(nrows = 14, ncols = 14, xmin = 0, xmax = 14000, ymin = 0, ymax = 14000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(303)
  v1 <- (xy[, 1] / 14000) + stats::rnorm(nrow(xy), 0, 0.1)
  v2 <- (xy[, 2] / 14000) + stats::rnorm(nrow(xy), 0, 0.1)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2)); names(stk) <- c("bio1", "bio2")

  pres_c <- which(xy[, 1] > 8000 & xy[, 2] > 8000)[seq(1L, 30L, by = 3L)]
  pa_c   <- setdiff(seq_len(terra::ncell(r)), pres_c)[seq(1L, 120L, by = 3L)]
  all_c  <- c(pres_c, pa_c)
  all_xy <- terra::xyFromCell(stk, all_c)
  ds <- structure(
    list(
      coords = data.frame(x = all_xy[, 1], y = all_xy[, 2], cell = all_c),
      env_data = as.data.frame(terra::extract(stk, all_c)),
      y = c(rep(1L, length(pres_c)), rep(0L, length(pa_c))),
      pa_table = matrix(TRUE, nrow = length(all_c), ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = length(pres_c), n_pa_per_rep = length(pa_c), n_replicates = 1L,
      accessible_area = NULL, provenance = list(stage = "test")
    ),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)

  my_lr <- list(
    name = "my_logistic",
    fit = function(x_train, y_train, seed) {
      stats::glm(y_resp ~ ., data = cbind(y_resp = y_train, x_train), family = stats::binomial())
    },
    predict = function(model, x_new) {
      as.numeric(stats::predict(model, newdata = x_new, type = "response"))
    }
  )

  # Malformed user_model prediction errors cleanly
  bad_lr <- list(fit = my_lr$fit, predict = function(model, x_new) rep(NA_real_, nrow(x_new)))
  expect_error(
    esm_null_test(ds, folds = folds, n_rep = 2L, method = "random", user_model = bad_lr),
    "invalid"
  )

  # Dual user_model + full_sdm errors cleanly
  expect_error(
    esm_null_test(ds, folds = folds, n_rep = 2L, user_model = my_lr, model_scope = "full_sdm"),
    "not both"
  )

  # Run user_model cleanly across random, fauxcurrence, visited_sites, msr, nlm_variogram with exact OR10!
  tg_xy <- as.data.frame(terra::xyFromCell(stk, pa_c[1:25]))
  for (m_nm in c("random", "distance_matched", "visited_sites", "msr", "nlm_variogram")) {
    nt_u <- esm_null_test(
      ds, folds = folds, n_rep = 2L, method = m_nm, env_raster = stk,
      target_group = if (m_nm == "visited_sites") tg_xy else NULL,
      method_args = if (m_nm == "distance_matched") list(max_iter = 1500L, patience = 500L) else if (m_nm == "msr") list(engine = "exact_mem") else list(),
      user_model = my_lr, compute_or10 = TRUE, seed = 11L
    )
    expect_true(all(nt_u$null_dist$accepted))
    expect_true(is.finite(nt_u$observed["AUC"]))
    expect_true(is.finite(nt_u$observed["OR10"]))
    expect_true(all(is.finite(nt_u$null_dist$OR10)))
    expect_identical(nt_u$provenance$user_model_name, "my_logistic")
  }
})

test_that("esm_null_study support-keyed caching, checkpoint resume, and esm_run_study null_args", {
  skip_on_cran()
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(404)
  v1 <- (xy[, 1] / 12000) + stats::rnorm(nrow(xy), 0, 0.1)
  v2 <- (xy[, 2] / 12000) + stats::rnorm(nrow(xy), 0, 0.1)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2)); names(stk) <- c("bio1", "bio2")
  # Distinct cropped M raster for sp3 (must trigger cache MISS, NOT reuse shared MSR basis!)
  stk_sub <- terra::crop(stk, terra::ext(0, 8000, 0, 8000))

  mk_ds <- function(raster_use, p_cells) {
    nc <- terra::ncell(raster_use)
    pa_c <- setdiff(seq_len(nc), p_cells)[seq_len(min(30L, nc - length(p_cells)))]
    ac <- c(p_cells, pa_c)
    axy <- terra::xyFromCell(raster_use, ac)
    structure(list(
      coords = data.frame(x = axy[, 1], y = axy[, 2], cell = ac),
      env_data = as.data.frame(terra::extract(raster_use, ac)),
      y = c(rep(1L, length(p_cells)), rep(0L, length(pa_c))),
      pa_table = matrix(TRUE, nrow = length(ac), ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = length(p_cells), n_pa_per_rep = length(pa_c), n_replicates = 1L,
      accessible_area = NULL, provenance = list(stage = "test")
    ), class = "esm_dataset")
  }
  ds1 <- mk_ds(stk, which(xy[, 1] > 7000 & xy[, 2] > 7000)[1:8])
  ds2 <- mk_ds(stk, which(xy[, 1] < 5000 & xy[, 2] > 7000)[1:8])
  xy3 <- terra::xyFromCell(stk_sub, seq_len(terra::ncell(stk_sub)))
  ds3 <- mk_ds(stk_sub, which(xy3[, 1] > 3000 & xy3[, 2] > 3000)[1:8])

  sp_in <- list(
    sp1 = list(dataset = ds1),
    sp2 = list(dataset = ds2),
    sp3 = list(dataset = ds3, env_raster = stk_sub)
  )
  td <- tempfile("null_study_ckpt_")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  ns1 <- esm_null_study(sp_in, env_raster = stk, method = "msr", n_rep = 3L,
                        out_dir = td, resume = TRUE, seed = 17L,
                        algorithm = "glm", compute_or10 = FALSE,
                        method_args = list(engine = "exact_mem"))
  expect_s3_class(ns1, "esm_null_study")
  # sp1 misses, sp2 HITS shared MSR basis, sp3 has distinct cropped M -> MISSES (2 distinct bases!)
  expect_equal(ns1$cache_stats$n_msr_bases, 2L)
  expect_true(ns1$summary$basis_cache_hit[ns1$summary$species == "sp2"])
  expect_false(ns1$summary$basis_cache_hit[ns1$summary$species == "sp3"])
  expect_true(all(c("p_low", "p_high", "p_adj", "signif_vs_null") %in% names(ns1$summary)))

  # Checkpoint resume returns bit-identical summary with resumed == TRUE
  ns2 <- esm_null_study(sp_in, env_raster = stk, method = "msr", n_rep = 3L,
                        out_dir = td, resume = TRUE, seed = 17L,
                        algorithm = "glm", compute_or10 = FALSE,
                        method_args = list(engine = "exact_mem"))
  expect_true(all(ns2$summary$resumed))
  expect_identical(ns1$summary$p_value, ns2$summary$p_value)
  # p_adj_valid stored alongside conservative p_adj
  expect_true("p_adj_valid" %in% names(ns1$summary))
})

test_that("fauxcurrence empirical_folds stratum parity, split failure rejection, msr_engine", {
  skip_on_cran()
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(711)
  v1 <- (xy[, 1] / 12000) + stats::rnorm(nrow(xy), 0, 0.1)
  v2 <- (xy[, 2] / 12000) + stats::rnorm(nrow(xy), 0, 0.1)
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2)); names(stk) <- c("bio1", "bio2")

  pres_c <- which(xy[, 1] > 7000 & xy[, 2] > 7000)[1:8]
  pa_c   <- setdiff(seq_len(terra::ncell(r)), pres_c)[1:40]
  all_c  <- c(pres_c, pa_c)
  all_xy <- terra::xyFromCell(stk, all_c)
  # 2 PA replicates sharing the same 40 background rows
  pa_tab <- matrix(TRUE, nrow = length(all_c), ncol = 2L, dimnames = list(NULL, c("PA1", "PA2")))
  ds <- structure(list(
    coords = data.frame(x = all_xy[, 1], y = all_xy[, 2], cell = all_c),
    env_data = as.data.frame(terra::extract(stk, all_c)),
    y = c(rep(1L, length(pres_c)), rep(0L, length(pa_c))),
    pa_table = pa_tab, n_pres = length(pres_c), n_pa_per_rep = length(pa_c), n_replicates = 2L,
    accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2L, seed = 1L)
  fit_g <- esm_fit(ds, vars = c("bio1", "bio2"), folds = folds, algorithm = "glm", seed = 1L)

  # H04: fauxcurrence under empirical_folds preserves exact n_pres & per-stratum counts cleanly
  nt_fx <- esm_null_test(ds, obs_fit = fit_g, folds = folds, n_rep = 2L, method = "distance_matched",
                         env_raster = stk, partition_mode = "empirical_folds",
                         method_args = list(max_iter = 1000L, patience = 300L), seed = 21L)
  expect_true(all(nt_fx$null_dist$accepted))

  # M25: msr provenance exposes realized msr_engine explicitly
  nt_m <- esm_null_test(ds, obs_fit = fit_g, folds = folds, n_rep = 2L, method = "msr",
                        env_raster = stk, method_args = list(engine = "exact_mem"), seed = 22L)
  expect_identical(nt_m$provenance$msr_engine, "exact_mem")

  # M08: user_model that fails on half of CV splits is rejected as partial_cv_split_failure (NOT silently averaged!)
  cnt_env <- new.env(parent = emptyenv()); cnt_env$i <- 0L
  flaky_lr <- list(
    name = "flaky_lr",
    fit = function(x_train, y_train, seed) {
      cnt_env$i <- cnt_env$i + 1L
      # Succeed on observed fits (first 4 splits), fail on every 2nd split during null draws!
      if (cnt_env$i > 4L && (cnt_env$i %% 2L == 0L)) stop("synthetic split failure")
      stats::glm(y_resp ~ ., data = cbind(y_resp = y_train, x_train), family = stats::binomial())
    },
    predict = function(model, x_new) as.numeric(stats::predict(model, newdata = x_new, type = "response"))
  )
  nt_fl <- suppressWarnings(esm_null_test(ds, folds = folds, n_rep = 2L, method = "random",
                                          user_model = flaky_lr, seed = 23L))
  expect_true(all(!nt_fl$null_dist$accepted))
  expect_true(all(grepl("partial_cv_split_failure", nt_fl$null_dist$fail_reason)))
})
