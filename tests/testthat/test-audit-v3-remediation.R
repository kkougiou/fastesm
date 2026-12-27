skip_on_cran()

# Regression checks for native kernels and statistical boundaries.

.audit_v3_make_ds <- function(n = 80L, p = 3L, seed = 101L) {
  set.seed(seed)
  X <- as.data.frame(matrix(stats::rnorm(n * p), nrow = n, ncol = p))
  names(X) <- paste0("v", seq_len(p))
  eta <- 1.4 * X$v1 - 1.1 * X$v2
  y <- as.integer(stats::rbinom(n, 1L, stats::plogis(eta)))
  if (sum(y == 1L) < 12L) y[seq_len(12L)] <- 1L
  if (sum(y == 0L) < 12L) y[seq.int(n - 11L, n)] <- 0L
  structure(
    list(
      coords = data.frame(
        x    = seq(1000, 1000 * n, length.out = n) + stats::rnorm(n, 0, 50),
        y    = (seq_len(n) %% 10L) * 1000 + stats::rnorm(n, 0, 50),
        cell = seq_len(n)
      ),
      env_data        = X,
      y               = y,
      pa_table        = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres          = sum(y == 1L),
      n_pa_per_rep    = sum(y == 0L),
      n_replicates    = 1L,
      accessible_area = NULL,
      provenance      = list(stage = "sample_pseudoabs", is_lonlat = FALSE, crs = "EPSG:3035")
    ),
    class = "esm_dataset"
  )
}

test_that("integer-coerced Rcpp inputs stay alive across OpenMP threads", {
  set.seed(501L)
  N <- 4500L
  cal <- matrix(stats::rnorm(200L * 2L), nrow = 200L, ncol = 2L)
  xp <- fastesm:::build_shape_xptr_cpp(cal)
  # Pass integer matrices so Rcpp::as<NumericMatrix> must coerce and retain storage outside OMP
  vm_int <- list(
    matrix(as.integer(seq_len(N) %% 17L), nrow = N, ncol = 1L),
    matrix(as.integer((seq_len(N) * 3L) %% 19L), nrow = N, ncol = 1L)
  )
  sh1 <- fastesm:::shape_query_xptr_list_cpp(xp, vm_int, 0L, 1L)
  sh2 <- fastesm:::shape_query_xptr_list_cpp(xp, vm_int, 0L, 2L)
  expect_identical(sh1, sh2)
  expect_true(all(is.finite(sh1)))

  # niche_matrix_cpp with integer vectors inside list (triggers Rcpp::as<NumericVector> coercion)
  sp_x <- list(as.integer(1:25), as.integer(5:29), as.integer(10:34))
  sp_y <- list(as.integer(1:25), as.integer(2:26), as.integer(3:27))
  bg_x <- as.numeric(seq(0, 40, length.out = 200L))
  bg_y <- as.numeric(seq(0, 40, length.out = 200L))
  nm1 <- fastesm:::niche_matrix_cpp(sp_x, sp_y, bg_x, bg_y, 0, 40, 0, 40, R = 25L, n_threads = 1L)
  nm2 <- fastesm:::niche_matrix_cpp(sp_x, sp_y, bg_x, bg_y, 0, 40, 0, 40, R = 25L, n_threads = 2L)
  expect_identical(nm1$D, nm2$D)

  # cenfa_cov_stats_cpp & cenfa_project_maps_cpp with integer-coerced X_fut_opt at N > 4096
  Xc <- matrix(stats::rnorm(N * 3L), nrow = N, ncol = 3L)
  Xf_int <- matrix(as.integer(round(Xc * 10)), nrow = N, ncol = 3L)
  w <- as.numeric(Xc[, 1L] > 0)
  st1 <- fastesm:::cenfa_cov_stats_cpp(Xc, w, Xf_int, n_threads = 1L)
  st2 <- fastesm:::cenfa_cov_stats_cpp(Xc, w, Xf_int, n_threads = 2L)
  expect_equal(st1$d_factor, st2$d_factor, tolerance = 1e-13)
  expect_equal(st1$S_sp, st2$S_sp, tolerance = 1e-13)
})

test_that("SFBI underflow clamp, n_uniq=5 basis gates, coupled specialist KDE, none mode", {
  skip_if_not_installed("mgcv")
  # 1. Underflow 1e-300 probabilities must NOT crash ucrtbase.dll / mgcv::gam
  p1_u <- c(rep(1e-300, 10L), seq(0.4, 0.99, length.out = 25L))
  p0_u <- c(rep(1e-300, 30L), seq(0.01, 0.6, length.out = 50L))
  s_u <- esm_sfbi(p1_u, p0_u, method = "gam")
  expect_true(is.finite(s_u[["SBI_m"]]))
  expect_identical(attr(s_u, "method_used"), "gam")
  expect_gte(attr(s_u, "n_bases_used"), 3L)

  # 2. n_uniq = 5 -> bs and ad MUST be skipped; tp, cr, ps succeed (n_bases_used == 3L)
  vals5 <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  p1_5 <- rep(vals5, times = c(1L, 2L, 4L, 8L, 12L))
  p0_5 <- rep(vals5, times = c(12L, 8L, 4L, 2L, 1L))
  s5 <- esm_sfbi(p1_5, p0_5, method = "gam")
  expect_true(is.na(s5[["SBI_bs"]]) && is.na(s5[["SBI_ad"]]))
  expect_identical(attr(s5, "n_bases_used"), 3L)
  expect_identical(attr(s5, "bases_succeeded"), c("tp", "cr", "ps"))
  expect_gt(s5[["SBI_m"]], 0.9)

  # 3. Identical distributions with unequal sample sizes -> flat curve plateau returns NA (not +/-1 noise)
  vals_eq <- seq(0.1, 0.9, length.out = 20L)
  s_flat <- esm_sfbi(rep(vals_eq, 2L), rep(vals_eq, 6L), method = "gam")
  expect_true(is.na(s_flat[["SBI_m"]]))

  # 4. Coupled boundary-corrected KDE proxy for tight upper-tail specialist (no artificial downturn!)
  set.seed(702L)
  p1_spec <- stats::rbeta(80L, 18, 1.5) # clustered near 1.0
  p0_spec <- stats::runif(400L, 0, 1)
  s_kde <- esm_sfbi(p1_spec, p0_spec, method = "kde_pe_proxy")
  expect_identical(attr(s_kde, "method_used"), "kde_pe_proxy")
  expect_true(is.finite(s_kde[["SBI_m"]]))
  expect_gt(s_kde[["SBI_m"]], 0.85)

  # 5. sfbi_method = "none" returns NA cleanly without running mgcv::gam
  s_none <- esm_sfbi(p1_spec, p0_spec, method = "none")
  expect_true(all(is.na(s_none)))
  expect_identical(attr(s_none, "method_used"), "none")
})

test_that("nested FFS inherits spatial inner folds, forwards algorithm/fit_args, rejects NA AUC in null", {
  ds <- .audit_v3_make_ds(n = 60L, p = 3L, seed = 801L)
  f_sp <- esm_make_folds(ds, method = "spatial_block", k = 3L, seed = 11L)
  nf <- esm_fit_nested_ffs(
    ds, vars = names(ds$env_data), outer_folds = f_sp,
    inner_k = 2L, ffs_num_trees = 25L,
    fit_args = list(algorithm = "glm", algo_args = list(poly = 1L, inter = FALSE), weighting = "equal"),
    n_threads = 1L, seed = 19L
  )
  expect_s3_class(nf, "esm_nested_fit")
  expect_identical(nf$final_fit$algorithm, "glm")
  expect_identical(nf$provenance$inner_cv_method_requested, f_sp$method_used)
  expect_true(all(nf$provenance$inner_cv_methods_used %in% c("spatial_block", "stratified_kfold")))
  expect_true(all(is.finite(nf$oof_pred)))
  expect_true(all(nf$oof_pred >= 0 & nf$oof_pred <= 1))

  # Null worker MUST mark accepted = FALSE when AUC is non-finite
  payload_na <- list(
    method = "random",
    base_coords = ds$coords,
    base_env = data.frame(v1 = rep(0, nrow(ds$env_data)), v2 = rep(0, nrow(ds$env_data))),
    pres_xy = NULL, pa_xy_all = NULL,
    bg_pool = data.frame(x = ds$coords$x, y = ds$coords$y, v1 = 0, v2 = 0),
    use_bg_pool = TRUE, grid_info = NULL, has_env_buffer = FALSE,
    min_retain = 0.5, max_attempts = 10L,
    vars = c("v1", "v2"), n_pres = ds$n_pres, n_pa_rep = ds$n_pa_per_rep, n_pa_replicates = 1L,
    fold_spec = list(method = "stratified_kfold", k = 3L, buffer_m = 0),
    fit_args = list(algorithm = "glm", weighting = "equal"),
    bias_weights = NULL, partition_mode = "refit_folds",
    draw_only = FALSE, base_seed = 9L, rng_kind = RNGkind(),
    eval_obs_y = rep(1L, nrow(ds$env_data)) # force single class -> NA AUC
  )
  # Directly verify non-finite AUC guard via degenerate single-class fold payload
  ds_bad <- ds
  ds_bad$y[] <- 1L
  expect_error(esm_null_test(ds_bad, n_rep = 2L))
})

test_that("randomForest equal_weight differs from none; maxnet downsampled subsamples & equal_weight warns", {
  set.seed(901L)
  n1 <- 20L; n0 <- 180L
  x1 <- c(stats::rnorm(n1, 1.0, 1.0), stats::rnorm(n0, -0.3, 1.0))
  x2 <- c(stats::rnorm(n1, -0.8, 1.0), stats::rnorm(n0, 0.2, 1.0))
  df <- data.frame(x1 = x1, x2 = x2)
  y <- c(rep(1L, n1), rep(0L, n0))
  nd <- data.frame(x1 = seq(-2, 2, length.out = 25L), x2 = seq(2, -2, length.out = 25L))

  if (requireNamespace("randomForest", quietly = TRUE)) {
    m_none <- fastesm:::.fastesm_fit_rf(df, y, backend = "randomForest", class_balance = "none",
                                        num_trees = 80L, seed = 12L)
    m_eq   <- fastesm:::.fastesm_fit_rf(df, y, backend = "randomForest", class_balance = "equal_weight",
                                        num_trees = 80L, seed = 12L)
    p_none <- fastesm:::.fastesm_pred_rf(m_none, nd)
    p_eq   <- fastesm:::.fastesm_pred_rf(m_eq, nd)
    expect_gt(max(abs(p_eq - p_none)), 1e-3)
  }

  if (requireNamespace("maxnet", quietly = TRUE)) {
    m_mx_none <- fastesm:::.fesm_fit_biv_nonrf("maxnet", df, y, class_balance = "none",
                                               algo_args = list(classes = "lq"), seed = 15L)
    m_mx_down <- fastesm:::.fesm_fit_biv_nonrf("maxnet", df, y, class_balance = "downsampled",
                                               algo_args = list(classes = "lq"), seed = 15L)
    expect_identical(m_mx_none$class_balance_effective, "none")
    expect_identical(m_mx_down$class_balance_effective, "downsampled")
    p_mx_n <- fastesm:::.fesm_pred_biv_nonrf(m_mx_none, nd)
    p_mx_d <- fastesm:::.fesm_pred_biv_nonrf(m_mx_down, nd)
    expect_gt(max(abs(p_mx_d - p_mx_n)), 1e-4)

    expect_warning(
      m_mx_eq <- fastesm:::.fesm_fit_biv_nonrf("maxnet", df, y, class_balance = "equal_weight",
                                               algo_args = list(classes = "lq"), seed = 15L),
      "does not support inverse-frequency"
    )
    expect_identical(m_mx_eq$class_balance_effective, "none")
  }
})

test_that("C++ ingress checks reject OOB x_assign, cyclic GBM trees, NaN cal_z, and avoid raw mutation", {
  # 1. OOB x_assign in varpart_raster_chunk_cpp (na_action_code = 1L)
  Y <- matrix(1:6, nrow = 2L, ncol = 3L)
  Q <- matrix(c(1, 0, 0, 1, 0, 0), nrow = 3L, ncol = 2L)
  X <- matrix(c(1, 1, 1, 0, 1, 0), nrow = 3L, ncol = 2L)
  expect_error(
    fastesm:::varpart_raster_chunk_cpp(
      Y, Q, Q, c(0L, 1L), c(1L, 1L), diag(3), 1L, 1L, 1e-12,
      X, c(0L, 99L), matrix(1L, 2L, 3L), matrix(0, 3L, 0L), integer(0), integer(0), 1L
    ),
    "x_assign"
  )

  # 2. Cyclic GBM tree rejected in compile_biv_gbm_cpp (both IMOS and flat mode)
  cyc_tree <- list(c(0L, 0L), c(0.0, 0.0), c(1L, 0L), c(1L, 0L))
  expect_error(fastesm:::compile_biv_gbm_cpp(list(cyc_tree), 0.0, 1L), "cycl|depth|root", ignore.case = TRUE)
  expect_error(fastesm:::compile_biv_gbm_cpp(list(cyc_tree), 0.0, 1L, max_grid_cells = 0), "cycl|depth|root", ignore.case = TRUE)

  # 3. NaN in cal_z rejected before std::nth_element
  cal_nan <- matrix(c(1, NaN, 3, 4, 5, 6), nrow = 3L, ncol = 2L)
  expect_error(fastesm:::shape_kdtree_cpp(cal_nan, matrix(1:4, 2L, 2L), 1.0, 1L), "non-finite")

  # 4. cube_fill_shard_chunk_cpp does NOT mutate aliased input raw buffer
  raw_orig <- fastesm:::cube_alloc_shard_cpp(64)
  raw_alias <- raw_orig
  raw_out <- fastesm:::cube_fill_shard_chunk_cpp(raw_orig, rep(1L, 64L), 0)
  expect_identical(raw_orig, raw_alias)
  expect_true(all(raw_orig == as.raw(0)))
  expect_true(all(raw_out == as.raw(255)))
})

test_that("CENFA departure/Kish cov have no wsum=1 singularity, xf==xc gives sqrt(sens), ENphylo uses imputed sf_mat", {
  set.seed(1701L)
  N <- 400L
  Xc <- matrix(stats::rnorm(N * 3L), nrow = N, ncol = 3L)
  colnames(Xc) <- c("e1", "e2", "e3")
  Xf <- Xc + matrix(rep(c(0.5, -0.3, 0.2), each = N), nrow = N, ncol = 3L)
  colnames(Xf) <- colnames(Xc)

  # Continuous weights summing to 1.001 -> old wsum-1 exploded by 1000x; fixed wsum is finite & exact!
  w_small <- stats::runif(N, 0.0, 1.0)
  w_small <- w_small * (1.001 / sum(w_small))
  c_small <- esm_cnfa(as.data.frame(Xc), w_small, env_fut = as.data.frame(Xf), make_maps = FALSE)
  c_scaled <- esm_cnfa(as.data.frame(Xc), w_small * 100.0, env_fut = as.data.frame(Xf), make_maps = FALSE)
  expect_equal(c_small$departure, c_scaled$departure, tolerance = 1e-11)
  expect_equal(c_small$sensitivity, c_scaled$sensitivity, tolerance = 1e-11)
  expect_equal(c_small$vulnerability, c_scaled$vulnerability, tolerance = 1e-11)

  # Identical current & future -> vulnerability_map == sqrt(sensitivity_map) > 0 (Rinnan & Lawler Eq. 6)
  r0 <- terra::rast(nrows = 15L, ncols = 15L, xmin = 0, xmax = 15, ymin = 0, ymax = 15, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  env_r <- c(
    terra::setValues(terra::rast(r0), (xy[, 1] - 7.5) / 4),
    terra::setValues(terra::rast(r0), (xy[, 2] - 7.5) / 4),
    terra::setValues(terra::rast(r0), (xy[, 1] + xy[, 2] - 15) / 5)
  )
  names(env_r) <- c("e1", "e2", "e3")
  sp_w <- terra::setValues(terra::rast(r0), as.numeric(xy[, 1] > 7 & xy[, 2] > 6))
  c_same <- esm_cnfa(env_r, sp_w, env_fut = env_r, vuln_method = "geometric", make_maps = TRUE)
  sm_v <- terra::values(c_same$maps[["sensitivity"]], mat = FALSE)
  vm_v <- terra::values(c_same$maps[["vulnerability"]], mat = FALSE)
  expect_equal(vm_v, sqrt(pmax(0, sm_v)), tolerance = 1e-12)
  expect_gt(mean(vm_v, na.rm = TRUE), 0.1)

  # esm_phylo_impute_niche projection responds to PGLS-imputed sf_mat
  if (requireNamespace("ape", quietly = TRUE)) {
    set.seed(1702L)
    tr <- ape::compute.brlen(ape::rtree(6L, tip.label = paste0("sp", 1:6)), method = "Grafen")
    occ_l <- lapply(1:5, function(i) {
      data.frame(x = stats::rnorm(18L, 3 + i * 2, 1.2), y = stats::rnorm(18L, 3 + i * 2, 1.2))
    })
    occ_l[[6L]] <- data.frame(x = c(12.0, 12.4), y = c(12.0, 12.3))
    names(occ_l) <- paste0("sp", 1:6)
    ep <- esm_phylo_impute_niche(env_cur = env_r, species_list = occ_l, tree = tr, min_occ = 10L, project = TRUE)
    expect_true("sp6" %in% names(ep$suitability))
    expect_true(all(is.finite(terra::values(ep$suitability[["sp6"]], mat = FALSE))))
  }
})

test_that("esm_calc_exdet is strictly affine-invariant and flags singular off-subspace queries as Inf / Type2", {
  set.seed(1801L)
  cal <- data.frame(a = stats::rnorm(120L, 10, 2), b = stats::rnorm(120L, 500, 100))
  cal$c <- 0.5 * cal$a + 0.01 * cal$b + stats::rnorm(120L, 0, 0.5)
  proj <- data.frame(a = stats::rnorm(40L, 10.5, 2.5), b = stats::rnorm(40L, 520, 120))
  proj$c <- 0.5 * proj$a + 0.01 * proj$b + stats::rnorm(40L, 0, 1.2)

  # Rescale columns by 1e-4 and 1e4 + shifts: NT1, NT2, and ExDet must be invariant!
  cal_sc <- data.frame(a = cal$a * 1e-4 + 7, b = cal$b * 1e4 - 999, c = cal$c * 0.01 + 3)
  proj_sc <- data.frame(a = proj$a * 1e-4 + 7, b = proj$b * 1e4 - 999, c = proj$c * 0.01 + 3)
  ex1 <- esm_calc_exdet(cal, proj, ridge = 1e-6)
  ex2 <- esm_calc_exdet(cal_sc, proj_sc, ridge = 1e-6)
  expect_equal(ex1$nt1, ex2$nt1, tolerance = 1e-10)
  expect_equal(ex1$nt2, ex2$nt2, tolerance = 1e-10)
  expect_equal(ex1$exdet, ex2$exdet, tolerance = 1e-10)

  # Singular covariance (ridge = 0): off-subspace point inside univariate bounds -> NT2 = Inf, Type2_Correlation!
  cal_sing <- data.frame(a = cal$a, b = 2.0 * cal$a + 1.0)
  proj_off <- data.frame(a = c(mean(cal$a), mean(cal$a)),
                         b = c(2.0 * mean(cal$a) + 1.0, 2.0 * mean(cal$a) + 2.0))
  ex_s <- esm_calc_exdet(cal_sing, proj_off, ridge = 0.0)
  expect_true(is.finite(ex_s$nt2[1L]))
  expect_true(is.infinite(ex_s$nt2[2L]) && ex_s$nt2[2L] > 0)
  expect_identical(ex_s$class[2L], "Type2_Correlation")
})

test_that("smooth cond_log_density has no 10*h jump and bootstrap uses Kish n_eff", {
  # 1. Weighted bootstrap counts sum to Kish n_eff = round(1 / sum(p_i^2)), not raw n_bg
  w <- c(rep(10, 5L), rep(1, 95L))
  p <- w / sum(w)
  n_eff_exp <- max(1L, as.integer(round(1 / sum(p^2))))
  cnt <- fastesm:::fesm_background_counts_cpp(w, 6L, 42L)
  expect_true(all(colSums(cnt) == n_eff_exp))
  expect_lt(n_eff_exp, length(w))

  # 2. Smooth conditional density: strictly monotone decay across 10*h_fixed with no upward jump
  bg <- seq(-1, 1, length.out = 51L)
  ax <- fastesm:::fesm_prepare_conditional_axis_cpp(
    bg, FALSE, rep(1, length(bg)), matrix(0, length(bg), 0L), 1.0
  )
  # Query points increasing far away from support [ -1, 1 ]
  qs <- seq(1.5, 25.0, by = 0.5)
  dens <- vapply(qs, function(q) {
    fastesm:::fesm_query_conditional_axis_cpp(ax, q, 1L, 5L, FALSE)$cond_log_density
  }, numeric(1))
  expect_true(all(is.finite(dens)))
  expect_true(all(diff(dens) <= 1e-12)) # strictly non-increasing, zero upward jump!
})

test_that("seed mixing, oof_only guard, MVE n=19, cos(lat), null agg, vc_mom, factor full_sdm, RF clamp, shape boundary", {
  # (a) Seed uniqueness for p >= 15 (105 pairs) and n_splits >= 100
  s_a <- fastesm:::.fesm_tuple_seed(1L, "biv_cv", 1L, 1L, 100L)
  s_b <- fastesm:::.fesm_tuple_seed(1L, "biv_cv", 1L, 2L, 0L)
  s_c <- fastesm:::.fesm_tuple_seed(1L, "biv_cv", 1L, 105L, 1L)
  s_d <- fastesm:::.fesm_tuple_seed(1L, "biv_cv", 2L, 5L, 1L)
  expect_length(unique(c(s_a, s_b, s_c, s_d)), 4L)

  # (b) oof_only = TRUE sets var_contrib$importance_pct to NA and warns in esm_aoa
  ds <- .audit_v3_make_ds(n = 80L, p = 3L, seed = 2101L)
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 2L)
  fit_oof <- esm_fit(ds, folds = fl, algorithm = "rf", num_trees = 30L, cv_num_trees = 30L,
                     oof_only = TRUE, seed = 3L)
  expect_true(all(is.na(fit_oof$var_contrib$importance_pct)))
  expect_true(isTRUE(attr(fit_oof$var_contrib, "oof_only")))
  expect_warning(aoa_oof <- esm_aoa(fit_oof, ds$env_data[1:10, ]), "oof_only")
  expect_s3_class(aoa_oof, "esm_aoa")

  # (d) MVE at n = 19 uses h_used = 18 (not 11!)
  set.seed(2102L)
  e19 <- matrix(stats::rnorm(19L * 2L), nrow = 19L, ncol = 2L)
  e20 <- matrix(stats::rnorm(20L * 2L), nrow = 20L, ncol = 2L)
  eo19 <- esm_ellipsoid_overlap(e19, e20, method = "mve", level = 0.95, n_qmc = 1024L, n_rep = 0L, seed = 1L)
  expect_equal(eo19$ellipsoid1$h_used, 18L)
  expect_equal(eo19$ellipsoid2$h_used, 19L)

  # (f) .fesm_null_fold_predictions respects agg = "median" and "committee" & survives single NA pair
  fit_glm <- esm_fit(ds, folds = fl, algorithm = "glm", weighting = "equal", seed = 5L)
  fit_med <- fit_glm; fit_med$provenance$agg <- "median"
  fit_com <- fit_glm; fit_com$provenance$agg <- "committee"
  r_mean <- fastesm:::.fesm_null_fold_predictions(fit_glm, NULL)
  r_med  <- fastesm:::.fesm_null_fold_predictions(fit_med, NULL)
  r_com  <- fastesm:::.fesm_null_fold_predictions(fit_com, NULL)
  p_mean <- unlist(lapply(r_mean, `[[`, "test_pred"), use.names = FALSE)
  p_med  <- unlist(lapply(r_med, `[[`, "test_pred"), use.names = FALSE)
  p_com  <- unlist(lapply(r_com, `[[`, "test_pred"), use.names = FALSE)
  expect_true(all(is.finite(p_med)))
  expect_true(all(p_com >= 0 & p_com <= 1))
  expect_gt(max(abs(p_med - p_mean)), 1e-4)

  # (h) esm_variance_partition(method = "vc_mom") populates pct_vc_mom (not pct_type2)
  r0 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6, ymin = 0, ymax = 6, crs = "EPSG:32634")
  set.seed(2103L)
  des <- expand.grid(gcm = c("G1", "G2"), ssp = c("S1", "S2"), stringsAsFactors = FALSE)
  rl <- lapply(seq_len(nrow(des)), function(i) terra::setValues(terra::rast(r0), stats::rnorm(36L, i, 0.2)))
  vp_vc <- esm_variance_partition(terra::rast(rl), design = des, factors = c("gcm", "ssp"),
                                  method = "vc_mom", chunk_rows = 3L, n_threads = 1L)
  expect_true("pct_vc_mom" %in% names(vp_vc$table))
  expect_true(all(is.finite(vp_vc$table$pct_vc_mom)))
  expect_true(all(is.na(vp_vc$table$pct_type2)))

  # (i) full_sdm_null handles factor predictors cleanly without crashing
  ds_fac <- ds
  ds_fac$env_data$hab <- factor(rep(c("A", "B", "C"), length.out = nrow(ds_fac$env_data)))
  fl_fac <- esm_make_folds(ds_fac, method = "stratified_kfold", k = 3L, seed = 4L)
  lrn <- fastesm:::.fesm_make_full_sdm_learner("glm")
  cv_fac <- fastesm:::.fesm_generic_cv_eval(ds_fac, fl_fac, names(ds_fac$env_data),
                                            lrn$fit, lrn$predict, seed = 7L)
  expect_true(is.finite(cv_fac$metrics[["AUC"]]))
  expect_true(cv_fac$metrics[["AUC"]] > 0.6)

  # (j) RF raster esm_shapley honors clamp = "univariate" on extrapolated raster cells
  fit_rf <- esm_fit(ds, folds = fl, algorithm = "rf", num_trees = 40L, cv_num_trees = 30L,
                    weighting = "equal", seed = 9L)
  r_ext <- c(
    terra::setValues(terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 3, ymin = 0, ymax = 3, crs = "EPSG:3035"), rep(25.0, 9L)),
    terra::setValues(terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 3, ymin = 0, ymax = 3, crs = "EPSG:3035"), rep(-25.0, 9L)),
    terra::setValues(terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 3, ymin = 0, ymax = 3, crs = "EPSG:3035"), rep(0.0, 9L))
  )
  names(r_ext) <- names(ds$env_data)
  sh_r_none <- esm_shapley(fit_rf, background = ds$env_data[1:20, ], newdata = r_ext, clamp = "none")
  sh_r_clamp <- esm_shapley(fit_rf, background = ds$env_data[1:20, ], newdata = r_ext, clamp = "univariate")
  expect_identical(sh_r_clamp$metadata$clamp, "univariate")
  expect_true(inherits(sh_r_clamp$shapley, "SpatRaster"))
  expect_true(all(is.finite(terra::values(sh_r_clamp$shapley, mat = TRUE))))

  # exact calibration min/max in Gower univar_comb MUST be classified as 1L (in-range, not 2L)
  cal_b <- data.frame(v1 = c(0.0, 1.0, 2.0, 3.0), v2 = c(10.0, 20.0, 30.0, 40.0))
  proj_b <- data.frame(v1 = c(0.0, 3.0, -0.1, 3.1), v2 = c(10.0, 40.0, 20.0, 20.0))
  sh_g <- esm_calc_shape(cal_b, proj_b, metric = "gower", univar_comb = TRUE)
  expect_identical(as.integer(sh_g$univar_comb), c(1L, 1L, 2L, 2L))
})

test_that("above-threshold OpenMP + bivrfexact even-k parity and CRAN core cap", {
  # 1. bivrfexact even-k (k = 4 pairs) median/committee & 1T == 2T above N >= 4096 OpenMP threshold
  ds4 <- .audit_v3_make_ds(n = 90L, p = 4L, seed = 4901L) # choose(4, 2) = 6 (even) pairs >= 4!
  fl4 <- esm_make_folds(ds4, method = "stratified_kfold", k = 3L, seed = 5L)
  fit_rf4 <- esm_fit(ds4, folds = fl4, algorithm = "rf", num_trees = 20L, cv_num_trees = 15L,
                     weighting = "equal", seed = 7L)
  expect_equal(fit_rf4$bundle$n_models, 6L)
  set.seed(4902L)
  big_q <- as.data.frame(matrix(stats::rnorm(4500L * 4L), nrow = 4500L, ncol = 4L))
  names(big_q) <- names(ds4$env_data)
  p1 <- esm_project(fit_rf4, list(cur = big_q), agg = "median", check_ranges = FALSE, n_threads = 1L)
  p2 <- esm_project(fit_rf4, list(cur = big_q), agg = "median", check_ranges = FALSE, n_threads = 2L)
  expect_identical(p1$suitability, p2$suitability)

  # 2. .fesm_resolve_threads() and .fesm_resolve_workers() cap at <= 2L under _R_CHECK_LIMIT_CORES_
  old_lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA)
  old_nc  <- Sys.getenv("NOT_CRAN", unset = NA)
  old_omp <- Sys.getenv("OMP_THREAD_LIMIT", unset = NA)
  on.exit({
    if (is.na(old_lim)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv(`_R_CHECK_LIMIT_CORES_` = old_lim)
    if (is.na(old_nc))  Sys.unsetenv("NOT_CRAN") else Sys.setenv(NOT_CRAN = old_nc)
    if (is.na(old_omp)) Sys.unsetenv("OMP_THREAD_LIMIT") else Sys.setenv(OMP_THREAD_LIMIT = old_omp)
  }, add = TRUE)
  Sys.setenv(`_R_CHECK_LIMIT_CORES_` = "TRUE")
  Sys.unsetenv("NOT_CRAN")
  Sys.unsetenv("OMP_THREAD_LIMIT")
  expect_identical(fastesm:::.fesm_resolve_threads(8L), 2L)
  expect_identical(fastesm:::.fesm_resolve_workers(6L), 2L)
  expect_identical(fastesm:::.fesm_resolve_threads(1L), 1L)
  expect_error(fastesm:::.fesm_resolve_threads(0L), "positive integer")
  expect_error(fastesm:::.fesm_resolve_workers(13L, max_workers = 12L), "1 to 12")
})
