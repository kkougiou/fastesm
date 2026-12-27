##============================================================================##
## fastesm deterministic compiled-kernel fixture ----
##============================================================================##

#' Exercise every compiled fastesm wrapper on small deterministic inputs.
#'
#' The returned list has one entry for each wrapper in fastesm/R/RcppExports.R.
#' All threaded wrappers receive `n_threads`; native seeds are explicit where
#' applicable.  External pointers are used transiently and represented by
#' semantic validation/query payloads, never by pointer addresses.
cycle1_fastesm_kernels <- function(n_threads = 1L) {
  n_threads <- as.integer(n_threads)
  if (length(n_threads) != 1L || is.na(n_threads) || n_threads < 1L) {
    stop("`n_threads` must be one positive integer.", call. = FALSE)
  }

  # Preserve the caller's R RNG state even though the native kernels use their
  # own explicit seeds.  This makes the fixture safe inside larger test runs.
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  saved_rng <- if (had_rng) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_rng) {
      assign(".Random.seed", saved_rng, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(20261202L)

  # Small finite matrices are shared by the bivariate, shape, novelty and
  # CENFA kernels.  Columns are environmental variables; rows are observations.
  cal_mat <- matrix(
    c(0, 0, 1, 1,
      0, 1, 1, 0),
    nrow = 4L,
    ncol = 2L
  )
  proj_mat <- matrix(
    c(0.25, 0.75, 0.5,
      0.75, 0.25, 0.5),
    nrow = 3L,
    ncol = 2L
  )

  # Trace: fastesm/src/biv_engines.cpp:383-564; test-model-boundaries.R:8-15 and test-biv-engines-v060.R:257-270.
  fit_x <- cbind(
    c(-1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5),
    c(0, 1, -1, 0.5, -0.5, 1.2, -1.2, 0.3)
  )
  fit_y <- c(0, 1, 0, 1, 1, 0, 1, 0)
  fit_beta <- fastesm:::fit_biv_glm_batch_cpp(
    X = fit_x,
    y = fit_y,
    w_case = rep(1, nrow(fit_x)),
    v1_idx0 = 0L,
    v2_idx0 = 1L,
    poly = 1L,
    inter = FALSE,
    max_iter = 50L,
    tol = 1e-12,
    ridge = 0,
    n_threads = n_threads
  )

  prediction_vars <- list(
    matrix(c(-1, 0, 1, 2), nrow = 4L, ncol = 1L),
    matrix(c(2, 1, 0, -1), nrow = 4L, ncol = 1L)
  )
  pair_v1 <- 0L
  pair_v2 <- 1L
  pair_weights <- 1
  pair_thresholds <- numeric(0)

  ##============================================================================##
  ## Bivariate compiled engines ----
  ##============================================================================##

  results <- list()
  firth <- fastesm:::fit_biv_firth_cpp(fit_x, fit_y, rep(1, nrow(fit_x)), 1L, FALSE, 50L, 5, 1e-8)
  results$fit_biv_firth_cpp <- firth
  lqp <- list(x = fit_x, y = fit_y)
  results$maxnet_lqp_fit_cpp <- fastesm:::maxnet_lqp_fit_cpp(
    list(lqp, lqp), 1, n_threads)$fits
  task <- list(x = fit_x, y = fit_y, w = rep(1, nrow(fit_x)))
  results$firth_biv_fit_batch_cpp <- fastesm:::firth_biv_fit_batch_cpp(
    list(task, task), 1L, FALSE, 50L, 5, 1e-8, n_threads)$fits
  # Two complementary folds cover all rows, with both classes in each split.
  # Compare predictions, scores and statuses, excluding the team size as for LQP.
  train <- as.integer(seq_len(nrow(fit_x)) <= 4L)
  frame <- list(x = fit_x, y = fit_y, state = cbind(train, 1L - train),
                pairs = matrix(c(0L, 1L), nrow = 2L), eval = fit_x)
  grid <- fastesm:::firth_grid_cpp(
    rep(list(frame), 8L), 1L, FALSE, 50L, 5, 1e-8, TRUE, TRUE, n_threads)
  stopifnot(length(grid$results) == 8L,
            all(is.finite(grid$results[[1L]][[1L]]$oof)))
  results$firth_grid_cpp <- grid$results
  ppm <- fastesm:::fit_biv_ppm_cpp(
    fit_x, fit_y, rep(1, nrow(fit_x)), numeric(nrow(fit_x)), 1L, FALSE, 0.1
  )
  qda <- fastesm:::fit_biv_qda_cpp(fit_x, fit_y, rep(1, nrow(fit_x)), FALSE, 0.1, 1e-6)
  results$fit_biv_ppm_cpp <- ppm
  results$fit_biv_qda_cpp <- qda
  results$fit_firth_design_cpp <- fastesm:::fit_firth_design_cpp(cbind(1, fit_x), fit_y,
                                                               rep(1, nrow(fit_x)), 50L, 5, 1e-8)
  results$predict_biv_surface_esm_cpp <- fastesm:::predict_biv_surface_esm_cpp(
    prediction_vars, list(firth, ppm, qda), rep(pair_v1, 3L), rep(pair_v2, 3L),
    rep(pair_weights, 3L), pair_thresholds,
    return_sd = TRUE, return_pair_mat = TRUE, n_threads = n_threads
  )
  results$fit_biv_glm_batch_cpp <- fit_beta
  results$predict_biv_glm_esm_cpp <- fastesm:::predict_biv_glm_esm_cpp(
    var_mats = prediction_vars,
    beta_mat = fit_beta,
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    poly = 1L,
    inter = FALSE,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )

  # Trace: fastesm/src/biv_engines.cpp:572-654; compiled-field layout follows
  # R/biv_engines.R:.fesm_compile_biv_gam and .fesm_compile_biv_ann.
  smooth_payload <- list(
    knots = c(-1, 0, 1),
    inv_h = c(1, 1, 1, 1),
    c0 = rep(0.1, 4L),
    c1 = numeric(4L),
    c2 = numeric(4L),
    c3 = numeric(4L)
  )
  gam_payload <- list(intercept = 0.05, s1 = smooth_payload, s2 = smooth_payload)
  ann_payload <- list(
    H = 1L,
    skip = FALSE,
    linout = FALSE,
    b2 = 0.05,
    ws1 = 0,
    ws2 = 0,
    b1 = 0.1,
    w11 = 0.2,
    w12 = -0.1,
    w2 = 0.3
  )
  results$predict_biv_gam_esm_cpp <- fastesm:::predict_biv_gam_esm_cpp(
    var_mats = prediction_vars,
    compiled_gams = list(gam_payload),
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )
  results$predict_biv_ann_esm_cpp <- fastesm:::predict_biv_ann_esm_cpp(
    var_mats = prediction_vars,
    compiled_anns = list(ann_payload),
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )

  # Trace: fastesm/src/biv_engines.cpp:661-849; fallback tree shape mirrors
  # tests/testthat/test-audit-remediation-v070.R:118-130.
  gbm_tree <- list(
    c(0L, -1L, -1L),
    c(0.5, -0.25, 0.25),
    c(1L, -1L, -1L),
    c(2L, -1L, -1L)
  )
  compiled_gbm <- fastesm:::compile_biv_gbm_cpp(
    trees = list(gbm_tree),
    initF = 0,
    n_trees = 1L,
    max_grid_cells = 100
  )
  results$compile_biv_gbm_cpp <- compiled_gbm
  results$predict_biv_gbm_esm_cpp <- fastesm:::predict_biv_gbm_esm_cpp(
    var_mats = prediction_vars,
    compiled_gbms = list(compiled_gbm),
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )

  # Trace: fastesm/src/biv_engines.cpp:857-932 and R/biv_engines.R:217-278.
  maxnet_payload <- list(
    clamp = TRUE,
    out_type = 1L,
    alpha = 0,
    entropy = 0,
    vmin0 = -2,
    vmax0 = 2,
    vmin1 = -2,
    vmax1 = 2,
    ftype = c(0L, 1L),
    fvar = c(0L, 1L),
    beta = c(0.2, -0.1),
    p1 = c(0, 0),
    p2 = c(0, 0),
    fmin = c(-2, 0),
    fmax = c(2, 4)
  )
  results$predict_biv_maxnet_esm_cpp <- fastesm:::predict_biv_maxnet_esm_cpp(
    var_mats = prediction_vars,
    compiled_maxnets = list(maxnet_payload),
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )

  # Trace: fastesm/src/biv_engines.cpp:906-932; SRE bounds follow
  # R/biv_engines.R:548-565.
  sre_bounds <- matrix(c(-1, 1, -1, 1), nrow = 1L, ncol = 4L)
  results$predict_biv_sre_esm_cpp <- fastesm:::predict_biv_sre_esm_cpp(
    var_mats = prediction_vars,
    bounds = sre_bounds,
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )

  # Trace: fastesm/src/biv_engines.cpp:1015-1074; baseline shapes are in
  # tests/testthat/test-biv-engines-v070.R:71-170.
  mars_payload <- list(
    coefficients = c(0.1, 0.2),
    direction = c(0, 2, 0, 0),
    cut = c(0, 0, 0, 0)
  )
  svm_payload <- list(
    sv = c(0, 0),
    coef = 1,
    center = c(0, 0),
    scale = c(1, 1),
    sigma = 0.5,
    offset = 0,
    A = 1,
    B = 0
  )
  results$predict_biv_mars_esm_cpp <- fastesm:::predict_biv_mars_esm_cpp(
    var_mats = prediction_vars,
    compiled_list = list(mars_payload),
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )
  results$predict_biv_svm_esm_cpp <- fastesm:::predict_biv_svm_esm_cpp(
    var_mats = prediction_vars,
    compiled_list = list(svm_payload),
    v1_idx0 = pair_v1,
    v2_idx0 = pair_v2,
    weights = pair_weights,
    pair_thresholds = pair_thresholds,
    agg_mode = 0L,
    return_sd = TRUE,
    return_pair_mat = TRUE,
    n_threads = n_threads
  )

  ##============================================================================##
  ## Hardware metadata, Shape/AOA and spatial distances ----
  ##============================================================================##

  # Trace: fastesm/src/fastesm_core.cpp:291-298 and fastesm_v03.cpp:269-290.
  # These two entries intentionally retain raw host metadata; cross-platform
  # equality is not asserted by the fixture consumer.
  results$fastesm_has_openmp_cpp <- fastesm:::fastesm_has_openmp_cpp()
  results$shape_kdtree_cpp <- fastesm:::shape_kdtree_cpp(
    cal_z = cal_mat,
    proj_z = proj_mat,
    base_stand = 1,
    n_threads = n_threads
  )
  train_w <- cal_mat
  state_mat <- matrix(
    c(1L, 0L, 1L, 0L,
      0L, 1L, 0L, 1L),
    nrow = 4L,
    ncol = 2L
  )
  aoa_stats <- fastesm:::aoa_train_stats_cpp(
    train_w = train_w,
    state_mat = state_mat,
    use_cv = TRUE,
    n_threads = n_threads
  )
  results$aoa_train_stats_cpp <- aoa_stats
  results$aoa_kdtree_query_cpp <- fastesm:::aoa_kdtree_query_cpp(
    train_w = train_w,
    query_w = proj_mat,
    d_bar = aoa_stats$d_bar,
    threshold_di = 1,
    compute_lpd = TRUE,
    n_threads = n_threads
  )
  results$thin_points_cpp <- fastesm:::thin_points_cpp(
    x = c(0, 0.5, 2),
    y = c(0, 0.5, 2),
    min_dist_m = 1,
    is_lonlat = FALSE,
    order_idx = c(1L, 2L, 3L)
  )
  results$min_dist_to_set_cpp <- fastesm:::min_dist_to_set_cpp(
    qx = c(0, 2),
    qy = c(0, 2),
    rx = c(0, 1),
    ry = c(0, 1),
    is_lonlat = FALSE,
    n_threads = n_threads
  )

  ##============================================================================##
  ## Cube allocation, writing, merge and readback ----
  ##============================================================================##

  # Trace: fastesm/src/fastesm_core.cpp:743-963; binary paths are scoped and
  # deliberately omitted from the returned payload.
  fixture_tmp <- tempfile("cycle1_fastesm_kernels_")
  dir.create(fixture_tmp, recursive = FALSE, showWarnings = FALSE)
  on.exit(unlink(fixture_tmp, recursive = TRUE, force = TRUE), add = TRUE)
  read_raw <- function(path) {
    file_size <- file.info(path)$size
    readBin(path, what = "raw", n = as.integer(file_size))
  }
  shard_one <- fastesm:::cube_alloc_shard_cpp(8.0)
  results$cube_alloc_shard_cpp <- shard_one
  shard_one <- fastesm:::cube_fill_shard_chunk_cpp(
    shard_raw = shard_one,
    bin_chunk = c(1L, 0L, 1L, 0L, 0L, 1L, 0L, 0L),
    cell_offset_0 = 0.0
  )
  results$cube_fill_shard_chunk_cpp <- shard_one
  shard_two <- fastesm:::cube_fill_shard_chunk_cpp(
    shard_raw = fastesm:::cube_alloc_shard_cpp(8.0),
    bin_chunk = c(0L, 1L, 1L, 0L, 0L, 0L, 1L, 0L),
    cell_offset_0 = 0.0
  )
  shard_one_path <- file.path(fixture_tmp, "shard_one.bin")
  shard_two_path <- file.path(fixture_tmp, "shard_two.bin")
  merged_path <- file.path(fixture_tmp, "merged.bin")
  fastesm:::cube_write_raw_cpp(shard_one_path, shard_one)
  results$cube_write_raw_cpp <- read_raw(shard_one_path)
  fastesm:::cube_write_raw_cpp(shard_two_path, shard_two)
  fastesm:::cube_merge_shards_cpp(
    shard_paths = c(shard_one_path, shard_two_path),
    out_path = merged_path,
    n_valid_cells = 8.0,
    block_words = 1L
  )
  results$cube_merge_shards_cpp <- read_raw(merged_path)
  results$cube_read_species_cpp <- fastesm:::cube_read_species_cpp(
    bin_path = merged_path,
    n_valid_cells = 8.0,
    n_species = 2L,
    sp_idx_1based = c(1L, 2L)
  )
  results$cube_richness_cpp <- fastesm:::cube_richness_cpp(
    bin_path = merged_path,
    n_valid_cells = 8.0,
    n_species = 2L,
    sp_idx_1based = NULL
  )

  ##============================================================================##
  ## Folds, KDE, OBR and raster dispersal kernels ----
  ##============================================================================##

  # Trace: fastesm/src/fastesm_v02.cpp:261-338; two valid candidate fold
  # columns ensure every training row has an out-of-fold comparison set.
  candidate_folds <- matrix(
    c(1L, 1L, 2L, 2L,
      1L, 2L, 1L, 2L),
    nrow = 4L,
    ncol = 2L
  )
  results$knndm_score_candidates_cpp <- fastesm:::knndm_score_candidates_cpp(
    tr_x = c(0, 1, 0, 1),
    tr_y = c(0, 0, 1, 1),
    pred_x = c(0.25, 0.75),
    pred_y = c(0.25, 0.75),
    cand_folds = candidate_folds,
    is_lonlat = FALSE,
    n_threads = n_threads
  )
  results$kde_bias_cpp <- fastesm:::kde_bias_cpp(
    qx = c(0, 0.5),
    qy = c(0, 0.5),
    ox = c(0, 1),
    oy = c(0, 1),
    bw_m = 1,
    is_lonlat = FALSE,
    n_threads = n_threads
  )
  results$msdm_obr_patches_cpp <- fastesm:::msdm_obr_patches_cpp(
    bin_rowmajor = c(1L, 1L, 0L, 0L, 1L, 0L),
    pres_cells_1based = 1L,
    H = 2L,
    W = 3L
  )
  results$dispersal_step_edt_cpp <- fastesm:::dispersal_step_edt_cpp(
    slices_mat = matrix(
      c(1L, 0L, 0L, 0L,
        0L, 1L, 0L, 0L),
      nrow = 4L,
      ncol = 2L
    ),
    H = 2L,
    W = 2L,
    dx_row_m = c(1, 1),
    dy_m = 1,
    max_dist_m_steps = 2,
    n_threads = n_threads
  )

  ##============================================================================##
  ## Niche, novelty, and external-pointer semantic payloads ----
  ##============================================================================##

  # Trace: fastesm/src/fastesm_v02.cpp:553-771 and fastesm_v04.cpp:1164-1488;
  # positive compact backgrounds keep both density payloads valid.
  occ1_x <- c(0.2, 0.3, 0.4)
  occ1_y <- c(0.2, 0.3, 0.4)
  occ2_x <- c(0.6, 0.7, 0.8)
  occ2_y <- c(0.6, 0.7, 0.8)
  bg1_x <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  bg1_y <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  bg2_x <- c(0.2, 0.4, 0.6, 0.8, 0.9)
  bg2_y <- c(0.2, 0.4, 0.6, 0.8, 0.9)
  results$niche_overlap_perm_cpp <- fastesm:::niche_overlap_perm_cpp(
    occ1_x = occ1_x,
    occ1_y = occ1_y,
    occ2_x = occ2_x,
    occ2_y = occ2_y,
    bg1_x = bg1_x,
    bg1_y = bg1_y,
    bg2_x = bg2_x,
    bg2_y = bg2_y,
    xmin = 0,
    xmax = 1,
    ymin = 0,
    ymax = 1,
    R = 5L,
    bw_x = 0.2,
    bw_y = 0.2,
    n_perm = 3L,
    seed = 11L,
    n_threads = n_threads,
    use_ecospat_href = FALSE,
    ecospat_exact_thresh = FALSE
  )
  results$fastesm_simd_info_cpp <- fastesm:::fastesm_simd_info_cpp()
  results$kde_bias_grid_fast_cpp <- fastesm:::kde_bias_grid_fast_cpp(
    ox = c(0.25, 0.75),
    oy = c(0.25, 0.75),
    H = 2L,
    W = 3L,
    xmin = 0,
    xmax = 1,
    ymin = 0,
    ymax = 1,
    dx_row_m = c(0.5, 0.5),
    dy_m = 0.5,
    bw_m = 0.5,
    valid_mask = rep(TRUE, 6L),
    n_threads = n_threads
  )
  results$kde_bias_bucket_exact_cpp <- fastesm:::kde_bias_bucket_exact_cpp(
    qx = c(0, 0.5),
    qy = c(0, 0.5),
    ox = c(0, 1),
    oy = c(0, 1),
    bw_m = 1,
    is_lonlat = FALSE,
    n_threads = n_threads
  )

  shape_xptr <- fastesm:::build_shape_xptr_cpp(cal_mat)
  shape_xptr_valid <- fastesm:::shape_xptr_valid_cpp(shape_xptr)
  results$build_shape_xptr_cpp <- shape_xptr_valid
  results$shape_xptr_valid_cpp <- fastesm:::shape_xptr_valid_cpp(shape_xptr)
  scenario_vars <- list(
    matrix(c(0, 1, 0.5, 1, 0, 0.5), nrow = 3L, ncol = 2L),
    matrix(c(1, 0, 0.5, 0, 1, 0.5), nrow = 3L, ncol = 2L)
  )
  results$shape_query_xptr_list_cpp <- fastesm:::shape_query_xptr_list_cpp(
    xp = shape_xptr,
    var_mats = scenario_vars,
    unique_sc_0 = c(0L, 1L),
    n_threads = n_threads
  )
  # The constructor hash records a query through its pointer, not only validity.
  results$build_shape_xptr_cpp <- results$shape_query_xptr_list_cpp
  results$mess_exdet_cpp <- fastesm:::mess_exdet_cpp(
    cal_mat = cal_mat,
    proj_mat = proj_mat,
    sigma_inv = diag(2),
    chol_inv = diag(2),
    cal_mean = c(0.5, 0.5),
    d2_max = 10,
    n_threads = n_threads
  )
  results$niche_matrix_cpp <- fastesm:::niche_matrix_cpp(
    sp_pc1 = list(c(0.2, 0.3, 0.4), c(0.6, 0.7, 0.8)),
    sp_pc2 = list(c(0.2, 0.3, 0.4), c(0.6, 0.7, 0.8)),
    bg_x = bg1_x,
    bg_y = bg1_y,
    xmin = 0,
    xmax = 1,
    ymin = 0,
    ymax = 1,
    R = 5L,
    bw_x = 0.2,
    bw_y = 0.2,
    n_threads = n_threads,
    use_ecospat_href = FALSE
  )
  results$msdm_priori_cpp <- fastesm:::msdm_priori_cpp(
    qx = c(0, 0.5),
    qy = c(0, 0.5),
    px = c(0, 1),
    py = c(0, 1),
    method_code = 2L,
    is_lonlat = FALSE,
    sigma_m = 1,
    n_threads = n_threads,
    coord_scale_m = 1
  )

  ##============================================================================##
  ## Clustering, regularised GLM, PERMANOVA, CENFA and dispersal ----
  ##============================================================================##

  # Trace: fastesm/src/fastesm_v04.cpp:142-564, 572-880, and 889-1157;
  # elastic-net and PERMANOVA dimensions match their native guards.
  results$fast_kmeans_cpp <- fastesm:::fast_kmeans_cpp(
    X = matrix(c(0, 0, 1, 1, 0, 1, 1, 0), nrow = 4L, ncol = 2L),
    K = 2L,
    max_iter = 5L,
    seed = 17L,
    n_threads = n_threads
  )
  results$elastic_net_binomial_cpp <- fastesm:::elastic_net_binomial_cpp(
    X_std = matrix(c(-1, 0, 1, -1, 0, 1), nrow = 3L, ncol = 2L),
    y01 = c(0, 1, 1),
    sample_w = rep(1, 3L),
    alpha = 0.5,
    lambda_seq = 0.1,
    max_iter = 25L,
    tol = 1e-6
  )
  results$proc_enm_cpp <- fastesm:::proc_enm_cpp(
    bg_pred = c(0.1, 0.2, 0.3, 0.4),
    test_pred = c(0.15, 0.25, 0.35, 0.45),
    omission_E = 0.05,
    sample_prop = 0.75,
    n_iter = 5L,
    seed = 17L,
    n_threads = n_threads,
    replace = TRUE
  )
  results$mahalanobis_permanova_cpp <- fastesm:::mahalanobis_permanova_cpp(
    Z_white = matrix(c(-1, -0.5, 0.5, 1, -1, -0.5, 0.5, 1), nrow = 4L, ncol = 2L),
    is_pres = c(0L, 0L, 1L, 1L),
    n_perm = 5L,
    seed = 17L,
    n_threads = n_threads
  )

  x_cur <- matrix(c(0, 1, 2, 3, 3, 2, 1, 0), nrow = 4L, ncol = 2L)
  x_fut <- x_cur + 0.5
  cenfa_stats <- fastesm:::cenfa_cov_stats_cpp(
    X_cur = x_cur,
    sp_weights = c(1, 2, 1, 1),
    X_fut_opt = x_fut,
    n_threads = n_threads
  )
  results$cenfa_cov_stats_cpp <- cenfa_stats
  results$cenfa_project_maps_cpp <- fastesm:::cenfa_project_maps_cpp(
    X_cur = x_cur,
    mu_g = cenfa_stats$mu_g,
    sd_g = cenfa_stats$sd_g,
    m_std = cenfa_stats$m_std,
    s_factor = c(1, 1),
    X_fut_opt = x_fut,
    d_factor = c(1, 1),
    vuln_method = 1L,
    vuln_w = c(1, 1),
    n_threads = n_threads
  )

  exposure_rows <- rep_len(seq_len(nrow(x_cur)), 2051L)
  results$niche_exposure_cpp <- getFromNamespace("niche_exposure_cpp", "fastesm")(
    X_cur = x_cur[exposure_rows, , drop = FALSE],
    X_fut = x_fut[exposure_rows, , drop = FALSE],
    mu = colMeans(x_cur), R_chol = diag(ncol(x_cur)),
    boundary_Bq = 0.25, n_threads = n_threads
  )

  results$niche_humboldt_cpp <- fastesm:::niche_humboldt_cpp(
    occ1_x = occ1_x,
    occ1_y = occ1_y,
    occ2_x = occ2_x,
    occ2_y = occ2_y,
    bg1_x = bg1_x,
    bg1_y = bg1_y,
    bg2_x = bg2_x,
    bg2_y = bg2_y,
    xmin = 0,
    xmax = 1,
    ymin = 0,
    ymax = 1,
    R = 5L,
    bw_x = 0.2,
    bw_y = 0.2,
    isopleth_prob = 0.9,
    margin_cells = 1L,
    n_perm = 3L,
    seed = 11L,
    n_threads = n_threads,
    use_ecospat_href = FALSE
  )

  # Trace: fastesm/src/fastesm_v04.cpp:1498-1794; all cells are finite and
  # suitable, so the length-one kernel gives a compact valid MigClim route.
  results$simulate_dispersal_ca_cpp <- fastesm:::simulate_dispersal_ca_cpp(
    init_occ = c(1L, 0L, 0L, 0L),
    suit_steps = matrix(rep(1, 4L), nrow = 4L, ncol = 1L),
    barrier_grid = integer(4L),
    H = 2L,
    W = 2L,
    engine_code = 0L,
    disp_kernel = 1,
    ldd_freq = 0,
    ldd_min_cells = 2L,
    ldd_max_cells = 10L,
    ini_mat_age = 1L,
    full_mat_age = 1L,
    moore_p_exp = 1,
    steps_per_period = 1L,
    n_reps = 3L,
    seed = 11L,
    n_threads = n_threads,
    moore_p_extinct = 0,
    moore_p_corner = 0.7071067811865475
  )

  # Cycle2 exact explanations: pointer entries record semantic results, not addresses.
  explanation_model <- list(beta = c(0.1, 0.4, -0.2), poly = 1L, inter = FALSE)
  explanation_weights <- c(1, 2, 1, 3)
  counts <- fastesm:::fesm_background_counts_cpp(explanation_weights, 4L, 19L)
  pointer <- fastesm:::fesm_prepare_shapley_cpp("glm", explanation_model,
    cal_mat, explanation_weights, counts, FALSE)
  explanation <- fastesm:::fesm_query_shapley_cpp(pointer, proj_mat, TRUE, n_threads)
  results$fesm_background_counts_cpp <- counts
  results$fesm_prepare_shapley_cpp <- list(pointer_type = typeof(pointer), baseline = explanation$baseline)
  results$fesm_query_shapley_cpp <- explanation
  results$fesm_predict_pair_cpp <- fastesm:::fesm_predict_pair_cpp("glm",
    explanation_model, proj_mat, FALSE, n_threads)

  fastesm:::fesm_enable_conditional_cpp(pointer, 1.0)
  conditional <- fastesm:::fesm_query_conditional_cpp(pointer, proj_mat, TRUE, 2L, 2L, FALSE, n_threads)
  results$fesm_enable_conditional_cpp <- list(enabled = TRUE, baseline = conditional$baseline)
  results$fesm_query_conditional_cpp <- conditional
  axis_pointer <- fastesm:::fesm_prepare_conditional_axis_cpp(cal_mat[, 1L], FALSE,
    explanation_weights, counts, 1.0)
  support <- fastesm:::fesm_query_conditional_axis_cpp(axis_pointer, 0.25, 2L, 2L, FALSE)
  results$fesm_prepare_conditional_axis_cpp <- list(pointer_type = typeof(axis_pointer), ess = support$ess)
  results$fesm_query_conditional_axis_cpp <- support
  ale <- fastesm:::fesm_ale_pair_cpp("glm", explanation_model, cal_mat[, 1L], cal_mat[, 2L],
    explanation_weights, c(0, 0.5, 1), c(0, 0.5, 1), 2L, 0L, n_threads, FALSE, FALSE)
  results$fesm_ale_pair_cpp <- ale
  results$fesm_ale_differences_cpp <- fastesm:::fesm_ale_differences_cpp(
    cal_mat[, 1L], cal_mat[, 2L], explanation_weights, c(0, 0.5, 1), c(0, 0.5, 1),
    as.numeric(ale$local_effect), 2L, 0L, FALSE)

  # Cycle3 F4: per-cell QR raster variance partitioning kernel
  vp_des <- expand.grid(
    gcm = factor(c("G1", "G2")),
    ssp = factor(c("S1", "S2")),
    pair = factor(c("P1", "P2"))
  )
  vp_X <- stats::model.matrix(~ gcm + ssp + pair, data = vp_des)
  vp_qf <- qr.Q(qr(vp_X))
  vp_asg <- as.integer(attr(vp_X, "assign"))
  vp_qblocks <- lapply(1:3, function(k) {
    qb <- qr.Q(qr(vp_X[, vp_asg != k, drop = FALSE]))
    rem <- vp_X[, vp_asg == k, drop = FALSE]
    rem <- rem - qb %*% crossprod(qb, rem)
    qr.Q(qr(rem))[, 1L, drop = FALSE]
  })
  vp_qt <- do.call(cbind, vp_qblocks)
  vp_Y <- matrix(
    c(0.2, 0.5, 0.3, 0.6, 0.4, 0.8, 0.5, 0.9,
      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5,
      0.1, 0.4, 0.7, 0.2, 0.6, 0.9, 0.3, 0.8,
      0.9, 0.3, 0.8, 0.2, 0.7, 0.1, 0.6, 0.4),
    nrow = 4L, ncol = 8L, byrow = TRUE
  )
  results$varpart_raster_chunk_cpp <- fastesm:::varpart_raster_chunk_cpp(
    Y = vp_Y,
    Q_full = vp_qf,
    Q_terms = vp_qt,
    term_col_start = c(0L, 1L, 2L),
    term_col_len = c(1L, 1L, 1L),
    C_inv = matrix(0.0, 0L, 0L),
    method_code = 0L,
    na_action_code = 0L,
    var_tol = 1e-24,
    X_full = matrix(0.0, 0L, 0L),
    x_assign = integer(0),
    m0_mask = matrix(0L, 0L, 0L),
    Z_all = matrix(0.0, 0L, 0L),
    z_col_start = integer(0),
    z_col_len = integer(0),
    n_threads = n_threads
  )

  # v1.1.0 kernels: mixed-type Gower Shape & 8-neighbour patch labeller
  g_cal_n <- matrix(c(0.0, 0.5, 1.0, 2.0, 4.0, 6.0), nrow = 3L, ncol = 2L)
  g_prj_n <- matrix(c(0.25, 1.5, 3.0, 7.0), nrow = 2L, ncol = 2L)
  g_cal_c <- matrix(c(1L, 1L, 2L), nrow = 3L, ncol = 1L)
  g_prj_c <- matrix(c(1L, -1L), nrow = 2L, ncol = 1L)
  g_base <- fastesm:::gower_base_stand_cpp(
    cal_num = g_cal_n,
    cal_cat = g_cal_c,
    inv_range = c(1.0, 0.25),
    is_const_num = c(FALSE, FALSE),
    max_n = 2000L,
    n_threads = n_threads
  )
  results$gower_base_stand_cpp <- g_base
  results$shape_gower_cpp <- fastesm:::shape_gower_cpp(
    cal_num = g_cal_n,
    proj_num = g_prj_n,
    cal_cat = g_cal_c,
    proj_cat = g_prj_c,
    inv_range = c(1.0, 0.25),
    is_const_num = c(FALSE, FALSE),
    const_vals = c(0.0, 0.0),
    base_stand = g_base,
    unseen_inf = FALSE,
    n_threads = n_threads
  )
  results$msdm_label_patches_cpp <- fastesm:::msdm_label_patches_cpp(
    bin_rowmajor = c(1L, 1L, 0L, 0L, 1L, 0L),
    H = 2L,
    W = 3L
  )

  # v2.0.0 retained null-suite kernels (geo + rangebreak + ellipsoid; MSR/NLMR/fauxcurrence moved to fastnulls)
  results$geo_dist_predict_cpp <- fastesm:::geo_dist_predict_cpp(
    tr_x = c(0, 1000, 2000), tr_y = c(0, 1000, 0),
    q_x = c(500, 1500), q_y = c(500, 500),
    scale = 1000.0, is_lonlat = FALSE, earth_radius_m = 6378137.0, n_threads = n_threads
  )
  results$geo_idw_predict_cpp <- fastesm:::geo_idw_predict_cpp(
    tr_x = c(0, 1000, 2000, 3000), tr_y = c(0, 1000, 0, 1000),
    tr_y_bin = c(1L, 1L, 0L, 0L), q_x = c(500, 2500), q_y = c(500, 500),
    idp = 2.0, max_nbrs = 0L, is_lonlat = FALSE, earth_radius_m = 6378137.0, n_threads = n_threads
  )
  rad_c <- fastesm:::geo_circles_radius_cpp(
    tr_x = c(0, 1000, 2000), tr_y = c(0, 1000, 0), is_lonlat = FALSE, earth_radius_m = 6378137.0
  )
  results$geo_circles_radius_cpp <- rad_c
  results$geo_circles_predict_cpp <- fastesm:::geo_circles_predict_cpp(
    tr_x = c(0, 1000, 2000), tr_y = c(0, 1000, 0),
    q_x = c(500, 5000), q_y = c(500, 5000),
    radius_m = rad_c, is_lonlat = FALSE, earth_radius_m = 6378137.0, n_threads = n_threads
  )
  results$geo_convhull_predict_cpp <- fastesm:::geo_convhull_predict_cpp(
    tr_x = c(0, 2000, 1000), tr_y = c(0, 0, 2000),
    q_x = c(1000, 5000), q_y = c(500, 5000), n_threads = n_threads
  )
  results$pwd_sample_cpp <- fastesm:::pwd_sample_cpp(
    fp_x = c(0, 1000), fp_y = c(0, 0),
    fa_x = c(200, 1200, 4000), fa_y = c(0, 0, 0),
    rp_x = c(100, 1100), rp_y = c(0, 0),
    order_1b = c(1L, 2L), tr = 0.5, nearest = TRUE, n_pairs = 1L,
    is_lonlat = FALSE, earth_radius_m = 6378137.0, seed = 13L
  )

  # Rangebreak + Ellipsoid QMC kernels
  results$rangebreak_pca_cpp <- fastesm:::rangebreak_pca_cpp(
    geo_x = c(0, 100, 200, 300, 1000, 1100, 1200, 1300),
    geo_y = c(0, 50, 100, 150, 0, 50, 100, 150),
    pc1 = c(-2, -1.8, -1.5, -1.2, 1.2, 1.5, 1.8, 2.0),
    pc2 = c(0.1, -0.2, 0.3, -0.1, -0.2, 0.2, -0.1, 0.3),
    n1 = 4L, n2 = 4L, n_rib = 0L,
    bg_pc1 = seq(-2.5, 2.5, length.out = 25L),
    bg_pc2 = seq(-1.0, 1.0, length.out = 25L),
    type_code = 0L, ribbon_width = 0.2, width_is_frac = TRUE,
    min_group_n = 2L, max_attempts = 20L, grid_res = 20L,
    bw_x = 0.5, bw_y = 0.5, is_lonlat = FALSE, n_rep = 3L,
    seed = 29L, n_threads = n_threads
  )
  Z_ell1 <- matrix(c(0, 1, -1, 0.5, -0.5, 0.2, 0.1, -0.3, 0.4, -0.2, 0.5, -0.4), nrow = 6L, ncol = 2L)
  Z_ell2 <- Z_ell1 + 0.3
  ef1 <- fastesm:::ellipsoid_fit_cpp(Z_ell1, method_code = 0L, h_size = 4L, q_chi2 = 5.991,
                                     mcd_c_alpha = 1.0, n_subsets = 20L, seed = 31L)
  results$ellipsoid_fit_cpp <- ef1
  results$ellipsoid_overlap_qmc_cpp <- fastesm:::ellipsoid_overlap_qmc_cpp(
    mu1 = ef1$center, cov1 = ef1$cov, mu2 = ef1$center + c(0.2, 0.2), cov2 = ef1$cov,
    q_chi2 = 5.991, n_qmc = 256L, r_scr = 4L, seed = 37L, n_threads = n_threads
  )

  # Deterministic compiled kernels
  cv_state <- matrix(c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L,
                       2L, 2L, 2L, 2L, 1L, 1L, 1L, 1L), nrow = 8L, ncol = 2L)
  results$fit_cv_biv_glm_cpp <- fastesm:::fit_cv_biv_glm_cpp(
    X = fit_x, y = fit_y, state_mat = cv_state,
    v1_idx0 = 0L, v2_idx0 = 1L,
    class_balance_code = 0L, poly = 1L, inter = FALSE,
    max_iter = 50L, tol = 1e-12, ridge = 0.0,
    return_split_te = TRUE, keep_split_preds = TRUE,
    eval_X = NULL, n_threads = n_threads
  )
  results$fit_cv_biv_sre_cpp <- fastesm:::fit_cv_biv_sre_cpp(
    X = fit_x, y = fit_y, state_mat = cv_state,
    v1_idx0 = 0L, v2_idx0 = 1L,
    quant = 0.025, return_split_te = TRUE, keep_split_preds = TRUE,
    eval_X = NULL, n_threads = n_threads
  )
  results$weighted_row_mean_na_cpp <- fastesm:::weighted_row_mean_na_cpp(
    M = matrix(c(0.2, NA_real_, 0.8, 0.4, 0.6, NA_real_), nrow = 3L, ncol = 2L),
    w = c(0.3, 0.7)
  )

  kd_xp <- fastesm:::build_exact_kdtree_xptr_cpp(cal_mat)
  kd_valid <- fastesm:::exact_kdtree_xptr_valid_cpp(kd_xp)
  results$build_exact_kdtree_xptr_cpp <- kd_valid
  results$exact_kdtree_xptr_valid_cpp <- kd_valid
  results$shape_kdtree_xptr_query_cpp <- fastesm:::shape_kdtree_xptr_query_cpp(
    xptr = kd_xp, proj_z = proj_mat, base_stand = 1.0, n_threads = n_threads
  )
  results$aoa_kdtree_xptr_query_cpp <- fastesm:::aoa_kdtree_xptr_query_cpp(
    xptr = kd_xp, query_w = proj_mat, d_bar = 1.0, threshold_di = 0.8,
    compute_lpd = TRUE, n_threads = n_threads
  )

  mi <- fastesm:::host_memory_info_cpp()
  results$host_memory_info_cpp <- list(
    is_list = is.list(mi),
    has_avail = is.logical(mi$available) && length(mi$available) == 1L && !is.na(mi$available),
    has_backend = is.character(mi$backend) && length(mi$backend) == 1L && nzchar(mi$backend)
  )

  mm_mat <- matrix(as.double(seq_len(24L)) / 3.0, nrow = 6L, ncol = 4L)
  mm_path <- tempfile(pattern = "fesm_kc_", fileext = ".fesm_mmap")
  mm_meta <- fastesm:::mmap_matrix_create_cpp(mm_mat, mm_path)
  on.exit({
    try(fastesm:::mmap_matrix_unmap_cpp(mm_meta$map_id), silent = TRUE)
    try(fastesm:::mmap_matrix_close_master_cpp(mm_meta$map_id), silent = TRUE)
    try(unlink(mm_path, force = TRUE), silent = TRUE)
  }, add = TRUE)
  mm_xp <- fastesm:::mmap_matrix_open_cpp(mm_meta$map_id, mm_meta$path)
  mm_dim <- fastesm:::mmap_matrix_dim_cpp(mm_xp)
  mm_blk <- fastesm:::mmap_matrix_read_block_cpp(mm_xp, 2L, 3L)
  mm_rows <- fastesm:::mmap_matrix_read_rows_cpp(mm_xp, c(1L, 4L, 6L))
  mm_cols <- fastesm:::mmap_matrix_read_cols_cpp(mm_xp, c(2L, 4L))
  mm_st1 <- fastesm:::mmap_matrix_stats_cpp()
  mm_unmap <- fastesm:::mmap_matrix_unmap_cpp(mm_meta$map_id)
  mm_close <- fastesm:::mmap_matrix_close_master_cpp(mm_meta$map_id)
  try(unlink(mm_path, force = TRUE), silent = TRUE)
  mm_st2 <- fastesm:::mmap_matrix_stats_cpp()
  results$mmap_matrix_create_cpp <- list(nrow = mm_meta$nrow, ncol = mm_meta$ncol, bytes = mm_meta$bytes)
  results$mmap_matrix_open_cpp <- mm_dim
  results$mmap_matrix_dim_cpp <- mm_dim
  results$mmap_matrix_read_block_cpp <- mm_blk
  results$mmap_matrix_read_rows_cpp <- mm_rows
  results$mmap_matrix_read_cols_cpp <- mm_cols
  results$mmap_matrix_unmap_cpp <- mm_unmap
  results$mmap_matrix_close_master_cpp <- mm_close
  results$mmap_matrix_stats_cpp <- list(
    open_mapped = mm_st1$n_worker_mapped >= 1L,
    open_owners = mm_st1$n_master_open >= 1L,
    closed_zero = mm_st2$n_worker_mapped == 0L && mm_st2$n_master_open == 0L
  )

  results
}
