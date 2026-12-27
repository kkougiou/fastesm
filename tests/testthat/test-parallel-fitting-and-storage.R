# Parallel fitting, shared memory and predictor extraction.

test_that("pre-sized OpenMP batch GLM and SRE CV (with split cache & inactive split) are 1T == 2T bit-identical", {
  set.seed(20261209L)
  n <- 90L
  X <- cbind(
    x1 = stats::rnorm(n),
    x2 = stats::rnorm(n, 1, 1.2),
    x3 = stats::rnorm(n, -0.5, 0.9),
    x4 = stats::rnorm(n, 2, 1.5)
  )
  y <- as.double(stats::plogis(0.9 * X[, 1L] - 0.7 * X[, 2L] + 0.3 * X[, 3L]) > stats::runif(n))
  # 4 splits (1 inactive split with all-training/no-test rows) x 6 pairs = 24 > OMP thresholds (4 and 8)
  st <- matrix(1L, nrow = n, ncol = 4L)
  st[seq(1L, n, by = 3L), 1L] <- 0L
  st[seq(2L, n, by = 3L), 2L] <- 0L
  st[seq(3L, n, by = 3L), 3L] <- 0L
  # split 4 has zero test rows -> sp.active == FALSE
  pairs <- utils::combn(seq_len(ncol(X)), 2L)
  v1 <- as.integer(pairs[1L, ] - 1L)
  v2 <- as.integer(pairs[2L, ] - 1L)
  X_ev <- X + 0.25

  g1 <- fastesm:::fit_cv_biv_glm_cpp(X, y, st, v1, v2, 0L, 2L, TRUE, 50L, 1e-12, 0.0, TRUE, TRUE, X_ev, 1L)
  g2 <- fastesm:::fit_cv_biv_glm_cpp(X, y, st, v1, v2, 0L, 2L, TRUE, 50L, 1e-12, 0.0, TRUE, TRUE, X_ev, 2L)
  expect_identical(g1, g2)
  expect_null(g1$split_te_preds[[4L]])
  expect_true(all(is.finite(g1$oof_mat)))

  s1 <- fastesm:::fit_cv_biv_sre_cpp(X, y, st, v1, v2, 0.025, TRUE, TRUE, X_ev, 1L)
  s2 <- fastesm:::fit_cv_biv_sre_cpp(X, y, st, v1, v2, 0.025, TRUE, TRUE, X_ev, 2L)
  expect_identical(s1, s2)
  expect_null(s1$split_te_preds[[4L]])
  expect_true(all(is.finite(s1$oof_mat)))
})

test_that("SharedMmapMatrix backing files always reside inside normalizePath(tempdir()), even when esm_run_study(..., temp_dir = custom_dir)", {
  td_root <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
  norm_cmp <- function(p) {
    p2 <- sub("/+$", "", normalizePath(p, winslash = "/", mustWork = FALSE))
    if (identical(.Platform$OS.type, "windows")) tolower(p2) else p2
  }
  is_inside_tempdir <- function(p) {
    pc <- norm_cmp(p)
    tc <- norm_cmp(td_root)
    identical(pc, tc) || startsWith(pc, paste0(tc, "/"))
  }

  # 1. Direct helpers refuse caller paths outside tempdir() (including '..' traversal) and never create them
  outside_dir <- file.path(dirname(td_root), paste0("fesm_gb03_outside_", Sys.getpid()))
  dotdot_dir  <- file.path(td_root, "..", paste0("fesm_gb03_dotdot_", Sys.getpid()))
  m <- matrix(as.double(1:24), nrow = 6L, ncol = 4L)

  b1 <- fastesm:::.fesm_mmap_bundle_create(list(v1 = m), temp_dir = outside_dir, threshold_bytes = 0)
  on.exit(fastesm:::.fesm_mmap_bundle_release(b1), add = TRUE)
  expect_true(b1$is_mmap)
  expect_false(dir.exists(outside_dir))
  expect_true(all(vapply(b1$paths, is_inside_tempdir, logical(1))))
  expect_true(fastesm:::.fesm_mmap_bundle_release(b1))
  b1 <- NULL

  b2 <- fastesm:::.fesm_mmap_bundle_create(list(v1 = m), temp_dir = dotdot_dir, threshold_bytes = 0)
  on.exit(fastesm:::.fesm_mmap_bundle_release(b2), add = TRUE)
  expect_true(b2$is_mmap)
  expect_false(dir.exists(normalizePath(dotdot_dir, winslash = "/", mustWork = FALSE)))
  expect_true(all(vapply(b2$paths, is_inside_tempdir, logical(1))))
  expect_true(fastesm:::.fesm_mmap_bundle_release(b2))
  b2 <- NULL

  # 2. esm_run_study(..., temp_dir = custom_dir) keeps SharedMmapMatrix in tempdir(), never in custom_dir
  skip_if_not_installed("terra")
  set.seed(20261210L)
  r <- terra::rast(nrows = 8L, ncols = 8L, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000, crs = "EPSG:3035")
  xy <- terra::crds(r)
  r_cur <- c(
    terra::setValues(r, xy[, 1L] / 4000 + stats::rnorm(64L, sd = 0.2)),
    terra::setValues(r, xy[, 2L] / 4000 + stats::rnorm(64L, sd = 0.2))
  )
  names(r_cur) <- c("b1", "b2")
  occ <- data.frame(species = "sp_a", x = xy[1:10, 1L], y = xy[1:10, 2L])

  out_d   <- tempfile("fesm_gb03_out_")
  custom_d <- tempfile("fesm_gb03_custom_terra_")
  dir.create(out_d, recursive = TRUE)
  dir.create(custom_d, recursive = TRUE)
  on.exit(unlink(c(out_d, custom_d), recursive = TRUE, force = TRUE), add = TRUE)

  old_opt <- options(fastesm.mmap_threshold_bytes = 0)
  on.exit(options(old_opt), add = TRUE)

  recorded_paths <- character(0)
  orig_create <- fastesm:::.fesm_mmap_create_matrix
  testthat::local_mocked_bindings(
    .fesm_mmap_create_matrix = function(mat, temp_dir = tempdir(), prefix = "fesm_mm_") {
      d <- orig_create(mat, temp_dir = temp_dir, prefix = prefix)
      recorded_paths <<- c(recorded_paths, d$path)
      d
    },
    .package = "fastesm"
  )

  st <- suppressWarnings(esm_run_study(
    occurrences = occ, env_baseline = r_cur,
    scenarios = list(Current = r_cur),
    out_dir = out_d, baseline = "Current",
    accessible_args = NULL,
    pa_args = list(method = "random", pa_ratio = 2, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.99, vif_max = 50),
    folds_args = list(method = "stratified_kfold", k = 3L),
    fit_args = list(algorithm = "glm"),
    eval_args = list(sfbi_method = "none"),
    filter_args = list(min_auc = 0.0, min_tss = -1.0, min_cbi = -1.0),
    project_args = list(scale = 1.0, chunk_cells = 64L),
    n_workers = 1L, resume = FALSE, temp_dir = custom_d, seed = 17L
  ))
  expect_s3_class(st, "esm_study")
  expect_true(length(recorded_paths) >= 1L)
  expect_true(all(vapply(recorded_paths, is_inside_tempdir, logical(1))))
  custom_cmp <- norm_cmp(custom_d)
  expect_false(any(startsWith(vapply(recorded_paths, norm_cmp, character(1)), paste0(custom_cmp, "/"))))
  expect_length(list.files(custom_d, pattern = "\\.fesm_mmap$"), 0L)
  expect_false(any(file.exists(recorded_paths)))
})

test_that(".fesm_mmap_bundle_release preserves errors, warns & returns FALSE on surviving files, and retries unlink after worker shutdown", {
  # 1. Surviving path + broken cluster: must preserve worker error, warn with surviving path, and return FALSE
  stuck_dir <- tempfile("fesm_gb04_surviving_")
  dir.create(stuck_dir, recursive = TRUE)
  on.exit(unlink(stuck_dir, recursive = TRUE, force = TRUE), add = TRUE)

  bad_bundle <- structure(
    list(is_mmap = TRUE, items = list(), map_ids = "fesm_gb04_fake_id", paths = stuck_dir),
    class = "fesm_mmap_bundle"
  )
  broken_cl <- structure(list(list()), class = c("SOCKcluster", "cluster"))
  warn_msg <- NULL
  res_rel <- withCallingHandlers(
    fastesm:::.fesm_mmap_bundle_release(bad_bundle, cl = broken_cl, stop_cluster = FALSE),
    warning = function(w) {
      warn_msg <<- c(warn_msg, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(res_rel)
  expect_true(length(warn_msg) >= 1L)
  expect_match(paste(warn_msg, collapse = " "), "failed to remove|backing file", ignore.case = TRUE)
  expect_match(paste(warn_msg, collapse = " "), "worker unmap", ignore.case = TRUE)
  expect_match(paste(warn_msg, collapse = " "), basename(stuck_dir), fixed = TRUE)

  # 2. Windows-specific real locked file held open by an exclusive file handle returns FALSE + warns, then cleans up
  if (identical(.Platform$OS.type, "windows")) {
    p_lock <- tempfile("fesm_gb04_locked_", fileext = ".fesm_mmap")
    con_lock <- file(p_lock, open = "wb")
    writeBin(raw(64L), con_lock)
    on.exit({
      try(close(con_lock), silent = TRUE)
      try(unlink(p_lock, force = TRUE), silent = TRUE)
    }, add = TRUE)
    b_lock <- structure(
      list(is_mmap = TRUE, items = list(), map_ids = character(0), paths = p_lock),
      class = "fesm_mmap_bundle"
    )

    w_lock <- NULL
    ok_lock <- withCallingHandlers(
      fastesm:::.fesm_mmap_bundle_release(b_lock, cl = NULL, stop_cluster = FALSE),
      warning = function(w) {
        w_lock <<- c(w_lock, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_false(ok_lock)
    expect_true(file.exists(p_lock))
    expect_match(paste(w_lock, collapse = " "), basename(p_lock), fixed = TRUE)

    close(con_lock)
    expect_true(fastesm:::.fesm_mmap_bundle_release(b_lock, cl = NULL, stop_cluster = FALSE))
    expect_false(file.exists(p_lock))
  }

  # 3. Owned-worker shutdown + post-shutdown unlink retry (NOT_CRAN to keep CRAN check fast)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    m2 <- matrix(as.double(1:64), nrow = 16L, ncol = 4L)
    b_w <- fastesm:::.fesm_mmap_bundle_create(list(v = m2), threshold_bytes = 0)
    p_w <- b_w$paths[1L]
    cl <- parallel::makeCluster(1L)
    stopped <- FALSE
    on.exit({
      if (!stopped) try(parallel::stopCluster(cl), silent = TRUE)
      try(unlink(p_w, force = TRUE), silent = TRUE)
    }, add = TRUE)
    fastesm:::.fesm_init_psock_cluster(cl)
    # Open under an untracked map_id on the worker so pre-shutdown unmap_fn leaves the worker handle open
    parallel::clusterCall(cl, function(fp) {
      asNamespace("fastesm")$mmap_matrix_open_cpp("gb04_untracked_worker_view", fp)
      TRUE
    }, p_w)
    ok_w <- fastesm:::.fesm_mmap_bundle_release(b_w, cl = cl, stop_cluster = TRUE)
    stopped <- TRUE
    expect_true(ok_w)
    expect_false(file.exists(p_w))
  }
})

test_that("mmap_matrix_open_cpp rejects corrupt/overflowing/non-positive dimensions cleanly without leaking handles", {
  skip_if_not(identical(.Platform$endian, "little"))
  make_corrupt_mmap <- function(nr_raw8, nc_raw8, pay_raw8) {
    fp <- tempfile("fesm_gb05_", fileext = ".fesm_mmap")
    u64_zero <- raw(8L)
    u64_64k  <- as.raw(c(0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00))
    hdr <- c(
      charToRaw("FESMMAP1"),
      as.raw(c(0x01, 0x00, 0x00, 0x00)),
      as.raw(c(0x04, 0x03, 0x02, 0x01)),
      nr_raw8,
      nc_raw8,
      u64_64k,
      pay_raw8,
      u64_zero,
      u64_zero
    )
    stopifnot(length(hdr) == 64L)
    con <- file(fp, "wb")
    on.exit(close(con), add = TRUE)
    writeBin(hdr, con)
    writeBin(raw(65536L - 64L), con)
    fp
  }

  u64_0       <- as.raw(c(0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00))
  u64_1       <- as.raw(c(0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00))
  u64_4       <- as.raw(c(0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00))
  u64_2p32    <- as.raw(c(0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00))
  u64_intmax  <- as.raw(c(0xff, 0xff, 0xff, 0x7f, 0x00, 0x00, 0x00, 0x00))
  u64_intmax1 <- as.raw(c(0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x00))
  u64_pay_im1 <- as.raw(c(0x00, 0x00, 0x00, 0x00, 0x04, 0x00, 0x00, 0x00))

  # Case 1: nrow = 2^32, ncol = 2^32, payload_bytes = 0 (64-bit multiplication wrap-around to 0!)
  f1 <- make_corrupt_mmap(u64_2p32, u64_2p32, u64_0)
  # Case 2: nrow = INT_MAX + 1 (0x80000000), ncol = 1
  f2 <- make_corrupt_mmap(u64_intmax1, u64_1, u64_pay_im1)
  # Case 3: nrow = 1, ncol = INT_MAX + 1
  f3 <- make_corrupt_mmap(u64_1, u64_intmax1, u64_pay_im1)
  # Case 4: nrow = 0, ncol = 4, payload_bytes = 0
  f4 <- make_corrupt_mmap(u64_0, u64_4, u64_0)
  # Case 5: nrow = INT_MAX, ncol = INT_MAX (n_elem > R_XLEN_T_MAX and n_elem * 8 overflows uint64_t)
  f5 <- make_corrupt_mmap(u64_intmax, u64_intmax, u64_0)
  files <- c(f1, f2, f3, f4, f5)
  on.exit(unlink(files, force = TRUE), add = TRUE)

  for (i in seq_along(files)) {
    expect_error(
      fastesm:::mmap_matrix_open_cpp(paste0("gb05_bad_", i), files[i]),
      "dimensions|overflow|representable|validation",
      ignore.case = TRUE
    )
    expect_identical(fastesm:::mmap_matrix_stats_cpp()$n_worker_mapped, 0L)
    # File must be cleanly unmapped and removable immediately on Windows
    expect_identical(unlink(files[i], force = TRUE), 0L)
    expect_false(file.exists(files[i]))
  }
})

test_that("maxnet esm_fit provenance$class_balance_effective and ODMAP distinguish downsampled vs none", {
  skip_if_not_installed("maxnet")
  set.seed(20261211L)
  n1 <- 16L; n0 <- 80L
  df <- data.frame(
    x1 = c(stats::rnorm(n1, 1.2, 0.8), stats::rnorm(n0, -0.4, 0.9)),
    x2 = c(stats::rnorm(n1, -1.0, 0.8), stats::rnorm(n0, 0.3, 0.9)),
    x3 = stats::rnorm(n1 + n0)
  )
  y <- c(rep(1L, n1), rep(0L, n0))
  pa <- matrix(TRUE, nrow = n1 + n0, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = seq_len(n1 + n0) * 100.0, y = seq_len(n1 + n0) * 50.0),
    y = y, env_data = df, pa_table = pa,
    n_pres = n1, n_pa_per_rep = n0, n_replicates = 1L,
    provenance = list(stage = "test")
  ), class = "esm_dataset")
  fl <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 3L)

  f_down <- suppressWarnings(esm_fit(
    ds, folds = fl, algorithm = "maxnet", class_balance = "downsampled",
    algo_args = list(classes = "lq"), seed = 11L
  ))
  f_none <- suppressWarnings(esm_fit(
    ds, folds = fl, algorithm = "maxnet", class_balance = "none",
    algo_args = list(classes = "lq"), seed = 11L
  ))

  expect_identical(f_down$provenance$class_balance_effective, "downsampled_presence_background")
  expect_identical(f_none$provenance$class_balance_effective, "native_presence_background")
  expect_false(identical(
    f_down$provenance$class_balance_effective,
    f_none$provenance$class_balance_effective
  ))

  od_down <- esm_extract_odmap(f_down)
  od_none <- esm_extract_odmap(f_none)
  val_down <- od_down$Content[od_down$Element == "Model settings (fitting)"][1L]
  val_none <- od_none$Content[od_none$Element == "Model settings (fitting)"][1L]
  expect_match(val_down, "class_balance_effective='downsampled_presence_background'", fixed = TRUE)
  expect_match(val_none, "class_balance_effective='native_presence_background'", fixed = TRUE)
})

test_that("esm_sfbi emits warning() and attaches sfbi_fallback attribute on GCV.Cp fallback or failed basis even when quiet = TRUE", {
  skip_if_not_installed("mgcv")
  set.seed(20261212L)
  p1 <- stats::rbeta(35L, 5, 2)
  p0 <- stats::rbeta(120L, 2, 5)

  # Clean fit -> zero sfbi_fallback attribute
  s_ok <- esm_sfbi(p1, p0, method = "gam", quiet = TRUE)
  expect_null(attr(s_ok, "sfbi_fallback"))

  orig_gam <- mgcv::gam

  # Case 1: REML fails for bs='tp' only -> damped GCV.Cp fallback fires with warning + attribute
  testthat::local_mocked_bindings(
    gam = function(formula, ..., method = "GCV.Cp") {
      f_txt <- paste(deparse(formula), collapse = " ")
      if (grepl("bs = \"tp\"|bs = 'tp'", f_txt) && identical(method, "REML")) {
        stop("simulated REML PIRLS failure")
      }
      orig_gam(formula, ..., method = method)
    },
    .package = "mgcv"
  )
  w_gcv <- character(0)
  s_gcv <- withCallingHandlers(
    esm_sfbi(p1, p0, method = "gam", quiet = TRUE),
    warning = function(w) {
      w_gcv <<- c(w_gcv, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(is.finite(s_gcv[["SBI_m"]]))
  expect_true(any(grepl("GCV\\.Cp", w_gcv)))
  fb1 <- attr(s_gcv, "sfbi_fallback")
  expect_true(is.list(fb1))
  expect_identical(fb1$gcv_fallback_bases, "tp")
  expect_length(fb1$failed_bases, 0L)
  expect_match(fb1$gcv_messages[["tp"]], "simulated REML PIRLS failure")

  # Case 2: Both REML and GCV.Cp fail for bs='ad' -> failed basis skipped with warning + attribute
  testthat::local_mocked_bindings(
    gam = function(formula, ..., method = "GCV.Cp") {
      f_txt <- paste(deparse(formula), collapse = " ")
      if (grepl("bs = \"ad\"|bs = 'ad'", f_txt)) {
        stop("simulated total ad basis failure")
      }
      orig_gam(formula, ..., method = method)
    },
    .package = "mgcv"
  )
  w_fail <- character(0)
  s_fail <- withCallingHandlers(
    esm_sfbi(p1, p0, method = "gam", quiet = TRUE),
    warning = function(w) {
      w_fail <<- c(w_fail, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(is.finite(s_fail[["SBI_m"]]))
  expect_true(is.na(s_fail[["SBI_ad"]]))
  expect_true(any(grepl("skipped bs='ad'", w_fail, fixed = TRUE)))
  fb2 <- attr(s_fail, "sfbi_fallback")
  expect_true(is.list(fb2))
  expect_identical(fb2$failed_bases, "ad")
  expect_length(fb2$gcv_fallback_bases, 0L)
  expect_match(fb2$failed_messages[["ad"]], "simulated total ad basis failure")
})

test_that("esm_cnfa warning accurately names the Kish effective-sample covariance denominator", {
  set.seed(20261213L)
  N <- 40L
  Xc <- matrix(stats::rnorm(N * 2L), nrow = N, ncol = 2L, dimnames = list(NULL, c("e1", "e2")))

  # Degenerate Kish denominator (2 positive cells, nearly all weight on 1 cell)
  w_deg <- numeric(N)
  w_deg[1L] <- 1.0
  w_deg[2L] <- 1e-15
  expect_error(
    expect_warning(
      esm_cnfa(as.data.frame(Xc), w_deg, make_maps = FALSE),
      "Kish effective-sample covariance denominator"
    ),
    "degenerate"
  )

  # Well-distributed continuous weights summing to < 1.0 do NOT degenerate Kish denominator
  w_prob <- numeric(N)
  w_prob[1:5] <- c(0.15, 0.20, 0.15, 0.10, 0.15) # sum = 0.75 <= 1.0, Kish n_eff > 4.6
  expect_no_warning(c_prob <- esm_cnfa(as.data.frame(Xc), w_prob, make_maps = FALSE))
  c_scaled <- esm_cnfa(as.data.frame(Xc), w_prob * 100.0, make_maps = FALSE)
  expect_equal(c_prob$sensitivity, c_scaled$sensitivity, tolerance = 1e-12)

  # SpatRaster path matches the same Kish warning
  skip_if_not_installed("terra")
  r0 <- terra::rast(nrows = 4L, ncols = 4L, xmin = 0, xmax = 4, ymin = 0, ymax = 4, crs = "EPSG:32634")
  env_r <- c(
    terra::setValues(terra::rast(r0), stats::rnorm(16L)),
    terra::setValues(terra::rast(r0), stats::rnorm(16L))
  )
  names(env_r) <- c("e1", "e2")
  w_r <- numeric(16L); w_r[1L] <- 1.0; w_r[2L] <- 1e-15
  expect_error(
    expect_warning(
      esm_cnfa(env_r, terra::setValues(terra::rast(r0), w_r), make_maps = FALSE),
      "Kish effective-sample covariance denominator"
    ),
    "degenerate"
  )
})

test_that("esm_select_thinning tabular predictor mode matches SpatRaster extraction identically", {
  skip_if_not_installed("terra")
  set.seed(20261214L)
  r <- terra::rast(nrows = 8L, ncols = 8L, xmin = 0, xmax = 16000, ymin = 0, ymax = 16000, crs = "EPSG:3035")
  xy <- terra::crds(r)
  env_r <- c(
    terra::setValues(r, xy[, 1L] / 10000 + stats::rnorm(64L, sd = 0.2)),
    terra::setValues(r, xy[, 2L] / 10000 + stats::rnorm(64L, sd = 0.2))
  )
  names(env_r) <- c("bio1", "bio12")
  occ <- data.frame(x = stats::runif(16L, 1000, 15000), y = stats::runif(16L, 1000, 15000))
  env_df <- terra::extract(env_r, as.matrix(occ))[, c("bio1", "bio12"), drop = FALSE]

  s_r <- esm_select_thinning(occ, env_r, distances_m = c(0, 2500), seed = 1L)
  s_t <- esm_select_thinning(occ, env_df, distances_m = c(0, 2500), seed = 1L)
  expect_identical(s_t$selected_name, s_r$selected_name)
  expect_identical(s_t$selected_dist_m, s_r$selected_dist_m)
  expect_identical(s_t$diagnostics, s_r$diagnostics)
})
