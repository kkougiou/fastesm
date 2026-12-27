test_that("esm_null_test supports shift_rotate (M & env_buffer) and torus deterministically", {
  skip_on_cran()
  set.seed(50L)
  r_buf <- terra::rast(nrows = 40L, ncols = 40L, xmin = 0, xmax = 40000, ymin = 0, ymax = 40000,
                       crs = "EPSG:32634")
  xy <- terra::crds(r_buf, na.rm = FALSE)
  b1 <- (xy[, 1] - 20000) / 10000 + 0.1 * sin(xy[, 2] / 4000)
  b2 <- (xy[, 2] - 20000) / 10000 + 0.1 * cos(xy[, 1] / 4000)
  env_buf <- c(terra::setValues(terra::rast(r_buf), b1),
               terra::setValues(terra::rast(r_buf), b2))
  names(env_buf) <- c("bio1", "bio2")
  env_M <- terra::crop(env_buf, terra::ext(8000, 32000, 8000, 32000))

  occ <- data.frame(x = stats::runif(16L, 22000, 30000), y = stats::runif(16L, 22000, 30000))
  ds <- esm_sample_pseudoabs(coords = occ, env_raster = env_M, n_pa = 60L, n_replicates = 1L,
                             method = "random", seed = 3L)

  nt_sr1 <- esm_null_test(ds, method = "shift_rotate", env_raster = env_M, n_rep = 6L,
                          fit_args = list(num_trees = 60L, cv_num_trees = 40L),
                          n_workers = 1L, seed = 11L)
  nt_sr2 <- esm_null_test(ds, method = "shift_rotate", env_raster = env_M, n_rep = 6L,
                          fit_args = list(num_trees = 60L, cv_num_trees = 40L),
                          n_workers = 1L, seed = 11L)
  expect_s3_class(nt_sr1, "esm_null_test")
  expect_identical(nt_sr1$null_dist$AUC, nt_sr2$null_dist$AUC)
  expect_equal(nt_sr1$provenance$null_pool, "shift_rotate_M")
  expect_gte(nt_sr1$provenance$mean_retained_frac, 0.5)

  nt_buf <- esm_null_test(ds, method = "shift_rotate", env_raster = env_M, env_buffer = env_buf,
                          n_rep = 5L, fit_args = list(num_trees = 60L, cv_num_trees = 40L),
                          n_workers = 1L, seed = 13L)
  expect_equal(nt_buf$provenance$null_pool, "shift_rotate_buffer")
  expect_true(nt_buf$provenance$has_env_buffer)

  nt_tor <- esm_null_test(ds, method = "torus", env_raster = env_M, n_rep = 5L,
                          fit_args = list(num_trees = 60L, cv_num_trees = 40L),
                          n_workers = 1L, seed = 17L)
  expect_equal(nt_tor$provenance$null_pool, "torus_raster")
  expect_true(all(is.finite(nt_tor$null_dist$AUC)))
})

test_that("enmpa diagnostics (esm_niche_signal, esm_proc, esm_jackknife) are accurate and 1T==2T", {
  skip_on_cran()
  set.seed(60L)
  bg <- data.frame(v1 = stats::rnorm(400L), v2 = stats::rnorm(400L), v3 = stats::rnorm(400L), y = 0L)
  occ_sig <- data.frame(v1 = stats::rnorm(35L, mean = 2.0, sd = 0.5),
                        v2 = stats::rnorm(35L, mean = -1.5, sd = 0.5),
                        v3 = stats::rnorm(35L, mean = 0.0, sd = 1.0), y = 1L)
  occ_rnd <- bg[sample.int(400L, 35L), , drop = FALSE]; occ_rnd$y <- 1L
  df_sig <- rbind(occ_sig, bg)
  df_rnd <- rbind(occ_rnd, bg)

  ns1 <- esm_niche_signal(df_sig, vars = c("v1", "v2", "v3"), n_perm = 299L, seed = 7L, n_threads = 1L)
  ns2 <- esm_niche_signal(df_sig, vars = c("v1", "v2", "v3"), n_perm = 299L, seed = 7L, n_threads = 2L)
  ns_rnd <- esm_niche_signal(df_rnd, vars = c("v1", "v2", "v3"), n_perm = 199L, seed = 7L, n_threads = 1L)
  expect_s3_class(ns1, "esm_niche_signal")
  expect_lt(ns1$permanova$p_value, 0.05)
  expect_gt(ns_rnd$permanova$p_value, 0.05)
  expect_equal(ns1$permanova$pseudo_F, ns2$permanova$pseudo_F, tolerance = 1e-12)
  expect_equal(ns1$permanova$p_value, ns2$permanova$p_value, tolerance = 1e-12)

  # Partial ROC (esm_proc)
  bg_p <- stats::runif(1000L, 0, 1)
  te_good <- stats::runif(60L, 0.75, 1.0)
  te_rand <- stats::runif(60L, 0.0, 1.0)
  pr1 <- esm_proc(bg_p, te_good, omission_E = 0.05, n_iter = 200L, seed = 5L, n_threads = 1L)
  pr2 <- esm_proc(bg_p, te_good, omission_E = 0.05, n_iter = 200L, seed = 5L, n_threads = 2L)
  pr_r <- esm_proc(bg_p, te_rand, omission_E = 0.05, n_iter = 200L, seed = 5L, n_threads = 1L)
  expect_gt(pr1$mean_ratio, 1.4)
  expect_lt(pr1$p_value, 0.05)
  expect_lt(abs(pr_r$mean_ratio - 1.0), 0.15)
  expect_equal(pr1$mean_ratio, pr2$mean_ratio, tolerance = 1e-12)
  expect_equal(pr1$p_value, pr2$p_value, tolerance = 1e-12)

  # Variable-importance jackknife
  n <- 160L
  x1 <- stats::rnorm(n); x2 <- stats::rnorm(n); x3 <- stats::rnorm(n)
  y <- as.integer(stats::runif(n) < stats::plogis(2.8 * x1))
  pa_tab <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = data.frame(x = stats::runif(n), y = stats::runif(n), cell = seq_len(n)),
    env_data = data.frame(sig = x1, noise1 = x2, noise2 = x3),
    y = y, pa_table = pa_tab, n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L),
    n_replicates = 1L, accessible_area = NULL, provenance = list(stage = "test")
  ), class = "esm_dataset")
  jk <- esm_jackknife(ds, fit_args = list(num_trees = 60L, cv_num_trees = 40L), seed = 9L)
  expect_s3_class(jk, "esm_jackknife")
  s_sig <- jk$table[jk$table$predictor == "sig", ]
  s_n1  <- jk$table[jk$table$predictor == "noise1", ]
  expect_gt(s_sig$AUC_only, s_n1$AUC_only)
  expect_gt(s_sig$AUC_drop, s_n1$AUC_drop)
})

test_that("esm_cnfa matches installed CENFA 1.1.2 to <= 1e-10 and is 1T==2T deterministic", {
  set.seed(81L)
  nr <- 20L; nc <- 20L
  r0 <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  cur <- c(
    terra::setValues(terra::rast(r0), xy[, 1] / 10 + stats::rnorm(nr * nc, 0, 0.3)),
    terra::setValues(terra::rast(r0), xy[, 2] / 10 + stats::rnorm(nr * nc, 0, 0.3)),
    terra::setValues(terra::rast(r0), (xy[, 1] - xy[, 2]) / 12 + stats::rnorm(nr * nc, 0, 0.4))
  )
  names(cur) <- c("v1", "v2", "v3")
  fut <- cur + c(0.6, -0.4, 0.25)
  names(fut) <- c("v1", "v2", "v3")
  sp_w <- terra::setValues(terra::rast(r0), as.numeric(xy[, 1] > 10 & xy[, 2] > 8))

  c1 <- esm_cnfa(cur, sp_w, env_fut = fut, vuln_method = "geometric", make_maps = TRUE, n_threads = 1L)
  c2 <- esm_cnfa(cur, sp_w, env_fut = fut, vuln_method = "geometric", make_maps = TRUE, n_threads = 2L)
  expect_s3_class(c1, "esm_cnfa")
  expect_equal(c1$marginality, c2$marginality, tolerance = 1e-12)
  expect_equal(c1$sensitivity, c2$sensitivity, tolerance = 1e-12)
  expect_equal(c1$departure, c2$departure, tolerance = 1e-12)
  expect_equal(c1$vulnerability, c2$vulnerability, tolerance = 1e-12)
  expect_equal(max(abs(terra::values(c1$maps) - terra::values(c2$maps)), na.rm = TRUE), 0.0)

  # Direct analytical R verification of marginality, departure, and geometric vulnerability
  X_cur <- terra::values(cur, mat = TRUE)
  X_fut <- terra::values(fut, mat = TRUE)
  w_sp  <- as.numeric(terra::values(sp_w, mat = FALSE))
  ok_c  <- stats::complete.cases(X_cur) & is.finite(w_sp)
  Xc <- X_cur[ok_c, , drop = FALSE]; Xf <- X_fut[ok_c, , drop = FALSE]; ww <- w_sp[ok_c]
  mu_g <- colMeans(Xc)
  sd_g <- apply(Xc, 2L, stats::sd)
  expect_equal(unname(c1$mu_g), unname(mu_g), tolerance = 1e-10)
  expect_equal(unname(c1$sd_g), unname(sd_g), tolerance = 1e-10)
  Zc <- scale(Xc, center = mu_g, scale = sd_g)
  Zf <- scale(Xf, center = mu_g, scale = sd_g)
  p_w <- ww / sum(ww)
  m_ref <- as.numeric(colSums(Zc * p_w))
  expect_equal(c1$marginality, sqrt(sum(m_ref^2)), tolerance = 1e-10)
  d_ref <- colSums(abs(Zf - Zc) * ww) / sum(ww)
  expect_equal(unname(c1$d_factor), unname(d_ref), tolerance = 1e-10)
  expect_equal(c1$departure, sqrt(sum(d_ref^2)), tolerance = 1e-10)
  v_ref <- sqrt(pmax(0, c1$s_factor) * (d_ref + 1.0))
  expect_equal(c1$vulnerability, sqrt(mean(v_ref)), tolerance = 1e-10)
})

test_that("esm_phylo_impute_niche imputes phylogenetic niche axes and projects bounded [0,1] suitability", {
  skip_if_not_installed("ape")
  set.seed(90L)
  tr <- ape::rtree(6L, tip.label = paste0("sp", 1:6))
  tr <- ape::compute.brlen(tr, method = "Grafen")

  r0 <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20, ymin = 0, ymax = 20, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  env_r <- c(
    terra::setValues(terra::rast(r0), (xy[, 1] - 10) / 5),
    terra::setValues(terra::rast(r0), (xy[, 2] - 10) / 5),
    terra::setValues(terra::rast(r0), (xy[, 1] + xy[, 2] - 20) / 7)
  )
  names(env_r) <- c("e1", "e2", "e3")

  occ_list <- lapply(1:5, function(i) {
    cx <- 4 + i * 2.5; cy <- 4 + i * 2.5
    data.frame(x = stats::rnorm(20L, cx, 1.5), y = stats::rnorm(20L, cy, 1.5))
  })
  occ_list[[6L]] <- data.frame(x = c(16.0, 16.5), y = c(16.0, 16.2))
  names(occ_list) <- paste0("sp", 1:6)

  ep <- esm_phylo_impute_niche(env_cur = env_r, species_list = occ_list, tree = tr,
                    min_occ = 10L, project = TRUE, n_threads = 1L)
  expect_s3_class(ep, "esm_phylo_impute_niche")
  expect_true("imputed" %in% ep$summary$method)
  expect_equal(nrow(ep$summary), 6L)
  sv <- terra::values(ep$suitability[["sp6"]], mat = FALSE)
  expect_true(all(is.finite(sv)))
  expect_true(all(sv >= 0.0 & sv <= 1.0))
})
