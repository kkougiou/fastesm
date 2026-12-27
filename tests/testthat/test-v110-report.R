test_that("esm_report produces standalone zero-Pandoc HTML and executable replay bundles for esm_fit & esm_ensemble", {
  skip_on_cran()
  set.seed(2026)
  r_tmpl <- terra::rast(nrows = 15, ncols = 15, xmin = 0, xmax = 15000,
                        ymin = 0, ymax = 15000, crs = "EPSG:3035")
  xy <- terra::crds(r_tmpl)
  v1 <- scale(xy[, 1])[, 1] + stats::rnorm(225, 0, 0.2)
  v2 <- scale(xy[, 2])[, 1] + stats::rnorm(225, 0, 0.2)
  v3 <- 0.5 * v1 - 0.5 * v2 + stats::rnorm(225, 0, 0.3)
  r_env <- c(terra::setValues(r_tmpl, v1), terra::setValues(r_tmpl, v2), terra::setValues(r_tmpl, v3))
  names(r_env) <- c("bio1", "bio12", "bio15")

  p_prob <- stats::plogis(1.2 * v1 + 1.0 * v2 - 0.5)
  p_cells <- sample(seq_len(225), 25, prob = p_prob, replace = FALSE)
  occ <- data.frame(x = xy[p_cells, 1], y = xy[p_cells, 2])

  ds <- esm_sample_pseudoabs(occ, r_env, method = "random", n_pa = 50L, n_replicates = 2L, seed = 11L)
  fl <- esm_make_folds(ds, method = "spatial_block", k = 3L, seed = 11L)

  fit_glm <- esm_fit(ds, folds = fl, algorithm = "glm", seed = 11L)
  ev_glm  <- esm_evaluate(fit_glm)

  # 1. Zero-Pandoc standalone HTML5 report
  d_html <- tempfile("rep_html_")
  rep_h <- esm_report(out_dir = d_html, fit = fit_glm, eval = ev_glm,
                      dataset = ds, folds = fl, format = "html",
                      use_pandoc = "never", write_xlsx = FALSE, dpi = 72L)
  expect_s3_class(rep_h, "esm_report")
  expect_identical(rep_h$renderer, "pure_html5")
  expect_true(file.exists(rep_h$html))
  html_txt <- paste(readLines(rep_h$html, warn = FALSE), collapse = "\n")
  expect_true(grepl("<!DOCTYPE html>", html_txt, fixed = TRUE))
  expect_true(grepl("eval_metrics", html_txt, fixed = TRUE))
  expect_true(grepl("data:image/png;base64,", html_txt, fixed = TRUE))

  # 2. Executable replay bundle for single esm_fit reproducing exact recorded metrics & threshold
  d_r1 <- tempfile("rep_fit_")
  rep_f <- esm_report(out_dir = d_r1, fit = fit_glm, eval = ev_glm,
                      dataset = ds, folds = fl, format = "r_script",
                      write_xlsx = FALSE, dpi = 72L)
  expect_true(file.exists(rep_f$r_script))
  expect_true(file.exists(rep_f$replay_bundle))
  expect_true(file.exists(rep_f$manifest_sha256))
  expect_no_error(parse(file = rep_f$r_script))

  env_f <- new.env(parent = globalenv())
  env_f$ESM_REPLAY_DIR <- d_r1
  expect_no_error(source(rep_f$r_script, local = env_f))
  expect_equal(env_f$replay_result$eval$metrics$AUC, ev_glm$metrics$AUC, tolerance = 1e-10)
  expect_equal(env_f$replay_result$eval$thresholds$selected, ev_glm$thresholds$selected, tolerance = 1e-10)

  # 3. Executable replay bundle for multi-algorithm esm_ensemble
  fit_rf <- esm_fit(ds, folds = fl, algorithm = "rf", num_trees = 50L, cv_num_trees = 30L, seed = 11L)
  ens    <- esm_ensemble(list(glm = fit_glm, rf = fit_rf), method = "weighted_mean", weighting = "somers_d")
  ev_ens <- esm_evaluate(ens)

  d_r2 <- tempfile("rep_ens_")
  rep_e <- esm_report(out_dir = d_r2, ensemble = ens, eval = ev_ens,
                      dataset = ds, folds = fl, format = "bundle",
                      use_pandoc = "never", write_xlsx = FALSE, dpi = 72L)
  expect_true(file.exists(rep_e$html))
  expect_true(file.exists(rep_e$rmd))
  expect_true(file.exists(rep_e$r_script))
  expect_no_error(parse(file = rep_e$r_script))

  env_e <- new.env(parent = globalenv())
  env_e$ESM_REPLAY_DIR <- d_r2
  expect_no_error(source(rep_e$r_script, local = env_e))
  expect_equal(env_e$replay_result$eval$metrics$AUC, ev_ens$metrics$AUC, tolerance = 1e-10)
  expect_equal(env_e$replay_result$eval$metrics$CRPS_ens, ev_ens$metrics$CRPS_ens, tolerance = 1e-10)
  expect_equal(env_e$replay_result$eval$thresholds$selected, ev_ens$thresholds$selected, tolerance = 1e-10)
})
