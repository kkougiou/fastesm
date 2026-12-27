test_that("fit and evaluation S3 plots preserve their diagnostic data", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  fixture <- cycle1_weight_fixture()
  fit <- esm_fit(fixture$dataset, folds = fixture$folds,
                 vars = c("signal1", "signal2"), algorithm = "glm",
                 weighting = "equal", n_threads = 1L)
  evaluation <- esm_evaluate(fit, sfbi_method = "kde")
  expect_identical(plot(fit)$data, fastesm:::esm_plot_vi(fit)$data)
  expect_identical(plot(evaluation)$data, fastesm:::esm_plot_eval(evaluation)$data)
  expect_identical(plot(evaluation, type = "calibration")$data,
                   fastesm:::esm_plot_calibration(evaluation)$data)
  expect_identical(plot(fit, type = "pdp", n_grid = 10L, max_bg = 5L)$data,
                   fastesm:::esm_plot_pdp(fit, n_grid = 10L, max_bg = 5L)$data)
  expect_identical(plot(fit, type = "bpdp", vars = fit$vars, n_grid = 10L)$data,
                   fastesm:::esm_plot_bpdp(fit, vars = fit$vars, n_grid = 10L)$data)
  expect_error(plot(fit, type = "unknown"), "arg")
})

test_that("projection S3 plots preserve summaries and all extrapolation views", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  summary <- data.frame(
    species = "synthetic", scenario = c("Current", "Future", "Future"),
    scale = c("all", "all", "local"), regime = "unrestricted",
    SRC_FullDisp = c(0, -50, 25)
  )
  projection <- structure(list(
    src_summary = summary, baseline = "Current",
    shape = matrix(seq_len(40L), ncol = 2L)
  ), class = "esm_projection")
  expect_identical(plot(projection)$data, fastesm:::esm_plot_src(projection)$data)
  expect_identical(plot(projection, type = "src_density")$data,
                   fastesm:::esm_plot_src_density(projection)$data)
  expect_identical(plot(projection, type = "src_density", data = summary)$data,
                   fastesm:::esm_plot_src_density(summary)$data)
  expect_identical(plot(projection, type = "extrapolation")$data,
                   fastesm:::esm_plot_extrapolation(projection)$data)

  raster <- terra::rast(nrows = 3, ncols = 3, vals = seq_len(9L))
  shape <- c(raster, terra::setValues(raster, rep(c(1L, 2L, 1L), 3L)))
  names(shape) <- c("extrapolation", "uni_comb")
  for (view in c("map", "univar_comb", "density")) {
    current <- plot(projection, type = "extrapolation", data = shape, view = view)
    original <- fastesm:::esm_plot_extrapolation(shape, type = view)
    expect_identical(current$data, original$data)
    expect_identical(ggplot2::ggplot_build(current)$data,
                     ggplot2::ggplot_build(original)$data)
  }
})

test_that("niche S3 shift plots retain the supplied COUE values", {
  skip_if_not_installed("ggplot2")
  overlap <- structure(list(
    D = 0.4, I = 0.6,
    coue = c(unfilling = 0.2, stability = 0.35, expansion = 0.65),
    p_values = list(equiv_D_lower = 0.04, sim_D_lower = 0.8)
  ), class = "esm_niche_overlap")
  current <- plot(overlap, type = "shift")
  original <- fastesm:::esm_plot_niche_shift(list(Overlap = overlap))
  expect_identical(attr(current, "coue_data"), attr(original, "coue_data"))
  expect_identical(attr(current, "p_values"), attr(original, "p_values"))
  comparisons <- list(A = overlap, B = overlap)
  combined <- plot(overlap, type = "shift", data = comparisons)
  expect_identical(attr(combined, "coue_data"),
                   attr(fastesm:::esm_plot_niche_shift(comparisons), "coue_data"))
})