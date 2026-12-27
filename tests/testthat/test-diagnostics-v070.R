skip_on_cran()

make_diagnostic_dataset_v070 <- function() {
  set.seed(704)
  env <- data.frame(x1 = rnorm(80), x2 = rnorm(80), x3 = rnorm(80))
  structure(list(env_data = env, y = rbinom(80, 1, plogis(env$x1 - env$x2)),
    coords = data.frame(x = 1:80, y = (1:80) %% 9), pa_table = matrix(TRUE, 80, 1),
    provenance = list(is_lonlat = FALSE)), class = "esm_dataset")
}

test_that("evaluation strips match direct predictions for all required algorithms", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  ds <- make_diagnostic_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2)
  fits <- lapply(c("rf", "glm", "gam", "sre"), function(algorithm) esm_fit(ds,
    folds = folds, algorithm = algorithm, weighting = "equal", num_trees = 20, seed = 704))
  names(fits) <- c("rf", "glm", "gam", "sre")
  fits$consensus <- esm_ensemble(fits, method = "mean", weighting = "equal")
  for (fit in fits) for (fixed in c("median", "mean", "min", "max")) {
    strip <- esm_eval_strip(fit, n_grid = 7, fixed_var = fixed, quantiles = c(0.25, 0.75))
    expect_s3_class(strip, "esm_eval_strip")
    expect_true(inherits(strip$plot, "ggplot"))
    for (condition in c("fixed", "q25", "q75")) {
      idx <- which(strip$grid_index$condition == condition)
      oracle <- vapply(idx, function(i) as.numeric(fastesm:::.fesm_predict_any_chunk(fit,
        strip$grid[i, , drop = FALSE])), numeric(1))
      column <- if (condition == "fixed") "suitability" else condition
      expect_equal(strip$data[[column]], oracle, tolerance = 1e-12)
    }
    expect_equal(strip$data$conditioning_min, pmin(strip$data$q25, strip$data$q75))
    expect_equal(strip$data$conditioning_max, pmax(strip$data$q25, strip$data$q75))
    expect_identical(strip$plot$theme$plot.background$fill, "#FFFFFF")
  }
  combined <- esm_eval_strip(models = fits, n_grid = 5, include_consensus = FALSE)
  expect_identical(combined$provenance$prediction_passes, 4L)
  expect_equal(nrow(combined$data), 5L * 3L * 5L)
  generated <- esm_eval_strip(models = fits[1:2], n_grid = 5, consensus_method = "mean")
  expect_setequal(levels(generated$data$model), c("rf", "glm", "consensus_mean"))
  expect_identical(generated$provenance$prediction_passes, 2L)
  expect_output(print(generated), "esm_eval_strip")
})

test_that("evaluation strips retain factors and reject invalid focal grids", {
  skip_if_not_installed("ggplot2")
  ds <- make_diagnostic_dataset_v070()
  ds$env_data$habitat <- factor(rep(c("a", "b"), 40))
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2)
  fit <- esm_fit(ds, folds = folds, algorithm = "glm", weighting = "equal")
  result <- esm_eval_strip(fit, vars = "x1", n_grid = 5)
  expect_identical(result$provenance$factor_modal_levels[["habitat"]], "a")
  expect_true(all(result$grid$habitat == "a"))
  expect_true(all(is.finite(result$data$suitability)))
  expect_error(esm_eval_strip(fit, vars = "habitat"), "numeric focal")
  expect_error(esm_eval_strip(fit, n_grid = 1), "n_grid")
  expect_error(esm_eval_strip(fit, quantiles = c(0.75, 0.25)), "quantiles")
  bad <- fit
  bad$cal_data <- bad$cal_data[80:1, ]
  expect_error(esm_eval_strip(models = list(a = fit, b = bad)), "aligned")
  # Predictor names may match the plotting-table column names without collision.
  names(ds$env_data)[1:3] <- c("variable", "value", "condition")
  fit <- esm_fit(ds, folds = folds, algorithm = "glm", weighting = "equal")
  result <- esm_eval_strip(fit, vars = "variable", n_grid = 5)
  expect_equal(ncol(result$grid), 4L)
  expect_equal(result$data$suitability, as.numeric(fastesm:::.fesm_predict_any_chunk(fit, result$grid)), tolerance = 1e-12)
})

test_that("niche plots preserve denominators, test names and supplied values", {
  skip_if_not_installed("ggplot2")
  x <- data.frame(label = c("A", "B"), D = c(0.4, 0.6), I = c(0.6, 0.8),
    unfilling = c(0.2, 0.3), stability = c(0.35, 0.6), expansion = c(0.65, 0.4),
    p_eq = c(0.04, NA), p_sim = c(0.2, 0.3))
  plot <- esm_plot_niche_shift(x)
  expect_true(inherits(plot, "ggplot"))
  expect_identical(plot$theme$plot.background$fill, "#FFFFFF")
  values <- attr(plot, "coue_data")
  expect_equal(values$value[values$component == "Unfilling"], x$unfilling)
  expect_true(all(values$denominator[values$component == "Unfilling"] == "baseline"))
  future <- values[values$denominator == "future", ]
  expect_equal(as.numeric(tapply(future$value, future$label, sum)), c(1, 1))
  tests <- attr(plot, "p_values")
  expect_setequal(tests$test, c("p_eq", "p_sim"))
  expect_equal(tests$p_value, c(0.04, 0.2, 0.3))
  object <- list(A = structure(list(D = 0.4, I = 0.6,
    coue = c(unfilling = 0.2, stability = 0.35, expansion = 0.65),
    p_values = list(equiv_D_lower = 0.04, equiv_I_higher = 0.15,
                    sim_D_lower = 0.8, sim_I_higher = 0.3)), class = "esm_niche_overlap"))
  list_plot <- esm_plot_niche_shift(object)
  expect_identical(attr(list_plot, "p_values")$test, names(object$A$p_values))
  expect_equal(attr(list_plot, "summary_data")$D, x$D[1])
  expect_warning(ggplot2::ggplot_build(plot), NA)
  bad <- x
  bad$D[1] <- 1.2
  expect_error(esm_plot_niche_shift(bad), "finite scalar")
  bad <- x
  bad$stability[1] <- 0.4
  expect_error(esm_plot_niche_shift(bad), "sum to one")
  bad <- x
  bad$p_eq[1] <- Inf
  expect_error(esm_plot_niche_shift(bad), "p-values")
})


test_that("SRC plots preserve sparse observations and metric support", {
  small <- data.frame(SRC_FullDisp=c(-100,-50,25))
  chart <- esm_plot_src_density(small)
  expect_identical(attr(chart,"display"),"points")
  expect_equal(ggplot2::ggplot_build(chart)$data[[1]]$x,small$SRC_FullDisp)
  many <- data.frame(PercLoss=seq(0,100,length.out=40))
  density <- esm_plot_src_density(many,metric="PercLoss")
  expect_identical(attr(density,"display"),"density")
  plotted <- ggplot2::ggplot_build(density)$data[[1]]$x
  expect_true(all(plotted >= 0 & plotted <= 100))
  expect_error(esm_plot_src_density(data.frame(SRC_FullDisp=-101)),"support")
  expect_error(esm_plot_src_density(small,quantiles=c(.9,.5,.1)),"increasing")
})
