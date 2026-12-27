test_that("niche exposure keeps cell IDs when environmental rows are absent", {
  template <- terra::rast(nrows = 4, ncols = 7, xmin = 500000, xmax = 507000,
                          ymin = 4000000, ymax = 4004000, crs = "EPSG:32634")
  cells <- seq_len(terra::ncell(template))
  baseline <- cbind(temperature = cells / 4, rainfall = cos(cells) + 10)
  baseline[c(2L, 9L, 22L), 1L] <- NA_real_
  future <- baseline
  peak <- 17L
  future[peak, ] <- future[peak, ] + c(8, 8)
  baseline_raster <- terra::setValues(terra::rast(template, nlyrs = 2L), baseline)
  future_raster <- terra::setValues(terra::rast(template, nlyrs = 2L), future)
  names(baseline_raster) <- names(future_raster) <- colnames(baseline)
  reference <- rep(1, length(cells))

  raster_result <- suppressWarnings(esm_niche_exposure(
    baseline_raster, future_raster, reference, metric = "euclidean",
    scale = FALSE, map_mask = "all_valid"
  ))
  matrix_result <- suppressWarnings(esm_niche_exposure(
    baseline, future, reference, metric = "euclidean", scale = FALSE
  ))
  displacement <- raster_result$maps[["displacement"]]
  values <- as.numeric(terra::values(displacement))
  expect_true(terra::compareGeom(displacement, template, stopOnError = FALSE))
  expect_identical(values, matrix_result$values$displacement)
  expect_identical(which(is.na(values)), c(2L, 9L, 22L))
  expect_identical(which.max(values), peak)
  expect_equal(terra::xyFromCell(displacement, which.max(values)),
               terra::xyFromCell(template, peak))
})

test_that("climate exposure reports low-variance leverage and explicit scales", {
  i <- seq_len(2100L)
  baseline <- cbind(temperature = sin(i), seasonality = 0.001 * cos(i))
  future <- sweep(baseline, 2L, c(0.01, 0.02), "+")
  weights <- as.numeric(i <= 1400L)
  expect_warning(
    result <- esm_niche_exposure(
      baseline, future, weights, metric = "euclidean", var_contrib = FALSE
    ),
    "seasonality.*baseline spatial SD"
  )
  expect_equal(result$leverage$temporal_shift, c(0.01, 0.02))
  expect_equal(result$leverage$spatial_sd, unname(apply(baseline, 2L, stats::sd)))
  expect_gt(result$leverage$leverage_share_pct[2L], 50)

  niche <- suppressWarnings(esm_niche_exposure(
    baseline, future, weights, metric = "euclidean", scale_mode = "species_niche"
  ))
  pca <- suppressWarnings(esm_niche_exposure(
    baseline, future, weights, metric = "euclidean", scale_mode = "pca_whitened"
  ))
  expect_gt(abs(niche$values$displacement[1L] - result$values$displacement[1L]), 1e-8)
  expect_equal(unname(pca$metric_matrix), unname(solve(stats::cov(baseline))), tolerance = 1e-12)
  pca_parallel <- suppressWarnings(esm_niche_exposure(
    baseline, future, weights, metric = "euclidean", scale_mode = "pca_whitened",
    n_threads = 2L
  ))
  expect_identical(pca_parallel$values, pca$values)
  expect_true(max(abs(pca$values$displacement^2 - pca$values$niche_shift^2 -
                        pca$values$reconfiguration^2)) < 1e-10)
})

test_that("niche exposure preserves the signed radial and orthogonal decomposition", {
  coordinates <- expand.grid(east = seq_len(6L), north = seq_len(8L))
  baseline <- cbind(temperature = 20 - coordinates$north,
                    rainfall = 500 + 20 * coordinates$east)
  future <- sweep(baseline, 2L, c(1, 0), "+")
  presence <- as.numeric(coordinates$north >= 2L & coordinates$north <= 7L)
  for (metric in c("euclidean", "mahalanobis", "cnfa")) {
    result <- suppressWarnings(esm_niche_exposure(baseline, future, presence, metric = metric))
    values <- result$values
    expect_true(max(abs(values$displacement^2 - values$niche_shift^2 -
                          values$reconfiguration^2)) < 1e-11)
    expect_true(all(abs(values$niche_shift) <= values$displacement + 1e-12))
    expect_true(all(values$exceedance >= 0))
    expect_true(all(values$niche_shift[coordinates$north >= 6L] < 0))
    expect_true(all(values$niche_shift[coordinates$north <= 3L] > 0))
    expect_gt(result$var_contrib$lovo_rel_share_pct[1L], 99.9)
    expect_identical(result$var_contrib$variable[1L], "temperature")
  }
  fitted <- esm_cnfa(baseline, presence, make_maps = FALSE)
  precomputed <- suppressWarnings(esm_niche_exposure(baseline, future, fitted, metric = "cnfa"))
  expect_true(is.finite(precomputed$summary$mean_displacement))
})

test_that("marginal GAM basis reuse preserves REML and user smoothing method", {
  skip_if_not_installed("mgcv")
  set.seed(193L)
  x <- data.frame(temperature = runif(160L), rainfall = rnorm(160L))
  y <- stats::rbinom(nrow(x), 1L, stats::plogis(x$rainfall - x$temperature))
  fold <- matrix(rep(1L, nrow(x)), ncol = 1L)
  fold[seq_len(30L), 1L] <- 0L
  train <- fold[, 1L] == 1L
  fit <- getFromNamespace(".fesm_fit_biv_nonrf", "fastesm")
  prepare <- getFromNamespace(".fesm_fold_gam_bases", "fastesm")
  for (basis in c("cr", "tp", "bs", "ps")) {
    settings <- list(bs = basis, k = 6L)
    if (basis == "ps") settings$method <- "ML"
    cached_basis <- prepare(x, y, fold, settings)[[1L]]
    reference <- fit("gam", x[train, ], y[train], algo_args = settings)
    cached <- fit("gam", x[train, ], y[train], algo_args = settings,
                  gam_basis = cached_basis)
    expect_match(paste(deparse(cached$raw_model$formula), collapse = ""),
                 "fesm_cached", fixed = TRUE)
    expect_identical(cached$raw_model$method, if (basis == "ps") "ML" else "REML")
    expect_identical(cached$raw_model$coefficients, reference$raw_model$coefficients)
    expect_identical(cached$raw_model$sp, reference$raw_model$sp)
    expect_identical(cached$compiled, reference$compiled)
  }
})

test_that("factored SVM Shapley matches a direct Gaussian oracle near large offsets", {
  origin <- 2^30
  support <- origin + cbind(c(-0.25, 0.25, 1, 180), c(0.5, 0.1, -0.5, 180))
  background <- origin + cbind(c(-0.1, 0.4, 1, 1.5), c(-0.8, 0.2, 0.2, 1))
  query <- origin + cbind(c(0.1, 0.7, 180), c(-0.3, 0.8, 180))
  weights <- c(1, 4, 2, 1) / 8
  coefficients <- c(-0.7, 0.4, 1.3, -0.13)
  compiled <- list(sv = as.numeric(support), coef = coefficients, sigma = 0.75,
                   center = c(0, 0), scale = c(1, 1), offset = 0.1,
                   A = -1.2, B = 0.15)
  direct <- function(x, y, link) {
    exponent <- -compiled$sigma * ((x - support[, 1L])^2 + (y - support[, 2L])^2)
    kernel <- ifelse(exponent < -708, 0, exp(exponent))
    eta <- (sum(coefficients * kernel) - compiled$offset) * compiled$A + compiled$B
    if (link) -eta else stats::plogis(-eta)
  }
  prepare <- getFromNamespace("fesm_prepare_shapley_cpp", "fastesm")
  evaluate <- getFromNamespace("fesm_query_shapley_cpp", "fastesm")
  for (link in c(FALSE, TRUE)) {
    fit <- prepare("svm", compiled, background, weights, matrix(numeric(), 0, 0), link)
    result <- evaluate(fit, query, TRUE, 1L)
    baseline <- sum(weights * mapply(direct, background[, 1L], background[, 2L],
                                     MoreArgs = list(link = link)))
    for (i in seq_len(nrow(query))) {
      q <- query[i, ]
      prediction <- direct(q[1L], q[2L], link)
      marginal_first <- sum(weights * vapply(background[, 2L], function(y) direct(q[1L], y, link), 0.0))
      marginal_second <- sum(weights * vapply(background[, 1L], function(x) direct(x, q[2L], link), 0.0))
      expected <- 0.5 * c(marginal_first - baseline + prediction - marginal_second,
                          marginal_second - baseline + prediction - marginal_first)
      expect_true(max(abs(result$shapley[i, ] - expected)) <= 1e-13)
      expect_equal(result$pred[i], prediction, tolerance = 1e-13)
    }
  }
})
