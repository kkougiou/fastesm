test_that("C02: a precomputed CENFA reference reports domain support", {
  cells <- expand.grid(east = seq_len(6L), north = seq_len(8L))
  baseline <- cbind(temperature = 20 - cells$north, rainfall = 500 + 20 * cells$east)
  future <- sweep(baseline, 2L, c(1, 0), "+")
  presence <- as.numeric(cells$north >= 2L & cells$north <= 7L)
  fitted <- esm_cnfa(baseline, presence, make_maps = FALSE)

  occupied <- suppressWarnings(esm_niche_exposure(baseline, future, presence, metric = "cnfa"))
  domain <- suppressWarnings(esm_niche_exposure(baseline, future, fitted, metric = "cnfa"))
  expect_identical(occupied$summary$n_occupied, 36L)
  expect_identical(domain$summary$n_occupied, NA_integer_)
  expect_identical(domain$summary$n_domain, 48L)
  expect_identical(domain$summary$support, "baseline_domain")
  expect_identical(domain$metadata$map_mask, "all_valid")
})

test_that("C03: exposure aligns uniquely named features and rejects mismatches", {
  baseline <- cbind(temperature = c(1, 2, 4, 8), rainfall = c(2, 1, 5, 3))
  future <- baseline + cbind(c(1, 3, 0, 1), c(0, 0, 2, 1))
  weights <- rep(1, nrow(baseline))
  exposure <- function(current, projected) {
    suppressWarnings(esm_niche_exposure(current, projected, weights, metric = "euclidean"))
  }
  aligned <- exposure(baseline, future)
  expect_identical(exposure(baseline, future[, 2:1, drop = FALSE])$values, aligned$values)
  expect_identical(exposure(unname(baseline), unname(future))$values, aligned$values)

  mismatched <- future
  colnames(mismatched)[2L] <- "snowfall"
  duplicated <- future
  colnames(duplicated)[2L] <- "temperature"
  expect_error(exposure(baseline, mismatched), "same unique predictor names")
  expect_error(exposure(baseline, duplicated), "same unique predictor names")
  expect_error(exposure(baseline, unname(future)), "same unique predictor names")
})

test_that("C05: CRPS uses available members and honours discarded PA replicates", {
  fit <- structure(list(
    y = c(1L, 1L, 0L, 0L), oof_ens = c(0.8, 0.7, 0.2, 0.3),
    oof_by_rep = list(
      PA1 = list(row_idx = 1:4, oof_mat = matrix(c(0.9, 0.8, 0.1, 0.4), ncol = 1L)),
      PA2 = list(row_idx = 1:4, oof_mat = matrix(c(0.7, 0.6, 0.3, 0.2), ncol = 1L))
    ),
    pair_weights = data.frame(
      replicate = c("PA1", "PA2"), pair = "v1+v2", weight = c(1, 1), retained = TRUE
    ),
    provenance = list(n_replicates = 2L)
  ), class = "esm_fit")
  available <- esm_evaluate(fit, sfbi_method = "none")
  expect_true(is.finite(available$metrics$CRPS_ens))

  nested <- fit
  nested$provenance$nested_oof_predictions <- TRUE
  outer <- esm_evaluate(nested, sfbi_method = "none")
  expect_identical(outer$metrics$CRPS_ens, NA_real_)
  expect_identical(outer$provenance$crps_source, "outer_member_predictions_unavailable")
  expect_identical(outer$provenance$crps_n_members, 0L)
  expect_identical(outer$metrics$AUC, available$metrics$AUC)

  fit$pair_weights$retained[1L] <- FALSE
  expect_identical(esm_evaluate(fit, sfbi_method = "none")$metrics$CRPS_ens, NA_real_)
  fit$provenance$fallback_equal <- TRUE
  expect_identical(esm_evaluate(fit, sfbi_method = "none")$metrics$CRPS_ens,
                   available$metrics$CRPS_ens)
})

test_that("C07: Kappa chance agreement supports 50000 background records", {
  probability <- c(rep(0.9, 2L), rep(0.1, 50000L))
  fit <- structure(list(
    y = c(rep(1L, 2L), rep(0L, 50000L)), oof_ens = probability,
    insample_ens = probability, provenance = list(n_replicates = 1L)
  ), class = "esm_fit")
  for (source in c("oof", "insample")) {
    result <- esm_evaluate(fit, threshold_source = source, threshold_method = "max_kappa",
                           sfbi_method = "none")
    expect_equal(result$metrics$MaxKappa, 1)
    expect_equal(result$metrics$Kappa, 1)
  }
})

test_that("C10: SVM prediction and Shapley use the stable Gaussian kernel", {
  origin <- 2^30
  query <- rbind(c(origin, 0), c(origin + 1, 0))
  compiled <- list(
    sv = c(origin, 0), coef = 1, sigma = 1,
    center = c(0, 0), scale = c(1, 1), offset = 0, A = -1, B = 0
  )
  prediction <- fastesm:::predict_biv_svm_esm_cpp(
    list(matrix(query[, 1L]), matrix(query[, 2L])), list(compiled),
    0L, 1L, 1, 0.5
  )$predictions
  expected <- stats::plogis(c(1, exp(-1)))
  expect_equal(as.numeric(prediction), expected, tolerance = 1e-14)

  prepared <- fastesm:::fesm_prepare_shapley_cpp(
    "svm", compiled, query, c(0.5, 0.5), matrix(numeric(), 0, 0), FALSE
  )
  explanation <- fastesm:::fesm_query_shapley_cpp(prepared, query, TRUE, 1L)
  expect_identical(as.numeric(explanation$pred), as.numeric(prediction))
  expect_equal(explanation$shapley[, 1L], expected - mean(expected), tolerance = 1e-14)
  expect_equal(explanation$shapley[, 2L], c(0, 0), tolerance = 1e-14)
})
