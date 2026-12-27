prediction_scale_fixture <- function(prediction_scale = "probability", multiplier = 1) {
  scores <- c(seq(0.52, 0.93, length.out = 14), seq(0.08, 0.76, length.out = 14))
  structure(list(
    algorithm = "glm",
    prediction_scale = prediction_scale,
    y = rep(c(1L, 0L), each = 14),
    oof_ens = multiplier * scores,
    insample_ens = multiplier * scores,
    provenance = list(n_replicates = 1L)
  ), class = "esm_fit")
}

test_that("scale declarations distinguish bounded non-probability scores", {
  probability <- prediction_scale_fixture()
  intensity <- prediction_scale_fixture("intensity")
  distance <- prediction_scale_fixture("niche_distance")
  expect_error(esm_ensemble(list(glm = probability, ppm = intensity)),
               "different `prediction_scale`", fixed = TRUE)
  expect_error(esm_ensemble(list(ppm = intensity)), "Consensus methods require", fixed = TRUE)
  expect_error(esm_ensemble(list(qda = distance)), "Consensus methods require", fixed = TRUE)
  expect_identical(fastesm:::.fesm_prediction_scale("qda"), "niche_distance")
  expect_identical(fastesm:::.fesm_prediction_scale("qda", list(mode = "posterior")), "probability")
  expect_identical(fastesm:::.fesm_prediction_scale("ppm"), "intensity")

  legacy <- probability
  legacy$prediction_scale <- NULL
  expect_identical(fastesm:::.fesm_fit_prediction_scale(legacy), "probability")
  expect_equal(esm_evaluate(legacy)$metrics, esm_evaluate(probability)$metrics)
})

test_that("non-probability models retain discrimination and skip calibration", {
  probability <- esm_evaluate(prediction_scale_fixture(), sfbi_method = "kde", eval_design = "pa")
  calibration <- c("Brier", "CRPS_ens", "cal_slope", "cal_intercept", "ECE")
  discrimination <- c("AUC", "AUC_PR", "Somers_D", "MaxTSS", "CBI")
  for (prediction_scale in c("intensity", "niche_distance")) {
    evaluation <- esm_evaluate(prediction_scale_fixture(prediction_scale), sfbi_method = "kde")
    expect_identical(evaluation$provenance$prediction_scale, prediction_scale)
    expect_identical(evaluation$provenance$calibration_skipped_scale, prediction_scale)
    expect_equal(nrow(evaluation$calibration_bins), 0L)
    expect_true(all(is.na(evaluation$metrics[calibration])))
    expect_equal(evaluation$metrics[discrimination], probability$metrics[discrimination])
    expect_true(is.finite(evaluation$metrics$SFBI))
  }
  large_intensity <- esm_evaluate(prediction_scale_fixture("intensity", 100), sfbi_method = "kde")
  expect_identical(large_intensity$provenance$sfbi_input_scale, "rescaled_intensity")
  expect_true(is.finite(large_intensity$metrics$SFBI))
  expect_gt(large_intensity$thresholds$selected, 1)
})

test_that("projection thresholds agree with the declared prediction scale", {
  evaluation <- esm_evaluate(prediction_scale_fixture("intensity", 100), sfbi_method = "none")
  resolve <- fastesm:::.resolve_regimes
  expect_error(resolve(NULL, prediction_scale = "intensity"), "Supply matching `eval`", fixed = TRUE)
  expect_error(resolve(NULL, evaluation, prediction_scale = "probability"),
               "different `prediction_scale`", fixed = TRUE)
  regimes <- resolve(NULL, evaluation, prediction_scale = "intensity")
  expect_equal(regimes$MSSS_Shape100$threshold, evaluation$thresholds$msss)
  expect_length(resolve(list(), prediction_scale = "intensity"), 0L)
})
