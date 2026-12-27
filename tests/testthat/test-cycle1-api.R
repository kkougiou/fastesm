test_that("The public API exports only the approved functions and plot methods", {
  expected <- c(
    "esm_accessible_area",
    "esm_ale",
    "esm_aoa",
    "esm_calc_exdet",
    "esm_calc_mess",
    "esm_calc_shape",
    "esm_calc_src",
    "esm_cnfa",
    "esm_clean_occurrences",
    "esm_compare_algorithms",
    "esm_cube_merge",
    "esm_cube_open",
    "esm_cube_richness",
    "esm_cube_slice",
    "esm_cube_to_raster",
    "esm_dispersal_constrain",
    "esm_ellipsoid_overlap",
    "esm_phylo_impute_niche",
    "esm_ensemble",
    "esm_eval_strip",
    "esm_evaluate",
    "esm_explain_shift",
    "esm_extract_odmap",
    "esm_fit",
    "esm_fit_multi",
    "esm_fit_nested",
    "esm_fit_nested_ffs",
    "esm_geo_null",
    "esm_infer_target_absences",
    "esm_kde_bias",
    "esm_limiting_factor",
    "esm_make_folds",
    "esm_mask_habitat",
    "esm_restrict_projection",
    "esm_niche_breadth",
    "esm_niche_exposure",
    "esm_niche_matrix",
    "esm_niche_overlap",
    "esm_niche_signal",
    "esm_niche_truncation",
    "esm_null_study",
    "esm_null_test",
    "esm_preflight",
    "esm_proc",
    "esm_project",
    "esm_project_nested",
    "esm_rangebreak_test",
    "esm_report",
    "esm_run_study",
    "esm_sample_pseudoabs",
    "esm_select_predictors",
    "esm_select_thinning",
    "esm_sfbi",
    "esm_shapley",
    "esm_simulate_dispersal",
    "esm_truncate_extrapolation",
    "esm_tune",
    "esm_uncertainty_map",
    "esm_variance_partition",
    "esm_varimp_perm"
  )
  additions <- c("esm_batch_run", "esm_cohort_bh", "esm_favourability",
                 "esm_null_models", "esm_plot_eval_strip")
  expect_identical(sort(getNamespaceExports("fastesm")), sort(c(expected, additions)))
  classes <- c("esm_eval", "esm_folds", "esm_fit", "esm_ensemble",
               "esm_projection", "esm_null_test", "esm_variance_partition",
               "esm_niche_overlap", "esm_shapley", "esm_ale", "esm_explain_shift",
               "esm_geo_null", "esm_rangebreak", "esm_ellipsoid_overlap")
  methods <- getNamespaceInfo(asNamespace("fastesm"), "S3methods")
  expect_setequal(methods[methods[, 1L] == "plot", 2L], classes)
  for (class_name in classes) {
    expect_true(is.function(utils::getS3method("plot", class_name)))
  }
  expect_identical(utils::getS3method("plot", "esm_fit"),
                   utils::getS3method("plot", "esm_ensemble"))
  description <- utils::packageDescription("fastesm")
  imports <- trimws(gsub("\\s*\\([^)]*\\)", "", strsplit(description$Imports, ",")[[1L]]))
  expect_false("ggplot2" %in% imports)
  expect_match(description$Suggests, "ggplot2")
  expect_false("sampbias" %in% imports)
  expect_match(description$Suggests, "sampbias")
  expect_identical(description$License, "GPL-3")
})
