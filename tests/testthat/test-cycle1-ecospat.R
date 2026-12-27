test_that("mean-fold weights match live ecospat 4.1.4 within score quantisation", {
  skip_on_cran()
  skip_if_not_installed("ecospat")
  skip_if_not_installed("biomod2")
  skip_if(utils::packageVersion("ecospat") != "4.1.4", "Reference contract is ecospat 4.1.4")
  # biomod2 attempts to attach optional learners that this GLM-only test never uses.
  attached_before <- "package:biomod2" %in% search()
  on.exit(if (!attached_before && "package:biomod2" %in% search()) detach("package:biomod2"), add = TRUE)
  withCallingHandlers({
    suppressPackageStartupMessages(library("biomod2", character.only = TRUE))
    loadNamespace("ecospat")
  }, warning = function(warning) {
    if (grepl("there is no package called '(cito|mda|gam)'", conditionMessage(warning))) {
      invokeRestart("muffleWarning")
    }
  })
  # Match the 30-presence / 300-background audit scale: biomod2 rounds predictions.
  fixture <- cycle1_weight_fixture(n_pa = 300L)
  foreach::registerDoSEQ()
  dataset <- fixture$dataset
  directory <- tempfile("cycle1_ecospat_")
  dir.create(directory)
  old_directory <- setwd(directory)
  on.exit(setwd(old_directory), add = TRUE)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  for (method in c("stratified_kfold", "repeated_split")) {
    folds <- esm_make_folds(dataset, method = method, k = 5L, n_splits = 5L, seed = 17L)
    calibration <- folds$calib_list[[1L]]
    colnames(calibration) <- paste0("_allData_RUN", seq_len(ncol(calibration)))
    formatted <- biomod2::BIOMOD_FormatingData(
      resp.name = "cycle1", resp.var = dataset$y, resp.xy = dataset$coords,
      expl.var = dataset$env_data, dir.name = directory
    )
    # The reference specifies the quadratic formula without passing bm.format.
    # biomod2 <= 4.3.4.5 emitted a formula-definition warning here whereas >= 4.3.4.8 does not.
    options <- withCallingHandlers(
      biomod2::bm_ModelingOptions(
        data.type = "binary", models = "GLM", strategy = "user.defined", user.base = "bigboss",
        user.val = list(GLM.binary.stats.glm = list(for_all_datasets = list(
          type = "quadratic", interaction.level = 0L, test = "none"
        )))
      ),
      warning = function(w) {
        if (grepl("No bm.format provided. No definition of formula through bm_MakeFormula.",
                  conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
    # ecospat 4.1.4 adds its own run/full-data names; an unnamed table avoids
    # duplicated prefixes while leaving every held-out membership unchanged.
    models <- ecospat::ecospat.ESM.Modeling(
      data = formatted, DataSplitTable = unname(calibration), Prevalence = 0.5,
      weighting.score = "SomersD", models = "GLM", modeling.id = method,
      models.options = options, parallel = FALSE, outdir = directory
    )
    expect_gt(length(models$models.), 0L)
    expect_identical(as.integer(models$NbRunEval), 5L)
    expect_identical(as.vector(models$calib.lines[, 1:5]), as.vector(calibration))
    ensemble <- ecospat::ecospat.ESM.EnsembleModeling(
      models, weighting.score = "SomersD", threshold = 0, models = "GLM"
    )
    fit <- esm_fit(dataset, folds = folds, algorithm = "glm",
      algo_args = list(poly = 2L, inter = FALSE), class_balance = "equal_weight",
      weight_aggregation = "mean_fold", seed = 33L)
    expect_identical(names(ensemble$weights), paste0("GLM.ESM.BIOMOD.", 1:6))
    reference <- as.numeric(ensemble$weights)
    expect_length(reference, nrow(fit$pair_weights))
    difference <- max(abs(fit$pair_weights$weight - reference))
    cat(sprintf("\nCYCLE1_ECOSPAT %s max_abs_diff=%.17g\n", method, difference))
    expect_lte(difference, 0.003)
  }
})