test_that("a complete plan controls the BH denominator across shuffled raw shards", {
  plan <- data.frame(species = letters[1:4], design = "baseline", algorithm = "rf",
                     test = "null", variable = "AUC")
  first <- transform(plan[1:2, ], p_value = c(.001, .01), p_high = c(.02, .04))
  last <- transform(plan[3, ], p_value = .1, p_high = .6)
  result <- esm_cohort_bh(plan, list(first, last))
  expect_identical(result, esm_cohort_bh(plan, list(last, first[2:1, ])))
  expect_equal(result$p_bh_across, c(.08, .08, .8, NA))
  expect_equal(result$n_planned, rep(4L, 4))
  expect_equal(result$n_evaluable, rep(3L, 4))
  expect_true(all(result$n_failed == 1L))
  expect_identical(result$status, c(rep("evaluated", 3), "missing"))
  expect_error(esm_cohort_bh(plan, list(first, first)), "duplicate")
  expect_error(esm_cohort_bh(rbind(plan, plan), first), "duplicate")
  expect_error(esm_cohort_bh(plan, result), "adjusted")
  expect_error(esm_cohort_bh(plan, transform(first, design = "new")), "undeclared")
  expect_error(esm_cohort_bh(plan, transform(first, p_high = -1)), "probabil")
  expect_error(esm_cohort_bh(plan, first["p_value"]), "columns")
  expect_true(all(is.na(esm_cohort_bh(plan, first[1, ])$p_bh_across)))
  different <- rbind(plan, transform(plan, algorithm = "glm"), transform(plan, variable = "CBI"),
                     transform(plan, design = "empirical"))
  expect_length(unique(esm_cohort_bh(different, first)$family_id), 4L)
})

test_that("niche components preserve within-taxon flags and separate design and predictor", {
  set.seed(1111)
  data <- data.frame(y = rep(0:1, each = 20), rain = rnorm(40), temp = runif(40))
  old <- esm_niche_signal(data, n_perm = 49)
  a <- esm_niche_signal(data, n_perm = 49, cohort_bh = TRUE, species = "a", design_id = "M")
  expect_identical(a$univariate, old$univariate)
  expect_identical(a$has_signal_bh, old$has_signal_bh)
  expect_identical(a$permanova, old$permanova)
  expect_null(a$across_taxa)
  b <- esm_niche_signal(data, n_perm = 49, cohort_bh = TRUE, species = "b", design_id = "M")
  plan <- expand.grid(species = c("a", "b", "c"), row = 1:5, stringsAsFactors = FALSE)
  plan <- cbind(plan["species"], a$components[plan$row, c("design", "algorithm", "test", "variable")])
  result <- esm_cohort_bh(plan, list(a$components, b$components))
  expect_length(unique(result$family_id), 5L)
  expect_setequal(result$test, c("permanova", "mean", "breadth"))
  expect_equal(result$p_bh_across[plan$species == "a"], pmin(1, a$components$p_value * 1.5))
  expect_true(all(result$n_failed == 1L))
})

test_that("null studies collect conservative raw probabilities after resume", {
  set.seed(1112)
  ds <- structure(list(
    coords = data.frame(x = runif(80), y = runif(80)), env_data = data.frame(a = rnorm(80), b = rnorm(80)),
    y = rep(0:1, c(60, 20)), pa_table = matrix(TRUE, 80, 1, dimnames = list(NULL, "PA1")),
    n_pres = 20L, n_pa_per_rep = 60L, n_replicates = 1L, provenance = list()
  ), class = "esm_dataset")
  input <- list(dataset = ds, folds = esm_make_folds(ds, method = "stratified_kfold", k = 3))
  args <- list(species_inputs = list(a = input, b = input), n_rep = 3L, out_dir = tempfile(),
               fit_args = list(num_trees = 20L, weighting = "equal"), seed = 1112L)
  old <- do.call(esm_null_models, args)
  args$cohort_bh <- TRUE
  args$design_id <- "random-refit"
  study <- do.call(esm_null_models, args)
  expect_identical(study$summary$p_adj, old$summary$p_adj)
  expect_identical(study$summary$signif_vs_null, old$summary$signif_vs_null)
  expect_true(all(study$summary$resumed))
  expect_equal(study$across_taxa$p_bh_across, p.adjust(old$summary$p_high, "BH"))
  expect_identical(study$components$p_high, old$summary$p_high)
  one <- esm_null_models(ds, folds = input$folds, n_rep = 3L, fit_args = args$fit_args,
                         cohort_bh = TRUE, species = "a", design_id = "random-refit")
  expect_null(one$across_taxa)
  expect_true("p_high" %in% names(one$components))
})
