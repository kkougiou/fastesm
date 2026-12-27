test_that("OOF Firth rows retain slot order, missing scores and strict thresholds", {
  tabulate_scores <- getFromNamespace(".fesm_firth_oof_table", "fastesm")
  tab <- tabulate_scores(list(c(.5, 0, NA_real_, .5), c(.75, .5, .2, .4)),
                         1:2, c(1L, 1L), c("PA1", "PA2"), list(c("x", "z")),
                         "x__z", c(0, .5), .5)
  expect_identical(tab$replicate, c("PA1", "PA2"))
  expect_identical(tab$max_tss, c(NA_real_, .2))
  expect_identical(tab$retained, c(FALSE, FALSE))
})

test_that("native Firth OOF finishing preserves scores, diagnostics and seeds", {
  fixture <- cycle1_weight_fixture(45L)
  ds <- fixture$dataset
  ds$env_data$copy <- ds$env_data$signal1
  attr(ds, ".fesm_keep_split_preds") <- TRUE
  run <- function(mode, threads, weighting, aggregation) {
    suppressWarnings(esm_fit(ds, folds = fixture$folds, algorithm = "firth_glm",
      weighting = weighting, weight_aggregation = aggregation, seed = 43L,
      oof_only = TRUE, min_weight = if (weighting == "equal") 2 else 0,
      training_backend = mode, n_threads = threads))
  }
  for (weighting in c("equal", "max_tss", "somers_d", "cbi")) {
    for (aggregation in c("pooled_oof", "mean_fold")) {
      ref <- run("reference", 1L, weighting, aggregation)
      one <- run("native", 1L, weighting, aggregation)
      many <- run("native", 12L, weighting, aggregation)
      for (key in c("oof_by_rep", "oof_ens", "pair_weights", "firth_stop_status",
                    "var_contrib", ".fesm_split_cache")) {
        expect_identical(ref[[key]], one[[key]])
        expect_identical(one[[key]], many[[key]])
      }
      expect_identical(ref$provenance$training_tasks$seed, one$provenance$training_tasks$seed)
      expect_identical(ref$provenance$fallback_equal, one$provenance$fallback_equal)
    }
  }
})
