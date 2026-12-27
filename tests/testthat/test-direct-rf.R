test_that("direct RF bypasses forest reconstruction for CV and retains final bundles", {
  fixture <- cycle1_weight_fixture(60L)
  ds <- fixture$dataset
  attr(ds, ".fesm_keep_split_preds") <- TRUE
  attr(ds, ".fesm_eval_env_data") <- ds$env_data[rev(seq_len(nrow(ds$env_data))), ]
  run <- function(mode, threads, minimum) suppressWarnings(esm_fit(ds, folds = fixture$folds,
    algorithm = "rf", num_trees = 40L, cv_num_trees = 22L, n_threads = threads,
    min_weight = minimum, training_backend = mode))
  for (minimum in c(0, 2)) {
    ref <- run("reference", 1L, minimum)
    one <- run("native", 1L, minimum)
    many <- run("native", 12L, minimum)
    expect_true(isTRUE(one$provenance$rf_direct))
    expect_false(isTRUE(ref$provenance$rf_direct))
    for (field in c("oof_ens", "insample_ens", "oof_by_rep", "pair_weights", ".fesm_split_cache")) {
      expect_identical(one[[field]], many[[field]])
      if (seeded_reference_supported()) {
        expect_equal(one[[field]], ref[[field]], tolerance = 1e-14)
      }
    }
    if (seeded_reference_supported()) {
      expect_identical(ref$pair_weights$auc_oof, one$pair_weights$auc_oof)
      expect_identical(ref$pair_weights$max_tss, one$pair_weights$max_tss)
    } else {
      expect_rf_distribution(one$oof_ens, ref$oof_ens)
    }
    expect_identical(ref$provenance$training_tasks$seed, one$provenance$training_tasks$seed)
  }
})
