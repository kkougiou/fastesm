test_that("esm_make_folds handles all 5 CV methods, adaptive branching, and leak-free LOO PA holdout", {
  set.seed(401)
  n_p <- 15L; n_a <- 60L
  df <- data.frame(
    v1 = c(rnorm(n_p, 2, 0.8), rnorm(n_a, 0, 1.2)),
    v2 = c(rnorm(n_p, -1, 0.8), rnorm(n_a, 1, 1.2)),
    v3 = factor(sample(c("a", "b", "c"), n_p + n_a, replace = TRUE))
  )
  coords <- data.frame(
    x = c(runif(n_p, 0, 100), runif(n_a, 0, 100)),
    y = c(runif(n_p, 0, 100), runif(n_a, 0, 100))
  )
  # 2 PA replicates: presences 1:15 in both, PAs 16:55 in PA1 and 36:75 in PA2
  pa_tab <- matrix(FALSE, nrow = n_p + n_a, ncol = 2L, dimnames = list(NULL, c("PA1", "PA2")))
  pa_tab[1:n_p, ] <- TRUE
  pa_tab[16:55, 1L] <- TRUE
  pa_tab[36:75, 2L] <- TRUE
  ds <- structure(list(
    coords = coords, env_data = df, y = c(rep(1L, n_p), rep(0L, n_a)),
    pa_table = pa_tab, n_pres = n_p, n_replicates = 2L, provenance = list(stage = "mock")
  ), class = "esm_dataset")

  # 1. Spatial block CV
  f_sp <- esm_make_folds(ds, method = "spatial_block", k = 5L, seed = 1L)
  expect_s3_class(f_sp, "esm_folds")
  expect_equal(f_sp$method_used, "spatial_block")
  expect_equal(length(f_sp$calib_list), 2L)
  for (cm in f_sp$calib_list) {
    # Every observation held out in exact 1 fold (leak-free complete OOF)
    expect_true(all(rowSums(!cm) == 1L))
  }

  # 2. Environmental block CV
  f_ev <- esm_make_folds(ds, method = "env_block", k = 5L, seed = 2L)
  expect_equal(f_ev$method_used, "env_block")
  expect_true(all(rowSums(!f_ev$calib_list[[1L]]) == 1L))

  # 3. Stratified k-fold
  f_sk <- esm_make_folds(ds, method = "stratified_kfold", k = 5L, seed = 3L)
  expect_true(all(rowSums(!f_sk$calib_list[[1L]]) == 1L))

  # 4. Adaptive small-sample branching (15 < 20 -> switches to repeated_split)
  f_ad <- esm_make_folds(ds, method = "spatial_block", k = 5L,
                         small_n_threshold = 20L, small_n_method = "repeated_split",
                         small_n_splits = 8L, seed = 4L)
  expect_true(f_ad$branched_small_n)
  expect_equal(f_ad$method_used, "repeated_split")
  expect_equal(f_ad$n_splits, 8L)

  # 5. Stratified LOO: 1 presence + disjoint 1/n_pres partition of PAs held out per split
  f_loo <- esm_make_folds(ds, method = "loo", seed = 5L)
  expect_equal(f_loo$n_splits, n_p)
  cm1 <- f_loo$calib_list[[1L]]
  # Every presence AND every PA held out exactly once across the 15 LOO splits
  expect_true(all(rowSums(!cm1) == 1L))
  # Each LOO split holds out exactly 1 presence
  yr1 <- ds$y[attr(cm1, "row_idx")]
  expect_true(all(colSums(!cm1[yr1 == 1L, , drop = FALSE]) == 1L))
  # Each LOO split holds out at least 1 PA and trains on remaining PAs
  expect_true(all(colSums(!cm1[yr1 == 0L, , drop = FALSE]) >= 1L))
  expect_true(all(colSums(cm1[yr1 == 0L, , drop = FALSE]) >= 1L))
})

test_that("esm_select_predictors prunes collinear/VIF continuous vars, preserves categoricals and blocks, and runs RF FFS", {
  set.seed(402)
  n <- 160L
  x1 <- rnorm(n)
  x2 <- x1 * 0.96 + rnorm(n, 0, 0.1)     # highly collinear with x1
  x3 <- rnorm(n)                         # strong independent signal
  x4 <- rnorm(n)                         # pure noise
  x_const <- rep(5.0, n)                 # zero-variance
  cat_v <- factor(sample(c("forest", "shrub", "rock"), n, replace = TRUE))

  lin <- 1.8 * x1 - 1.6 * x3 + ifelse(cat_v == "forest", 0.8, -0.4)
  prob <- 1 / (1 + exp(-lin))
  y <- rbinom(n, 1L, prob)
  # Ensure clean presence-first ordering
  ord <- order(y, decreasing = TRUE)
  env_df <- data.frame(x1 = x1, x2 = x2, x3 = x3, x4 = x4, x_const = x_const, cat_v = cat_v)[ord, ]
  y <- y[ord]
  coords <- data.frame(x = runif(n, 0, 100), y = runif(n, 0, 100))
  pa_tab <- matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1"))
  ds <- structure(list(
    coords = coords, env_data = env_df, y = y, pa_table = pa_tab,
    n_pres = sum(y == 1L), n_replicates = 1L, provenance = list(stage = "mock")
  ), class = "esm_dataset")

  # Step A: VIF + cor pruning with block preservation
  vs_vif <- esm_select_predictors(
    ds, method = "vif_only", cor_max = 0.7, vif_max = 5,
    blocks = list(clim = c("x1", "x2", "x3"), noise = "x4", lulc = "cat_v"),
    min_per_block = 1L
  )
  expect_s3_class(vs_vif, "esm_varselect")
  expect_false("x_const" %in% vs_vif$selected_vars)
  expect_true("cat_v" %in% vs_vif$selected_vars)        # categorical preserved
  expect_true(xor("x1" %in% vs_vif$selected_vars, "x2" %in% vs_vif$selected_vars)) # collinear pair pruned
  expect_true("x3" %in% vs_vif$selected_vars)
  expect_true("x4" %in% vs_vif$selected_vars)           # protected by min_per_block = 1L

  # Step B: Fast RF FFS should pick the strong signal vars (x1/x2 + x3) over pure noise x4
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 4L, seed = 9L)
  vs_ffs <- esm_select_predictors(
    ds, method = "ffs", cor_max = 0.7, vif_max = 5, folds = folds,
    ffs_metric = "auc", ffs_min_gain = 0.01, num_trees = 150L, seed = 9L
  )
  expect_s3_class(vs_ffs, "esm_varselect")
  expect_true(is.data.frame(vs_ffs$ffs_trace))
  expect_true(all(c("x3") %in% vs_ffs$selected_vars))
  expect_true(any(c("x1", "x2") %in% vs_ffs$selected_vars))
})
