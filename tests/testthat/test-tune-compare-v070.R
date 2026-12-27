skip_on_cran()

make_tune_dataset_v070 <- function() {
  set.seed(703)
  n <- 80L
  env <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  y <- rbinom(n, 1, plogis(0.7 * env$x1 - 0.5 * env$x2))
  structure(list(env_data = env, y = y,
    coords = data.frame(x = seq_len(n), y = seq_len(n) %% 9),
    pa_table = matrix(TRUE, n, 1, dimnames = list(NULL, "PA1")),
    provenance = list(is_lonlat = FALSE)), class = "esm_dataset")
}

test_that("unified tuning preserves the winning recipe and exact OOF score", {
  ds <- make_tune_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2, seed = 31)
  grids <- list(rf = data.frame(min_node_size = c(3L, 7L)),
    glm = data.frame(poly = 1:2), gam = data.frame(k = c(3L, 4L)),
    ann = data.frame(size = c(2L, 3L)), sre = data.frame(quant = c(0, 0.05)))
  if (requireNamespace("gbm", quietly = TRUE)) grids$gbm <- data.frame(n_trees = c(20L, 30L))
  if (requireNamespace("maxnet", quietly = TRUE)) grids$maxnet <- data.frame(regmult = c(1, 2))
  if (requireNamespace("earth", quietly = TRUE)) grids$mars <- data.frame(degree = 1:2)
  if (requireNamespace("kernlab", quietly = TRUE)) grids$svm <- data.frame(C = c(0.5, 1))
  for (algorithm in names(grids)) {
    before <- .Random.seed
    tuned <- esm_tune(ds, algorithm, folds = folds, grid = grids[[algorithm]],
      metric = "auc", weighting = "equal", num_trees = 20L, cv_num_trees = 20L, seed = 77)
    expect_s3_class(tuned, "esm_tune")
    expect_identical(tuned$best_eval$metrics$AUC, tuned$results$score[1L])
    expect_identical(tuned$best_fit$provenance$seed, tuned$results$candidate_seed[1L])
    expect_identical(tuned$best_fit$folds, folds)
    expect_identical(.Random.seed, before)
    expect_true(all(diff(tuned$results$score) <= 0))
    expect_output(print(tuned), algorithm)
    expect_identical(tuned$provenance$candidate_seeds, 78:79)
  }
})

test_that("candidate parallelism is deterministic and releases workers", {
  skip_on_cran()
  old_opt <- options(fastesm.max_commit_gb = 130)
  on.exit(options(old_opt), add = TRUE)
  ds <- make_tune_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2, seed = 31)
  grid <- data.frame(poly = 1:2)
  set.seed(704)
  before <- .Random.seed
  connections <- nrow(showConnections())
  one <- esm_tune(ds, "glm", folds = folds, grid = grid, metric = "auc", weighting = "equal")
  two <- esm_tune(ds, "glm", folds = folds, grid = grid, metric = "auc", weighting = "equal", n_workers = 2)
  expect_identical(one$results, two$results)
  expect_identical(one$best_fit$oof_ens, two$best_fit$oof_ens)
  expect_identical(.Random.seed, before)
  expect_equal(nrow(showConnections()), connections)
})

test_that("tuning rejects invalid grids, retains candidate errors and supports no refit", {
  ds <- make_tune_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2)
  fit <- esm_tune(ds, "glm", folds = folds, grid = data.frame(poly = c(3L, 1L)),
                  refit = FALSE, weighting = "equal")
  expect_null(fit$best_fit)
  expect_identical(fit$best_args$poly, 1L)
  expect_true(nzchar(fit$results$error[2]))
  expect_true(is.na(fit$results$score[2]))
  expect_error(esm_tune(ds, "glm", grid = data.frame(poly = NA_real_)), "no missing")
  expect_error(esm_tune(ds, "glm", grid = data.frame(nonsense = 1)), "Unsupported")
  expect_error(esm_tune(ds, "glm", n_workers = 13), "1 to 12")
  expect_error(esm_tune(ds, "glm", memory_budget_gb = 1e-9), "memory")
  expect_error(esm_tune(ds, "glm", folds = folds, grid = data.frame(poly = 3)), "No candidate")
})

test_that("aligned comparison includes all six consensus rules and correct ranks", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  ds <- make_tune_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2)
  multi <- esm_fit_multi(ds, algorithms = c("glm", "sre"), folds = folds, weighting = "equal")
  rules <- c("weighted_mean", "mean", "median", "committee", "mean_thr", "mean_sup")
  comparison <- esm_compare_algorithms(multi, consensus_methods = rules,
    ensemble_args = list(weighting = "equal"), sfbi_method = "kde",
    scenarios = list(current = ds$env_data), correlation_heatmap = TRUE)
  expect_equal(nrow(comparison$table), 8L)
  expect_true(inherits(comparison$plot, "ggplot"))
  expect_identical(comparison$metric_plot$theme$plot.background$fill, "#FFFFFF")
  expect_equal(dim(comparison$cor_matrix), c(8L, 8L))
  expect_equal(dim(comparison$projection_cor$current), c(8L, 8L))
  table <- comparison$table
  metrics <- comparison$provenance$rank_metrics
  oracle <- rowMeans(vapply(metrics, function(metric) rank(
    if (metric %in% c("Brier", "ECE")) table[[metric]] else -table[[metric]]), numeric(8)))
  expect_equal(table$mean_rank, oracle)
  expect_true(all(diff(table$mean_rank) >= 0))
  pair <- fastesm:::.fesm_compare_models_v070(multi)
  pair[[2]]$y <- rev(pair[[2]]$y)
  expect_error(esm_compare_algorithms(pair, plot = FALSE), "aligned")
  pair <- fastesm:::.fesm_compare_models_v070(multi)
  pair[[2]]$oof_ens[1] <- NA_real_
  expect_error(esm_compare_algorithms(pair, plot = FALSE), "finite OOF")
  constant <- cbind(a = rep(0.5, 10), b = seq_len(10))
  result <- fastesm:::.fesm_cor_v070(constant)
  expect_true(all(is.na(result[1, ])))
  expect_equal(result[2, 2], 1, tolerance = 1e-15)
})


test_that("Boyce-TSS preserves negative CBI and undefined components", {
  metrics <- data.frame(CBI = c(-0.8, 0.5, NA, 0.3), MaxTSS = c(0.2, 0.7, 0.8, NA))
  score <- fastesm:::.fesm_tune_score_v070(metrics, "boyce_tss")
  expect_equal(score, c(-0.3, 0.6, NA, NA))
  ds <- make_tune_dataset_v070()
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 2)
  tuned <- esm_tune(ds, "glm", folds = folds, grid = data.frame(poly = 1:2),
                    metric = "boyce_tss", weighting = "equal")
  expect_identical(tuned$results$score, (tuned$results$CBI + tuned$results$MaxTSS) / 2)
  expect_identical(tuned$results$score[1],
    (tuned$best_eval$metrics$CBI + tuned$best_eval$metrics$MaxTSS) / 2)
})


test_that("integer calibration predictors combine without weakening alignment", {
  ds <- make_tune_dataset_v070()
  ds$env_data[] <- lapply(ds$env_data,function(x) as.integer(round(x*10)))
  folds <- esm_make_folds(ds,method="stratified_kfold",k=2L,seed=31L)
  multi <- esm_fit_multi(ds,algorithms=c("glm","sre"),folds=folds,
    weighting="equal",n_threads=1L,seed=12L)
  expect_type(multi$fits$glm$cal_env,"integer")
  expect_s3_class(esm_ensemble(multi),"esm_ensemble")
  altered <- multi
  altered$fits$sre$cal_env[1,1] <- altered$fits$sre$cal_env[1,1]+1L
  expect_error(esm_ensemble(altered),"align exactly")
})
