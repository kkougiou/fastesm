# Synthetic fixtures for the Cycle 1 weighting and committee contracts.
cycle1_weight_fixture <- function(n_pa = 120L) {
  set.seed(614L)
  y <- c(rep(1L, 30L), rep(0L, n_pa))
  env <- data.frame(
    signal1 = rnorm(length(y), 1.1 * y),
    signal2 = rnorm(length(y), -0.8 * y),
    noise1 = rnorm(length(y)), noise2 = rnorm(length(y))
  )
  dataset <- structure(list(
    y = y, env_data = env, n_pres = sum(y == 1L),
    n_pa_per_rep = sum(y == 0L), n_replicates = 1L,
    coords = data.frame(x = seq_along(y), y = rep(0, length(y))),
    pa_table = matrix(TRUE, length(y), 1L, dimnames = list(NULL, "PA1")),
    provenance = list(stage = "synthetic_cycle1", is_lonlat = FALSE)
  ), class = "esm_dataset")
  list(dataset = dataset, folds = esm_make_folds(
    dataset, method = "stratified_kfold", k = 5L, seed = 17L
  ))
}

cycle1_fit_values <- function(fit) {
  fit[c("oof_ens", "insample_ens", "oof_by_rep", "pair_weights", "var_contrib")]
}