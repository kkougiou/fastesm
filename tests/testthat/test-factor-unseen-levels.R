skip_on_cran()

test_that("spatial-block CV and projection handle unseen and single-level factor levels cleanly", {
  set.seed(4201)
  n <- 120L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  # Level 'rare_c' only appears in high-x1 spatial block (held out during spatial CV)
  cat_var <- ifelse(x1 > 1.35, "rare_c", ifelse(x2 > 0, "a", "b"))
  p_true <- stats::plogis(1.2 * x1 - 0.8 * x2 + ifelse(cat_var == "a", 0.5, -0.3))
  y <- as.integer(runif(n) < p_true)
  if (sum(y == 1L) < 15L) y[order(p_true, decreasing = TRUE)[1:20]] <- 1L

  env_df <- data.frame(
    v1 = x1, v2 = x2,
    land = factor(cat_var, levels = c("a", "b", "rare_c", "unseen_future"))
  )
  ds <- structure(list(
    y = y,
    coords = data.frame(x = x1 * 10000, y = x2 * 10000),
    env_data = env_df,
    pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
    n_pres = sum(y == 1L), n_pa_per_rep = sum(y == 0L), n_replicates = 1L
  ), class = "esm_dataset")

  fl <- esm_make_folds(ds, method = "spatial_block", k = 4L, seed = 4202L)
  new_df <- data.frame(
    v1 = c(0.1, -0.5, 1.5, NA_real_),
    v2 = c(0.2, 0.3, -0.2, 0.1),
    land = factor(c("a", "unseen_future", "rare_c", "a"),
                  levels = c("a", "b", "rare_c", "unseen_future"))
  )

  for (alg in c("glm", "gam", "maxnet")) {
    if (alg == "gam" && !requireNamespace("mgcv", quietly = TRUE)) next
    if (alg == "maxnet" && !requireNamespace("maxnet", quietly = TRUE)) next
    extra <- if (alg == "maxnet") list(class_balance = "none", algo_args = list(classes = "lq")) else list(class_balance = "equal_weight")
    ft <- do.call(esm_fit, c(list(dataset = ds, folds = fl, algorithm = alg, n_threads = 1L, seed = 1L), extra))
    ev <- esm_evaluate(ft, threshold_source = "oof")
    pr <- esm_project(ft, eval = ev, scenarios = list(Future = new_df), baseline = "Future", n_threads = 1L)
    sv <- as.numeric(pr$suitability[, "Future"])
    # Rows 1-3 have complete inputs (row 2 has unseen factor level -> re-normalised over continuous pair)
    expect_true(all(is.finite(sv[1:3])))
    # Row 4 has true missing environmental NA -> strict NA propagation preserved
    expect_true(is.na(sv[4L]))
  }
})
