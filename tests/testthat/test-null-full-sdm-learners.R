test_that("model_scope = 'full_sdm' 9-learner multivariate p = 3 acceptance tests & obs_fit guard", {
  skip_on_cran()
  expect_true(utils::packageVersion("fastesm") >= "1.2.0")

  # Construct p = 3 synthetic dataset where 3rd variable (bio3) carries the PRIMARY ecological signal!
  set.seed(2026)
  n_p <- 24L; n_a <- 72L; n_tot <- n_p + n_a
  x_c <- stats::runif(n_tot, 0, 10000)
  y_c <- stats::runif(n_tot, 0, 10000)
  bio1 <- stats::rnorm(n_tot, 0, 1)
  bio2 <- stats::rnorm(n_tot, 0, 1)
  bio3 <- c(stats::rnorm(n_p, 2.2, 0.6), stats::rnorm(n_a, -0.5, 0.8))

  ds <- structure(
    list(
      coords = data.frame(x = x_c, y = y_c, cell = seq_len(n_tot)),
      env_data = data.frame(bio1 = bio1, bio2 = bio2, bio3 = bio3),
      y = c(rep(1L, n_p), rep(0L, n_a)),
      pa_table = matrix(TRUE, nrow = n_tot, ncol = 1L, dimnames = list(NULL, "PA1")),
      n_pres = n_p, n_pa_per_rep = n_a, n_replicates = 1L,
      accessible_area = NULL, provenance = list(stage = "test")
    ),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)

  # Incompatible bivariate esm_fit MUST be rejected loudly under model_scope = "full_sdm"!
  biv_fit <- esm_fit(ds, vars = c("bio1", "bio2", "bio3"), folds = folds, algorithm = "glm", seed = 1L)
  expect_error(
    esm_null_test(ds, obs_fit = biv_fit, folds = folds, n_rep = 2L,
                  model_scope = "full_sdm", algorithm = "glm"),
    "incompatible"
  )

  # All 9 multivariate learners tested on p = 3 (refit_folds + OR10, plus empirical_folds check on glm/rf)
  learner_pkgs <- c(
    rf     = "ranger",
    glm    = "stats",
    gam    = "mgcv",
    ann    = "nnet",
    gbm    = "gbm",
    maxnet = "maxnet",
    sre    = "stats",
    mars   = "earth",
    svm    = "kernlab"
  )

  for (alg in names(learner_pkgs)) {
    pkg_req <- learner_pkgs[[alg]]
    if (!requireNamespace(pkg_req, quietly = TRUE)) next
    nt <- esm_null_test(
      ds, vars = c("bio1", "bio2", "bio3"), folds = folds, n_rep = 2L,
      method = "random", model_scope = "full_sdm", algorithm = alg,
      fit_args = list(cv_num_trees = 40L), compute_or10 = TRUE, seed = 7L
    )
    expect_s3_class(nt, "esm_null_test")
    expect_identical(nt$provenance$model_scope, "full_sdm")
    expect_true(is.finite(nt$observed["AUC"]), info = paste("alg =", alg))
    expect_gt(nt$observed["AUC"], 0.70, label = paste("observed AUC for", alg))
    expect_true(is.finite(nt$observed["OR10"]), info = paste("observed OR10 for", alg))
    expect_true(all(nt$null_dist$accepted), info = paste("accepted for", alg))
    expect_true(all(is.finite(nt$null_dist$OR10)), info = paste("null OR10 for", alg))
  }

  # Also verify empirical_folds with model_scope = "full_sdm"
  nt_emp <- esm_null_test(
    ds, vars = c("bio1", "bio2", "bio3"), folds = folds, n_rep = 2L,
    method = "random", partition_mode = "empirical_folds",
    model_scope = "full_sdm", algorithm = "glm", seed = 7L
  )
  expect_true(all(nt_emp$null_dist$accepted))
  expect_gt(nt_emp$observed["AUC"], 0.85)
})
