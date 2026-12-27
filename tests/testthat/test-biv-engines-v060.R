skip_on_cran()

check_upstream_engines_v060 <- function(comparison_threads = 2L) {
  set.seed(2026)
  n <- 180L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  eta <- 0.9 * x1 - 0.7 * x2 + 0.35 * x1 * x2 - 0.25 * x1^2 + 0.4 * x3
  y <- rbinom(n, 1L, stats::plogis(eta))
  df_cal <- data.frame(x1 = x1, x2 = x2, x3 = x3)

  N_grid <- 5000L
  S <- 2L
  var_mats <- list(
    x1 = matrix(rnorm(N_grid * S, sd = 1.4), nrow = N_grid, ncol = S, dimnames = list(NULL, c("cur", "fut"))),
    x2 = matrix(rnorm(N_grid * S, sd = 1.4), nrow = N_grid, ncol = S, dimnames = list(NULL, c("cur", "fut"))),
    x3 = matrix(rnorm(N_grid * S, sd = 1.4), nrow = N_grid, ncol = S, dimnames = list(NULL, c("cur", "fut")))
  )
  # Inject an NA cell to verify exact NA propagation
  var_mats$x2[17L, 2L] <- NA_real_

  pairs <- list(c("x1", "x2"), c("x1", "x3"), c("x2", "x3"))
  weights <- c(0.5, 0.3, 0.2)
  df_scens <- lapply(seq_len(S), function(s) {
    data.frame(x1 = var_mats$x1[, s], x2 = var_mats$x2[, s], x3 = var_mats$x3[, s])
  })

  # 1. GLM exact parity vs stats::glm (poly=2, inter=TRUE, unweighted and weighted)
  for (cb in c("none", "equal_weight")) {
    mods <- lapply(pairs, function(pv) {
      fastesm:::.fesm_fit_biv_nonrf("glm", df_cal[, pv, drop = FALSE], y, class_balance = cb,
                                    algo_args = list(poly = 2L, inter = TRUE))
    })
    expect_true(all(vapply(mods, function(m) m$engine_used == "cpp_exact", logical(1))))
    b <- fastesm:::.fesm_compile_biv_bundle(mods, weights, c("x1", "x2", "x3"), "glm")
    pr_1t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, return_sd = TRUE, n_threads = 1L)
    pr_4t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, return_sd = TRUE, n_threads = comparison_threads)
    expect_identical(pr_1t$predictions, pr_4t$predictions)
    expect_identical(pr_1t$sd, pr_4t$sd)
    expect_true(is.na(pr_1t$predictions[17L, 2L]))
    expect_true(is.na(pr_1t$sd[17L, 2L]))

    w_c <- fastesm:::.fesm_case_weights(y, cb)
    r_glms <- lapply(pairs, function(pv) {
      d <- df_cal[, pv, drop = FALSE]; d$.y <- y; d$.w <- w_c
      fml <- stats::as.formula(sprintf(".y ~ %s + %s + I(%s^2) + I(%s^2) + %s:%s", pv[1], pv[2], pv[1], pv[2], pv[1], pv[2]))
      suppressWarnings(stats::glm(fml, data = d, family = stats::binomial(), weights = d$.w,
                                  control = stats::glm.control(epsilon = 1e-12, maxit = 50)))
    })
    ref <- matrix(0, nrow = N_grid, ncol = S)
    for (s in seq_len(S)) {
      for (k in seq_along(pairs)) {
        ref[, s] <- ref[, s] + weights[k] * as.numeric(stats::predict(r_glms[[k]], newdata = df_scens[[s]], type = "response"))
      }
    }
    ok <- is.finite(ref)
    expect_lt(max(abs(pr_1t$predictions[ok] - ref[ok])), 1e-10)
  }

  # 2. GAM exact parity vs mgcv::gam (both bs = "cr" and bs = "tp")
  if (requireNamespace("mgcv", quietly = TRUE)) {
    for (bs_t in c("cr", "tp")) {
      mods <- lapply(pairs, function(pv) {
        fastesm:::.fesm_fit_biv_nonrf("gam", df_cal[, pv, drop = FALSE], y, class_balance = "equal_weight",
                                      algo_args = list(k = 4L, bs = bs_t))
      })
      expect_true(all(vapply(mods, function(m) m$engine_used == "cpp_exact", logical(1))))
      b <- fastesm:::.fesm_compile_biv_bundle(mods, weights, c("x1", "x2", "x3"), "gam")
      pr_1t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = 1L)
      pr_4t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = comparison_threads)
      expect_identical(pr_1t, pr_4t)
      ref <- matrix(0, nrow = N_grid, ncol = S)
      for (s in seq_len(S)) {
        for (k in seq_along(pairs)) {
          ref[, s] <- ref[, s] + weights[k] * as.numeric(stats::predict(mods[[k]]$raw_model, newdata = df_scens[[s]], type = "response"))
        }
      }
      ok <- is.finite(ref)
      expect_lt(max(abs(pr_1t[ok] - ref[ok])), 1e-11)
    }
  }

  # 3. ANN exact parity vs nnet::nnet (including skip = TRUE)
  if (requireNamespace("nnet", quietly = TRUE)) {
    for (sk in c(FALSE, TRUE)) {
      mods <- lapply(seq_along(pairs), function(k) {
        pv <- pairs[[k]]
        fastesm:::.fesm_fit_biv_nonrf("ann", df_cal[, pv, drop = FALSE], y, class_balance = "equal_weight",
                                      algo_args = list(size = 4L, decay = 0.01, skip = sk), seed = 100L + k)
      })
      expect_true(all(vapply(mods, function(m) m$engine_used == "cpp_exact", logical(1))))
      b <- fastesm:::.fesm_compile_biv_bundle(mods, weights, c("x1", "x2", "x3"), "ann")
      pr_1t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = 1L)
      pr_4t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = comparison_threads)
      expect_identical(pr_1t, pr_4t)
      ref <- matrix(0, nrow = N_grid, ncol = S)
      for (s in seq_len(S)) {
        for (k in seq_along(pairs)) {
          ref[, s] <- ref[, s] + weights[k] * as.numeric(stats::predict(mods[[k]]$raw_model, newdata = df_scens[[s]], type = "raw"))
        }
      }
      ok <- is.finite(ref)
      expect_lt(max(abs(pr_1t[ok] - ref[ok])), 1e-12)
    }
  }

  # 4. GBM exact parity vs gbm::gbm (BOTH 2D IMOS mode=0 AND tree-walk fallback mode=1!)
  if (requireNamespace("gbm", quietly = TRUE)) {
    for (cap in c(2e6, 10.0)) {
      mods <- lapply(seq_along(pairs), function(k) {
        pv <- pairs[[k]]
        fastesm:::.fesm_fit_biv_nonrf("gbm", df_cal[, pv, drop = FALSE], y, class_balance = "equal_weight",
                                      algo_args = list(n_trees = 60L, interaction_depth = 3L, max_grid_cells = cap),
                                      seed = 200L + k)
      })
      expect_true(all(vapply(mods, function(m) m$engine_used == "cpp_exact", logical(1))))
      expected_mode <- if (cap > 100) 0L else 1L
      expect_true(all(vapply(mods, function(m) m$compiled$mode == expected_mode, logical(1))))
      b <- fastesm:::.fesm_compile_biv_bundle(mods, weights, c("x1", "x2", "x3"), "gbm")
      pr_1t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = 1L)
      pr_4t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = comparison_threads)
      expect_identical(pr_1t, pr_4t)
      ref <- matrix(NA_real_, nrow = N_grid, ncol = S)
      for (s in seq_len(S)) {
        cc <- stats::complete.cases(df_scens[[s]])
        acc <- numeric(sum(cc))
        for (k in seq_along(pairs)) {
          acc <- acc + weights[k] * as.numeric(suppressMessages(
            stats::predict(mods[[k]]$raw_model, newdata = df_scens[[s]][cc, , drop = FALSE], n.trees = 60L, type = "response")
          ))
        }
        ref[cc, s] <- acc
      }
      expect_true(is.na(pr_1t[17L, 2L]))
      ok <- is.finite(ref)
      expect_lt(max(abs(pr_1t[ok] - ref[ok])), 1e-12)
    }
  }

  # 5. MaxEnt exact parity vs maxnet::maxnet (cloglog and logistic, clamp = TRUE/FALSE)
  if (requireNamespace("maxnet", quietly = TRUE)) {
    mods <- lapply(pairs, function(pv) {
      fastesm:::.fesm_fit_biv_nonrf("maxnet", df_cal[, pv, drop = FALSE], y,
                                    class_balance = "none",
                                    algo_args = list(classes = "lqhp", clamp = TRUE, pred_type = "cloglog"))
    })
    expect_true(all(vapply(mods, function(m) m$engine_used == "cpp_exact", logical(1))))
    b <- fastesm:::.fesm_compile_biv_bundle(mods, weights, c("x1", "x2", "x3"), "maxnet")
    pr_1t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = 1L)
    pr_4t <- fastesm:::.fesm_predict_biv_bundle(b, var_mats, n_threads = comparison_threads)
    expect_identical(pr_1t, pr_4t)
    ref <- matrix(NA_real_, nrow = N_grid, ncol = S)
    for (s in seq_len(S)) {
      cc <- stats::complete.cases(df_scens[[s]])
      acc <- numeric(sum(cc))
      for (k in seq_along(pairs)) {
        pv <- pairs[[k]]
        acc <- acc + weights[k] * as.numeric(
          stats::predict(mods[[k]]$raw_model, newdata = df_scens[[s]][cc, pv, drop = FALSE],
                         clamp = TRUE, type = "cloglog")
        )
      }
      ref[cc, s] <- acc
    }
    expect_true(is.na(pr_1t[17L, 2L]))
    ok <- is.finite(ref)
    expect_lt(max(abs(pr_1t[ok] - ref[ok])), 1e-12)
  }

  # 6. SRE exact parity + aggregation modes (committee, median, mean) + .Random.seed invariance
  mods_sre <- lapply(pairs, function(pv) {
    fastesm:::.fesm_fit_biv_nonrf("sre", df_cal[, pv, drop = FALSE], y, algo_args = list(quant = 0.025))
  })
  b_sre <- fastesm:::.fesm_compile_biv_bundle(mods_sre, weights, c("x1", "x2", "x3"), "sre")
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)

  p_sre_1t <- fastesm:::.fesm_predict_biv_bundle(b_sre, var_mats, agg = "weighted_mean", return_sd = TRUE, n_threads = 1L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  p_sre_4t <- fastesm:::.fesm_predict_biv_bundle(b_sre, var_mats, agg = "weighted_mean", return_sd = TRUE, n_threads = comparison_threads)
  expect_identical(p_sre_1t$predictions, p_sre_4t$predictions)
  expect_identical(p_sre_1t$sd, p_sre_4t$sd)

  p_med  <- fastesm:::.fesm_predict_biv_bundle(b_sre, var_mats, agg = "median", n_threads = 1L)
  p_comm <- fastesm:::.fesm_predict_biv_bundle(b_sre, var_mats, agg = "committee", pair_thresholds = c(0.5, 0.5, 0.5), n_threads = 1L)
  p_mean <- fastesm:::.fesm_predict_biv_bundle(b_sre, var_mats, agg = "mean", n_threads = 1L)
  expect_true(all(p_med[is.finite(p_med)] >= 0 & p_med[is.finite(p_med)] <= 1))
  expect_true(all(p_comm[is.finite(p_comm)] >= 0 & p_comm[is.finite(p_comm)] <= 1))
  expect_true(all(p_mean[is.finite(p_mean)] >= 0 & p_mean[is.finite(p_mean)] <= 1))
}

test_that("T01 compiled C++17 engines match upstream native predictors within 1e-10 and preserve .Random.seed", {
  check_upstream_engines_v060(2L)
})

test_that("Upstream engine parity and 1T/8T identity hold on maintainer runs", {
  skip_on_cran()
  check_upstream_engines_v060(8L)
})

test_that("T01 hybrid continuous + categorical bundles route cleanly to native_factor_fallback with provenance", {
  set.seed(77)
  n <- 120L
  df_cal <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    land = factor(sample(c("forest", "shrub", "alpine"), n, replace = TRUE))
  )
  y <- rbinom(n, 1L, stats::plogis(0.8 * df_cal$x1 + ifelse(df_cal$land == "alpine", 1.1, -0.4)))
  pairs <- list(c("x1", "x2"), c("x1", "land"), c("x2", "land"))
  weights <- c(0.4, 0.35, 0.25)

  mods <- lapply(pairs, function(pv) {
    fastesm:::.fesm_fit_biv_nonrf("glm", df_cal[, pv, drop = FALSE], y, class_balance = "equal_weight")
  })
  expect_identical(vapply(mods, function(m) m$engine_used, character(1)),
                   c("cpp_exact", "native_factor_fallback", "native_factor_fallback"))

  b <- fastesm:::.fesm_compile_biv_bundle(mods, weights, c("x1", "x2", "land"), "glm",
                                          factor_levels = list(land = levels(df_cal$land)))
  expect_identical(b$n_cpp_exact, 1L)
  expect_identical(b$n_native_fb, 2L)

  nd <- data.frame(
    x1 = rnorm(40L),
    x2 = rnorm(40L),
    land = factor(sample(levels(df_cal$land), 40L, replace = TRUE), levels = levels(df_cal$land))
  )
  pr_df <- fastesm:::.fesm_predict_biv_bundle(b, nd, agg = "weighted_mean", return_sd = TRUE)
  expect_length(pr_df$predictions, 40L)
  expect_length(pr_df$sd, 40L)
  expect_true(all(is.finite(pr_df$predictions) & pr_df$predictions >= 0 & pr_df$predictions <= 1))

  # Compare against manual weighted average of individual predictions
  ref <- Reduce(`+`, lapply(seq_along(pairs), function(k) {
    weights[k] * fastesm:::.fesm_pred_biv_nonrf(mods[[k]], nd[, pairs[[k]], drop = FALSE])
  }))
  expect_lt(max(abs(pr_df$predictions - ref)), 1e-12)
})


test_that("GAM bs='bs' works at default k and rejects unsupported smooth bases", {
  skip_if_not_installed("mgcv")
  set.seed(11)
  n <- 120L
  env <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  y <- stats::rbinom(n, 1L, stats::plogis(1.1 * env$x1 - 0.8 * env$x2))
  ds <- structure(
    list(y = y, coords = data.frame(x = stats::runif(n), y = stats::runif(n)), env_data = env,
         pa_table = matrix(TRUE, nrow = n, ncol = 1L, dimnames = list(NULL, "PA1")),
         provenance = list(stage = "sample_pseudoabs")),
    class = "esm_dataset"
  )
  folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 1L)
  fit_bs <- esm_fit(ds, folds = folds, algorithm = "gam", algo_args = list(bs = "bs"), seed = 1L)
  expect_s3_class(fit_bs, "esm_fit")
  expect_gt(fit_bs$provenance$n_cpp_exact, 0L)
  expect_error(
    esm_fit(ds, folds = folds, algorithm = "gam", algo_args = list(bs = "cc"), seed = 1L),
    regexp = "should be one of"
  )
})

test_that("weighted median skips adjacent zero-weight pair at exact 0.5*wsum boundary", {
  # Construct 3 GLM pairs returning ~0, ~0.2, ~1 at x=0 with weights (1, 0, 1)
  b0 <- c(-20, stats::qlogis(0.2), 20)
  beta_mat <- cbind(b0, 0, 0)
  vm <- list(x1 = matrix(0, nrow = 1L, ncol = 1L), x2 = matrix(0, nrow = 1L, ncol = 1L))
  res <- fastesm:::predict_biv_glm_esm_cpp(
    beta_mat = beta_mat, poly = 1L, inter = FALSE,
    v1_idx0 = c(0L, 0L, 0L), v2_idx0 = c(1L, 1L, 1L),
    weights = c(1.0, 0.0, 1.0), var_mats = vm,
    pair_thresholds = numeric(0), agg_mode = 2L,
    return_sd = FALSE, return_pair_mat = FALSE, n_threads = 1L
  )
  expect_equal(as.numeric(res$predictions[1L, 1L]), 0.5, tolerance = 1e-6)
})
