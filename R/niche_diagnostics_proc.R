#' Pre-Modeling Univariate & Mahalanobis PERMANOVA Niche Signal Test
#'
#' Tests whether observed species occurrences occupy a non-random subset of
#' available environmental space (`M`) prior to model fitting using both
#' univariate permutation tests (mean and SD shift per predictor) and an
#' \eqn{O(N \cdot P)} C++17 OpenMP Mahalanobis-whitened PERMANOVA.
#'
#' @param dataset An `"esm_dataset"` object (or `data.frame` containing `y` and
#'   numeric predictor columns).
#' @param vars Optional character vector of continuous predictor names. Response
#'   (`"y"`) and coordinate names (`"x"`, `"y_coord"`, `"lon"`, `"lat"`,
#'   `"longitude"`, `"latitude"`) are explicitly rejected even when supplied in
#'   `vars` to prevent response leakage.
#' @param n_perm Number of permutations for univariate and PERMANOVA tests
#'   (default `999L`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @param cohort_bh Collect raw PERMANOVA, mean and breadth components for
#'   [esm_cohort_bh()]. Existing within-taxon adjustments are retained.
#' @param species Taxon identifier when collecting components.
#' @param design_id Prespecified analysis ID, including sampling protocol.
#' @details Exchangeability holds under the pooled presence + background sample
#'   representing accessible area `M` (`Cobos & Peterson, 2022`). `$has_signal`
#'   is a descriptive summary indicator (`PERMANOVA p <= 0.05` or any univariate
#'   `p_mean <= 0.05`); `$has_signal_bh` provides the Benjamini--Hochberg
#'   multiplicity-adjusted global summary (`PERMANOVA p <= 0.05` or any
#'   `p_mean_bh <= 0.05`).
#'
#' @return An object of class `"esm_niche_signal"` containing `$univariate`
#'   (`data.frame` of observed vs. background mean/SD, standardized shifts,
#'   two-tailed permutation p-values, and BH-adjusted `p_mean_bh`),
#'   `$permanova` (algebraically computed `pseudo_F` and `R2`, and a finite
#'   Monte Carlo permutation `p_value` calculated as `(ge_cnt + 1)/(B + 1)`),
#'   descriptive
#'   `$has_signal`, BH-adjusted `$has_signal_bh`, and `esmverse_meta_v1`.
#' @references
#' Arias-Giraldo, L. F. & Cobos, M. E. (2024). enmpa: An R package for
#' ecological niche modeling using presence-absence data and generalized linear
#' models. *Biodiversity Informatics*, 18, 28-42.
#' <https://doi.org/10.17161/bi.v18i.21742>.
#'
#' Arias-Giraldo, L. F., Cobos, M. E. & Peterson, A. T. (2023). *enmpa:
#' Ecological Niche Modeling using Presence-Absence Data*. R package version
#' 0.1.5. <https://doi.org/10.32614/CRAN.package.enmpa>.
#' (`enmpa::niche_signal()`.)
#'
#' Cobos, M. E. & Peterson, A. T. (2022). Detecting signals of species'
#' ecological niches in results of studies with defined sampling protocols:
#' example application to pathogen niches. *Biodiversity Informatics*, 17,
#' 50-58. <https://doi.org/10.17161/bi.v17i.15985>.
#'
#' Anderson, M. J. (2001). A new method for non-parametric multivariate analysis
#' of variance. *Austral Ecology*, 26(1), 32-46.
#' <https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.
#' @export
esm_niche_signal <- function(
  dataset,
  vars = NULL,
  n_perm = 999L,
  seed = 1L,
  n_threads = 1L,
  cohort_bh = FALSE,
  species = NULL,
  design_id = NULL
) {
  if (!is.logical(cohort_bh) || length(cohort_bh) != 1L || is.na(cohort_bh)) {
    stop("cohort_bh must be TRUE or FALSE.", call. = FALSE)
  }
  if (cohort_bh) {
    .cohort_id(species)
    .cohort_id(design_id)
  }
  if (inherits(dataset, "esm_dataset")) {
    env_df <- dataset$env_data
    y <- as.integer(dataset$y)
  } else if (is.data.frame(dataset) && "y" %in% names(dataset)) {
    env_df <- dataset
    y <- as.integer(dataset$y)
  } else {
    stop(
      "`dataset` must be an `esm_dataset` or `data.frame` with a binary `y` column.",
      call. = FALSE
    )
  }
  # case-insensitive expanded response/coordinate/admin leakage guard
  forbidden_lower <- c(
    "y",
    "y_bin",
    "x",
    "y_coord",
    "lon",
    "lat",
    "longitude",
    "latitude",
    "decimallongitude",
    "decimallatitude",
    "id",
    "row_id",
    "fold",
    "replicate",
    "cell"
  )
  num_v <- names(env_df)[vapply(env_df, is.numeric, logical(1))]
  if (is.null(vars)) {
    vars <- num_v[!(tolower(num_v) %in% forbidden_lower)]
  } else {
    vars_req <- as.character(vars)
    bad_v <- vars_req[tolower(vars_req) %in% forbidden_lower]
    if (length(bad_v) > 0L) {
      stop(
        sprintf(
          "`vars` cannot include response, coordinate, or metadata column(s): %s.",
          paste(bad_v, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    miss_v <- setdiff(vars_req, num_v)
    if (length(miss_v) > 0L) {
      stop(
        sprintf("Requested `vars` missing or non-numeric: %s.", paste(miss_v, collapse = ", ")),
        call. = FALSE
      )
    }
    vars <- unique(vars_req)
  }
  if (length(vars) < 1L) {
    stop("At least 1 numeric predictor is required.", call. = FALSE)
  }

  M <- as.matrix(env_df[, vars, drop = FALSE])
  storage.mode(M) <- "double"
  # Reject non-finite values (Inf/-Inf/NaN/NA) explicitly
  if (any(is.infinite(M))) {
    stop(
      "`esm_niche_signal()` does not accept infinite (`Inf`/`-Inf`) predictor values.",
      call. = FALSE
    )
  }
  ok <- stats::complete.cases(M) & y %in% c(0L, 1L)
  M <- M[ok, , drop = FALSE]
  y <- y[ok]
  n_p <- sum(y == 1L)
  n_b <- sum(y == 0L)
  if (n_p < 2L || n_b < 2L) {
    stop("Need >= 2 presences and >= 2 background/PA points.", call. = FALSE)
  }

  sds_chk <- apply(M, 2L, stats::sd)
  if (!any(is.finite(sds_chk) & sds_chk > 1e-12)) {
    stop("All selected predictors have zero variance.", call. = FALSE)
  }

  B <- max(19L, as.integer(n_perm))
  N <- nrow(M)

  # Univariate permutation tests (mean shift & SD ratio), without mutating global RNG state
  uni_rows <- .fesm_with_seed(
    seed,
    lapply(seq_along(vars), function(j) {
      v <- M[, j]
      vp <- v[y == 1L]
      obs_m <- mean(vp)
      obs_sd <- stats::sd(vp)
      bg_m <- mean(v)
      bg_sd <- stats::sd(v)
      null_m <- numeric(B)
      null_sd <- numeric(B)
      for (b in seq_len(B)) {
        s <- v[sample.int(N, size = n_p, replace = FALSE)]
        null_m[b] <- mean(s)
        null_sd[b] <- stats::sd(s)
      }
      p_m <- (sum(abs(null_m - bg_m) >= abs(obs_m - bg_m) - 1e-12) + 1.0) / (B + 1.0)
      p_sd <- (sum(null_sd <= obs_sd + 1e-12) + 1.0) / (B + 1.0)
      data.frame(
        variable = vars[j],
        pres_mean = obs_m,
        bg_mean = bg_m,
        std_shift = if (is.finite(bg_sd) && bg_sd > 0) (obs_m - bg_m) / bg_sd else 0.0,
        pres_sd = obs_sd,
        bg_sd = bg_sd,
        sd_ratio = if (is.finite(bg_sd) && bg_sd > 0) obs_sd / bg_sd else 1.0,
        p_mean = p_m,
        p_sd_narrow = p_sd,
        stringsAsFactors = FALSE
      )
    })
  )
  uni_df <- do.call(rbind, uni_rows)

  # Exact O(N * P) Mahalanobis-whitened PERMANOVA in C++17 OpenMP!
  sds <- apply(M, 2L, stats::sd)
  keep_c <- is.finite(sds) & sds > 1e-12
  Z <- scale(M[, keep_c, drop = FALSE])
  S <- stats::cov(Z)
  diag(S) <- diag(S) + 1e-6
  eig <- eigen(S, symmetric = TRUE)
  ev <- pmax(1e-8, eig$values)
  W_half <- eig$vectors %*% diag(ev^(-0.5), length(ev)) %*% t(eig$vectors)
  Z_white <- Z %*% W_half

  nt_use <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  perm_res <- mahalanobis_permanova_cpp(
    Z_white = Z_white,
    is_pres = as.integer(y == 1L),
    n_perm = B,
    seed = as.integer(seed),
    n_threads = nt_use
  )

  # joint BH adjustment across PERMANOVA + all univariate mean & dispersion tests!
  n_u <- nrow(uni_df)
  all_p_bh <- stats::p.adjust(c(perm_res$p_value, uni_df$p_mean, uni_df$p_sd_narrow), method = "BH")
  perm_res$p_value_bh <- all_p_bh[1L]
  uni_df$p_mean_bh <- all_p_bh[1L + seq_len(n_u)]
  uni_df$p_sd_bh <- all_p_bh[1L + n_u + seq_len(n_u)]

  out_ns <- structure(
    list(
      univariate = uni_df,
      permanova = perm_res,
      has_signal = isTRUE(perm_res$p_value <= 0.05) ||
        any(uni_df$p_mean <= 0.05) ||
        any(uni_df$p_sd_narrow <= 0.05),
      has_signal_bh = any(all_p_bh <= 0.05, na.rm = TRUE)
    ),
    class = "esm_niche_signal"
  )
  if (cohort_bh) {
    out_ns$components <- data.frame(
      species = species,
      design = design_id,
      algorithm = "niche_signal",
      test = c("permanova", rep(c("mean", "breadth"), each = n_u)),
      variable = c("all", rep(uni_df$variable, 2L)),
      p_value = c(perm_res$p_value, uni_df$p_mean, uni_df$p_sd_narrow)
    )
  }
  .fesm_attach_meta(
    out_ns,
    function_name = "esm_niche_signal",
    engine_used = "mahalanobis_permanova_cpp",
    n_threads = nt_use,
    seed = as.integer(seed),
    null_method = "niche_signal_permutation",
    parity_ref = "Cobos & Peterson (2022) / enmpa::niche_signal"
  )
}

#' @export
print.esm_niche_signal <- function(x, ...) {
  cat(sprintf(
    "<esm_niche_signal> PERMANOVA F=%.2f (R2=%.4f, p=%.4f) | signal=%s\n",
    x$permanova$pseudo_F,
    x$permanova$R2,
    x$permanova$p_value,
    x$has_signal
  ))
  print(
    x$univariate[, c("variable", "std_shift", "sd_ratio", "p_mean", "p_sd_narrow")],
    row.names = FALSE
  )
  invisible(x)
}

#' C++17 OpenMP Partial ROC (`pROC`) Evaluation
#'
#' Computes Peterson et al. (2008) threshold-independent Partial ROC AUC ratio
#' (`AUC_partial / AUC_random` above sensitivity `1 - omission_E`) across the
#' exact sorted union of background and test thresholds with OpenMP bootstrap
#' uncertainty (sampling with replacement by default, matching `enmpa::proc_enm`)
#' and a finite resampling tail proportion `(n_le_1 + 1) / (n_ok + 1)` for
#' `ratio <= 1` across valid bootstrap replicates (returning `NA_real_` when
#' `n_ok == 0`).
#'
#' @param bg_pred Numeric vector (or `terra::SpatRaster`) of model suitability
#'   predictions across the accessible background domain.
#' @param test_pred Numeric vector of model suitability predictions at
#'   presence localities. Declare the prediction source in `eval_scope`.
#' @param eval_scope One of `"oof_cv"`, `"independent_test"`,
#'   `"in_sample_resubstitution"` or `"unknown"` (default). Recorded in
#'   the result without inferring independence from prediction values.
#' @param omission_E Maximum tolerable omission error rate in `[0, 1)` (default
#'   `0.05`, i.e., 5% omission / 95% sensitivity floor).
#' @param sample_prop Fraction of `test_pred` sampled per bootstrap iteration
#'   (default `0.5`).
#' @param replace Logical; if `TRUE` (default, following Peterson et al. 2008 and
#'   `enmpa::proc_enm`), samples `test_pred` with replacement per bootstrap
#'   replicate. Set `FALSE` for subsampling without replacement.
#' @param n_iter Number of bootstrap iterations (default `500L`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_proc"` with `$auc_full`, `$ratio_full`,
#'   `$mean_auc`, `$mean_ratio`, `$sd_ratio`, `$p_value`, `$auc_boot`, and
#'   `$ratio_boot`.
#' @references
#' Peterson, A. T., Papeş, M. & Soberón, J. (2008). Rethinking receiver
#' operating characteristic analysis applications in ecological niche modeling.
#' *Ecological Modelling*, 213(1), 63-72.
#' <https://doi.org/10.1016/j.ecolmodel.2007.11.008>.
#'
#' Cobos, M. E., Peterson, A. T., Barve, N. & Osorio-Olvera, L. (2019). kuenm:
#' an R package for detailed development of ecological niche models using Maxent.
#' *PeerJ*, 7, e6281. <https://doi.org/10.7717/peerj.6281>.
#'
#' Arias-Giraldo, L. F. & Cobos, M. E. (2024). enmpa: An R package for
#' ecological niche modeling using presence-absence data and generalized linear
#' models. *Biodiversity Informatics*, 18, 28-42.
#' <https://doi.org/10.17161/bi.v18i.21742>.
#'
#' Arias-Giraldo, L. F., Cobos, M. E. & Peterson, A. T. (2023). *enmpa:
#' Ecological Niche Modeling using Presence-Absence Data*. R package version
#' 0.1.5. <https://doi.org/10.32614/CRAN.package.enmpa>.
#' (`enmpa::proc_enm()`.)
#' @export
esm_proc <- function(
  bg_pred,
  test_pred,
  omission_E = 0.05,
  sample_prop = 0.5,
  replace = TRUE,
  n_iter = 500L,
  seed = 1L,
  n_threads = 1L,
  eval_scope = "unknown"
) {
  scopes <- c("oof_cv", "independent_test", "in_sample_resubstitution", "unknown")
  if (!is.character(eval_scope) || length(eval_scope) != 1L || !eval_scope %in% scopes) {
    stop("Unknown eval_scope. Supply an exact prediction source.", call. = FALSE)
  }
  if (inherits(bg_pred, "SpatRaster")) {
    bg_pred <- terra::values(bg_pred[[1L]], mat = FALSE)
  }
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  res <- proc_enm_cpp(
    bg_pred = as.numeric(bg_pred),
    test_pred = as.numeric(test_pred),
    omission_E = as.numeric(omission_E),
    sample_prop = as.numeric(sample_prop),
    n_iter = max(1L, as.integer(n_iter)),
    seed = as.integer(seed),
    n_threads = nt,
    replace = isTRUE(replace)
  )
  res$omission_E <- as.numeric(omission_E)
  res$replace <- isTRUE(replace)
  res$eval_scope <- eval_scope
  class(res) <- "esm_proc"
  .fesm_attach_meta(
    res,
    function_name = "esm_proc",
    engine_used   = "proc_enm_cpp",
    n_threads     = nt,
    seed          = as.integer(seed),
    parity_ref    = "Peterson et al. (2008) / enmpa::proc_enm()"
  )
}

#' @export
print.esm_proc <- function(x, ...) {
  cat("Prediction source:", x$eval_scope %||% "unknown", "\n")
  cat(sprintf(
    "<esm_proc> E=%.2f | AUC_ratio=%.4f (boot mean=%.4f +/- %.4f, p=%.4f)\n",
    x$omission_E,
    x$ratio_full,
    x$mean_ratio,
    x$sd_ratio,
    x$p_value
  ))
  invisible(x)
}

#' Predictor Jackknife Evaluation for RF-ESM
#'
#' Evaluates each predictor's unique and standalone cross-validated contribution
#' to an RF-ESM by comparing the full-variable ESM against (1) leave-one-out
#' ESMs (`without_var`, measuring unique information lost) and (2) univariate
#' single-predictor RF models (`only_var`, measuring standalone predictive power)
#' on identical CV folds.
#'
#' @param dataset An `"esm_dataset"` object.
#' @param vars Character vector of predictors (or `"esm_varselect"` object).
#' @param folds Optional `"esm_folds"` object (created automatically if `NULL`).
#' @param fit_args Named list of arguments forwarded to [esm_fit()].
#' @param n_threads Integer threads passed to `ranger` (default `1L`).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_jackknife"` with `$full_metrics` and
#'   `$table` (`data.frame` per predictor with `AUC_without`, `AUC_drop`,
#'   `AUC_only`, `MaxTSS_without`, `MaxTSS_only`, `CBI_without`, `CBI_only`).
#' @references
#' Phillips, S. J., Anderson, R. P. & Schapire, R. E. (2006). Maximum entropy
#' modeling of species geographic distributions. *Ecological Modelling*,
#' 190(3-4), 231-259. <https://doi.org/10.1016/j.ecolmodel.2005.03.026>.
#' (Maxent-style leave-one-out and univariate predictor jackknife evaluation.)
#' @keywords internal
esm_jackknife <- function(
  dataset,
  vars = NULL,
  folds = NULL,
  fit_args = list(num_trees = 200L, cv_num_trees = 100L),
  n_threads = 1L,
  seed = 1L
) {
  if (!inherits(dataset, "esm_dataset")) {
    stop("`dataset` must be an `esm_dataset`.", call. = FALSE)
  }
  if (inherits(vars, "esm_varselect")) {
    vars <- vars$selected_vars
  }
  if (is.null(vars)) {
    vars <- names(dataset$env_data)
  }
  vars <- intersect(as.character(vars), names(dataset$env_data))
  if (length(vars) < 3L) {
    stop(
      "`esm_jackknife()` requires at least 3 predictors (so leave-one-out retains >= 2).",
      call. = FALSE
    )
  }

  if (is.null(folds)) {
    folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
  }
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  eval_sub <- function(v_sub, s_id) {
    fa <- utils::modifyList(
      list(
        dataset = dataset,
        vars = v_sub,
        folds = folds,
        zero_weight_policy = "equal_fallback",
        n_threads = nt,
        seed = as.integer(s_id)
      ),
      fit_args
    )
    ef <- suppressWarnings(do.call(esm_fit, fa))
    suppressWarnings(esm_evaluate(ef))$metrics
  }

  m_full <- eval_sub(vars, seed)
  y_all <- dataset$y
  n_all <- nrow(dataset$env_data)
  pa_tab <- dataset$pa_table

  # Univariate single-predictor OOF RF evaluation on the exact same folds
  eval_uni <- function(v_one, s_id) {
    oof_sum <- numeric(n_all)
    oof_cnt <- integer(n_all)
    n_t <- if (!is.null(fit_args$cv_num_trees)) as.integer(fit_args$cv_num_trees) else 100L
    for (r in seq_len(ncol(pa_tab))) {
      cal <- folds$calib_list[[r]]
      st <- .fesm_fold_state_mat(folds, r)
      rows_r <- attr(cal, "row_idx")
      if (is.null(rows_r)) {
        rows_r <- which(pa_tab[, r])
      }
      df_r <- data.frame(
        y_resp = factor(y_all[rows_r], levels = c(0L, 1L)),
        x = dataset$env_data[[v_one]][rows_r]
      )
      for (sp in seq_len(ncol(cal))) {
        tr <- which(st[, sp] == 1L)
        te <- which(st[, sp] == 0L)
        if (length(te) == 0L || length(unique(df_r$y_resp[tr])) < 2L) {
          next
        }
        fit_u <- ranger::ranger(
          y_resp ~ x,
          data = df_r[tr, , drop = FALSE],
          num.trees = n_t,
          probability = TRUE,
          num.threads = nt,
          seed = as.integer(s_id + r * 31L + sp)
        )
        pr <- stats::predict(fit_u, data = df_r[te, , drop = FALSE], num.threads = nt)$predictions
        p1 <- if ("1" %in% colnames(pr)) as.numeric(pr[, "1"]) else as.numeric(pr[, ncol(pr)])
        oof_sum[rows_r[te]] <- oof_sum[rows_r[te]] + p1
        oof_cnt[rows_r[te]] <- oof_cnt[rows_r[te]] + 1L
      }
    }
    ok <- oof_cnt > 0L
    if (!any(ok)) {
      return(list(AUC = NA_real_, MaxTSS = NA_real_, CBI = NA_real_))
    }
    p_oof <- oof_sum[ok] / oof_cnt[ok]
    y_oof <- y_all[ok]
    list(
      AUC = .fastesm_auc(y_oof, p_oof),
      MaxTSS = .fastesm_max_tss(y_oof, p_oof)$max_tss,
      CBI = .fastesm_cbi(p_oof[y_oof == 1L], p_oof[y_oof == 0L])$cbi
    )
  }

  rows_jk <- lapply(seq_along(vars), function(j) {
    v <- vars[j]
    m_wo <- eval_sub(setdiff(vars, v), seed + j * 101L)
    m_on <- eval_uni(v, seed + j * 211L)
    data.frame(
      predictor = v,
      AUC_full = m_full$AUC[1L],
      AUC_without = m_wo$AUC[1L],
      AUC_drop = m_full$AUC[1L] - m_wo$AUC[1L],
      AUC_only = m_on$AUC,
      MaxTSS_without = m_wo$MaxTSS[1L],
      MaxTSS_only = m_on$MaxTSS,
      CBI_without = m_wo$CBI[1L],
      CBI_only = m_on$CBI,
      stringsAsFactors = FALSE
    )
  })
  tbl <- do.call(rbind, rows_jk)
  tbl <- tbl[order(-tbl$AUC_drop, -tbl$AUC_only), , drop = FALSE]
  rownames(tbl) <- NULL

  structure(list(full_metrics = m_full, table = tbl), class = "esm_jackknife")
}

#' @export
print.esm_jackknife <- function(x, ...) {
  cat(sprintf(
    "<esm_jackknife> Full ESM AUC=%.4f | MaxTSS=%.4f | CBI=%.4f\n",
    x$full_metrics$AUC[1L],
    x$full_metrics$MaxTSS[1L],
    x$full_metrics$CBI[1L]
  ))
  print(
    x$table[, c("predictor", "AUC_without", "AUC_drop", "AUC_only", "MaxTSS_only")],
    row.names = FALSE
  )
  invisible(x)
}
