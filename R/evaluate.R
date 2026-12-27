.fesm_uses_unbounded_maxnet <- function(fit) {
  if (inherits(fit, "esm_ensemble")) {
    return(any(vapply(fit$fits, .fesm_uses_unbounded_maxnet, logical(1))))
  }
  algorithm <- fit$algorithm %||% fit$provenance$algorithm
  identical(algorithm, "maxnet") &&
    isTRUE(fit$provenance$algo_args$pred_type %in% c("link", "exponential"))
}

.fesm_has_probability_values <- function(scores) {
  all(is.na(scores) | (scores >= 0 & scores <= 1))
}

.fesm_average_precision <- function(observed, scores) {
  # Exact tie-invariant step-function Precision-Recall AUC (Average Precision)
  ord_pr <- order(scores, decreasing = TRUE)
  p_ord  <- scores[ord_pr]
  y_ord  <- observed[ord_pr]
  tp_cum <- cumsum(y_ord == 1L)
  n_pos_tot <- tp_cum[length(tp_cum)]
  grp_end <- which(c(diff(p_ord) != 0, TRUE))
  rec_g   <- tp_cum[grp_end] / as.numeric(n_pos_tot)
  prec_g  <- tp_cum[grp_end] / as.numeric(grp_end)
  sum(diff(c(0.0, rec_g)) * prec_g)
}


#' Pooled OOF ESM Evaluation, Robust Five-Basis SFBI, and Multi-Criterion Thresholding
#'
#' Computes deduplicated pooled out-of-fold discrimination, precision-recall,
#' calibration, and Boyce indices (`AUC`, `AUC_PR`, `Somers_D`, `Brier`,
#' `RMSE`, `Bias`, `LogLoss`, `Tjur_R2`, `ECE`, `MCE`, `MaxTSS`, `MaxKappa`,
#' `CBI`, `SFBI`/`SBI`), along with multi-criterion binarization thresholds
#' (`"optimal_composite"`, `"msss"`, `"equal_ss"`, `"max_kappa"`, `"p05"`,
#' `"p10"`, `"min_pres"`) and thresholded confusion-matrix statistics
#' (`Sensitivity`, `Specificity`, `Sorensen`, `Jaccard`, `FPB`, `Kappa`, `MCC`,
#' `CCR`, `PPP`, `NPP`, `Omission_Rate`). Probability and calibration metrics
#' require `[0, 1]` scores. For Maxnet link or exponential scores, discrimination
#' and threshold metrics use the original score scale. Probability metrics are
#' `NA` and the calibration table is empty. Intensity and niche-distance fits
#' also omit probability calibration. For SFBI, intensity scores at presences
#' and background points share one affine rescaling to the unit interval.
#' The original scores are used for CBI and threshold selection.
#'
#' @details
#' **Evaluation recorded metadata and optimism caveats:**
#' - When `fit` was produced by [esm_fit()] with performance-derived ensemble
#'   weights (`weighting != "equal"`), pair weights were estimated on the pooled
#'   out-of-fold predictions; `MaxTSS`, `MaxKappa`, and thresholded metrics at
#'   `Threshold` (when `threshold_source = "oof"`) are pooled optimisation
#'   summaries on the same OOF vector. These binary classifications lack an
#'   independent test set. For strictly independent outer threshold and feature-selection
#'   evaluation, use [esm_fit_nested_ffs()] and inspect `$outer_binary_eval`.
#' - Presence–pseudo-absence model outputs in `[0, 1]` measure relative habitat
#'   suitability conditional on the pseudo-absence ratio and class-balancing
#'   scheme (e.g., Valavi down-sampling), **not** calibrated absolute occurrence
#'   probabilities unless evaluated against true presence–absence data or
#'   prevalence-calibrated.
#' - Exact prediction, ensemble-weight, and threshold recorded metadata are recorded
#'   separately in `$provenance` (`prediction_provenance`, `weight_provenance`,
#'   `threshold_provenance`).
#' - MaxKappa uses all prediction scores for up to 500 distinct scores. For larger
#'   sets it searches the minimum, maximum and 400 quantiles from 0.005 to 0.995.
#' - Nested evaluations report `NA` for `CRPS_ens` when only the aggregated outer
#'   predictions are available.
#'
#' @param fit An `"esm_fit"` object returned by [esm_fit()].
#' @param threshold_source Vector used to select binary thresholds: `"oof"`
#'   (default; pooled OOF ensemble suitability vector; optimisation summary) or
#'   `"insample"` (full-data predictions, for legacy `ecospat` comparisons).
#' @param threshold_method Primary threshold criterion reported in `$metrics`
#'   and `$threshold`: `"optimal_composite"` (default; maximizes
#'   `CCR + PPP + NPP + (1 - MR)` across candidate thresholds), `"msss"`,
#'   `"equal_ss"`, `"max_kappa"`, `"p05"`, `"p10"`, or `"min_pres"`.
#' @param bg_pred Optional numeric vector of background predictions
#'   on the fitted prediction scale (e.g., all cells in accessible area `M`) for `CBI` and `SFBI`.
#'   If `NULL` (default), uses held-out OOF pseudo-absence predictions
#'   (`fit$oof_ens[fit$y == 0L]`).
#' @param boyce_window Moving-window width as a fraction of the suitability range
#'   for `CBI` (default `0.1`).
#' @param boyce_steps Number of moving-window steps for `CBI` (default `101L`).
#' @param sfbi_method Method for the Smoothed-Function Boyce Index (`SFBI`/`SBI`):
#'   `"gam"` (default; five-basis `mgcv::gam` via [esm_sfbi()], warning loudly
#'   if `mgcv` is unavailable and falling back to `"kde"`), `"kde"` /
#'   `"kde_pe_proxy"` (fast coupled-bandwidth, boundary-reflected KDE P/E ratio
#'   proxy, distinct from Liu et al. 2025 5-basis GAM), or `"none"` (skip SFBI).
#' @param sfbi_ktry Maximum GAM smoother basis dimension `k` forwarded to
#'   [esm_sfbi()] (default `10L`).
#' @param n_cal_bins Number of equal-width suitability bins on `[0, 1]` for
#'   calibration reliability summaries `ECE` and `MCE` (default `10L`).
#' @param eval_design Evaluation sampling design governing calibration-metric
#'   interpretation: `"auto"` (default; resolves `"po"` when upstream recorded metadata
#'   indicates pseudo-absence or inferred target-group sampling, else
#'   `"unknown"`), `"po"` (presence-only / presence-background; emits a clear
#'   warning noting that `pa_only_calibration` metrics reflect conditional
#'   pseudo-absence balance and cannot establish absolute occupancy probability), or
#'   `"pa"` (true presence-absence survey data). All `v1.0.x` metric columns
#'   remain in exact original order, with `W_TPR_TNR`, `Se_star`, `MAE`,
#'   `cal_slope`, `cal_intercept`, and multi-member `CRPS_ens` appended.
#' @param include_offset For a point-process fit, include the known log effort
#'   offset at evaluation rows. Defaults to the fit's setting, which is
#'   `FALSE` by default. Supply any `bg_pred` on the same intensity scale.
#'
#' @details
#' **Additional `v1.1.0` metrics and recorded metadata boundary:**
#' - `W_TPR_TNR`: prevalence-weighted average of Sensitivity (TPR) and
#'   Specificity (TNR) following `flexsdm` (`w * TPR + (1 - w) * TNR` with
#'   `w = n0 / (n1 + n0)`, up-weighting Sensitivity when presences are rare).
#' - `Se_star`: Sensitivity evaluated at the `equal_ss` threshold (`Se = Sp`,
#'   breaking exact ties toward minimum `|Se - Sp|` then highest `Se`).
#' - `MAE`: Mean Absolute Error `mean(abs(oof - y))`.
#' - `cal_slope`, `cal_intercept`: Logistic recalibration slope and intercept
#'   from `glm(y ~ qlogis(clip(p, 1e-6, 1 - 1e-6)), family = binomial())`,
#'   returning `NA_real_` (with diagnostic note in `$provenance`) on
#'   separation, zero variance, or non-convergence.
#' - `CRPS_ens`: Empirical ensemble Continuous Ranked Probability Score
#'   (`mean(|p_i - y|) - 0.5 * mean(|p_i - p_j|)`) computed strictly across
#'   multi-algorithm `esm_ensemble` OOF members (`m >= 2`) or replicate-level
#'   `esm_fit` OOF predictions (`n_replicates >= 2`, over observations present
#'   in `>= 2` replicates). Returns `NA_real_` when `m < 2`; never computed
#'   across non-exchangeable bivariate pairs and never substituted with Brier.
#' - `$provenance$metric_validity` separates `pa_only_calibration` metrics from
#'   `prevalence_sensitive_threshold` metrics.
#'
#' @return An object of class `"esm_eval"` with `$metrics` (1-row `data.frame`),
#'   `$thresholds` (named list of all 7 candidate thresholds on the score scale plus
#'   `$selected`, `$selected_method`, and `$optimal_criterion`), `$boyce_curve`,
#'   `$sfbi_components`, `$calibration_bins`, and `$provenance`. The recorded metadata
#'   records `weight_aggregation` and `fallback_equal`; the print summary explicitly
#'   identifies an equal-weight fallback.
#' @references
#' Allouche, O., Tsoar, A. & Kadmon, R. (2006). Assessing the accuracy of
#' species distribution models: prevalence, kappa and the true skill statistic
#' (TSS). *Journal of Applied Ecology*, 43(6), 1223-1232.
#' <https://doi.org/10.1111/j.1365-2664.2006.01214.x>.
#'
#' Hirzel, A. H., Le Lay, G., Helfer, V., Randin, C. & Guisan, A. (2006).
#' Evaluating the ability of habitat suitability models to predict species
#' presences. *Ecological Modelling*, 199(2), 142-152.
#' <https://doi.org/10.1016/j.ecolmodel.2006.05.017>. (Boyce Index, CBI.)
#'
#' Liu, C., Newell, G., White, M. & Machunter, J. (2025). Improving the
#' estimation of the Boyce index using statistical smoothing methods for
#' evaluating species distribution models with presence-only data. *Ecography*,
#' 2025(1), e07218. <https://doi.org/10.1111/ecog.07218>. (SFBI.)
#'
#' Lawson, C. R., Hodgson, J. A., Wilson, R. J. & Richards, S. A. (2014).
#' Prevalence, thresholds and the performance of presence-absence models.
#' *Methods in Ecology and Evolution*, 5(1), 54-64.
#' <https://doi.org/10.1111/2041-210X.12123>.
#'
#' Barbosa, A. M., Real, R., Muñoz, A.-R. & Brown, J. A. (2013). New measures
#' for assessing model equilibrium and prediction mismatch in species
#' distribution models. *Diversity and Distributions*, 19(10), 1333-1338.
#' <https://doi.org/10.1111/ddi.12100>. (R package `modEvA`.)
#' @export
esm_evaluate <- function(fit,
                         threshold_source = c("oof", "insample"),
                         threshold_method = c("optimal_composite", "msss", "equal_ss",
                                              "max_kappa", "p05", "p10", "min_pres"),
                         bg_pred = NULL,
                         boyce_window = 0.1,
                         boyce_steps = 101L,
                         sfbi_method = c("gam", "kde", "kde_pe_proxy", "none"),
                         sfbi_ktry = 10L,
                         n_cal_bins = 10L,
                         eval_design = c("auto", "po", "pa"),
                         include_offset = isTRUE(fit$provenance$algo_args$include_offset)) {
  if (!inherits(fit, "esm_fit") && !inherits(fit, "esm_ensemble")) {
    stop("`fit` must be an `esm_fit` or `esm_ensemble` object.", call. = FALSE)
  }
  threshold_source <- match.arg(threshold_source)
  threshold_method <- match.arg(threshold_method)
  sfbi_method      <- match.arg(sfbi_method)
  eval_design      <- match.arg(eval_design)
  include_offset   <- .fesm_use_ppm_offset(fit, include_offset)

  y   <- as.integer(fit$y)
  oof <- as.numeric(fit$oof_ens)
  log_effort <- if (include_offset) fit$refit_args$algo_args$log_effort_offset else NULL
  if (include_offset) oof <- .fesm_apply_ppm_offset(oof, log_effort)
  ok  <- is.finite(oof) & !is.na(y)
  y_ok   <- y[ok]
  oof_ok <- oof[ok]
  prediction_scale <- .fesm_fit_prediction_scale(fit)
  probability_scale <- prediction_scale == "probability" &&
    !.fesm_uses_unbounded_maxnet(fit) &&
    .fesm_has_probability_values(oof[!is.na(y)])

  if (sum(y_ok == 1L) < 1L || sum(y_ok == 0L) < 1L) {
    stop("OOF predictions lack finite presences or pseudo-absences for evaluation.", call. = FALSE)
  }

  # Thresholds use the score scale of their selection source.
  src_raw <- if (threshold_source == "oof") oof else as.numeric(fit$insample_ens)
  if (include_offset && threshold_source == "insample") {
    src_raw <- .fesm_apply_ppm_offset(src_raw, log_effort)
  }
  ok_s <- is.finite(src_raw) & !is.na(y)
  y_s  <- y[ok_s]
  p_s  <- src_raw[ok_s]

  # Compute all 6 base candidate thresholds + optimal_composite
  p1_s <- p_s[y_s == 1L]
  p0_s <- p_s[y_s == 0L]
  n1_s <- length(p1_s)
  n0_s <- length(p0_s)
  N_s  <- n1_s + n0_s

  mt_s <- .fastesm_max_tss(y_s, p_s)
  thr_msss <- mt_s$thr

  u_grid <- sort(unique(p_s))
  if (length(u_grid) > 500L) {
    u_grid <- unique(c(u_grid[1L], stats::quantile(p_s, probs = seq(0.005, 0.995, length.out = 400L), names = FALSE),
                       u_grid[length(u_grid)]))
  }
  p1_ss <- sort(p1_s)
  p0_ss <- sort(p0_s)
  tp_g <- n1_s - findInterval(u_grid, p1_ss, left.open = TRUE)
  tn_g <- findInterval(u_grid, p0_ss, left.open = TRUE)
  sens_g <- tp_g / n1_s
  spec_g <- tn_g / n0_s
  thr_eqss <- u_grid[which.min(abs(sens_g - spec_g))]

  fn_g <- n1_s - tp_g
  fp_g <- n0_s - tn_g
  po_g <- (tp_g + tn_g) / N_s
  pe_g <- ((tp_g + fp_g) * as.double(n1_s) + (fn_g + tn_g) * as.double(n0_s)) / (as.numeric(N_s)^2)
  kap_g <- ifelse(pe_g >= 1, 0, (po_g - pe_g) / (1 - pe_g))
  thr_mkap <- u_grid[which.max(kap_g)]

  thr_minp <- min(p1_s)
  thr_p05  <- as.numeric(stats::quantile(p1_s, probs = 0.05, names = FALSE, type = 7))
  thr_p10  <- as.numeric(stats::quantile(p1_s, probs = 0.10, names = FALSE, type = 7))

  cand_named <- c(
    msss      = thr_msss,
    equal_ss  = thr_eqss,
    max_kappa = thr_mkap,
    min_pres  = thr_minp,
    p05       = thr_p05,
    p10       = thr_p10
  )

  comp_scores <- vapply(cand_named, function(t) {
    tp <- sum(p1_s >= t); fn <- n1_s - tp
    tn <- sum(p0_s < t);  fp <- n0_s - tn
    ccr <- (tp + tn) / N_s
    ppp <- if ((tp + fp) > 0) tp / (tp + fp) else 0
    npp <- if ((tn + fn) > 0) tn / (tn + fn) else 0
    mr  <- (fp + fn) / N_s
    ccr + ppp + npp + (1 - mr)
  }, numeric(1))
  best_idx <- which.max(comp_scores)
  thr_opt  <- unname(cand_named[best_idx])
  opt_crit <- names(cand_named)[best_idx]

  thr_list <- list(
    optimal_composite = thr_opt,
    msss              = thr_msss,
    equal_ss          = thr_eqss,
    max_kappa         = thr_mkap,
    p05               = thr_p05,
    p10               = thr_p10,
    min_pres          = thr_minp,
    optimal_criterion = opt_crit,
    selected_method   = threshold_method,
    selected          = switch(threshold_method,
      optimal_composite = thr_opt,
      msss              = thr_msss,
      equal_ss          = thr_eqss,
      max_kappa         = thr_mkap,
      p05               = thr_p05,
      p10               = thr_p10,
      min_pres          = thr_minp
    )
  )

  # Evaluate threshold-independent AND pooled-threshold summary metrics on OOF vector
  auc_val <- .fastesm_auc(y_ok, oof_ok)
  sd_val  <- 2 * auc_val - 1
  brier   <- if (probability_scale) mean((oof_ok - y_ok)^2) else NA_real_
  rmse_val <- sqrt(brier)
  bias_val <- if (probability_scale) mean(oof_ok - y_ok) else NA_real_
  mt_oof  <- .fastesm_max_tss(y_ok, oof_ok)

  # Pooled MaxKappa optimisation summary on OOF vector (deduplicated single sweep)
  p1_o <- oof_ok[y_ok == 1L]; p0_o <- oof_ok[y_ok == 0L]
  n1_o <- length(p1_o); n0_o <- length(p0_o); N_o <- n1_o + n0_o
  if (threshold_source == "oof") {
    sens_o_g <- sens_g
    spec_o_g <- spec_g
    max_kappa_oof <- max(kap_g)
  } else {
    u_oof <- sort(unique(oof_ok))
    if (length(u_oof) > 500L) {
      u_oof <- unique(c(u_oof[1L], stats::quantile(oof_ok, probs = seq(0.005, 0.995, length.out = 400L), names = FALSE),
                        u_oof[length(u_oof)]))
    }
    tp_o <- n1_o - findInterval(u_oof, sort(p1_o), left.open = TRUE)
    tn_o <- findInterval(u_oof, sort(p0_o), left.open = TRUE)
    sens_o_g <- tp_o / n1_o
    spec_o_g <- tn_o / n0_o
    fn_o <- n1_o - tp_o
    fp_o <- n0_o - tn_o
    po_o <- (tp_o + tn_o) / N_o
    pe_o <- ((tp_o + fp_o) * as.double(n1_o) + (fn_o + tn_o) * as.double(n0_o)) / (as.numeric(N_o)^2)
    max_kappa_oof <- max(ifelse(pe_o >= 1, 0, (po_o - pe_o) / (1 - pe_o)))
  }

  auc_pr <- .fesm_average_precision(y_ok, oof_ok)

  # Calibration metrics: LogLoss, Tjur R^2, ECE, MCE + reliability bins
  logloss <- tjur_r2 <- NA_real_
  if (probability_scale) {
    p_clip <- pmin(pmax(oof_ok, 1e-15), 1 - 1e-15)
    logloss <- -mean(y_ok * log(p_clip) + (1 - y_ok) * log(1 - p_clip))
    tjur_r2 <- mean(oof_ok[y_ok == 1L]) - mean(oof_ok[y_ok == 0L])
  }

  nb <- max(2L, as.integer(n_cal_bins))
  brks <- seq(0.0, 1.0, length.out = nb + 1L)
  bin_id <- if (probability_scale) {
    pmin(nb, pmax(1L, findInterval(oof_ok, brks, rightmost.closed = TRUE)))
  } else integer()
  cal_rows <- vector("list", nb)
  for (b in seq_len(nb)) {
    idx_b <- which(bin_id == b)
    n_b <- length(idx_b)
    if (n_b > 0L) {
      mp <- mean(oof_ok[idx_b])
      of <- mean(y_ok[idx_b] == 1L)
      ae <- abs(of - mp)
    } else {
      mp <- NA_real_; of <- NA_real_; ae <- NA_real_
    }
    cal_rows[[b]] <- data.frame(
      bin       = b,
      bin_lower = brks[b],
      bin_upper = brks[b + 1L],
      bin_mid   = 0.5 * (brks[b] + brks[b + 1L]),
      n         = n_b,
      mean_pred = mp,
      obs_freq  = of,
      abs_err   = ae,
      stringsAsFactors = FALSE
    )
  }
  cal_bins <- do.call(rbind, cal_rows)
  if (!probability_scale) cal_bins <- cal_bins[FALSE, , drop = FALSE]
  ne_b <- cal_bins$n > 0L
  ece_val <- if (any(ne_b)) sum((cal_bins$n[ne_b] / length(oof_ok)) * cal_bins$abs_err[ne_b]) else NA_real_
  mce_val <- if (any(ne_b)) max(cal_bins$abs_err[ne_b]) else NA_real_

  bg_vec <- if (is.null(bg_pred)) oof_ok[y_ok == 0L] else as.numeric(bg_pred)
  cbi_res <- .fastesm_cbi(oof_ok[y_ok == 1L], bg_vec, window_width = boyce_window, n_steps = boyce_steps)
  sfbi_pres <- oof_ok[y_ok == 1L]
  sfbi_bg <- bg_vec
  sfbi_input_scale <- prediction_scale
  if (prediction_scale == "intensity" && sfbi_method != "none") {
    # Use one positive affine transform for the two samples so the GAM's
    # probability-boundary safeguard cannot collapse unbounded intensities.
    sfbi_bg <- sfbi_bg[is.finite(sfbi_bg)]
    support <- range(c(sfbi_pres, sfbi_bg))
    span <- diff(support)
    if (is.finite(span) && span > 0) {
      sfbi_pres <- 1e-6 + (1 - 2e-6) * ((sfbi_pres - support[1L]) / span)
      sfbi_bg <- 1e-6 + (1 - 2e-6) * ((sfbi_bg - support[1L]) / span)
    } else {
      sfbi_pres[] <- 0.5
      sfbi_bg[] <- 0.5
    }
    sfbi_input_scale <- "rescaled_intensity"
  }
  if ((prediction_scale == "probability" && !probability_scale) ||
      (sfbi_method != "none" && !.fesm_has_probability_values(sfbi_bg))) {
    sfbi_used <- "unavailable_on_score_scale"
    sfbi_comp <- esm_sfbi(sfbi_pres, sfbi_bg, method = "none", quiet = TRUE)
  } else if (identical(sfbi_method, "none")) {
    sfbi_used <- "none"
    sfbi_comp <- esm_sfbi(sfbi_pres, sfbi_bg, ktry = sfbi_ktry, method = "none", quiet = TRUE)
  } else if (identical(sfbi_method, "gam")) {
    if (requireNamespace("mgcv", quietly = TRUE)) {
      sfbi_used <- "gam"
    } else {
      warning(
        "Package 'mgcv' is not installed; falling back from 5-basis GAM SFBI to coupled KDE P/E ratio proxy (distinct from Liu et al. 2025).",
        call. = FALSE
      )
      sfbi_used <- "kde_pe_proxy"
    }
    sfbi_comp <- esm_sfbi(sfbi_pres, sfbi_bg, ktry = sfbi_ktry, method = sfbi_used, quiet = TRUE)
  } else {
    sfbi_used <- "kde_pe_proxy"
    sfbi_comp <- esm_sfbi(sfbi_pres, sfbi_bg, ktry = sfbi_ktry, method = "kde_pe_proxy", quiet = TRUE)
  }
  sbi_val <- unname(sfbi_comp[["SBI_m"]])

  t_sel <- thr_list$selected
  p1 <- oof_ok[y_ok == 1L]
  p0 <- oof_ok[y_ok == 0L]
  n1 <- length(p1); n0 <- length(p0); N <- n1 + n0
  tp <- sum(p1 >= t_sel); fn <- n1 - tp
  tn <- sum(p0 < t_sel);  fp <- n0 - tn

  sens <- tp / n1
  spec <- tn / n0
  tss_sel <- sens + spec - 1
  sorensen <- if ((2 * tp + fp + fn) > 0) (2 * tp) / (2 * tp + fp + fn) else 0
  jaccard  <- if ((tp + fp + fn) > 0) tp / (tp + fp + fn) else 0
  fpb      <- 2 * jaccard
  po <- (tp + tn) / N
  pe <- ((tp + fp) * as.double(n1) + (fn + tn) * as.double(n0)) / (as.numeric(N)^2)
  kappa <- if (pe >= 1) 0 else (po - pe) / (1 - pe)
  mcc_den <- sqrt(as.numeric(tp + fp) * as.numeric(tp + fn) * as.numeric(tn + fp) * as.numeric(tn + fn))
  mcc <- if (is.finite(mcc_den) && mcc_den > 0) (as.numeric(tp) * as.numeric(tn) - as.numeric(fp) * as.numeric(fn)) / mcc_den else 0
  ccr <- (tp + tn) / N
  ppp <- if ((tp + fp) > 0) tp / (tp + fp) else 0
  npp <- if ((tn + fn) > 0) tn / (tn + fn) else 0
  omission <- fn / n1

  # v1.1.0 metrics (Audit C1-C5): W_TPR_TNR, Se_star, MAE, cal_slope/intercept, CRPS_ens
  w_abs <- n0 / N
  w_tpr_tnr <- w_abs * sens + (1.0 - w_abs) * spec

  diff_o_g <- abs(sens_o_g - spec_o_g)
  min_diff <- min(diff_o_g)
  cand_eq  <- which(diff_o_g <= min_diff + 1e-12)
  best_eq  <- cand_eq[which.max(sens_o_g[cand_eq])]
  se_star  <- sens_o_g[best_eq]

  mae_val <- if (probability_scale) mean(abs(oof_ok - y_ok)) else NA_real_

  cal_slope <- NA_real_
  cal_intercept <- NA_real_
  cal_glm_status <- "ok"
  lp_cal <- if (probability_scale) stats::qlogis(pmin(pmax(oof_ok, 1e-6), 1.0 - 1e-6)) else numeric()
  if (!probability_scale) {
    cal_glm_status <- "score_outside_probability_scale"
  } else if (length(unique(lp_cal)) < 2L || stats::sd(lp_cal) <= 1e-12) {
    cal_glm_status <- "degenerate_constant_predictor"
  } else {
    g_cal <- tryCatch(
      suppressWarnings(stats::glm(y_ok ~ lp_cal, family = stats::binomial())),
      error = function(e) NULL
    )
    if (is.null(g_cal) || !isTRUE(g_cal$converged)) {
      cal_glm_status <- "non_convergent"
    } else {
      cf_cal <- stats::coef(g_cal)
      se_cal <- tryCatch(summary(g_cal)$coefficients[, 2L], error = function(e) rep(Inf, 2L))
      if (length(cf_cal) == 2L && all(is.finite(cf_cal)) &&
          length(se_cal) == 2L && all(is.finite(se_cal)) &&
          abs(cf_cal[2L]) <= 50 && max(se_cal) <= 50) {
        cal_intercept <- unname(as.numeric(cf_cal[1L]))
        cal_slope     <- unname(as.numeric(cf_cal[2L]))
      } else {
        cal_glm_status <- "separated_or_unstable"
      }
    }
  }

  # Exact empirical ensemble CRPS across exchangeable OOF members (m >= 2 only)
  crps_member_score <- function(p_vec, y_i) {
    m <- length(p_vec)
    term1 <- mean(abs(p_vec - y_i))
    ps <- sort(p_vec)
    # 0.5 * mean_{a,b} |p_a - p_b| = (1 / m^2) * sum_{k=1}^m (2*k - m - 1) * ps[k]
    k_idx <- seq_len(m)
    term2 <- sum((2.0 * k_idx - m - 1.0) * ps) / (as.numeric(m)^2)
    term1 - term2
  }
  crps_ens <- NA_real_
  crps_source <- "none_single_member"
  crps_n_obs <- 0L
  crps_n_members <- 1L
  is_nested_proxy <- isTRUE(fit$provenance$nested_oof_predictions)
  fallback_equal <- isTRUE(fit$provenance$fallback_equal) || isTRUE(fit$provenance$fallback_equal_weights)
  if (!probability_scale) {
    crps_source <- "score_outside_probability_scale"
    crps_n_members <- 0L
  } else if (is_nested_proxy) {
    crps_source <- "outer_member_predictions_unavailable"
    crps_n_members <- 0L
  } else if (inherits(fit, "esm_ensemble") && length(fit$fits) >= 2L &&
      all(vapply(fit$fits, function(fi) length(fi$oof_ens) == length(y), logical(1)))) {
    mem_mat <- do.call(cbind, lapply(fit$fits, function(fi) as.numeric(fi$oof_ens)[ok]))
    crps_n_members <- ncol(mem_mat)
    row_scores <- vapply(seq_len(nrow(mem_mat)), function(i) {
      pv <- mem_mat[i, ]
      pv <- pv[is.finite(pv)]
      if (length(pv) < 2L || !.fesm_has_probability_values(pv)) return(NA_real_)
      crps_member_score(pv, y_ok[i])
    }, numeric(1))
    fin_c <- is.finite(row_scores)
    if (any(fin_c)) {
      crps_ens <- mean(row_scores[fin_c])
      crps_n_obs <- sum(fin_c)
      crps_source <- "ensemble_algorithms"
    }
  } else if (inherits(fit, "esm_fit") && !is.null(fit$oof_by_rep) && length(fit$oof_by_rep) >= 2L) {
    n_rep_c <- length(fit$oof_by_rep)
    crps_n_members <- n_rep_c
    n_all_y <- length(y)
    rep_mat <- matrix(NA_real_, nrow = n_all_y, ncol = n_rep_c)
    pw <- fit$pair_weights
    for (r in seq_len(n_rep_c)) {
      obr <- fit$oof_by_rep[[r]]
      if (is.null(obr) || is.null(obr$oof_mat) || is.null(obr$row_idx)) next
      om <- obr$oof_mat
      rows_r <- obr$row_idx
      if (length(rows_r) != nrow(om) || any(!is.finite(rows_r)) ||
          any(rows_r < 1L | rows_r > n_all_y)) next
      w_r <- rep(1.0, ncol(om))
      if (is.data.frame(pw) && all(c("replicate", "pair", "weight") %in% names(pw))) {
        rn <- names(fit$oof_by_rep)[r]
        sub_pw <- pw[as.character(pw$replicate) == as.character(rn), , drop = FALSE]
        if (nrow(sub_pw) == ncol(om)) {
          w_cand <- as.numeric(sub_pw$weight)
          if ("retained" %in% names(sub_pw) && !fallback_equal) {
            w_cand[is.na(sub_pw$retained) | !sub_pw$retained] <- 0.0
          }
          w_r <- ifelse(is.finite(w_cand) & w_cand > 0, w_cand, 0.0)
        }
      }
      w_pos <- w_r > 0
      if (!any(w_pos)) next
      w_use <- w_r[w_pos]
      om_sub <- om[, w_pos, drop = FALSE]
      num_r <- rowSums(sweep(ifelse(is.finite(om_sub), om_sub, 0.0), 2L, w_use, `*`))
      den_r <- rowSums(sweep(ifelse(is.finite(om_sub), 1.0, 0.0), 2L, w_use, `*`))
      pr_r <- ifelse(den_r > 0, num_r / den_r, NA_real_)
      rep_mat[rows_r, r] <- pr_r
    }
    rep_ok <- rep_mat[ok, , drop = FALSE]
    row_scores <- vapply(seq_len(nrow(rep_ok)), function(i) {
      pv <- rep_ok[i, ]
      pv <- pv[is.finite(pv)]
      if (length(pv) < 2L || !.fesm_has_probability_values(pv)) return(NA_real_)
      crps_member_score(pv, y_ok[i])
    }, numeric(1))
    fin_c <- is.finite(row_scores)
    if (any(fin_c)) {
      crps_ens <- mean(row_scores[fin_c])
      crps_n_obs <- sum(fin_c)
      crps_source <- "pa_replicates"
    }
  }

  # Resolve eval_design & PA-only calibration boundary
  ds_prov <- fit$provenance$upstream$dataset %||% fit$provenance$upstream
  abs_type <- if (is.list(ds_prov)) ds_prov$absence_type else NULL
  ds_stage <- if (is.list(ds_prov)) ds_prov$stage else NULL
  n_pa_rep <- if (!is.null(fit$pa_table) && is.matrix(fit$pa_table)) ncol(fit$pa_table) else 1L
  design_resolved <- if (!identical(eval_design, "auto")) {
    eval_design
  } else if (!is.null(abs_type) && abs_type %in% c("pseudo_absence", "inferred_target_group")) {
    "po"
  } else if (identical(ds_stage, "sample_pseudoabs") || n_pa_rep > 1L) {
    "po"
  } else {
    "unknown"
  }
  if (identical(eval_design, "po") && probability_scale) {
    warning(
      "eval_design = 'po': calibration metrics (Brier, MAE, LogLoss, ECE, MCE, cal_slope, cal_intercept, CRPS_ens, W_TPR_TNR, Se_star) reflect conditional presence/pseudo-absence balance, not true occupancy probability calibration.",
      call. = FALSE
    )
  }

  weight_aggregation <- fit$provenance$weight_aggregation %||% "pooled_oof"
  weighting_mode  <- if (!is.null(fit$provenance$weighting)) as.character(fit$provenance$weighting) else "unknown"
  pred_prov <- if (is_nested_proxy) {
    "outer_nested_oof"
  } else if (identical(weighting_mode, "equal")) {
    "pooled_oof_equal_weights"
  } else if (fallback_equal) {
    "pooled_oof_equal_fallback"
  } else if (weight_aggregation == "mean_fold") {
    "pooled_oof_with_mean_fold_weights"
  } else {
    "pooled_oof_with_pooled_weights"
  }
  weight_prov <- if (is_nested_proxy) {
    "in_fold_nested"
  } else if (identical(weighting_mode, "equal")) {
    "fixed_equal"
  } else if (fallback_equal) {
    "fallback_equal"
  } else if (weight_aggregation == "mean_fold") {
    "mean_fold_performance_weighted"
  } else {
    "pooled_oof_performance_weighted"
  }
  thr_prov <- if (threshold_source == "oof") "pooled_oof_optimization_summary" else "insample_optimization_summary"

  metrics <- data.frame(
    n_pres            = n1,
    n_pa_unique       = n0,
    n_replicates      = fit$provenance$n_replicates,
    AUC               = auc_val,
    AUC_PR            = auc_pr,
    Somers_D          = sd_val,
    Brier             = brier,
    RMSE              = rmse_val,
    Bias              = bias_val,
    LogLoss           = logloss,
    Tjur_R2           = tjur_r2,
    ECE               = ece_val,
    MCE               = mce_val,
    MaxTSS            = mt_oof$max_tss,
    MaxKappa          = max_kappa_oof,
    TSS_at_thr        = tss_sel,
    CBI               = cbi_res$cbi,
    SFBI              = sbi_val,
    SBI               = sbi_val,
    Sensitivity       = sens,
    Specificity       = spec,
    Sorensen          = sorensen,
    Jaccard           = jaccard,
    FPB               = fpb,
    Kappa             = kappa,
    MCC               = mcc,
    CCR               = ccr,
    PPP               = ppp,
    NPP               = npp,
    Omission_Rate     = omission,
    Threshold         = t_sel,
    Threshold_Method  = threshold_method,
    Threshold_Source  = threshold_source,
    W_TPR_TNR         = w_tpr_tnr,
    Se_star           = se_star,
    MAE               = mae_val,
    cal_slope         = cal_slope,
    cal_intercept     = cal_intercept,
    CRPS_ens          = crps_ens,
    stringsAsFactors  = FALSE
  )

  fold_prov <- NULL
  if (!is.null(fit$folds) && inherits(fit$folds, "esm_folds")) {
    fold_prov <- .fesm_folds_provenance(fit$folds)
  }

  prov <- list(
    stage                 = "evaluate_esm",
    upstream              = fit$provenance,
    fold_provenance       = fold_prov,
    fallback_equal        = fallback_equal,
    weight_aggregation    = weight_aggregation,
    prediction_provenance = pred_prov,
    weight_provenance     = weight_prov,
    threshold_provenance  = thr_prov,
    max_metric_note       = "MaxTSS, MaxKappa, and thresholded metrics at Threshold are pooled optimization summaries on threshold_source, not independently held-out binary scores.",
    probability_semantics = if (!probability_scale) {
      "score_outside_probability_scale"
    } else if (identical(design_resolved, "pa")) {
      "true_presence_absence_occupancy_probability"
    } else {
      "presence_pseudoabsence_suitability_not_calibrated_occurrence_probability"
    },
    eval_design_requested = eval_design,
    eval_design_resolved  = design_resolved,
    metric_validity       = list(
      pa_only_calibration = c("Brier", "RMSE", "MAE", "Bias", "LogLoss", "ECE", "MCE",
                              "cal_slope", "cal_intercept", "CRPS_ens", "W_TPR_TNR", "Se_star"),
      prevalence_sensitive_threshold = c("Kappa", "MCC", "CCR", "PPP", "NPP",
                                         "Sorensen", "Jaccard", "FPB")
    ),
    cal_glm_status        = cal_glm_status,
    cal_logit_eps         = 1e-6,
    crps_source           = crps_source,
    crps_n_obs            = as.integer(crps_n_obs),
    crps_n_members        = as.integer(crps_n_members),
    threshold_source      = threshold_source,
    threshold_method      = threshold_method,
    optimal_criterion     = opt_crit,
    bg_source             = if (is.null(bg_pred)) "oof_pseudoabs" else "user_background",
    boyce_window          = boyce_window,
    boyce_steps           = as.integer(boyce_steps),
    prediction_scale      = prediction_scale,
    calibration_skipped_scale = if (probability_scale) {
      NULL
    } else if (prediction_scale == "probability") {
      "model_score"
    } else {
      prediction_scale
    },
    sfbi_input_scale      = sfbi_input_scale,
    sfbi_method_requested = sfbi_method,
    sfbi_method_used      = sfbi_used,
    sfbi_n_bases_used     = attr(sfbi_comp, "n_bases_used"),
    sfbi_bases_succeeded  = attr(sfbi_comp, "bases_succeeded"),
    sfbi_ktry             = as.integer(sfbi_ktry),
    n_cal_bins            = nb,
    canonical_scale       = if (probability_scale) "0_to_1" else "model_score"
  )
  if (prediction_scale == "intensity") prov$include_offset <- include_offset

  out_eval <- structure(
    list(
      metrics          = metrics,
      thresholds       = thr_list,
      boyce_curve      = cbi_res$curve,
      sfbi_components  = sfbi_comp,
      calibration_bins = cal_bins,
      passed_filter    = NA,
      provenance       = prov
    ),
    class = "esm_eval"
  )
  .fesm_attach_meta(
    out_eval,
    function_name = "esm_evaluate",
    algorithm     = if (inherits(fit, "esm_ensemble")) fit$algorithms else fit$algorithm,
    engine_used   = "oof_eval",
    n_threads     = 1L,
    seed          = NA_integer_,
    weighting     = weighting_mode,
    parity_ref    = .fesm_parity_ver(c("ecospat", "flexsdm"))
  )
}

#' Two-Stage Performance Retention Filter for ESM Evaluations
#'
#' Applies transparent two-stage retention criteria (e.g., Stage 1 discrimination
#' `AUC >= 0.7 & MaxTSS >= 0.4`, Stage 2 continuous Boyce calibration
#' `CBI >= 0.5`) to a single `"esm_eval"` object or a table/list of evaluations.
#'
#' @param eval_obj Either an `"esm_eval"` object, a named list of `"esm_eval"`
#'   objects, or a `data.frame` with metric columns (`AUC`, `MaxTSS`, `CBI`, etc.).
#' @param min_auc Minimum required pooled OOF `AUC` (default `0.7`; `NULL` to skip).
#' @param min_tss Minimum required pooled OOF `MaxTSS` (default `0.4`; `NULL` to skip).
#' @param min_cbi Minimum required pooled OOF `CBI` (default `0.5`; `NULL` to skip).
#' @param max_brier Optional maximum allowed `Brier` score (default `NULL` = skipped).
#'
#' @return If `eval_obj` is an `"esm_eval"`, returns the updated `"esm_eval"`
#'   with `$passed_filter`, `$stage1_pass`, `$stage2_pass`, and filter metadata
#'   in `$provenance`. If a `data.frame` or list of `"esm_eval"`, returns a
#'   `data.frame` with `stage1_pass`, `stage2_pass`, and `passed_filter` columns.
#' @references
#' Allouche, O., Tsoar, A. & Kadmon, R. (2006). Assessing the accuracy of
#' species distribution models: prevalence, kappa and the true skill statistic
#' (TSS). *Journal of Applied Ecology*, 43(6), 1223-1232.
#' <https://doi.org/10.1111/j.1365-2664.2006.01214.x>.
#'
#' Hirzel, A. H., Le Lay, G., Helfer, V., Randin, C. & Guisan, A. (2006).
#' Evaluating the ability of habitat suitability models to predict species
#' presences. *Ecological Modelling*, 199(2), 142-152.
#' <https://doi.org/10.1016/j.ecolmodel.2006.05.017>.
#' @keywords internal
esm_filter_models <- function(eval_obj,
                              min_auc = 0.7,
                              min_tss = 0.4,
                              min_cbi = 0.5,
                              max_brier = NULL) {
  eval_row <- function(df) {
    s1 <- rep(TRUE, nrow(df))
    if (!is.null(min_auc) && "AUC" %in% names(df)) {
      s1 <- s1 & is.finite(df$AUC) & (df$AUC >= min_auc)
    }
    if (!is.null(min_tss) && "MaxTSS" %in% names(df)) {
      s1 <- s1 & is.finite(df$MaxTSS) & (df$MaxTSS >= min_tss)
    }
    if (!is.null(max_brier) && "Brier" %in% names(df)) {
      s1 <- s1 & is.finite(df$Brier) & (df$Brier <= max_brier)
    }
    s2 <- rep(TRUE, nrow(df))
    if (!is.null(min_cbi) && "CBI" %in% names(df)) {
      s2 <- s2 & is.finite(df$CBI) & (df$CBI >= min_cbi)
    }
    df$stage1_pass   <- s1
    df$stage2_pass   <- s2
    df$passed_filter <- s1 & s2
    df
  }

  if (inherits(eval_obj, "esm_eval")) {
    m <- eval_row(eval_obj$metrics)
    eval_obj$metrics       <- m
    eval_obj$stage1_pass   <- m$stage1_pass[1L]
    eval_obj$stage2_pass   <- m$stage2_pass[1L]
    eval_obj$passed_filter <- m$passed_filter[1L]
    eval_obj$provenance$filter <- list(min_auc = min_auc, min_tss = min_tss,
                                       min_cbi = min_cbi, max_brier = max_brier)
    return(eval_obj)
  }

  if (is.list(eval_obj) && !is.data.frame(eval_obj)) {
    dfs <- lapply(names(eval_obj), function(nm) {
      d <- eval_obj[[nm]]$metrics
      d$species <- nm
      d
    })
    return(eval_row(do.call(rbind, dfs)))
  }

  if (is.data.frame(eval_obj)) {
    return(eval_row(eval_obj))
  }

  stop("`eval_obj` must be an `esm_eval`, a list of `esm_eval`, or a metrics `data.frame`.", call. = FALSE)
}

#' @export
print.esm_eval <- function(x, ...) {
  m <- x$metrics
  cat(sprintf("<esm_eval> AUC=%.3f | SomersD=%.3f | MaxTSS=%.3f | CBI=%.3f | SBI=%.3f | Brier=%.3f\n",
              m$AUC, m$Somers_D, m$MaxTSS, m$CBI, m$SBI, m$Brier))
  cat(sprintf("  Threshold (%s, %s): %.4f (Sens=%.3f, Spec=%.3f, FPB=%.3f)%s\n",
              m$Threshold_Method, m$Threshold_Source, m$Threshold,
              m$Sensitivity, m$Specificity, m$FPB,
              if (!is.na(x$passed_filter)) sprintf(" | pass=%s", x$passed_filter) else ""))
  if (isTRUE(x$provenance$fallback_equal)) {
    cat("  fallback_equal=TRUE: evaluation uses the equal-weight fallback ensemble.\n")
  }
  invisible(x)
}
