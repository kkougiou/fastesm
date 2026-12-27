# Internal shared RF fitting and lightweight evaluation helpers
# Used consistently by Stage 3 (FFS), Stage 5 (ESM fitting), and Stage 6 (evaluation)

#' @noRd
.fastesm_auc <- function(y, p) {
  ok <- is.finite(p) & !is.na(y)
  y <- as.integer(y[ok])
  p <- as.numeric(p[ok])
  n1 <- sum(y == 1L)
  n0 <- sum(y == 0L)
  if (n1 == 0L || n0 == 0L) {
    return(NA_real_)
  }
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}

#' @noRd
.fastesm_max_tss <- function(y, p) {
  ok <- is.finite(p) & !is.na(y)
  y <- as.integer(y[ok])
  p <- as.numeric(p[ok])
  n1 <- sum(y == 1L)
  n0 <- sum(y == 0L)
  if (n1 == 0L || n0 == 0L) {
    return(list(max_tss = NA_real_, thr = NA_real_, sens = NA_real_, spec = NA_real_))
  }

  ord <- order(p, decreasing = TRUE)
  ps <- p[ord]
  ys <- y[ord]
  tp <- cumsum(ys == 1L)
  fp <- cumsum(ys == 0L)

  # Evaluate only at last occurrence of each unique score (exact threshold cutpoints)
  is_last <- c(ps[-length(ps)] != ps[-1L], TRUE)
  tp_u <- tp[is_last]
  fp_u <- fp[is_last]
  thr_u <- ps[is_last]

  sens <- tp_u / n1
  spec <- 1 - fp_u / n0
  tss <- sens + spec - 1
  idx <- which.max(tss)
  list(max_tss = tss[idx], thr = thr_u[idx], sens = sens[idx], spec = spec[idx])
}

#' @noRd
.fastesm_cbi <- function(pres_pred, bg_pred, window_width = 0.1, n_steps = 101L) {
  pres_pred <- pres_pred[is.finite(pres_pred)]
  bg_pred <- bg_pred[is.finite(bg_pred)]
  if (length(pres_pred) < 2L || length(bg_pred) < 2L) {
    return(list(cbi = NA_real_, curve = data.frame(hs = numeric(0), pe = numeric(0))))
  }
  pres_s <- sort(pres_pred)
  bg_s <- sort(bg_pred)
  n_p <- length(pres_s)
  n_b <- length(bg_s)
  lo <- min(pres_s[1L], bg_s[1L])
  hi <- max(pres_s[n_p], bg_s[n_b])
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) {
    return(list(cbi = NA_real_, curve = data.frame(hs = numeric(0), pe = numeric(0))))
  }
  rng <- hi - lo
  w <- window_width * rng
  starts <- seq(lo, hi - w, length.out = max(10L, as.integer(n_steps)))
  ends <- starts + w
  mids <- 0.5 * (starts + ends)
  m_len <- length(mids)

  p_lo <- findInterval(starts, pres_s, left.open = TRUE)
  p_hi <- findInterval(ends, pres_s, left.open = TRUE)
  p_hi[m_len] <- findInterval(ends[m_len], pres_s, left.open = FALSE)
  b_lo <- findInterval(starts, bg_s, left.open = TRUE)
  b_hi <- findInterval(ends, bg_s, left.open = TRUE)
  b_hi[m_len] <- findInterval(ends[m_len], bg_s, left.open = FALSE)

  p_i <- (p_hi - p_lo) / n_p
  b_i <- (b_hi - b_lo) / n_b
  pe <- ifelse(b_i > 0, p_i / b_i, NA_real_)

  ok <- is.finite(pe) & pe > 0
  # Include leading zero-P/E bins only when adjacent to non-zero, matching Hirzel/ecospat duplicate removal
  pe_valid <- pe[is.finite(pe)]
  hs_valid <- mids[is.finite(pe)]
  if (length(pe_valid) < 3L) {
    return(list(cbi = NA_real_, curve = data.frame(hs = hs_valid, pe = pe_valid)))
  }
  # Drop consecutive identical P/E runs (ecospat.boyce rm.duplicate = TRUE convention)
  keep <- c(TRUE, diff(pe_valid) != 0)
  if (sum(keep) < 3L) {
    cbi_val <- suppressWarnings(stats::cor(hs_valid, pe_valid, method = "spearman"))
  } else {
    cbi_val <- suppressWarnings(stats::cor(hs_valid[keep], pe_valid[keep], method = "spearman"))
  }
  list(cbi = as.numeric(cbi_val), curve = data.frame(hs = hs_valid, pe = pe_valid))
}

#' Coupled, boundary-reflected KDE P/E ratio proxy (distinct from Liu et al. 2025 5-basis GAM SFBI)
#' @noRd
.fastesm_sbi_kde <- function(pres_pred, bg_pred, n_grid = 256L) {
  pres_pred <- pres_pred[is.finite(pres_pred)]
  bg_pred <- bg_pred[is.finite(bg_pred)]
  if (length(pres_pred) < 3L || length(bg_pred) < 3L) {
    return(NA_real_)
  }
  lo <- min(c(pres_pred, bg_pred))
  hi <- max(c(pres_pred, bg_pred))
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) {
    return(NA_real_)
  }
  if (stats::sd(bg_pred) == 0) {
    return(NA_real_)
  }

  # Coupled shared bandwidth prevents unequal-n smoothing distortion and artificial
  # upper-tail downturns on specialist distributions; boundary reflection on [lo, hi]
  # eliminates kernel edge leakage at the suitability support boundaries.
  span <- hi - lo
  bw <- suppressWarnings(stats::bw.nrd0(c(pres_pred, bg_pred)))
  if (!is.finite(bw) || bw <= 0) {
    bw <- suppressWarnings(stats::bw.nrd0(bg_pred))
  }
  if (!is.finite(bw) || bw <= 0) {
    bw <- 0.05 * span
  }
  bw <- max(bw, 1e-6 * span)

  p_ref <- c(pres_pred, 2.0 * lo - pres_pred, 2.0 * hi - pres_pred)
  b_ref <- c(bg_pred, 2.0 * lo - bg_pred, 2.0 * hi - bg_pred)
  dp <- stats::density(p_ref, bw = bw, from = lo, to = hi, n = as.integer(n_grid))
  db <- stats::density(b_ref, bw = bw, from = lo, to = hi, n = as.integer(n_grid))

  max_db <- max(db$y, na.rm = TRUE)
  if (!is.finite(max_db) || max_db <= 0) {
    return(NA_real_)
  }
  ok <- is.finite(dp$y) & is.finite(db$y) & (db$y > 1e-12 * max_db)
  if (sum(ok) < 3L) {
    return(NA_real_)
  }
  ratio <- dp$y[ok] / db$y[ok]
  if (diff(range(ratio)) <= 1e-12 * max(1.0, max(abs(ratio)))) {
    return(NA_real_)
  }
  as.numeric(suppressWarnings(stats::cor(dp$x[ok], ratio, method = "spearman")))
}

#' Robust Five-Basis Smoothed-Function Boyce Index (`SFBI`)
#'
#' Computes the Smoothed-Function Boyce Index (Liu et al., 2025) by fitting
#' five binomial Generalized Additive Models (`mgcv::gam` spline bases `"tp"`,
#' `"cr"`, `"bs"`, `"ps"`, and `"ad"`, with `method = "REML"` and stable
#' fallback) of presence vs. background against predicted suitability (clamped
#' to `[1e-6, 1 - 1e-6]` to prevent C-level `mgcv` underflow failures), with
#' strict basis-dimension guards (`bs = "ad"` requires `>= 9` unique values and
#' `k >= 8`; `bs = "bs"` requires `>= 6` unique values and `k >= 5`) and a
#' `1e-12` flat-curve plateau tolerance, then correlating each smoother's
#' response curve and their ensemble mean (`SBI_m`) against suitability via
#' Spearman's rank correlation. Optionally supports a fast coupled-bandwidth,
#' boundary-reflected KDE P/E ratio proxy (`method = "kde"` / `"kde_pe_proxy"`,
#' distinct from the Liu et al. 2025 5-basis GAM SFBI) or `method = "none"` to
#' skip SFBI calculation.
#'
#' @param pres_pred Numeric vector of predicted suitability values at presence
#'   locations.
#' @param bg_pred Numeric vector of predicted suitability values at background
#'   or pseudo-absence locations.
#' @param ktry Maximum smoother basis dimension `k` for `mgcv::gam` (default
#'   `10L`). Automatically adapted downward for sparse/tied unique prediction
#'   counts, gating `bs = "ad"` to `n_uniq >= 9` (`k >= 8`) and `bs = "bs"` to
#'   `n_uniq >= 6` (`k >= 5`).
#' @param method `"gam"` (default; five-basis `mgcv::gam` SFBI per Liu et al.
#'   2025), `"kde"` / `"kde_pe_proxy"` (fast coupled-bandwidth, boundary-reflected
#'   KDE P/E ratio proxy, distinct from Liu et al. 2025 5-basis GAM), or `"none"`
#'   (skip SFBI and return `NA_real_`).
#' @param n_eval Optional integer length of the prediction evaluation grid
#'   (default `NULL` = `max(2L, length(bg_pred))`, matching Liu et al. 2025).
#' @param quiet Logical; suppress diagnostic messages from skipped bases
#'   (default `TRUE`).
#'
#' @return Named numeric vector of length 6: `SBI_tp`, `SBI_cr`, `SBI_bs`,
#'   `SBI_ps`, `SBI_ad`, and `SBI_m` (the ensemble mean SFBI), carrying
#'   attributes `n_bases_used`, `bases_succeeded`, `method_used`, and (when
#'   damped `GCV.Cp` fallback or failed-basis skipping occurs) `sfbi_fallback`.
#'   Under `method = "kde"` (`"kde_pe_proxy"`), `SBI_m` holds the coupled KDE
#'   P/E ratio proxy and individual GAM basis entries are `NA_real_`.
#' @references
#' Liu, C., Newell, G., White, M. & Machunter, J. (2025). Improving the
#' estimation of the Boyce index using statistical smoothing methods for
#' evaluating species distribution models with presence-only data. *Ecography*,
#' 2025(1), e07218. <https://doi.org/10.1111/ecog.07218>. (Smoothed-Function
#' Boyce Index, SFBI.)
#'
#' Hirzel, A. H., Le Lay, G., Helfer, V., Randin, C. & Guisan, A. (2006).
#' Evaluating the ability of habitat suitability models to predict species
#' presences. *Ecological Modelling*, 199(2), 142-152.
#' <https://doi.org/10.1016/j.ecolmodel.2006.05.017>.
#'
#' Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R*
#' (2nd ed.). Chapman and Hall/CRC. <https://doi.org/10.1201/9781315370279>.
#' (R package `mgcv`.)
#' @export
esm_sfbi <- function(
  pres_pred,
  bg_pred,
  ktry = 10L,
  method = c("gam", "kde", "kde_pe_proxy", "none"),
  n_eval = NULL,
  quiet = TRUE
) {
  method <- match.arg(method)
  out_names <- c("SBI_tp", "SBI_cr", "SBI_bs", "SBI_ps", "SBI_ad", "SBI_m")
  na_out <- stats::setNames(rep(NA_real_, 6L), out_names)
  attach_sfbi_attr <- function(vec, n_bases, succeeded, method_used, fallback = NULL) {
    attr(vec, "n_bases_used") <- as.integer(n_bases)
    attr(vec, "bases_succeeded") <- as.character(succeeded)
    attr(vec, "method_used") <- as.character(method_used)
    if (!is.null(fallback)) {
      attr(vec, "sfbi_fallback") <- fallback
    }
    vec
  }

  if (!is.numeric(pres_pred) || !is.numeric(bg_pred)) {
    stop("`pres_pred` and `bg_pred` must be numeric vectors.", call. = FALSE)
  }
  if (identical(method, "none")) {
    return(attach_sfbi_attr(na_out, 0L, character(0), "none"))
  }

  p1 <- as.numeric(pres_pred[is.finite(pres_pred)])
  p0 <- as.numeric(bg_pred[is.finite(bg_pred)])
  if (length(p1) == 0L || length(p0) == 0L) {
    return(attach_sfbi_attr(
      na_out,
      0L,
      character(0),
      if (method %in% c("kde", "kde_pe_proxy")) "kde_pe_proxy" else "gam"
    ))
  }

  if (method %in% c("kde", "kde_pe_proxy")) {
    na_out[["SBI_m"]] <- .fastesm_sbi_kde(p1, p0)
    return(attach_sfbi_attr(na_out, 0L, character(0), "kde_pe_proxy"))
  }

  if (!requireNamespace("mgcv", quietly = TRUE)) {
    warning(
      "Package 'mgcv' is required for `esm_sfbi(method = 'gam')`; returning NA.",
      call. = FALSE
    )
    return(attach_sfbi_attr(na_out, 0L, character(0), "gam"))
  }

  # Clamp probabilities to [1e-6, 1 - 1e-6] before mgcv::gam to eliminate C-level
  # ucrtbase.dll segfaults / PIRLS instability on underflow values (e.g. 1e-300).
  eps_clamp <- 1e-6
  p1 <- pmin(1.0 - eps_clamp, pmax(eps_clamp, p1))
  p0 <- pmin(1.0 - eps_clamp, pmax(eps_clamp, p0))

  p_comb <- c(p1, p0)
  n1 <- length(p1)
  n0 <- length(p0)
  n_uniq <- length(unique(p_comb))
  if (n_uniq < 2L) {
    return(attach_sfbi_attr(na_out, 0L, character(0), "gam"))
  }

  df_gam <- data.frame(p = p_comb, oc = c(rep(1L, n1), rep(0L, n0)))
  min_p <- min(p_comb)
  max_p <- max(p_comb)
  n_grid <- if (is.null(n_eval)) max(2L, n0) else max(2L, as.integer(n_eval))
  prd_seq <- if (min_p == max_p) rep(min_p, n_grid) else seq(min_p, max_p, length.out = n_grid)
  df_pred <- data.frame(p = prd_seq)

  ktry_i <- max(3L, as.integer(ktry))
  basis_types <- c("tp", "cr", "bs", "ps", "ad")
  res <- na_out
  pred_list <- list()
  gcv_fallback_bases <- character(0)
  failed_bases <- character(0)
  gcv_messages <- list()
  failed_messages <- list()

  for (i in seq_along(basis_types)) {
    bs_type <- basis_types[i]
    if (bs_type == "ad") {
      if (n_uniq < 9L) {
        if (!isTRUE(quiet)) {
          message(sprintf("Skipping bs='ad': unique values (%d) < 9.", n_uniq))
        }
        next
      }
      k_val <- min(ktry_i, n_uniq - 1L)
      if (k_val < 8L) {
        if (!isTRUE(quiet)) {
          message(sprintf("Skipping bs='ad': k (%d) < 8.", k_val))
        }
        next
      }
    } else if (bs_type == "bs") {
      if (n_uniq < 6L) {
        if (!isTRUE(quiet)) {
          message(sprintf("Skipping bs='bs': unique values (%d) < 6.", n_uniq))
        }
        next
      }
      k_val <- min(ktry_i, n_uniq - 1L)
      if (k_val < 5L) {
        if (!isTRUE(quiet)) {
          message(sprintf("Skipping bs='bs': k (%d) < 5.", k_val))
        }
        next
      }
    } else if (bs_type == "ps") {
      if (n_uniq < 4L) {
        if (!isTRUE(quiet)) {
          message(sprintf("Skipping bs='ps': unique values (%d) < 4.", n_uniq))
        }
        next
      }
      k_val <- min(ktry_i, n_uniq)
      if (k_val < 4L) next
    } else {
      if (n_uniq < 3L) {
        if (!isTRUE(quiet)) {
          message(sprintf("Skipping bs='%s': unique values (%d) < 3.", bs_type, n_uniq))
        }
        next
      }
      k_val <- min(ktry_i, n_uniq)
      if (k_val < 3L) next
    }

    fml <- stats::as.formula(
      sprintf("oc ~ s(p, bs = '%s', k = %d)", bs_type, k_val),
      env = asNamespace("mgcv")
    )
    fit_try <- tryCatch(
      {
        mod <- suppressWarnings(mgcv::gam(
          fml,
          data = df_gam,
          family = stats::binomial(),
          method = "REML"
        ))
        pr <- as.numeric(stats::predict(mod, newdata = df_pred, type = "response"))
        list(pred = pr, err = NULL, gcv_fallback = FALSE, reml_err = NULL)
      },
      error = function(e) {
        reml_msg <- conditionMessage(e)
        # Clean damped fallback if REML PIRLS fails on extreme separation
        tryCatch(
          {
            mod2 <- suppressWarnings(mgcv::gam(
              fml,
              data = df_gam,
              family = stats::binomial(),
              method = "GCV.Cp",
              control = mgcv::gam.control(irls.reg = 1e-3)
            ))
            pr2 <- as.numeric(stats::predict(mod2, newdata = df_pred, type = "response"))
            list(pred = pr2, err = NULL, gcv_fallback = TRUE, reml_err = reml_msg)
          },
          error = function(e2) {
            list(pred = NULL, err = e2, gcv_fallback = FALSE, reml_err = reml_msg)
          }
        )
      }
    )

    if (isTRUE(fit_try$gcv_fallback)) {
      gcv_fallback_bases <- c(gcv_fallback_bases, bs_type)
      gcv_messages[[bs_type]] <- fit_try$reml_err
      warning(
        sprintf(
          "esm_sfbi(): REML GAM fit failed for bs='%s' (k=%d) (%s); fell back to damped GCV.Cp (irls.reg = 1e-3).",
          bs_type,
          k_val,
          fit_try$reml_err
        ),
        call. = FALSE
      )
    } else if (!is.null(fit_try$err)) {
      err_msg <- conditionMessage(fit_try$err)
      failed_bases <- c(failed_bases, bs_type)
      failed_messages[[bs_type]] <- err_msg
      warning(
        sprintf(
          "esm_sfbi(): GAM fit failed and skipped bs='%s' (k=%d): %s",
          bs_type,
          k_val,
          err_msg
        ),
        call. = FALSE
      )
    }

    if (is.null(fit_try$err) && !is.null(fit_try$pred) && length(fit_try$pred) == length(prd_seq)) {
      pr_fin <- fit_try$pred[is.finite(fit_try$pred)]
      if (length(pr_fin) >= 2L) {
        pred_list[[bs_type]] <- fit_try$pred
        if (diff(range(pr_fin)) > 1e-12 && diff(range(prd_seq)) > 1e-12) {
          res[i] <- as.numeric(suppressWarnings(
            stats::cor(prd_seq, fit_try$pred, method = "spearman", use = "complete.obs")
          ))
        }
      }
    }
  }

  if (length(pred_list) > 0L) {
    pm <- do.call(cbind, pred_list)
    prd_m <- rowMeans(pm, na.rm = TRUE)
    pm_fin <- prd_m[is.finite(prd_m)]
    if (length(pm_fin) >= 2L && diff(range(pm_fin)) > 1e-12 && diff(range(prd_seq)) > 1e-12) {
      res[["SBI_m"]] <- as.numeric(suppressWarnings(
        stats::cor(prd_seq, prd_m, method = "spearman", use = "complete.obs")
      ))
    }
  }
  sfbi_fb <- if (length(gcv_fallback_bases) > 0L || length(failed_bases) > 0L) {
    list(
      gcv_fallback_bases = gcv_fallback_bases,
      failed_bases = failed_bases,
      gcv_messages = gcv_messages,
      failed_messages = failed_messages
    )
  } else {
    NULL
  }
  attach_sfbi_attr(res, length(pred_list), names(pred_list), "gam", fallback = sfbi_fb)
}

#' Equal bootstrap counts for ranger, whose denominator is the full training set.
#' Round the minority target once, including ties, before encoding it as fractions.
#' @noRd
.ranger_balanced_sample <- function(n0, n1, fraction = NULL) {
  total <- as.double(n0) + n1
  if (min(n0, n1) < 1L) {
    stop("Balanced sampling requires both classes.", call. = FALSE)
  }
  scale <- if (is.null(fraction)) 1 else fraction
  draws <- max(1, round(min(n0, n1) * scale))
  share <- draws / total
  # Avoid falling just below the one-row minimum in ranger's input check.
  if (share * total < draws) {
    share <- share * (1 + .Machine$double.eps)
  }
  list(fractions = rep(share, 2L), mass = rep(draws, 2L))
}

#' Fit a single binary probability RF model with Valavi down-sampling or equal weighting
#' @noRd
.fastesm_fit_rf <- function(
  x_df,
  y,
  backend = c("ranger", "randomForest"),
  class_balance = c("downsampled", "equal_weight", "none"),
  num_trees = 1000L,
  mtry = NULL,
  min_node_size = 5L,
  sample_fraction = NULL,
  n_threads = 1L,
  seed = 1L,
  oob_error = TRUE,
  compute_importance = TRUE
) {
  backend <- match.arg(backend)
  class_balance <- match.arg(class_balance)

  y_int <- as.integer(y)
  n1 <- sum(y_int == 1L)
  n0 <- sum(y_int == 0L)
  if (n1 < 1L || n0 < 1L) {
    stop(
      "Cannot fit RF model: training data must contain both presences (1) and pseudo-absences (0).",
      call. = FALSE
    )
  }

  p <- ncol(x_df)
  mtry_use <- if (is.null(mtry)) {
    max(1L, as.integer(floor(sqrt(p))))
  } else {
    min(p, max(1L, as.integer(mtry)))
  }
  df_fit <- x_df
  df_fit$.y <- factor(y_int, levels = c(0L, 1L))

  # Retain the class masses supplied to the backend, before RF compilation.
  sampling <- list(method = "empirical", mass = c(n0, n1))
  model <- if (backend == "ranger") {
    args <- list(
      dependent.variable.name = ".y",
      data = df_fit,
      num.trees = as.integer(num_trees),
      mtry = mtry_use,
      min.node.size = as.integer(min_node_size),
      probability = TRUE,
      respect.unordered.factors = "partition",
      importance = if (isTRUE(compute_importance)) "impurity" else "none",
      oob.error = isTRUE(oob_error),
      num.threads = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
      seed = as.integer(seed),
      verbose = FALSE
    )
    sf_val <- if (!is.null(sample_fraction) && is.finite(sample_fraction)) {
      max(0.05, min(1.0, as.numeric(sample_fraction)))
    } else {
      NULL
    }
    if (class_balance == "downsampled") {
      balanced <- .ranger_balanced_sample(n0, n1, sf_val)
      args$replace <- TRUE
      args$sample.fraction <- balanced$fractions
      sampling <- list(method = "stratified", mass = balanced$mass)
    } else if (class_balance == "equal_weight") {
      w <- ifelse(y_int == 1L, 0.5 / n1, 0.5 / n0)
      args$case.weights <- w / sum(w) * length(w)
      if (!is.null(sf_val)) args$sample.fraction <- sf_val
    } else if (!is.null(sf_val)) {
      args$sample.fraction <- sf_val
    }
    if (!is.null(args$case.weights)) {
      sampling <- list(
        method = "weighted",
        mass = c(sum(args$case.weights[y_int == 0L]), sum(args$case.weights[y_int == 1L]))
      )
    }
    do.call(ranger::ranger, args)
  } else {
    if (!requireNamespace("randomForest", quietly = TRUE)) {
      stop(
        "Package 'randomForest' must be installed when `backend = 'randomForest'`.",
        call. = FALSE
      )
    }
    .fesm_with_seed(seed, {
      if (class_balance == "downsampled" && n0 != n1) {
        n_min <- min(n1, n0)
        sampling <- list(method = "stratified", mass = c(n_min, n_min))
        randomForest::randomForest(
          x = x_df,
          y = df_fit$.y,
          ntree = as.integer(num_trees),
          mtry = mtry_use,
          nodesize = as.integer(min_node_size),
          strata = df_fit$.y,
          sampsize = stats::setNames(sampling$mass, c("0", "1")),
          importance = TRUE
        )
      } else if (class_balance == "equal_weight") {
        # Class costs do not establish the training prior of the vote fraction.
        sampling <- list(method = "class_cost", mass = c(NA_real_, NA_real_))
        randomForest::randomForest(
          x = x_df,
          y = df_fit$.y,
          ntree = as.integer(num_trees),
          mtry = mtry_use,
          nodesize = as.integer(min_node_size),
          classwt = c("0" = 0.5 / n0, "1" = 0.5 / n1),
          importance = TRUE
        )
      } else {
        randomForest::randomForest(
          x = x_df,
          y = df_fit$.y,
          ntree = as.integer(num_trees),
          mtry = mtry_use,
          nodesize = as.integer(min_node_size),
          importance = TRUE
        )
      }
    })
  }
  attr(model, ".fesm_sampling") <- sampling
  model
}

#' Predict class-1 probability from a fitted ranger or randomForest object
#' @noRd
.fastesm_pred_rf <- function(mod, newdata, n_threads = 1L) {
  if (inherits(mod, c("ranger", "bivrf_native"))) {
    pr <- stats::predict(
      mod,
      data = newdata,
      num.threads = .fesm_resolve_threads(max(1L, as.integer(n_threads)))
    )$predictions
    if (is.matrix(pr) && "1" %in% colnames(pr)) {
      as.numeric(pr[, "1"])
    } else if (is.matrix(pr)) {
      as.numeric(pr[, ncol(pr)])
    } else {
      as.numeric(pr)
    }
  } else if (inherits(mod, "randomForest")) {
    pr <- stats::predict(mod, newdata = newdata, type = "prob")
    if (is.matrix(pr) && "1" %in% colnames(pr)) {
      as.numeric(pr[, "1"])
    } else {
      as.numeric(pr[, ncol(pr)])
    }
  } else {
    stop("Unsupported RF model object.", call. = FALSE)
  }
}
