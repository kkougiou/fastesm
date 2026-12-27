#' Regularized Target Encoding for Categorical Predictors
#'
#' Encodes categorical (`factor` or `character`) predictor columns into numeric
#' response-informed values using smoothed Bayesian target encoding. Defaults to
#' deterministic stratified K-fold out-of-fold encoding (`method = "oof"`),
#' ensuring no training row ever observes its own fold's target labels even when
#' fed to nonlinear tree learners (`ranger`).
#'
#' @param df A `data.frame` of predictors.
#' @param y Binary numeric/integer response vector (`0` / `1`) of length `nrow(df)`.
#' @param cols Optional character vector of categorical column names to encode.
#'   Defaults to all `factor` and `character` columns in `df`.
#' @param smoothing Positive numeric prior strength \eqn{m} shrinking rare
#'   categories toward the prior response prevalence \eqn{p_0} (default `10`).
#' @param method Encoding scheme: `"oof"` (default; out-of-fold stratified K-fold
#'   encoding designed to prevent target leakage in tree learners), `"loo"` (leave-one-out
#'   encoding; note that LOO encodings can still leak row labels to decision
#'   trees via category-count shifts and should only be used with linear/smooth
#'   learners or explicit diagnostics), or `"global"` (in-sample smoothed means,
#'   suitable for building external lookup maps).
#' @param k Integer number of folds when `method = "oof"` and `folds = NULL`
#'   (default `5L`).
#' @param folds Optional integer fold-ID vector of length `nrow(df)` for
#'   `method = "oof"`.
#' @param seed Deterministic integer seed for stratified K-fold assignment when
#'   `method = "oof"` (default `1L`).
#' @param loo Optional legacy logical switch kept for backwards compatibility:
#'   when non-`NULL`, overrides `method` (`TRUE` -> `"loo"`, `FALSE` -> `"global"`).
#'
#' @return A list with `$data` (encoded `data.frame`), `$encoded_cols`,
#'   `$mapping` (named list of lookup vectors per column), `$prior`, and
#'   `$method`.
#' @references
#' Micci-Barreca, D. (2001). A preprocessing scheme for high-cardinality
#' categorical attributes in classification and prediction problems. *ACM SIGKDD
#' Explorations Newsletter*, 3(1), 27-32.
#' <https://doi.org/10.1145/507533.507538>.
#'
#' Benito, B. (2023). *BlasBenito/collinear: CRAN release v1.0.1*. Zenodo.
#' <https://doi.org/10.5281/zenodo.10039489>.
#' @keywords internal
esm_target_encode <- function(df,
                              y,
                              cols = NULL,
                              smoothing = 10.0,
                              method = c("oof", "loo", "global"),
                              k = 5L,
                              folds = NULL,
                              seed = 1L,
                              loo = NULL) {
  if (!is.data.frame(df)) stop("`df` must be a data.frame.", call. = FALSE)
  y <- as.numeric(y)
  n_rows <- nrow(df)
  if (length(y) != n_rows) stop("`y` length must match `nrow(df)`.", call. = FALSE)
  smoothing <- max(0.0, as.numeric(smoothing))
  if (!is.null(loo)) {
    method <- if (isTRUE(loo)) "loo" else "global"
  } else {
    method <- match.arg(method)
  }

  if (is.null(cols)) {
    is_cat <- vapply(df, function(x) is.factor(x) || is.character(x), logical(1))
    cols <- names(df)[is_cat]
  } else {
    cols <- intersect(as.character(cols), names(df))
  }

  ok_y <- is.finite(y)
  n_ok_tot <- sum(ok_y)
  s_ok_tot <- if (n_ok_tot > 0L) sum(y[ok_y]) else 0.0
  p0 <- if (n_ok_tot > 0L) s_ok_tot / n_ok_tot else 0.5
  out_df <- df
  mappings <- list()

  # Prepare stratified K-fold IDs for leak-free OOF encoding
  fold_id <- NULL
  if (method == "oof" && length(cols) > 0L) {
    if (!is.null(folds) && length(folds) == n_rows) {
      fold_id <- as.integer(folds)
      fold_id[!is.finite(fold_id)] <- 1L
    } else {
      p_idx <- which(ok_y & y >= 0.5)
      a_idx <- which(ok_y & y < 0.5)
      k_eff <- min(max(2L, as.integer(k)), length(p_idx), length(a_idx))
      if (k_eff < 2L) {
        # Degenerate single-class or tiny sample: use fixed row-excluded LOO prior
        method <- "loo"
      } else {
        fold_id <- rep(1L, n_rows)
        fold_id <- .fesm_with_seed(seed, {
          fi <- rep(1L, n_rows)
          fi[sample(p_idx)] <- rep(seq_len(k_eff), length.out = length(p_idx))
          fi[sample(a_idx)] <- rep(seq_len(k_eff), length.out = length(a_idx))
          fi
        })
      }
    }
  }

  # Row-excluded LOO prior vector (strictly 0.5 when n_ok_tot <= 1)
  p0_loo_all <- if (n_ok_tot <= 1L) {
    rep(0.5, n_rows)
  } else {
    in_ok_all <- as.numeric(ok_y)
    y_zero <- ifelse(ok_y, y, 0.0)
    (s_ok_tot - y_zero) / pmax(1.0, n_ok_tot - in_ok_all)
  }

  for (cn in cols) {
    v_chr <- as.character(df[[cn]])
    lvls <- unique(v_chr[!is.na(v_chr)])
    map_v <- stats::setNames(numeric(length(lvls)), lvls)
    for (lv in lvls) {
      idx <- which(!is.na(v_chr) & v_chr == lv & ok_y)
      n_c <- length(idx)
      s_c <- if (n_c > 0L) sum(y[idx]) else 0.0
      map_v[[lv]] <- (s_c + smoothing * p0) / (n_c + smoothing)
    }

    if (method == "oof" && !is.null(fold_id)) {
      enc <- rep(0.5, n_rows)
      u_folds <- unique(fold_id)
      for (f in u_folds) {
        tr <- which(fold_id != f & ok_y)
        te <- which(fold_id == f)
        if (length(te) == 0L) next
        p0_f <- if (length(tr) > 0L) mean(y[tr]) else 0.5
        enc_te <- rep(p0_f, length(te))
        if (length(tr) > 0L) {
          v_tr <- v_chr[tr]
          y_tr <- y[tr]
          ok_tr <- !is.na(v_tr)
          if (any(ok_tr)) {
            v_tr_ok <- v_tr[ok_tr]
            y_tr_ok <- y_tr[ok_tr]
            n_by <- as.numeric(table(v_tr_ok))
            s_by <- as.numeric(tapply(y_tr_ok, v_tr_ok, sum))
            lv_tr <- names(table(v_tr_ok))
            mp_f <- stats::setNames((s_by + smoothing * p0_f) / (n_by + smoothing), lv_tr)
            v_te <- v_chr[te]
            m_hit <- match(v_te, lv_tr)
            ok_m <- !is.na(m_hit)
            if (any(ok_m)) enc_te[ok_m] <- unname(mp_f[m_hit[ok_m]])
          }
        }
        enc[te] <- enc_te
      }
    } else if (method == "loo") {
      # Initialize NA categories with exact row-excluded prior p0_loo_all!
      enc <- p0_loo_all
      for (lv in lvls) {
        idx <- which(!is.na(v_chr) & v_chr == lv & ok_y)
        n_c <- length(idx)
        s_c <- if (n_c > 0L) sum(y[idx]) else 0.0
        idx_all <- which(!is.na(v_chr) & v_chr == lv)
        if (n_c > 0L) {
          in_ok <- as.numeric(ok_y[idx_all])
          y_row <- ifelse(ok_y[idx_all], y[idx_all], 0.0)
          denom <- pmax(1e-12, (n_c - in_ok) + smoothing)
          enc[idx_all] <- ((s_c - y_row) + smoothing * p0_loo_all[idx_all]) / denom
        } else {
          enc[idx_all] <- p0_loo_all[idx_all]
        }
      }
    } else {
      enc <- rep(p0, n_rows)
      m_hit <- match(v_chr, lvls)
      ok_m <- !is.na(m_hit)
      if (any(ok_m)) enc[ok_m] <- unname(map_v[m_hit[ok_m]])
    }

    out_df[[cn]] <- enc
    mappings[[cn]] <- map_v
  }

  list(
    data         = out_df,
    encoded_cols = cols,
    mapping      = mappings,
    prior        = p0,
    method       = method
  )
}

#' @keywords internal
.fastesm_mixed_assoc <- function(df, cor_method = "pearson") {
  p <- ncol(df)
  vn <- names(df)
  M <- diag(1.0, p)
  dimnames(M) <- list(vn, vn)
  if (p < 2L) return(M)

  is_num <- vapply(df, is.numeric, logical(1))
  num_idx <- which(is_num)
  if (length(num_idx) >= 2L) {
    R_num <- suppressWarnings(abs(stats::cor(df[, num_idx, drop = FALSE],
                                             method = cor_method,
                                             use = "pairwise.complete.obs")))
    R_num[!is.finite(R_num)] <- 0.0
    M[num_idx, num_idx] <- R_num
  }

  # Correlation ratio eta (num vs cat) & bias-corrected Cramer's V (cat vs cat)
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      if (is_num[i] && is_num[j]) next
      xi <- df[[i]]
      xj <- df[[j]]
      ok <- !is.na(xi) & !is.na(xj)
      if (sum(ok) < 3L) {
        val <- 0.0
      } else if (is_num[i] != is_num[j]) {
        xn <- if (is_num[i]) as.numeric(xi[ok]) else as.numeric(xj[ok])
        xc <- if (is_num[i]) as.factor(xj[ok]) else as.factor(xi[ok])
        mu <- mean(xn)
        sst <- sum((xn - mu)^2)
        if (!is.finite(sst) || sst <= 0 || nlevels(xc) < 2L) {
          val <- 0.0
        } else {
          g_n <- as.numeric(table(xc))
          g_m <- as.numeric(tapply(xn, xc, mean))
          ok_g <- g_n > 0 & is.finite(g_m)
          ssb <- sum(g_n[ok_g] * (g_m[ok_g] - mu)^2)
          val <- sqrt(min(1.0, max(0.0, ssb / sst)))
        }
      } else {
        tab <- table(as.factor(xi[ok]), as.factor(xj[ok]))
        tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
        if (nrow(tab) < 2L || ncol(tab) < 2L) {
          val <- 0.0
        } else {
          n_tot <- sum(tab)
          chi2 <- tryCatch(
            as.numeric(suppressWarnings(stats::chisq.test(tab, correct = FALSE)$statistic)),
            error = function(e) 0.0
          )
          if (!is.finite(chi2) || n_tot <= 1) {
            val <- 0.0
          } else {
            r_n <- nrow(tab); c_n <- ncol(tab)
            phi2 <- max(0.0, (chi2 / n_tot) - ((r_n - 1.0) * (c_n - 1.0)) / (n_tot - 1.0))
            r_corr <- r_n - ((r_n - 1.0)^2) / (n_tot - 1.0)
            c_corr <- c_n - ((c_n - 1.0)^2) / (n_tot - 1.0)
            denom <- min(r_corr - 1.0, c_corr - 1.0)
            val <- if (denom > 1e-12) sqrt(min(1.0, max(0.0, phi2 / denom))) else 0.0
          }
        }
      }
      M[i, j] <- val
      M[j, i] <- val
    }
  }
  diag(M) <- 1.0
  M
}

#' @keywords internal
.fastesm_univariate_pref_scores <- function(env_df, y, vars, folds = NULL, cc_idx = NULL, seed = 1L) {
  n <- nrow(env_df)
  y <- as.integer(y)

  # Build list of (tr, te) splits: honor user-supplied `esm_folds` when provided!
  split_pairs <- list()
  if (!is.null(folds) && inherits(folds, "esm_folds") && length(folds$calib_list) > 0L) {
    map_orig <- if (!is.null(cc_idx)) {
      m <- rep(NA_integer_, length(cc_idx))
      m[which(cc_idx)] <- seq_len(n)
      m
    } else {
      seq_len(n)
    }
    for (r in seq_along(folds$calib_list)) {
      cm <- folds$calib_list[[r]]
      st <- .fesm_fold_state_mat(folds, r)
      rows_orig <- attr(cm, "row_idx")
      if (is.null(rows_orig)) next
      rows_loc <- map_orig[rows_orig]
      keep_r <- !is.na(rows_loc)
      if (!any(keep_r)) next
      for (s in seq_len(ncol(cm))) {
        tr <- rows_loc[keep_r & (st[, s] == 1L)]
        te <- rows_loc[keep_r & (st[, s] == 0L)]
        if (length(tr) >= 4L && length(te) >= 1L) {
          split_pairs[[length(split_pairs) + 1L]] <- list(tr = tr, te = te)
        }
      }
    }
  }

  if (length(split_pairs) == 0L) {
    k_cv <- min(5L, sum(y == 1L), sum(y == 0L))
    if (k_cv < 2L) return(stats::setNames(rep(0.5, length(vars)), vars))
    f_id <- .fesm_with_seed(seed, {
      fi <- integer(n)
      p_idx <- sample(which(y == 1L))
      a_idx <- sample(which(y == 0L))
      fi[p_idx] <- rep(seq_len(k_cv), length.out = length(p_idx))
      fi[a_idx] <- rep(seq_len(k_cv), length.out = length(a_idx))
      fi
    })
    for (k in seq_len(k_cv)) {
      split_pairs[[k]] <- list(tr = which(f_id != k), te = which(f_id == k))
    }
  }

  scores <- stats::setNames(numeric(length(vars)), vars)
  for (v in vars) {
    col_v <- env_df[[v]]
    oof_sum <- numeric(n)
    oof_cnt <- integer(n)
    is_n <- is.numeric(col_v)
    for (sp in split_pairs) {
      tr <- sp$tr[!is.na(col_v[sp$tr])]
      te <- sp$te[!is.na(col_v[sp$te])]
      if (length(tr) < 4L || length(te) == 0L || length(unique(y[tr])) < 2L) next
      pr <- NULL
      if (is_n) {
        x_tr <- as.numeric(col_v[tr])
        x_te <- as.numeric(col_v[te])
        sx <- stats::sd(x_tr)
        if (!is.finite(sx) || sx <= 0) {
          pr <- rep(mean(y[tr]), length(te))
        } else {
          mx <- mean(x_tr)
          z_tr <- (x_tr - mx) / sx
          z_te <- (x_te - mx) / sx
          fit_q <- tryCatch(
            suppressWarnings(stats::glm.fit(cbind(1, z_tr, z_tr^2), y[tr], family = stats::binomial())),
            error = function(e) NULL
          )
          if (!is.null(fit_q) && all(is.finite(fit_q$coefficients))) {
            eta <- as.numeric(cbind(1, z_te, z_te^2) %*% fit_q$coefficients)
            pr <- stats::plogis(pmax(-15, pmin(15, eta)))
          } else {
            sgn <- suppressWarnings(stats::cor(z_tr, y[tr]))
            pr <- if (is.finite(sgn) && sgn < 0) -z_te else z_te
          }
        }
      } else {
        enc_tr <- esm_target_encode(data.frame(v = col_v[tr], stringsAsFactors = FALSE),
                                    y = y[tr], cols = "v", smoothing = 10.0, method = "global")
        mp <- enc_tr$mapping[["v"]]
        v_te <- as.character(col_v[te])
        pr <- unname(mp[v_te])
        pr[is.na(pr)] <- enc_tr$prior
      }
      ok_p <- is.finite(pr)
      if (any(ok_p)) {
        oof_sum[te[ok_p]] <- oof_sum[te[ok_p]] + pr[ok_p]
        oof_cnt[te[ok_p]] <- oof_cnt[te[ok_p]] + 1L
      }
    }
    ok <- oof_cnt > 0L
    scores[[v]] <- if (sum(ok) >= 4L && length(unique(y[ok])) == 2L) {
      .fastesm_auc(y[ok], oof_sum[ok] / oof_cnt[ok])
    } else {
      0.5
    }
  }
  scores
}

#' Predictor Collinearity/VIF Screening, Response-Guided Pruning & Elastic-Net / RF Consensus Selection
#'
#' Performs reproducible, cross-validated predictor screening in two composable steps:
#' (A) pairwise correlation filtering and iterative stepwise VIF pruning
#' (supporting both continuous-only and mixed numeric/categorical associations
#' via Pearson/Spearman, bias-corrected Cram\'er's \eqn{V}, and correlation
#' ratio \eqn{\eta}, plus `collinear`-style response-guided `preference_order`),
#' and (B) optional embedded selection via fast in-memory RF Forward Feature
#' Selection (`method = "ffs"`) or a two-learner elastic-net + random-forest
#' consensus (`method = "enet_rf_consensus"`, conceptually adapted from
#' Adde et al. 2023; combines our self-contained C++17 coordinate-descent
#' elastic-net binomial GLM with `ranger` permutation importance via equal-weight
#' normalised score averaging \eqn{S_j = 0.5\,|\beta_j|/\max_k|\beta_k| + 0.5\,\max(0, I_j)/\max_k\max(0, I_k)}; zero `glmnet` dependency).
#'
#' @param data Either an `"esm_dataset"`, a `data.frame` of predictors, or a
#'   `terra::SpatRaster` (for `method = "vif_only"`).
#' @param vars Optional character vector of candidate predictor names (default
#'   all predictors in `data`).
#' @param method Screening mode: `"vif_only"` (default), `"ffs"` (Step A
#'   collinearity/VIF followed by fast in-memory RF Forward Feature Selection),
#'   or `"enet_rf_consensus"` (Step A collinearity/VIF followed by C++17
#'   elastic-net GLM + `ranger` permutation-importance consensus, conceptually
#'   adapted from Adde et al. 2023).
#' @param cor_max Maximum allowed absolute pairwise correlation/association
#'   between predictors (default `0.7`; set `NULL` or `>= 1` to skip).
#' @param cor_method Correlation method for numeric pairs: `"pearson"` (default)
#'   or `"spearman"`.
#' @param cor_mixed Logical; if `TRUE`, computes mixed numeric/categorical
#'   associations (Pearson/Spearman for num-num, correlation ratio \eqn{\eta}
#'   for num-cat, bias-corrected Cram\'er's \eqn{V} for cat-cat) so redundant
#'   categorical predictors are screened alongside numeric ones (default
#'   `FALSE` for legacy numeric-only pruning).
#' @param preference_order Optional preference ordering controlling which
#'   predictor is retained when two predictors are collinear or exceed `vif_max`:
#'   `NULL` or `"none"` (default; drops higher mean association / highest VIF),
#'   `"auto_cv"` (ranks predictors automatically by univariate out-of-fold AUC
#'   using an `"esm_dataset"`), or an explicit character vector ordered from
#'   highest to lowest priority (as in `collinear::collinear()`).
#' @param vif_max Maximum allowed stepwise Variance Inflation Factor for
#'   continuous predictors (default `10`; set `NULL` or `Inf` to skip).
#' @param blocks Optional named list of character vectors assigning predictors
#'   to thematic blocks (e.g., `list(climate = ..., lulc = ..., static = ...)`).
#' @param min_per_block Minimum number of predictors protected per block during
#'   correlation/VIF pruning (default `0L`; set `1L` to guarantee every block
#'   retains at least one predictor).
#' @param keep_vars Optional character vector of predictors to force-retain
#'   through screening.
#' @param folds Optional `"esm_folds"` object used for `method = "ffs"`. If
#'   `NULL` and `data` is an `"esm_dataset"`, defaults to
#'   `esm_make_folds(data, method = "spatial_block", seed = seed)`.
#' @param ffs_metric OOF scoring metric for FFS: `"auc"` (default), `"max_tss"`,
#'   or `"cbi"`.
#' @param ffs_max_vars Maximum number of predictors to select in FFS (default
#'   `NULL` = no hard cap).
#' @param ffs_min_gain Minimum OOF metric improvement required to accept an
#'   additional predictor in FFS (default `0.005`).
#' @param consensus_max_vars Optional maximum number of predictors retained by
#'   `method = "enet_rf_consensus"` (default `NULL` = keep non-zero elastic-net
#'   / RF consensus set, minimum 2).
#' @param consensus_alpha Elastic-net mixing parameter in `[0, 1]` for
#'   `method = "enet_rf_consensus"` (`1` = LASSO, `0` = ridge, default `0.5`).
#' @param consensus_n_folds Integer number of internal CV folds used to tune the
#'   C++17 elastic-net regularization penalty `lambda` in
#'   `method = "enet_rf_consensus"` (default `5L`).
#' @param class_balance Class imbalance rule for RF / consensus models:
#'   `"downsampled"` (default, Valavi et al. 2021), `"equal_weight"`, or `"none"`.
#' @param num_trees Number of trees per RF fit during FFS / consensus (default `300L`).
#' @param n_threads Number of threads passed to `ranger` during FFS / consensus (default `1L`).
#' @param n_workers Optional integer number of parallel PSOCK workers for
#'   evaluating candidate variable subsets in parallel during `method = "ffs"`
#'   (default `1L`).
#' @param raster_sample_n Maximum valid raster cells sampled when `data` is a
#'   `terra::SpatRaster` (default `50000L`).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_varselect"` with `$selected_vars`,
#'   `$dropped_vars`, `$vif_table`, `$ffs_trace`, `$consensus_scores`,
#'   `$preference_scores`, `$blocks`, and `$provenance`.
#' @references
#' Dormann, C. F., Elith, J., Bacher, S., Buchmann, C., Carl, G., Carré, G.,
#' Marquéz, J. R. G., Gruber, B., Lafourcade, B., Leitão, P. J., Münkemüller,
#' T., McClean, C., Osborne, P. E., Reineking, B., Schröder, B., Skidmore,
#' A. K., Zurell, D. & Lautenbach, S. (2013). Collinearity: a review of methods
#' to deal with it and a simulation study evaluating their performance.
#' *Ecography*, 36(1), 27-46.
#' <https://doi.org/10.1111/j.1600-0587.2012.07348.x>.
#'
#' Naimi, B. (2023). *usdm: Uncertainty Analysis for Species Distribution
#' Models*. R package version 2.1-7.
#' <https://doi.org/10.32614/CRAN.package.usdm>. (`vifstep()` and `vifcor()`
#' stepwise VIF screening.)
#'
#' Benito, B. (2023). *BlasBenito/collinear: CRAN release v1.0.1*. Zenodo.
#' <https://doi.org/10.5281/zenodo.10039489>.
#'
#' Meyer, H., Reudenbach, C., Hengl, T., Katurji, M. & Nauss, T. (2018).
#' Improving performance of spatio-temporal machine learning models using
#' forward feature selection and target-oriented validation. *Environmental
#' Modelling & Software*, 101, 1-9.
#' <https://doi.org/10.1016/j.envsoft.2017.12.001>. (R package `CAST`.)
#'
#' Adde, A., Rey, P.-L., Fopp, F., Petitpierre, B., Schweiger, A. K.,
#' Broennimann, O., Lehmann, A., Zimmermann, N. E., Altermatt, F., Pellissier,
#' L. & Guisan, A. (2023). Too many candidates: Embedded covariate selection
#' procedure for species distribution modelling with the covsel R package.
#' *Ecological Informatics*, 75, 102080.
#' <https://doi.org/10.1016/j.ecoinf.2023.102080>. (R package `covsel`.)
#' @export
esm_select_predictors <- function(data,
                                  vars = NULL,
                                  method = c("vif_only", "ffs", "enet_rf_consensus"),
                                  cor_max = 0.7,
                                  cor_method = c("pearson", "spearman"),
                                  cor_mixed = FALSE,
                                  preference_order = NULL,
                                  vif_max = 10,
                                  blocks = NULL,
                                  min_per_block = 0L,
                                  keep_vars = character(0),
                                  folds = NULL,
                                  ffs_metric = c("auc", "max_tss", "cbi"),
                                  ffs_max_vars = NULL,
                                  ffs_min_gain = 0.005,
                                  consensus_max_vars = NULL,
                                  consensus_alpha = 0.5,
                                  consensus_n_folds = 5L,
                                  class_balance = c("downsampled", "equal_weight", "none"),
                                  num_trees = 300L,
                                  n_threads = 1L,
                                  n_workers = 1L,
                                  raster_sample_n = 50000L,
                                  seed = 1L) {
  method <- match.arg(method)
  cor_method <- match.arg(cor_method)
  ffs_metric <- match.arg(ffs_metric)
  class_balance <- match.arg(class_balance)
  min_per_block <- max(0L, as.integer(min_per_block))
  consensus_alpha <- min(1.0, max(0.0, as.numeric(consensus_alpha)))
  n_threads <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  n_workers <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
  consensus_n_folds <- max(2L, as.integer(consensus_n_folds))

  upstream_prov <- NULL
  ds_obj <- NULL
  if (inherits(data, "esm_dataset")) {
    ds_obj <- data
    upstream_prov <- data$provenance
    env_df <- data$env_data
  } else if (inherits(data, "SpatRaster")) {
    if (method %in% c("ffs", "enet_rf_consensus")) {
      stop(sprintf("`method = '%s'` requires an `esm_dataset` (with presence/PA labels), not a raw SpatRaster.", method),
           call. = FALSE)
    }
    env_df <- .fesm_with_seed(seed, terra::spatSample(data, size = as.integer(raster_sample_n),
                                                      method = "random", na.rm = TRUE, as.df = TRUE))
  } else if (is.data.frame(data)) {
    if (method %in% c("ffs", "enet_rf_consensus")) {
      stop(sprintf("`method = '%s'` requires an `esm_dataset` object.", method), call. = FALSE)
    }
    env_df <- data
  } else {
    stop("`data` must be an `esm_dataset`, `data.frame`, or `terra::SpatRaster`.", call. = FALSE)
  }

  if (is.null(vars)) vars <- names(env_df)
  vars <- intersect(as.character(vars), names(env_df))
  if (length(vars) == 0L) stop("No candidate predictor variables found in `data`.", call. = FALSE)

  cc_idx <- stats::complete.cases(env_df[, vars, drop = FALSE])
  env_sub <- env_df[cc_idx, vars, drop = FALSE]
  if (nrow(env_sub) < 3L) stop("Insufficient complete rows for predictor screening.", call. = FALSE)

  is_num <- vapply(env_sub, is.numeric, logical(1))
  cat_vars <- vars[!is_num]
  num_vars <- vars[is_num]
  keep_vars <- intersect(as.character(keep_vars), vars)

  # Build preference rank map (smaller rank = HIGHER priority to retain)
  pref_scores <- NULL
  pref_rank <- NULL
  if (!is.null(preference_order) && !(length(preference_order) == 1L && identical(preference_order, "none"))) {
    if (length(preference_order) == 1L && identical(preference_order, "auto_cv")) {
      if (is.null(ds_obj)) {
        warning("`preference_order = 'auto_cv'` requires an `esm_dataset`; ignoring preference ordering.", call. = FALSE)
      } else {
        pref_scores <- .fastesm_univariate_pref_scores(env_sub, ds_obj$y[cc_idx], vars,
                                                       folds = folds, cc_idx = cc_idx, seed = seed)
        ord_v <- names(sort(pref_scores, decreasing = TRUE))
        pref_rank <- stats::setNames(seq_along(ord_v), ord_v)
      }
    } else {
      po_clean <- unique(intersect(as.character(preference_order), vars))
      rem_v <- setdiff(vars, po_clean)
      ord_v <- c(po_clean, rem_v)
      pref_rank <- stats::setNames(seq_along(ord_v), ord_v)
    }
  }

  # Map variable -> block name (if blocks supplied)
  var_block <- stats::setNames(rep(NA_character_, length(vars)), vars)
  if (!is.null(blocks)) {
    for (bn in names(blocks)) {
      hit <- intersect(as.character(blocks[[bn]]), vars)
      var_block[hit] <- bn
    }
  }

  can_drop <- function(v, current_all) {
    if (v %in% keep_vars) return(FALSE)
    if (min_per_block > 0L && !is.na(var_block[[v]])) {
      bn <- var_block[[v]]
      rem_in_blk <- sum(var_block[current_all] == bn, na.rm = TRUE)
      if (rem_in_blk <= min_per_block) return(FALSE)
    }
    TRUE
  }

  dropped_rows <- list()
  record_drop <- function(v, reason, stat_val = NA_real_) {
    dropped_rows[[length(dropped_rows) + 1L]] <<- data.frame(
      variable = v, reason = reason, value = as.numeric(stat_val), stringsAsFactors = FALSE
    )
  }

  # 1. Remove zero-variance continuous predictors & single-level categoricals
  sds <- vapply(num_vars, function(v) stats::sd(env_sub[[v]]), numeric(1))
  zero_v <- num_vars[!is.finite(sds) | sds <= 0]
  for (v in zero_v) record_drop(v, "zero_variance", 0.0)
  active_num <- setdiff(num_vars, zero_v)

  active_cat <- cat_vars
  if (length(active_cat) > 0L && isTRUE(cor_mixed)) {
    n_lv <- vapply(active_cat, function(v) length(unique(env_sub[[v]])), integer(1))
    zv_c <- active_cat[n_lv < 2L]
    for (v in zv_c) record_drop(v, "zero_variance", 0.0)
    active_cat <- setdiff(active_cat, zv_c)
  }

  # 2. Iterative pairwise correlation / mixed-association pruning
  if (!is.null(cor_max) && is.finite(cor_max) && cor_max < 1) {
    if (isTRUE(cor_mixed)) {
      active_pool <- vars[vars %in% c(active_num, active_cat)]
      if (length(active_pool) >= 2L) {
        R_full <- .fastesm_mixed_assoc(env_sub[, active_pool, drop = FALSE], cor_method = cor_method)
        repeat {
          if (length(active_pool) < 2L) break
          R <- R_full[active_pool, active_pool, drop = FALSE]
          diag(R) <- 0
          pairs_idx <- which(R > cor_max & upper.tri(R), arr.ind = TRUE)
          if (nrow(pairs_idx) == 0L) break
          pair_r <- R[pairs_idx]
          ord_p <- order(pair_r, decreasing = TRUE)
          dropped_any <- FALSE
          for (k_idx in ord_p) {
            v1 <- active_pool[pairs_idx[k_idx, 1L]]
            v2 <- active_pool[pairs_idx[k_idx, 2L]]
            d1 <- can_drop(v1, active_pool)
            d2 <- can_drop(v2, active_pool)
            if (!d1 && !d2) next
            if (d1 && d2) {
              if (!is.null(pref_rank) && pref_rank[[v1]] != pref_rank[[v2]]) {
                v_drop <- if (pref_rank[[v1]] > pref_rank[[v2]]) v1 else v2
              } else {
                m1 <- mean(R[v1, setdiff(active_pool, v1)])
                m2 <- mean(R[v2, setdiff(active_pool, v2)])
                v_drop <- if (m1 >= m2) v1 else v2
              }
            } else {
              v_drop <- if (d1) v1 else v2
            }
            record_drop(v_drop, "cor_prune", pair_r[k_idx])
            active_pool <- setdiff(active_pool, v_drop)
            dropped_any <- TRUE
            break
          }
          if (!dropped_any) break
        }
        active_num <- intersect(active_num, active_pool)
        active_cat <- intersect(active_cat, active_pool)
      }
    } else if (length(active_num) >= 2L) {
      R_full <- abs(stats::cor(env_sub[, active_num, drop = FALSE], method = cor_method))
      diag(R_full) <- 0
      repeat {
        if (length(active_num) < 2L) break
        R <- R_full[active_num, active_num, drop = FALSE]
        cur_all <- c(active_num, active_cat)
        pairs_idx <- which(R > cor_max & upper.tri(R), arr.ind = TRUE)
        if (nrow(pairs_idx) == 0L) break
        pair_r <- R[pairs_idx]
        ord_p <- order(pair_r, decreasing = TRUE)
        dropped_any <- FALSE
        for (k_idx in ord_p) {
          v1 <- active_num[pairs_idx[k_idx, 1L]]
          v2 <- active_num[pairs_idx[k_idx, 2L]]
          d1 <- can_drop(v1, cur_all)
          d2 <- can_drop(v2, cur_all)
          if (!d1 && !d2) next
          if (d1 && d2) {
            if (!is.null(pref_rank) && pref_rank[[v1]] != pref_rank[[v2]]) {
              v_drop <- if (pref_rank[[v1]] > pref_rank[[v2]]) v1 else v2
            } else {
              m1 <- mean(R[v1, setdiff(active_num, v1)])
              m2 <- mean(R[v2, setdiff(active_num, v2)])
              v_drop <- if (m1 >= m2) v1 else v2
            }
          } else {
            v_drop <- if (d1) v1 else v2
          }
          record_drop(v_drop, "cor_prune", pair_r[k_idx])
          active_num <- setdiff(active_num, v_drop)
          dropped_any <- TRUE
          break
        }
        if (!dropped_any) break
      }
    }
  }

  # Helper for robust stepwise VIF computation
  calc_vifs <- function(df_num) {
    p_n <- ncol(df_num)
    vn <- names(df_num)
    if (p_n <= 1L) return(stats::setNames(rep(1.0, p_n), vn))
    R <- stats::cor(df_num)
    inv_R <- tryCatch(solve(R), error = function(e) NULL)
    if (!is.null(inv_R) && all(is.finite(diag(inv_R))) && all(diag(inv_R) >= 0.999999)) {
      return(stats::setNames(as.numeric(diag(inv_R)), vn))
    }
    vifs <- numeric(p_n)
    names(vifs) <- vn
    for (j in seq_len(p_n)) {
      fit_j <- stats::lm(df_num[[j]] ~ ., data = df_num[, -j, drop = FALSE])
      r2 <- summary(fit_j)$r.squared
      vifs[j] <- if (!is.finite(r2) || r2 >= 1 - 1e-12) Inf else 1 / (1 - r2)
    }
    vifs
  }

  # 3. Iterative stepwise VIF pruning on continuous predictors (respecting preference_order!)
  if (!is.null(vif_max) && is.finite(vif_max) && length(active_num) >= 2L) {
    repeat {
      if (length(active_num) < 2L) break
      vifs <- calc_vifs(env_sub[, active_num, drop = FALSE])
      cur_all <- c(active_num, active_cat)
      droppable <- vapply(active_num, can_drop, logical(1), current_all = cur_all)
      cand_vifs <- vifs[droppable]
      if (length(cand_vifs) == 0L) break
      viol <- cand_vifs[!is.finite(cand_vifs) | cand_vifs > vif_max]
      if (length(viol) > 0L) {
        if (!is.null(pref_rank)) {
          # Drop lowest-priority (largest rank) predictor among violating variables
          viol_names <- names(viol)
          v_drop <- viol_names[which.max(pref_rank[viol_names])]
          val_drop <- cand_vifs[[v_drop]]
        } else {
          max_v <- max(cand_vifs)
          ties <- names(cand_vifs)[cand_vifs == max_v]
          if (length(ties) > 1L) {
            R_abs <- abs(stats::cor(env_sub[, active_num, drop = FALSE]))
            diag(R_abs) <- 0
            mc <- vapply(ties, function(v) mean(R_abs[v, ]), numeric(1))
            v_drop <- ties[which.max(mc)]
          } else {
            v_drop <- ties[1L]
          }
          val_drop <- max_v
        }
        record_drop(v_drop, "vif_prune", val_drop)
        active_num <- setdiff(active_num, v_drop)
      } else {
        break
      }
    }
  }

  final_vifs <- if (length(active_num) >= 1L) calc_vifs(env_sub[, active_num, drop = FALSE]) else numeric(0)
  vif_rows <- list()
  if (length(active_num) > 0L) {
    vif_rows[[1L]] <- data.frame(
      variable = active_num,
      type     = "continuous",
      block    = unname(var_block[active_num]),
      vif      = as.numeric(final_vifs[active_num]),
      status   = "kept_vif",
      stringsAsFactors = FALSE
    )
  }
  if (length(active_cat) > 0L) {
    vif_rows[[length(vif_rows) + 1L]] <- data.frame(
      variable = active_cat,
      type     = "categorical",
      block    = unname(var_block[active_cat]),
      vif      = NA_real_,
      status   = "kept_categorical",
      stringsAsFactors = FALSE
    )
  }
  vif_table <- if (length(vif_rows) > 0L) do.call(rbind, vif_rows) else data.frame(
    variable = character(0), type = character(0), block = character(0),
    vif = numeric(0), status = character(0), stringsAsFactors = FALSE
  )
  rownames(vif_table) <- NULL

  selected <- vars[vars %in% c(active_num, active_cat)]
  ffs_trace <- NULL
  consensus_scores <- NULL

  # 4A. Step B: Optional Fast In-Memory RF Forward Feature Selection
  if (method == "ffs" && length(selected) >= 2L) {
    if (is.null(folds)) {
      folds <- esm_make_folds(ds_obj, method = "spatial_block", seed = seed)
    }

    score_subset <- function(sub_vars, eval_seed) {
      n_all <- nrow(ds_obj$env_data)
      y_all <- ds_obj$y
      oof_sum <- numeric(n_all)
      oof_cnt <- integer(n_all)

      for (r in seq_len(folds$n_replicates)) {
        cm <- folds$calib_list[[r]]
        st <- .fesm_fold_state_mat(folds, r)
        rows <- attr(cm, "row_idx")
        x_rep <- ds_obj$env_data[rows, sub_vars, drop = FALSE]
        y_rep <- y_all[rows]
        rep_sum <- numeric(length(rows))
        rep_cnt <- integer(length(rows))

        for (s in seq_len(ncol(cm))) {
          tr <- which(st[, s] == 1L)
          te <- which(st[, s] == 0L)
          if (length(te) == 0L || length(unique(y_rep[tr])) < 2L) next
          mod <- .fastesm_fit_rf(
            x_df = x_rep[tr, , drop = FALSE], y = y_rep[tr],
            backend = "ranger", class_balance = class_balance,
            num_trees = as.integer(num_trees), n_threads = n_threads,
            seed = as.integer(eval_seed) + r * 100L + s,
            oob_error = FALSE, compute_importance = FALSE
          )
          pr <- .fastesm_pred_rf(mod, x_rep[te, , drop = FALSE], n_threads = n_threads)
          rep_sum[te] <- rep_sum[te] + pr
          rep_cnt[te] <- rep_cnt[te] + 1L
        }
        has_oof <- rep_cnt > 0L
        rep_oof <- rep_sum[has_oof] / rep_cnt[has_oof]
        u_rows <- rows[has_oof]
        oof_sum[u_rows] <- oof_sum[u_rows] + rep_oof
        oof_cnt[u_rows] <- oof_cnt[u_rows] + 1L
      }

      ok <- oof_cnt > 0L
      oof_vec <- oof_sum[ok] / oof_cnt[ok]
      y_vec <- y_all[ok]
      if (ffs_metric == "auc") {
        .fastesm_auc(y_vec, oof_vec)
      } else if (ffs_metric == "max_tss") {
        .fastesm_max_tss(y_vec, oof_vec)$max_tss
      } else {
        .fastesm_cbi(oof_vec[y_vec == 1L], oof_vec[y_vec == 0L])$cbi
      }
    }

    # Persistent single PSOCK cluster across all FFS steps (lazily spawned only when >= 2 candidates exist)
    eff_w_ffs <- .fesm_resolve_workers(max(1L, as.integer(n_workers)))
    cl_ffs <- NULL
    on.exit(if (!is.null(cl_ffs)) try(parallel::stopCluster(cl_ffs), silent = TRUE), add = TRUE)

    wf_ffs <- function(tk) {
      ns <- asNamespace("fastesm")
      ctx <- ns$.fesm_worker_cache$ffs_ctx
      env_d <- ctx$env_d; y_all <- ctx$y_all; state_l <- ctx$state_l
      n_rep <- ctx$n_rep; class_balance <- ctx$class_balance
      num_trees <- ctx$num_trees; ffs_metric <- ctx$ffs_metric
      n_all <- nrow(env_d)
      oof_sum <- numeric(n_all); oof_cnt <- integer(n_all)
      for (r in seq_len(n_rep)) {
        st <- state_l[[r]]
        rows <- attr(st, "row_idx")
        x_rep <- env_d[rows, tk$vars, drop = FALSE]
        y_rep <- y_all[rows]
        rep_sum <- numeric(length(rows)); rep_cnt <- integer(length(rows))
        for (s in seq_len(ncol(st))) {
          tr <- which(st[, s] == 1L); te <- which(st[, s] == 0L)
          if (length(te) == 0L || length(unique(y_rep[tr])) < 2L) next
          mod <- ns$.fastesm_fit_rf(
            x_df = x_rep[tr, , drop = FALSE], y = y_rep[tr],
            backend = "ranger", class_balance = class_balance,
            num_trees = num_trees, n_threads = 1L,
            seed = as.integer(tk$seed) + r * 100L + s,
            oob_error = FALSE, compute_importance = FALSE
          )
          pr <- ns$.fastesm_pred_rf(mod, x_rep[te, , drop = FALSE], n_threads = 1L)
          rep_sum[te] <- rep_sum[te] + pr
          rep_cnt[te] <- rep_cnt[te] + 1L
        }
        has_oof <- rep_cnt > 0L
        u_rows <- rows[has_oof]
        oof_sum[u_rows] <- oof_sum[u_rows] + (rep_sum[has_oof] / rep_cnt[has_oof])
        oof_cnt[u_rows] <- oof_cnt[u_rows] + 1L
      }
      ok <- oof_cnt > 0L
      oof_vec <- oof_sum[ok] / oof_cnt[ok]
      y_vec <- y_all[ok]
      if (ffs_metric == "auc") {
        ns$.fastesm_auc(y_vec, oof_vec)
      } else if (ffs_metric == "max_tss") {
        ns$.fastesm_max_tss(y_vec, oof_vec)$max_tss
      } else {
        ns$.fastesm_cbi(oof_vec[y_vec == 1L], oof_vec[y_vec == 0L])$cbi
      }
    }
    environment(wf_ffs) <- baseenv()

    eval_candidates <- function(cand_vars_list, cand_seeds) {
      n_c <- length(cand_vars_list)
      if (eff_w_ffs > 1L && n_c > 1L) {
        if (is.null(cl_ffs)) {
          cl_ffs <<- parallel::makeCluster(min(eff_w_ffs, n_c))
          .fesm_init_psock_cluster(cl_ffs)
          ffs_ctx <- list(
            env_d = ds_obj$env_data[, selected, drop = FALSE],
            y_all = ds_obj$y,
            state_l = lapply(seq_len(folds$n_replicates), function(rr) .fesm_fold_state_mat(folds, rr)),
            n_rep = folds$n_replicates,
            class_balance = class_balance,
            num_trees = as.integer(num_trees),
            ffs_metric = ffs_metric
          )
          parallel::clusterCall(cl_ffs, .fesm_worker_cache_set, key = "ffs_ctx", value = ffs_ctx)
        }
        tasks <- lapply(seq_len(n_c), function(ii) list(vars = cand_vars_list[[ii]], seed = cand_seeds[ii]))
        return(as.numeric(unlist(parallel::parLapplyLB(cl_ffs, tasks, wf_ffs))))
      }
      vapply(seq_len(n_c), function(ii) score_subset(cand_vars_list[[ii]], cand_seeds[ii]), numeric(1))
    }

    trace_list <- list()
    must_keep_ffs <- intersect(keep_vars, selected)
    best_pair <- NULL
    best_score <- -Inf
    if (length(must_keep_ffs) >= 2L) {
      best_pair <- must_keep_ffs
      best_score <- eval_candidates(list(must_keep_ffs), as.integer(seed) + 17L)[1L]
      trace_list[[1L]] <- data.frame(
        step = 1L, n_vars = length(must_keep_ffs), vars = paste(must_keep_ffs, collapse = "+"),
        score = best_score, stringsAsFactors = FALSE
      )
    } else {
      cmb <- if (length(must_keep_ffs) == 1L) {
        lapply(setdiff(selected, must_keep_ffs), function(v) c(must_keep_ffs, v))
      } else {
        utils::combn(selected, 2L, simplify = FALSE)
      }
      s1_seeds <- as.integer(seed) + seq_along(cmb) * 17L
      s1_scores <- eval_candidates(cmb, s1_seeds)
      for (idx in seq_along(cmb)) {
        sc <- s1_scores[idx]
        trace_list[[length(trace_list) + 1L]] <- data.frame(
          step = 1L, n_vars = 2L, vars = paste(cmb[[idx]], collapse = "+"),
          score = sc, stringsAsFactors = FALSE
        )
        if (is.finite(sc) && sc > best_score) {
          best_score <- sc
          best_pair <- cmb[[idx]]
        }
      }
    }

    cur_vars <- if (is.null(best_pair)) selected[1:2] else best_pair
    max_v <- if (is.null(ffs_max_vars)) length(selected) else min(length(selected), max(length(cur_vars), as.integer(ffs_max_vars)))

    step_i <- 2L
    while (length(cur_vars) < max_v) {
      rem <- setdiff(selected, cur_vars)
      if (length(rem) == 0L) break
      cand_list  <- lapply(rem, function(v) c(cur_vars, v))
      cand_seeds <- as.integer(seed) + step_i * 1000L + seq_along(rem) * 13L
      cand_sc    <- eval_candidates(cand_list, cand_seeds)
      cand_best_v <- NULL
      cand_best_sc <- -Inf
      for (j in seq_along(rem)) {
        sc <- cand_sc[j]
        trace_list[[length(trace_list) + 1L]] <- data.frame(
          step = step_i, n_vars = length(cand_list[[j]]), vars = paste(cand_list[[j]], collapse = "+"),
          score = sc, stringsAsFactors = FALSE
        )
        if (is.finite(sc) && sc > cand_best_sc) {
          cand_best_sc <- sc
          cand_best_v <- rem[j]
        }
      }
      if (!is.null(cand_best_v) && is.finite(cand_best_sc) && (cand_best_sc - best_score) >= ffs_min_gain) {
        cur_vars <- c(cur_vars, cand_best_v)
        best_score <- cand_best_sc
        step_i <- step_i + 1L
      } else {
        break
      }
    }

    # Enforce min_per_block after FFS greedy stopping when requested
    if (min_per_block > 0L && !is.null(blocks)) {
      for (bn in names(blocks)) {
        blk_cand <- selected[var_block[selected] == bn & !is.na(var_block[selected])]
        have_b <- intersect(cur_vars, blk_cand)
        need_n <- min(min_per_block, length(blk_cand)) - length(have_b)
        if (need_n > 0L) {
          rem_b <- setdiff(blk_cand, cur_vars)
          if (length(rem_b) > 0L) {
            b_cands <- lapply(rem_b, function(v) c(cur_vars, v))
            b_sc <- eval_candidates(b_cands, as.integer(seed) + 9000L + seq_along(rem_b) * 11L)
            ord_b <- order(b_sc, decreasing = TRUE)
            cur_vars <- c(cur_vars, rem_b[utils::head(ord_b, need_n)])
          }
        }
      }
    }

    ffs_unselected <- setdiff(selected, cur_vars)
    for (v in ffs_unselected) record_drop(v, "ffs_unselected", NA_real_)
    selected <- cur_vars
    ffs_trace <- do.call(rbind, trace_list)
  }

  # 4B. Step B: Two-learner consensus (conceptually adapted from Adde et al. 2023): C++17 Elastic-Net GLM + ranger permutation importance
  # Strictly leak-free: target encoding, scaling, AND class weights are fitted inside each CV fold!
  if (method == "enet_rf_consensus" && length(selected) >= 2L) {
    cand_df <- ds_obj$env_data[, selected, drop = FALSE]
    ok_c <- stats::complete.cases(cand_df)
    cand_df <- cand_df[ok_c, , drop = FALSE]
    y_c <- as.numeric(ds_obj$y[ok_c])
    n_c <- nrow(cand_df)
    n1 <- sum(y_c == 1)
    n0 <- sum(y_c == 0)

    # Helper to encode & standardize training/validation splits strictly without leakage
    cat_cols_c <- selected[vapply(cand_df[selected], function(x) is.factor(x) || is.character(x), logical(1))]
    build_fold_mats <- function(df_tr, y_tr, df_te = NULL) {
      if (length(cat_cols_c) > 0L) {
        enc_tr <- esm_target_encode(df_tr, y = y_tr, cols = cat_cols_c, smoothing = 10.0, method = "global")
        X_tr <- as.matrix(enc_tr$data[, selected, drop = FALSE])
        if (!is.null(df_te)) {
          df_te_e <- df_te
          for (cn in cat_cols_c) {
            mp <- enc_tr$mapping[[cn]]
            vt <- as.character(df_te[[cn]])
            ev <- unname(mp[vt])
            ev[is.na(ev)] <- enc_tr$prior
            df_te_e[[cn]] <- ev
          }
          X_te <- as.matrix(df_te_e[, selected, drop = FALSE])
        } else {
          X_te <- NULL
        }
      } else {
        X_tr <- as.matrix(df_tr[, selected, drop = FALSE])
        X_te <- if (!is.null(df_te)) as.matrix(df_te[, selected, drop = FALSE]) else NULL
      }
      storage.mode(X_tr) <- "double"
      mu_tr <- colMeans(X_tr)
      sd_tr <- apply(X_tr, 2L, stats::sd)
      sd_tr[!is.finite(sd_tr) | sd_tr <= 0] <- 1.0
      X_tr_s <- as.matrix(scale(X_tr, center = mu_tr, scale = sd_tr))
      X_te_s <- if (!is.null(X_te)) {
        storage.mode(X_te) <- "double"
        as.matrix(scale(X_te, center = mu_tr, scale = sd_tr))
      } else NULL
      list(X_tr = X_tr_s, X_te = X_te_s)
    }

    make_bal_weights <- function(yv) {
      nv <- length(yv)
      m1 <- sum(yv == 1); m0 <- sum(yv == 0)
      if (class_balance == "none") {
        rep(1.0 / max(1L, nv), nv)
      } else {
        ifelse(yv == 1, 0.5 / max(1, m1), 0.5 / max(1, m0))
      }
    }

    # Build CV splits (honor user-supplied `folds` if present, else deterministic stratified K-fold)
    k_cv <- min(consensus_n_folds, as.integer(n1), as.integer(n0))
    cv_splits <- list()
    if (!is.null(folds) && inherits(folds, "esm_folds") && length(folds$calib_list) > 0L) {
      map_orig <- rep(NA_integer_, length(ok_c))
      map_orig[which(ok_c)] <- seq_len(n_c)
      for (r in seq_along(folds$calib_list)) {
        cm <- folds$calib_list[[r]]
        st <- .fesm_fold_state_mat(folds, r)
        rows_orig <- attr(cm, "row_idx")
        if (is.null(rows_orig)) next
        rows_loc <- map_orig[rows_orig]
        keep_r <- !is.na(rows_loc)
        for (s in seq_len(ncol(cm))) {
          tr <- rows_loc[keep_r & (st[, s] == 1L)]
          te <- rows_loc[keep_r & (st[, s] == 0L)]
          if (length(tr) >= 3L && length(te) >= 1L && length(unique(y_c[tr])) == 2L) {
            cv_splits[[length(cv_splits) + 1L]] <- list(tr = tr, te = te)
          }
        }
      }
    }
    if (length(cv_splits) == 0L && k_cv >= 2L) {
      fid <- .fesm_with_seed(as.integer(seed) + 41L, {
        fi <- integer(n_c)
        fi[sample(which(y_c == 1))] <- rep(seq_len(k_cv), length.out = as.integer(n1))
        fi[sample(which(y_c == 0))] <- rep(seq_len(k_cv), length.out = as.integer(n0))
        fi
      })
      for (k in seq_len(k_cv)) {
        tr <- which(fid != k)
        te <- which(fid == k)
        if (length(tr) >= 3L && length(te) >= 1L && length(unique(y_c[tr])) == 2L) {
          cv_splits[[length(cv_splits) + 1L]] <- list(tr = tr, te = te)
        }
      }
    }

    # Full-data elastic-net path using leak-free OOF target encoding for categoricals!
    if (length(cat_cols_c) > 0L) {
      te_obj <- esm_target_encode(cand_df, y = y_c, cols = cat_cols_c, smoothing = 10.0,
                                  method = "oof", k = max(2L, k_cv), seed = as.integer(seed) + 41L)
      X_raw <- as.matrix(te_obj$data[, selected, drop = FALSE])
    } else {
      X_raw <- as.matrix(cand_df[, selected, drop = FALSE])
    }
    storage.mode(X_raw) <- "double"
    mu_x <- colMeans(X_raw)
    sd_x <- apply(X_raw, 2L, stats::sd)
    sd_x[!is.finite(sd_x) | sd_x <= 0] <- 1.0
    X_std <- as.matrix(scale(X_raw, center = mu_x, scale = sd_x))
    sw <- make_bal_weights(y_c)

    enet_full <- elastic_net_binomial_cpp(
      X_std      = X_std,
      y01        = y_c,
      sample_w   = sw,
      alpha      = consensus_alpha,
      lambda_seq = numeric(0),
      max_iter   = 250L,
      tol        = 1e-6
    )
    lam_grid <- enet_full$lambda
    L_lam <- length(lam_grid)

    # Leak-free K-fold CV: re-encode, re-scale, and re-weight strictly inside each training fold!
    best_li <- max(1L, as.integer(ceiling(L_lam * 0.5)))
    if (length(cv_splits) >= 1L && L_lam >= 2L) {
      cv_dev <- numeric(L_lam)
      n_used_sp <- 0L
      for (sp in cv_splits) {
        tr <- sp$tr; te <- sp$te
        fm <- build_fold_mats(cand_df[tr, , drop = FALSE], y_c[tr], cand_df[te, , drop = FALSE])
        sw_tr <- make_bal_weights(y_c[tr])
        ef_k <- tryCatch(
          elastic_net_binomial_cpp(
            X_std      = fm$X_tr,
            y01        = y_c[tr],
            sample_w   = sw_tr,
            alpha      = consensus_alpha,
            lambda_seq = lam_grid,
            max_iter   = 200L,
            tol        = 1e-6
          ),
          error = function(e) NULL
        )
        if (is.null(ef_k)) next
        eta_te <- sweep(fm$X_te %*% ef_k$beta, 2L, ef_k$b0, "+")
        eta_te[] <- pmax(-15, pmin(15, eta_te))
        p_te <- stats::plogis(eta_te)
        p_te[] <- pmax(1e-12, pmin(1.0 - 1e-12, p_te))
        sw_te <- make_bal_weights(y_c[te])
        w_te <- sw_te / sum(sw_te)
        for (li in seq_len(L_lam)) {
          cv_dev[li] <- cv_dev[li] - 2.0 * sum(w_te * (y_c[te] * log(p_te[, li]) + (1.0 - y_c[te]) * log(1.0 - p_te[, li])))
        }
        n_used_sp <- n_used_sp + 1L
      }
      if (n_used_sp > 0L) {
        best_li <- which.min(cv_dev)
        if (sum(abs(enet_full$beta[, best_li]) > 1e-8) < min(2L, length(selected))) {
          nz_cnt <- colSums(abs(enet_full$beta) > 1e-8)
          ok_li <- which(nz_cnt >= min(2L, length(selected)))
          if (length(ok_li) > 0L) best_li <- ok_li[1L]
        }
      }
    }
    if (!isTRUE(enet_full$converged[best_li])) {
      warning(sprintf("Elastic-net coordinate descent did not fully converge at selected lambda (max KKT residual = %.3e).",
                      enet_full$max_kkt_resid[best_li]), call. = FALSE)
    }
    enet_beta <- as.numeric(enet_full$beta[, best_li])
    enet_abs <- abs(enet_beta)

    # Unregularized ranger permutation importance on original predictors
    rf_df <- cand_df
    rf_df$.y <- factor(ifelse(y_c == 1, "P", "A"), levels = c("A", "P"))
    rf_args <- list(
      formula     = stats::as.formula(".y ~ ."),
      data        = rf_df,
      probability = TRUE,
      num.trees   = as.integer(num_trees),
      importance  = "permutation",
      num.threads = max(1L, as.integer(n_threads)),
      seed        = as.integer(seed) + 79L,
      verbose     = FALSE
    )
    if (class_balance == "downsampled") {
      rf_args$sample.fraction <- .ranger_balanced_sample(n0, n1)$fractions
      rf_args$replace <- TRUE
    } else if (class_balance == "equal_weight") {
      rf_args$case.weights <- sw
    }
    rf_mod <- do.call(ranger::ranger, rf_args)
    rf_imp <- as.numeric(rf_mod$variable.importance[selected])
    rf_imp[!is.finite(rf_imp)] <- 0.0
    rf_pos <- pmax(0.0, rf_imp)

    enet_norm <- if (max(enet_abs) > 0) enet_abs / max(enet_abs) else rep(0.0, length(selected))
    rf_norm   <- if (max(rf_pos) > 0) rf_pos / max(rf_pos) else rep(0.0, length(selected))
    cons_sc   <- 0.5 * enet_norm + 0.5 * rf_norm

    cs_df <- data.frame(
      variable        = selected,
      enet_beta       = enet_beta,
      enet_abs_beta   = enet_abs,
      rf_importance   = rf_imp,
      consensus_score = cons_sc,
      selected        = FALSE,
      stringsAsFactors = FALSE
    )
    ord_cs <- order(cs_df$consensus_score, decreasing = TRUE)
    cs_df <- cs_df[ord_cs, , drop = FALSE]
    rownames(cs_df) <- NULL

    # Determine selected variables (strictly protect keep_vars AND min_per_block before applying cap!)
    cap_v <- if (is.null(consensus_max_vars)) {
      n_sup <- sum(cs_df$enet_abs_beta > 1e-8 & cs_df$rf_importance > 0)
      if (n_sup < 2L) n_sup <- sum(cs_df$enet_abs_beta > 1e-8 | cs_df$rf_importance > 0)
      max(min(2L, nrow(cs_df)), n_sup)
    } else {
      min(nrow(cs_df), max(min(2L, nrow(cs_df)), as.integer(consensus_max_vars)))
    }

    protected <- intersect(keep_vars, selected)
    if (min_per_block > 0L && !is.null(blocks)) {
      for (bn in names(blocks)) {
        blk_cand <- cs_df$variable[var_block[cs_df$variable] == bn & !is.na(var_block[cs_df$variable])]
        have_b <- intersect(protected, blk_cand)
        if (length(have_b) < min(min_per_block, length(blk_cand))) {
          need_b <- setdiff(blk_cand, protected)
          protected <- c(protected, utils::head(need_b, min_per_block - length(have_b)))
        }
      }
    }
    protected <- unique(protected)
    rem_ranked <- setdiff(cs_df$variable, protected)
    chosen <- c(protected, utils::head(rem_ranked, max(0L, cap_v - length(protected))))

    cs_df$selected <- cs_df$variable %in% chosen
    consensus_unselected <- setdiff(selected, chosen)
    for (v in consensus_unselected) {
      sc_v <- cs_df$consensus_score[match(v, cs_df$variable)]
      record_drop(v, "consensus_unselected", sc_v)
    }
    selected <- cs_df$variable[cs_df$selected]
    consensus_scores <- cs_df
  }

  dropped_df <- if (length(dropped_rows) > 0L) do.call(rbind, dropped_rows) else data.frame(
    variable = character(0), reason = character(0), value = numeric(0), stringsAsFactors = FALSE
  )

  prov <- list(
    stage            = "select_predictors",
    upstream         = upstream_prov,
    method           = method,
    cor_max          = if (is.null(cor_max)) NA_real_ else as.numeric(cor_max),
    cor_method       = cor_method,
    cor_mixed        = isTRUE(cor_mixed),
    preference_mode  = if (is.null(preference_order)) "none" else if (length(preference_order) == 1L && preference_order == "auto_cv") "auto_cv" else "explicit",
    vif_max          = if (is.null(vif_max)) NA_real_ else as.numeric(vif_max),
    ffs_metric       = if (method == "ffs") ffs_metric else NA_character_,
    ffs_min_gain     = if (method == "ffs") ffs_min_gain else NA_real_,
    consensus_alpha  = if (method == "enet_rf_consensus") consensus_alpha else NA_real_,
    class_balance    = if (method %in% c("ffs", "enet_rf_consensus")) class_balance else NA_character_,
    n_input_vars     = length(vars),
    n_selected       = length(selected),
    selected_vars    = selected,
    seed             = as.integer(seed)
  )

  structure(
    list(
      selected_vars     = selected,
      dropped_vars      = dropped_df,
      vif_table         = vif_table,
      ffs_trace         = ffs_trace,
      consensus_scores  = consensus_scores,
      preference_scores = pref_scores,
      blocks            = blocks,
      provenance        = prov
    ),
    class = "esm_varselect"
  )
}

#' @export
print.esm_varselect <- function(x, ...) {
  cat(sprintf("<esm_varselect> method='%s' | %d/%d predictors selected (cor_mixed=%s, pref='%s')\n",
              x$provenance$method, length(x$selected_vars), x$provenance$n_input_vars,
              isTRUE(x$provenance$cor_mixed), x$provenance$preference_mode))
  cat("  Selected:", paste(x$selected_vars, collapse = ", "), "\n")
  invisible(x)
}
