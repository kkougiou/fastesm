# Internal helper: deterministic tuple seed mixing without linear collision
.fesm_tuple_seed <- function(base_seed, ...) {
  dig <- .fesm_digest_hex(list(as.integer(base_seed), ...))
  # Convert leading 7 hex nibbles (28 bits) to positive R integer in [1, 2^28]
  val <- strtoi(substr(dig, 1L, 7L), base = 16L)
  if (is.na(val) || val <= 0L) val <- 1L
  as.integer(val)
}

# Validate user_model callback specification
.fesm_validate_user_model <- function(user_model) {
  if (!is.list(user_model) || !is.function(user_model$fit) || !is.function(user_model$predict)) {
    stop("`user_model` must be a list with functions `fit(x_train, y_train, seed)` and `predict(model, x_new)` (plus optional `name`).",
         call. = FALSE)
  }
  nm <- if (!is.null(user_model$name) && is.character(user_model$name) && nzchar(user_model$name[1L])) {
    user_model$name[1L]
  } else "custom_user_model"
  list(fit = user_model$fit, predict = user_model$predict, name = nm)
}

# Generic per-fold prediction record engine supporting user_model & model_scope = "full_sdm"
# Computes exact AUC, Somers_D, AUC_PR, MaxTSS, CBI, and lower-tail OR10 WITHOUT touching pair_weights!
.fesm_generic_cv_eval <- function(dataset,
                                  folds,
                                  vars,
                                  fit_fn,
                                  pred_fn,
                                  partition_mode = c("refit_folds", "empirical_folds"),
                                  compute_or10 = TRUE,
                                  eval_env_data = NULL,
                                  seed = 1L) {
  partition_mode <- match.arg(partition_mode)
  y_all <- as.integer(dataset$y)
  n_obs <- length(y_all)
  env_tr_src <- dataset$env_data[, vars, drop = FALSE]
  env_te_src <- if (!is.null(eval_env_data)) eval_env_data[, vars, drop = FALSE] else env_tr_src

  oof_sum <- numeric(n_obs)
  oof_cnt <- integer(n_obs)
  records <- list()
  fail_msgs <- character(0)
  n_splits_attempted <- 0L

  for (r in seq_len(folds$n_replicates)) {
    st <- .fesm_fold_state_mat(folds, r)
    rows <- attr(st, "row_idx")
    if (is.null(rows)) rows <- which(dataset$pa_table[, r])
    for (s in seq_len(ncol(st))) {
      tr_rows <- rows[st[, s] == 1L]
      te_rows <- rows[st[, s] == 0L]
      if (!length(tr_rows) || !length(te_rows)) next
      y_tr <- y_all[tr_rows]
      if (length(unique(y_tr)) != 2L || sum(y_tr == 1L) < 2L || sum(y_tr == 0L) < 2L) next
      n_splits_attempted <- n_splits_attempted + 1L

      x_tr <- env_tr_src[tr_rows, , drop = FALSE]
      x_te <- env_te_src[te_rows, , drop = FALSE]
      s_seed <- .fesm_tuple_seed(seed, "generic_cv", r, s)

      fit_res <- tryCatch(
        .fesm_with_seed(s_seed, {
          mod <- fit_fn(x_tr, y_tr, s_seed)
          p_te <- pred_fn(mod, x_te)
          p_tr <- if (isTRUE(compute_or10) || partition_mode == "empirical_folds") {
            pred_fn(mod, x_tr)
          } else NULL
          list(ok = TRUE, train_pred = p_tr, test_pred = p_te)
        }),
        error = function(e) list(ok = FALSE, msg = conditionMessage(e))
      )
      if (!isTRUE(fit_res$ok)) {
        fail_msgs <- c(fail_msgs, fit_res$msg)
        next
      }
      p_te <- fit_res$test_pred
      if (!is.numeric(p_te) || length(p_te) != length(te_rows) || any(!is.finite(p_te))) {
        stop("Learner or `user_model$predict()` returned invalid test predictions (must be finite numeric vector of length `nrow(x_new)`).",
             call. = FALSE)
      }
      p_tr <- fit_res$train_pred
      if (!is.null(p_tr)) {
        if (!is.numeric(p_tr) || length(p_tr) != length(tr_rows) || any(!is.finite(p_tr))) {
          stop("Learner or `user_model$predict()` returned invalid training predictions (must be finite numeric vector of length `nrow(x_new)`).",
               call. = FALSE)
        }
      }
      oof_sum[te_rows] <- oof_sum[te_rows] + as.numeric(p_te)
      oof_cnt[te_rows] <- oof_cnt[te_rows] + 1L
      records[[paste(r, s, sep = ":")]] <- list(
        replicate  = r,
        split      = s,
        train      = tr_rows,
        test       = te_rows,
        train_pred = if (!is.null(p_tr)) as.numeric(p_tr) else NULL,
        test_pred  = as.numeric(p_te)
      )
    }
  }

  metric_names <- c("AUC", "Somers_D", "AUC_PR", "MaxTSS", "CBI", "OR10")
  if (!length(records)) {
    return(list(
      metrics            = stats::setNames(rep(NA_real_, 6L), metric_names),
      records            = records,
      oof_pred           = rep(NA_real_, n_obs),
      n_splits_ok        = 0L,
      n_splits_attempted = n_splits_attempted,
      n_splits_failed    = length(fail_msgs),
      fail_reason        = if (length(fail_msgs) > 0L) paste(unique(fail_msgs)[1L]) else "no_valid_cv_splits"
    ))
  }

  calc_auc_pr <- function(obs_y, pr_v) {
    rk <- order(pr_v, decreasing = TRUE)
    pv <- pr_v[rk]
    pos <- cumsum(obs_y[rk] == 1L)
    ends <- which(c(diff(pv) != 0, TRUE))
    rec <- pos[ends] / sum(obs_y == 1L)
    prec <- pos[ends] / ends
    sum(diff(c(0, rec)) * prec)
  }

  calc_or10_from_records <- function(recs) {
    rates <- vapply(recs, function(rec) {
      if (is.null(rec$train_pred)) return(NA_real_)
      tp <- rec$train_pred[y_all[rec$train] == 1L]
      ep <- rec$test_pred[y_all[rec$test] == 1L]
      tp <- tp[is.finite(tp)]; ep <- ep[is.finite(ep)]
      if (!length(tp) || !length(ep)) return(NA_real_)
      thr <- stats::quantile(tp, 0.1, names = FALSE, type = 7L)
      mean(ep < thr)
    }, numeric(1))
    if (any(is.finite(rates))) mean(rates[is.finite(rates)]) else NA_real_
  }

  oof_pred <- ifelse(oof_cnt > 0L, oof_sum / oof_cnt, NA_real_)
  if (partition_mode == "empirical_folds") {
    per_split <- lapply(records, function(rec) {
      obs <- y_all[rec$test]; pr <- rec$test_pred
      ok <- is.finite(pr) & !is.na(obs)
      obs <- obs[ok]; pr <- pr[ok]
      if (length(unique(obs)) != 2L) return(rep(NA_real_, 6L))
      auc <- .fastesm_auc(obs, pr)
      apr <- calc_auc_pr(obs, pr)
      mtss <- .fastesm_max_tss(obs, pr)$max_tss
      cbi <- .fastesm_cbi(pr[obs == 1L], pr[obs == 0L])$cbi
      or10 <- if (!is.null(rec$train_pred)) {
        tp <- rec$train_pred[y_all[rec$train] == 1L]; tp <- tp[is.finite(tp)]
        if (length(tp)) mean(pr[obs == 1L] < stats::quantile(tp, 0.1, type = 7L, names = FALSE)) else NA_real_
      } else NA_real_
      c(auc, 2 * auc - 1, apr, mtss, cbi, or10)
    })
    mat <- do.call(rbind, per_split)
    vals <- vapply(seq_len(6L), function(j) {
      fv <- mat[, j][is.finite(mat[, j])]
      if (length(fv)) mean(fv) else NA_real_
    }, numeric(1))
    metrics_out <- stats::setNames(vals, metric_names)
  } else {
    ok <- is.finite(oof_pred) & !is.na(y_all)
    if (!any(ok) || length(unique(y_all[ok])) != 2L) {
      metrics_out <- stats::setNames(rep(NA_real_, 6L), metric_names)
    } else {
      oy <- y_all[ok]; op <- oof_pred[ok]
      auc <- .fastesm_auc(oy, op)
      metrics_out <- c(
        AUC      = auc,
        Somers_D = 2 * auc - 1,
        AUC_PR   = calc_auc_pr(oy, op),
        MaxTSS   = .fastesm_max_tss(oy, op)$max_tss,
        CBI      = .fastesm_cbi(op[oy == 1L], op[oy == 0L])$cbi,
        OR10     = if (isTRUE(compute_or10)) calc_or10_from_records(records) else NA_real_
      )
    }
  }

  list(
    metrics            = metrics_out,
    records            = records,
    oof_pred           = oof_pred,
    n_splits_ok        = length(records),
    n_splits_attempted = n_splits_attempted,
    n_splits_failed    = length(fail_msgs),
    fail_reason        = if (length(fail_msgs) > 0L) fail_msgs[1L] else NA_character_
  )
}

# =============================================================================
# Full SDM fitting for nine multivariate learners (rf, glm, gam, ann, gbm,
#             maxnet, sre, mars, svm) with per-learner small-n guards!
# =============================================================================
.fesm_make_full_sdm_learner <- function(algorithm, fit_args = list()) {
  alg <- tolower(as.character(algorithm)[1L])
  if (!(alg %in% .fesm_supported_algorithms())) {
    stop(sprintf("Unsupported `full_sdm` algorithm '%s'.", alg), call. = FALSE)
  }
  .fesm_check_algo_pkg(alg)

  cb <- if (!is.null(fit_args$class_balance)) fit_args$class_balance else "downsampled"
  aa <- if (!is.null(fit_args$algo_args) && is.list(fit_args$algo_args)) fit_args$algo_args else list()

  case_wts <- function(y_tr) {
    if (identical(cb, "none")) return(rep(1.0, length(y_tr)))
    n1 <- sum(y_tr == 1L); n0 <- sum(y_tr == 0L)
    ifelse(y_tr == 1L, 0.5 / max(1L, n1), 0.5 / max(1L, n0))
  }

  if (alg == "rf") {
    backend <- if (!is.null(fit_args$backend)) fit_args$backend else "ranger"
    ntrees <- as.integer(if (!is.null(fit_args$cv_num_trees)) fit_args$cv_num_trees else if (!is.null(fit_args$num_trees)) fit_args$num_trees else 150L)
    mns <- as.integer(if (!is.null(fit_args$min_node_size)) fit_args$min_node_size else 5L)
    return(list(
      name = "full_sdm_rf",
      fit = function(x_tr, y_tr, sd_i) {
        mtry_use <- if (!is.null(fit_args$mtry)) min(ncol(x_tr), as.integer(fit_args$mtry)) else max(1L, as.integer(floor(sqrt(ncol(x_tr)))))
        .fastesm_fit_rf(
          x_tr, y_tr, backend = backend, class_balance = cb,
          num_trees = ntrees, mtry = mtry_use, min_node_size = mns,
          sample_fraction = fit_args$sample_fraction, n_threads = 1L, seed = sd_i
        )
      },
      predict = function(mod, x_new) as.numeric(.fastesm_pred_rf(mod, x_new, n_threads = 1L))
    ))
  }

  # Guard unseen factor levels cleanly for native learners
  extract_xlevels <- function(df_in) {
    xl <- list()
    for (nm in names(df_in)) {
      if (is.factor(df_in[[nm]]) || is.character(df_in[[nm]])) {
        xl[[nm]] <- levels(as.factor(df_in[[nm]]))
      }
    }
    xl
  }
  mask_unseen_df <- function(x_new, xl) {
    unseen <- rep(FALSE, nrow(x_new))
    x_safe <- x_new
    for (nm in names(xl)) {
      if (!(nm %in% names(x_safe))) next
      ch <- as.character(x_safe[[nm]])
      bad <- !is.na(ch) & !(ch %in% xl[[nm]])
      if (any(bad)) {
        unseen <- unseen | bad
        ch[bad] <- xl[[nm]][1L]
      }
      x_safe[[nm]] <- factor(ch, levels = xl[[nm]])
    }
    list(data = x_safe, unseen = unseen)
  }

  if (alg == "glm") {
    poly_deg <- as.integer(if (!is.null(aa$poly)) aa$poly else 2L)
    return(list(
      name = "full_sdm_glm",
      fit = function(x_tr, y_tr, sd_i) {
        p <- ncol(x_tr); n <- nrow(x_tr)
        use_poly <- (poly_deg >= 2L) && (n >= 4L * p + 4L)
        vnames <- colnames(x_tr)
        xl <- extract_xlevels(x_tr)
        terms_v <- unlist(lapply(vnames, function(v) {
          col <- x_tr[[v]]
          if (is.numeric(col)) {
            if (use_poly && length(unique(col[is.finite(col)])) >= 4L) c(v, paste0("I(", v, "^2)")) else v
          } else {
            if (length(unique(stats::na.omit(col))) >= 2L) v else character(0)
          }
        }))
        fm <- stats::as.formula(if (length(terms_v) > 0L) paste("y_resp ~", paste(terms_v, collapse = " + ")) else "y_resp ~ 1")
        df <- cbind(y_resp = y_tr, x_tr)
        w <- case_wts(y_tr)
        g <- suppressWarnings(stats::glm(fm, data = df, family = stats::quasibinomial(), weights = w))
        if (length(stats::coef(g)) > 1L && any(!is.finite(stats::coef(g)[-1L])) && all(is.na(stats::coef(g)[-1L]))) {
          stop("full_sdm_glm: rank-deficient design matrix (all slopes NA).", call. = FALSE)
        }
        p_tr <- suppressWarnings(as.numeric(stats::predict(g, newdata = x_tr, type = "response")))
        if (!all(is.finite(p_tr))) stop("full_sdm_glm: non-finite training predictions.", call. = FALSE)
        list(model = g, xlevels = xl)
      },
      predict = function(mod, x_new) {
        mk <- mask_unseen_df(x_new, mod$xlevels)
        p <- suppressWarnings(as.numeric(stats::predict(mod$model, newdata = mk$data, type = "response")))
        p <- pmin(1.0, pmax(0.0, p))
        if (any(mk$unseen)) p[mk$unseen] <- NA_real_
        p
      }
    ))
  }

  if (alg == "gam") {
    k_req <- as.integer(if (!is.null(aa$k)) aa$k else 4L)
    return(list(
      name = "full_sdm_gam",
      fit = function(x_tr, y_tr, sd_i) {
        n <- nrow(x_tr); p <- ncol(x_tr); vnames <- colnames(x_tr)
        xl <- extract_xlevels(x_tr)
        max_k_budget <- max(3L, as.integer(floor((n - 3L) / p)))
        terms_v <- unlist(lapply(vnames, function(v) {
          col <- x_tr[[v]]
          if (is.numeric(col)) {
            nu <- length(unique(col[is.finite(col)]))
            kj <- min(k_req, max_k_budget, nu - 1L)
            if (kj >= 3L && nu >= 5L) sprintf("s(%s, k = %d)", v, kj) else v
          } else {
            if (length(unique(stats::na.omit(col))) >= 2L) v else character(0)
          }
        }))
        fm <- stats::as.formula(if (length(terms_v) > 0L) paste("y_resp ~", paste(terms_v, collapse = " + ")) else "y_resp ~ 1")
        df <- cbind(y_resp = y_tr, x_tr)
        w <- case_wts(y_tr)
        g <- suppressWarnings(mgcv::gam(fm, data = df, family = stats::quasibinomial(), weights = w, method = "REML"))
        list(model = g, xlevels = xl)
      },
      predict = function(mod, x_new) {
        mk <- mask_unseen_df(x_new, mod$xlevels)
        p <- suppressWarnings(as.numeric(stats::predict(mod$model, newdata = mk$data, type = "response")))
        p <- pmin(1.0, pmax(0.0, p))
        if (any(mk$unseen)) p[mk$unseen] <- NA_real_
        p
      }
    ))
  }

  if (alg == "ann") {
    size_req <- as.integer(if (!is.null(aa$size)) aa$size else 4L)
    decay_use <- as.numeric(if (!is.null(aa$decay)) aa$decay else 0.05)
    return(list(
      name = "full_sdm_ann",
      fit = function(x_tr, y_tr, sd_i) {
        n <- nrow(x_tr)
        xl <- extract_xlevels(x_tr)
        act_v <- names(x_tr)[vapply(x_tr, function(col) length(unique(stats::na.omit(col))) >= 2L, logical(1))]
        if (length(act_v) == 0L) stop("full_sdm_ann: all predictors are constant in training fold.", call. = FALSE)
        mm_fml <- stats::reformulate(act_v, intercept = FALSE)
        mf <- stats::model.frame(mm_fml, data = x_tr, na.action = stats::na.pass)
        tt <- stats::terms(mf)
        xm <- stats::model.matrix(tt, data = mf)
        p_m <- ncol(xm)
        mu <- colMeans(xm)
        sdv <- apply(xm, 2L, stats::sd)
        sdv[!is.finite(sdv) | sdv <= 1e-12] <- 1.0
        xs <- scale(xm, center = mu, scale = sdv)
        size_use <- max(1L, min(size_req, as.integer(floor(max(1, n - 2L) / (p_m + 2L)))))
        w <- case_wts(y_tr)
        w <- w * (length(y_tr) / sum(w))
        nn <- suppressWarnings(nnet::nnet(
          x = as.matrix(xs), y = as.numeric(y_tr), weights = w,
          size = size_use, decay = decay_use, linout = FALSE, entropy = TRUE,
          maxit = 200L, trace = FALSE
        ))
        list(model = nn, mu = mu, sdv = sdv, terms = tt, xlevels = xl)
      },
      predict = function(mod, x_new) {
        mk <- mask_unseen_df(x_new, mod$xlevels)
        mf <- stats::model.frame(mod$terms, data = mk$data, na.action = stats::na.pass, xlev = mod$xlevels)
        xm <- stats::model.matrix(mod$terms, data = mf)
        xs <- as.matrix(scale(xm, center = mod$mu, scale = mod$sdv))
        p <- as.numeric(stats::predict(mod$model, newdata = xs, type = "raw"))
        p <- pmin(1.0, pmax(0.0, p))
        if (any(mk$unseen)) p[mk$unseen] <- NA_real_
        p
      }
    ))
  }

  if (alg == "gbm") {
    nt_gbm <- as.integer(if (!is.null(aa$n.trees)) aa$n.trees else 100L)
    sh_gbm <- as.numeric(if (!is.null(aa$shrinkage)) aa$shrinkage else 0.05)
    return(list(
      name = "full_sdm_gbm",
      fit = function(x_tr, y_tr, sd_i) {
        n <- nrow(x_tr); p <- ncol(x_tr)
        xl <- extract_xlevels(x_tr)
        df <- cbind(y_resp = as.integer(y_tr), x_tr)
        w <- case_wts(y_tr); w <- w * (n / sum(w))
        bag <- if (n < 24L) 1.0 else 0.75
        min_obs <- max(1L, min(5L, as.integer(floor(n * bag / 4L))))
        g <- suppressWarnings(gbm::gbm(
          y_resp ~ ., data = df, distribution = "bernoulli", weights = w,
          n.trees = nt_gbm, interaction.depth = min(3L, p), shrinkage = sh_gbm,
          n.minobsinnode = min_obs, bag.fraction = bag, verbose = FALSE, n.cores = 1L
        ))
        list(model = g, n.trees = nt_gbm, xlevels = xl)
      },
      predict = function(mod, x_new) {
        mk <- mask_unseen_df(x_new, mod$xlevels)
        p <- suppressWarnings(as.numeric(stats::predict(mod$model, newdata = mk$data, n.trees = mod$n.trees, type = "response")))
        p <- pmin(1.0, pmax(0.0, p))
        if (any(mk$unseen)) p[mk$unseen] <- NA_real_
        p
      }
    ))
  }

  if (alg == "maxnet") {
    reg_m <- as.numeric(if (!is.null(aa$regmult)) aa$regmult else 1.0)
    return(list(
      name = "full_sdm_maxnet",
      fit = function(x_tr, y_tr, sd_i) {
        xl <- extract_xlevels(x_tr)
        y_fit <- as.integer(y_tr)
        x_fit <- x_tr
        idx1 <- which(y_fit == 1L); idx0 <- which(y_fit == 0L)
        if (identical(cb, "downsampled") && length(idx1) != length(idx0) && min(length(idx1), length(idx0)) >= 2L) {
          keep_i <- .fesm_with_seed(sd_i, {
            if (length(idx0) > length(idx1)) c(idx1, sort(sample(idx0, length(idx1), replace = FALSE)))
            else c(sort(sample(idx1, length(idx0), replace = FALSE)), idx0)
          })
          y_sub <- y_fit[keep_i]
          x_sub <- x_fit[keep_i, , drop = FALSE]
          if (any(vapply(x_sub, function(v) length(unique(stats::na.omit(v))) >= 2L, logical(1)))) {
            y_fit <- y_sub; x_fit <- x_sub
          }
        } else if (identical(cb, "equal_weight") && length(idx1) != length(idx0)) {
          warning("`full_sdm_maxnet`: `maxnet` does not support inverse-frequency case weights; fitting unweighted.", call. = FALSE)
        }
        # Explicit feature-class ladder for small-n stability
        fc_seq <- if (sum(y_fit == 1L) >= 15L) c("lqph", "lq", "l") else if (sum(y_fit == 1L) >= 8L) c("lq", "l") else c("l")
        mod <- NULL
        for (fc in fc_seq) {
          mod <- tryCatch(
            suppressWarnings(maxnet::maxnet(p = y_fit, data = x_fit,
                                            f = maxnet::maxnet.formula(y_fit, x_fit, classes = fc),
                                            regmult = reg_m)),
            error = function(e) NULL
          )
          if (!is.null(mod)) break
        }
        if (is.null(mod)) stop("full_sdm_maxnet: failed to fit even linear feature class.", call. = FALSE)
        list(model = mod, xlevels = xl)
      },
      predict = function(mod, x_new) {
        mk <- mask_unseen_df(x_new, mod$xlevels)
        p <- suppressWarnings(as.numeric(stats::predict(mod$model, newdata = mk$data, type = "cloglog", clamp = TRUE)))
        p <- pmin(1.0, pmax(0.0, p))
        if (any(mk$unseen)) p[mk$unseen] <- NA_real_
        p
      }
    ))
  }

  if (alg == "sre") {
    quant <- as.numeric(if (!is.null(aa$quant)) aa$quant else 0.025)
    return(list(
      name = "full_sdm_sre",
      fit = function(x_tr, y_tr, sd_i) {
        xp <- x_tr[y_tr == 1L, , drop = FALSE]
        if (nrow(xp) < 2L) stop("full_sdm_sre: fewer than 2 training presences.", call. = FALSE)
        vnames <- colnames(x_tr)
        is_num <- vapply(xp, is.numeric, logical(1))
        lo <- rep(NA_real_, length(vnames)); hi <- rep(NA_real_, length(vnames))
        cat_levs <- vector("list", length(vnames))
        for (j in seq_along(vnames)) {
          col <- xp[[j]]
          if (is_num[j]) {
            lo[j] <- stats::quantile(col, probs = quant, names = FALSE, type = 7L, na.rm = TRUE)
            hi[j] <- stats::quantile(col, probs = 1.0 - quant, names = FALSE, type = 7L, na.rm = TRUE)
          } else {
            cat_levs[[j]] <- unique(as.character(stats::na.omit(col)))
          }
        }
        list(lo = lo, hi = hi, is_num = is_num, cat_levs = cat_levs, vars = vnames)
      },
      predict = function(mod, x_new) {
        inside <- rep(TRUE, nrow(x_new))
        for (j in seq_along(mod$vars)) {
          v <- x_new[[mod$vars[j]]]
          if (mod$is_num[j]) {
            inside <- inside & is.finite(v) & (v >= mod$lo[j]) & (v <= mod$hi[j])
          } else {
            ch <- as.character(v)
            inside <- inside & !is.na(ch) & (ch %in% mod$cat_levs[[j]])
          }
        }
        as.numeric(inside)
      }
    ))
  }

  if (alg == "mars") {
    deg_req <- as.integer(if (!is.null(aa$degree)) aa$degree else 2L)
    return(list(
      name = "full_sdm_mars",
      fit = function(x_tr, y_tr, sd_i) {
        xl <- extract_xlevels(x_tr)
        w <- case_wts(y_tr); w <- w * (length(y_tr) / sum(w))
        deg <- if (nrow(x_tr) >= 20L) deg_req else 1L
        m <- tryCatch(
          suppressWarnings(earth::earth(x = x_tr, y = y_tr, weights = w,
                                        glm = list(family = stats::quasibinomial()), degree = deg)),
          error = function(e) suppressWarnings(earth::earth(x = x_tr, y = y_tr, weights = w,
                                                            glm = list(family = stats::quasibinomial()), degree = 1L))
        )
        list(model = m, xlevels = xl)
      },
      predict = function(mod, x_new) {
        mk <- mask_unseen_df(x_new, mod$xlevels)
        p <- suppressWarnings(as.numeric(stats::predict(mod$model, newdata = mk$data, type = "response")))
        p <- pmin(1.0, pmax(0.0, p))
        if (any(mk$unseen)) p[mk$unseen] <- NA_real_
        p
      }
    ))
  }

  # alg == "svm"
  list(
    name = "full_sdm_svm",
    fit = function(x_tr, y_tr, sd_i) {
      if (sum(y_tr == 1L) < 3L || sum(y_tr == 0L) < 3L) {
        stop("full_sdm_svm: requires >= 3 presences and >= 3 absences per training fold.", call. = FALSE)
      }
      xl <- extract_xlevels(x_tr)
      act_v <- names(x_tr)[vapply(x_tr, function(col) length(unique(stats::na.omit(col))) >= 2L, logical(1))]
      if (length(act_v) == 0L) stop("full_sdm_svm: all predictors are constant in training fold.", call. = FALSE)
      mm_fml <- stats::reformulate(act_v, intercept = FALSE)
      mf <- stats::model.frame(mm_fml, data = x_tr, na.action = stats::na.pass)
      tt <- stats::terms(mf)
      xm <- stats::model.matrix(tt, data = mf)
      mu <- colMeans(xm)
      sdv <- apply(xm, 2L, stats::sd)
      sdv[!is.finite(sdv) | sdv <= 1e-12] <- 1.0
      xs <- as.matrix(scale(xm, center = mu, scale = sdv))
      yf <- factor(y_tr, levels = c(0L, 1L))
      cw <- NULL
      if (!identical(cb, "none")) {
        # kernlab multiplies C by these weights. Keep the mean multiplier at one.
        half_n <- length(y_tr) / 2
        cw <- c("0" = half_n / sum(y_tr == 0L), "1" = half_n / sum(y_tr == 1L))
      }
      m <- suppressWarnings(kernlab::ksvm(xs, yf, kernel = "rbfdot", prob.model = TRUE,
                                          class.weights = cw, scaled = FALSE))
      list(model = m, mu = mu, sdv = sdv, terms = tt, xlevels = xl)
    },
    predict = function(mod, x_new) {
      mk <- mask_unseen_df(x_new, mod$xlevels)
      mf <- stats::model.frame(mod$terms, data = mk$data, na.action = stats::na.pass, xlev = mod$xlevels)
      xm <- stats::model.matrix(mod$terms, data = mf)
      xs <- as.matrix(scale(xm, center = mod$mu, scale = mod$sdv))
      pr <- tryCatch(
        suppressWarnings(kernlab::predict(mod$model, xs, type = "probabilities")),
        error = function(e) NULL
      )
      out <- if (!is.null(pr) && is.matrix(pr) && "1" %in% colnames(pr) && all(is.finite(pr[, "1"]))) {
        pmin(1.0, pmax(0.0, as.numeric(pr[, "1"])))
      } else {
        dv <- suppressWarnings(as.numeric(kernlab::predict(mod$model, xs, type = "decision")))
        stats::plogis(dv)
      }
      if (any(mk$unseen)) out[mk$unseen] <- NA_real_
      out
    }
  )
}
