# Internal continuation for validated numeric Firth fits. The frame and its
# finishing function stay together and never enter a persistent predictor cache.
.fesm_firth_defer <- function() {
  structure(new.env(parent = emptyenv()), class = "fesm_firth_defer")
}

.fesm_firth_request <- function(rd, vars, control, balance, keep, threads, finish) {
  pairs <- utils::combn(seq_along(vars), 2L) - 1L
  frames <- lapply(rd, function(r) {
    state <- r$st
    storage.mode(state) <- "integer"
    list(x = as.matrix(r$x_rep), y = as.numeric(r$y_rep), state = state, pairs = pairs,
         eval = if (!is.null(r$eval_rep)) as.matrix(r$eval_rep))
  })
  structure(list(frames = frames, control = control, balanced = balance != "none",
                 keep = keep, threads = threads, finish = finish), class = "fesm_firth_request")
}

.fesm_firth_execute <- function(requests, isolate = FALSE) {
  first <- requests[[1L]]
  fields <- c("control", "balanced", "keep", "threads")
  if (!all(vapply(requests, function(x) identical(x[fields], first[fields]), TRUE))) {
    stop("Incompatible Firth controls within a batch.", call. = FALSE)
  }
  ctrl <- first$control
  counts <- vapply(requests, function(x) length(x$frames), 1L)
  starts <- cumsum(counts) - counts
  frames <- unlist(lapply(requests, function(x) x$frames), recursive = FALSE, use.names = FALSE)
  cv <- firth_grid_cpp(frames, ctrl$poly, ctrl$inter, ctrl$maxit, ctrl$maxstep, ctrl$tol,
                       first$balanced, first$keep, first$threads)
  # Only deferred OOF draws can share a batch. Keep version lookups local to
  # this call, so a later fit never inherits version metadata from a prior run.
  versions <- if (length(requests) > 1L) {
    list(fastesm = as.character(utils::packageVersion("fastesm")),
         bivrfexact = as.character(utils::packageVersion("bivrfexact")))
  }
  lapply(seq_along(requests), function(i) {
    result <- cv$results[starts[i] + seq_len(counts[i])]
    finish <- function() requests[[i]]$finish(result, cv$threads, length(requests), versions)
    if (!isolate) return(finish())
    tryCatch(suppressWarnings(finish()),
             error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err"))
  })
}

# All columns follow the original replicate-major slot order. Use the existing
# scalar scores without changing their arithmetic, eligibility or tie handling.
.fesm_firth_oof_table <- function(scores, r, j, rep_names, pairs, labels, weight, min_weight) {
  values <- vapply(scores, identity, numeric(4L), USE.NAMES = FALSE)
  first <- vapply(pairs, `[[`, "", 1L, USE.NAMES = FALSE)
  second <- vapply(pairs, `[[`, "", 2L, USE.NAMES = FALSE)
  data.frame(replicate = rep_names[r], pair_id = j, var1 = first[j], var2 = second[j],
             pair = labels[j], auc_oof = values[1L, ], somers_d = values[2L, ],
             max_tss = values[3L, ], thr_msss = values[4L, ], weight = weight,
             retained = is.finite(weight) & weight > min_weight,
             stringsAsFactors = FALSE, row.names = NULL)
}

.fesm_firth_slots <- function(results, rep_data, specs, pairs, score, aggregation,
                              weighting, keep, oof_only, min_weight, controls,
                              balance, seed, threads) {
  slots <- lapply(specs, function(sp) {
    r <- sp$r
    j <- sp$j
    rd <- rep_data[[r]]
    cv <- results[[r]][[j]]
    split_scores <- NULL
    if (aggregation == "mean_fold") {
      split_scores <- vapply(seq_along(cv$status), function(s) {
        if (cv$status[s] == "not_run") return(NA_real_)
        .fesm_fold_metric(rd$y_rep[which(rd$st[, s] == 0L)], cv$test[[s]], weighting)
      }, 0)
    }
    sc <- score(r, j, pairs[[j]], rd$y_rep, cv$oof, split_scores, cv)
    cache <- function(values) {
      if (!keep || !length(values)) return(NULL)
      lapply(values, function(x) if (length(x)) x else NULL)
    }
    list(slot = sp$slot, r = r, j = j, oof_j = cv$oof,
         ins_j = if (!oof_only) rep(NA_real_, rd$nr), mod_full = NULL,
         w_j = sc$w_j, pw_row = sc$pw_row, glm_cv_status = cv$status,
         sp_te = cache(cv$test), sp_tp = cache(cv$positive), sp_ev = cache(cv$eval))
  })
  selected <- which(vapply(slots, function(x) is.finite(x$w_j) && x$w_j > min_weight, TRUE))
  if (!oof_only && length(selected)) {
    slots <- .fesm_firth_refit(slots, selected, rep_data, pairs, controls, balance, threads)
  }
  tasks <- .fesm_firth_tasks(slots, rep_data, seed, threads)
  list(slots = slots, tasks = tasks)
}

.fesm_firth_refit <- function(slots, selected, rd, pairs, controls, balance, threads) {
  inputs <- lapply(selected, function(i) {
    sp <- slots[[i]]
    frame <- rd[[sp$r]]
    list(x = as.matrix(frame$x_rep[, pairs[[sp$j]], drop = FALSE]),
         y = as.numeric(frame$y_rep), w = .fesm_case_weights(frame$y_rep, balance))
  })
  result <- firth_biv_fit_batch_cpp(inputs, controls$poly, controls$inter, controls$maxit,
                                    controls$maxstep, controls$tol, threads)
  for (k in seq_along(selected)) {
    i <- selected[k]
    sp <- slots[[i]]
    fit <- result$fits[[k]]
    if (fit$status == "invalid") stop(fit$error, call. = FALSE)
    engine <- if (fit$status == "rank_deficient") "rejected_rank_deficient" else "cpp_exact"
    model <- structure(list(algorithm = "firth_glm", vars = pairs[[sp$j]], engine_used = engine,
      compiled = fit, raw_model = NULL, trained_xlevels = list(), stop_status = fit$status,
      firth_poly = fit$poly, firth_inter = fit$inter, firth_fallback = fit$fallback,
      firth_max_score = fit$max_score, actual = result$actual, actual_threads = result$actual_threads),
      class = "fesm_biv_model")
    slots[[i]]$mod_full <- model
    slots[[i]]$ins_j <- .fesm_pred_biv_nonrf(model, rd[[sp$r]]$x_rep[, model$vars, drop = FALSE])
  }
  slots
}

.fesm_firth_tasks <- function(slots, rd, seed, threads, full_only = FALSE) {
  # Reconstruct the public task order (including full fits) without per-fold data frames.
  folds <- lapply(slots, function(x) {
    ids <- if (!full_only) which(x$glm_cv_status != "not_run") else integer()
    if (!is.null(x$mod_full)) c(ids, 0L) else ids
  })
  slot <- rep.int(seq_along(slots), lengths(folds))
  fold <- unlist(folds, use.names = FALSE)
  if (!length(fold)) return(NULL)
  r <- vapply(slots, function(x) x$r, 1L)[slot]
  j <- vapply(slots, function(x) x$j, 1L)[slot]
  seeds <- vapply(seq_along(fold), function(i) {
    if (fold[i] == 0L) .fesm_tuple_seed(seed, "biv_full", r[i], j[i])
    else .fesm_tuple_seed(seed, "biv_cv", r[i], j[i], fold[i])
  }, 1L)
  sizes <- lapply(rd, function(x) c(x$nr, colSums(x$st == 1L, na.rm = TRUE)))
  n <- vapply(seq_along(fold), function(i) as.integer(sizes[[r[i]]][fold[i] + 1L]), 1L)
  actual <- ifelse(fold == 0L, "firth_biv_fit_batch_cpp", "firth_grid_cpp")
  used <- rep.int(threads, length(fold))
  for (i in which(fold == 0L)) used[i] <- slots[[slot[i]]]$mod_full$actual_threads
  data.frame(replicate = r, pair = j, fold = fold, seed = seeds, requested = "native",
             actual = actual, native = TRUE, reason = NA_character_, n_train = n,
             order_hits = 0L, threads = used, stringsAsFactors = FALSE)
}

# Null generators own the RNG and rejection policy. Delay only fitting and the
# deterministic evaluation that consumes it. Failed draws keep their original row.
.fesm_after_firth <- function(fit, evaluate) {
  if (!inherits(fit, "fesm_firth_request")) return(evaluate(fit))
  previous <- fit$evaluate
  fit$evaluate <- if (is.null(previous)) evaluate else function(result) {
    value <- tryCatch(suppressWarnings(previous(result)),
                      error = function(e) structure(list(msg = conditionMessage(e)), class = "fesm_fit_err"))
    evaluate(value)
  }
  fit
}

.fesm_null_firth_group <- function(tasks, worker, ...) {
  rows <- lapply(tasks, worker, ...)
  ready <- which(vapply(rows, inherits, TRUE, "fesm_firth_request"))
  if (!length(ready)) return(rows)
  fits <- .fesm_firth_execute(rows[ready], isolate = TRUE)
  for (i in seq_along(ready)) {
    k <- ready[i]
    fit <- fits[[i]]
    row <- rows[[k]]$evaluate(fit)
    if (!inherits(fit, "fesm_fit_err")) {
      attr(row, "firth_batch") <- fit$provenance$firth_batch
      attr(row, "training_tasks") <- fit$provenance$training_tasks
    }
    rows[[k]] <- row
  }
  rows
}

.fesm_null_firth_cached <- function(tasks) {
  .fesm_null_firth_group(tasks, .fesm_null_worker_run_cached)
}
