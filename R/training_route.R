# Cache only the identity and order of raw predictors. No fitted statistics,
# response, fold eligibility or transformed features cross a task boundary.
.fesm_pair_order <- function(cache, frame, rows, vars, training) {
  key <- match(vars, names(frame))
  if (length(key) != 2L || anyNA(key) || anyDuplicated(rows) ||
      !identical(frame[rows, vars, drop = FALSE], training)) {
    stop("Training records do not match the predictor mapping.", call. = FALSE)
  }
  if (!identical(cache$frame, frame)) {
    cache$frame <- frame
    cache$orders <- vector("list", ncol(frame))
  }
  position <- integer(nrow(frame))
  position[rows] <- seq_along(rows)
  hits <- 0L
  ranks <- matrix(0L, length(rows), 2L)
  for (j in 1:2) {
    id <- key[j]
    if (is.null(cache$orders[[id]])) {
      cache$orders[[id]] <- order(frame[[id]], method = "radix")
    } else {
      hits <- hits + 1L
    }
    local <- position[cache$orders[[id]]]
    ranks[, j] <- local[local > 0L]
  }
  list(x = training, ranks = ranks, hits = hits)
}

.fesm_native_pair <- function(algorithm, x, y, args, balance, seed, threads, raw,
                              backend, trees, mtry, minimum, fraction, order_map,
                              query = NULL, is_cv = FALSE) {
  fallback <- function(reason) list(model = NULL, reason = reason)
  if (raw) return(fallback("upstream model requested"))
  if (threads > 12L) return(fallback("thread count outside verified range"))
  if (!all(vapply(x, is.numeric, TRUE)) || !all(is.finite(as.matrix(x)))) {
    return(fallback("unsupported predictor"))
  }
  if (algorithm == "rf") {
    if (backend != "ranger" || balance != "downsampled" ||
        !requireNamespace("ranger", quietly = TRUE) || utils::packageVersion("ranger") != "0.18.0" ||
        !is.null(fraction) && (!is.finite(fraction) || fraction < 0.05 || fraction > 1)) {
      return(fallback("unsupported RF sampling or backend"))
    }
    if (!is.null(mtry) && !mtry %in% 1:2) return(fallback("unsupported mtry"))
    if (!is.null(query) && !all(is.finite(as.matrix(query)))) {
      return(fallback("non-finite RF prediction data"))
    }
    model <- bivrfexact::bivrf_fit_exact(x, y, seed, mtry %||% 1L, minimum, fraction,
                                          trees, threads, FALSE, order_map, newdata = query,
                                          prediction_only = is_cv && !is.null(query))
    return(list(model = model, actual_threads = model$actual_threads, reason = NA_character_))
  }
  if (algorithm == "maxnet") return(.fesm_try_lqp(x, y, balance, args, seed, threads))
  if (algorithm != "firth_glm") return(fallback("reference learner"))
  fallback("unsupported Firth grid configuration")
}

# Recover task identities for the reference PSOCK and GLM/SRE batch paths.
# These paths already return the completed slots and full-data models.
.fesm_reference_tasks <- function(slots, records, models, seed, requested, actual, reason) {
  eligible <- lapply(records, function(record) {
    which(vapply(seq_len(ncol(record$st)), function(split) {
      state <- record$st[, split]
      train <- record$y_rep[which(state == 1L)]
      any(state == 0L, na.rm = TRUE) && any(train == 1L) && any(train == 0L)
    }, TRUE))
  })
  rows <- lapply(slots, function(slot) {
    r <- slot$r
    j <- slot$j
    folds <- eligible[[r]]
    if (!is.null(models[[slot$slot]])) folds <- c(folds, 0L)
    if (!length(folds)) return(NULL)
    seeds <- vapply(folds, function(fold) {
      if (!fold) .fesm_tuple_seed(seed, "biv_full", r, j)
      else .fesm_tuple_seed(seed, "biv_cv", r, j, fold)
    }, 1L)
    sizes <- c(records[[r]]$nr, colSums(records[[r]]$st == 1L, na.rm = TRUE))
    data.frame(replicate = r, pair = j, fold = folds, seed = seeds,
               requested = requested, actual = actual, native = FALSE, reason = reason,
               n_train = as.integer(sizes[folds + 1L]), order_hits = 0L, threads = 1L)
  })
  do.call(rbind, rows)
}
