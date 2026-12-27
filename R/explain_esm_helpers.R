# Shared input and pair handling for exact ESM explanations.
.fesm_explain_integer <- function(value, minimum = 0L) {
  is.numeric(value) && length(value) == 1L && is.finite(value) &&
    value >= minimum && value <= .Machine$integer.max && value == floor(value)
}

.fesm_explain_object <- function(object, scale, clamp = c("none", "univariate", "unconstrained")) {
  clamp <- match.arg(clamp)
  if (!inherits(object, "esm_fit") && !inherits(object, "esm_ensemble")) {
    stop("`object` must be an esm_fit or linear esm_ensemble.", call. = FALSE)
  }
  if (inherits(object, "esm_ensemble")) {
    if (!object$method %in% c("mean", "weighted_mean")) {
      stop("Exact pairwise explanations support only linear ensembles ('mean' or 'weighted_mean').", call. = FALSE)
    }
    fits <- object$fits
    weights <- if (object$method == "mean") rep(1, length(fits)) else object$weights
  } else {
    fits <- list(object)
    weights <- 1
  }
  prediction_scale <- .fesm_fit_prediction_scale(object)
  algorithms <- vapply(fits, function(fit) fit$algorithm, character(1))
  if (scale == "link" && any(algorithms %in% c("rf", "sre"))) {
    stop("`scale = 'link'` is undefined for rf and sre, including ensembles containing them.", call. = FALSE)
  }
  if (identical(clamp, "univariate")) .fesm_validate_clamp_bounds(object)
  if (identical(clamp, "unconstrained")) {
    fits <- lapply(fits, function(fi) {
      if (!identical(fi$algorithm, "maxnet") || is.null(fi$bundle)) return(fi)
      b <- fi$bundle
      if (!is.null(b$cpp_payload) && !is.null(b$cpp_payload$data$compiled_list)) {
        b$cpp_payload$data$compiled_list <- lapply(b$cpp_payload$data$compiled_list, function(cm) {
          cm$clamp <- FALSE
          cm
        })
      }
      if (!is.null(b$native_payload) && !is.null(b$native_payload$models)) {
        b$native_payload$models <- lapply(b$native_payload$models, function(m) {
          m$clamp <- FALSE
          m
        })
      }
      fi$bundle <- b
      fi
    })
  }
  weights <- as.numeric(weights) / max(weights)
  list(fits = fits, weights = weights / sum(weights), vars = object$vars,
       factor_levels = object$factor_levels, algorithms = algorithms,
       prediction_scale = prediction_scale,
       clamp = clamp, cal_ranges = object$cal_ranges,
       source_object = object)
}

.fesm_explain_clamp_df <- function(df, schema) {
  if (!identical(schema$clamp, "univariate")) return(df)
  if (all(schema$algorithms == "sre")) return(df)
  .fesm_clamp_env_copy(df, schema$source_object)
}

.fesm_explain_table <- function(data, schema, apply_clamp = FALSE) {
  if (inherits(data, "SpatRaster")) {
    if (!all(schema$vars %in% names(data))) stop("Raster is missing model predictors.", call. = FALSE)
    data <- as.data.frame(data[[schema$vars]], na.rm = FALSE)
  }
  if (!is.data.frame(data) || anyDuplicated(names(data)) || !all(schema$vars %in% names(data))) {
    stop("Data must contain uniquely named model predictor columns.", call. = FALSE)
  }
  data <- data[, schema$vars, drop = FALSE]
  for (variable in schema$vars) {
    if (variable %in% names(schema$factor_levels)) {
      data[[variable]] <- factor(as.character(data[[variable]]), levels = schema$factor_levels[[variable]])
    } else {
      if (!is.numeric(data[[variable]])) stop("Numeric predictor required: ", variable, call. = FALSE)
      data[[variable]][!is.finite(data[[variable]])] <- NA_real_
    }
  }
  if (isTRUE(apply_clamp)) data <- .fesm_explain_clamp_df(data, schema)
  rownames(data) <- NULL
  data
}

.fesm_explain_background <- function(background, weights, schema) {
  data <- .fesm_explain_table(background, schema)
  if (is.null(weights)) weights <- rep(1, nrow(data))
  if (!is.numeric(weights) || length(weights) != nrow(data) ||
      any(!is.finite(weights)) || any(weights < 0)) {
    stop("`background_weights` must be finite non-negative weights aligned to background rows or cells.", call. = FALSE)
  }
  valid <- stats::complete.cases(data) & weights > 0
  if (!any(valid)) stop("Background has no complete positive-weight rows.", call. = FALSE)
  weights <- weights[valid] / max(weights[valid])
  list(data = data[valid, , drop = FALSE], weights = weights / sum(weights),
       n_input = nrow(data), rows = which(valid))
}

.fesm_explain_compiled_models <- function(bundle) {
  payload <- bundle$cpp_payload
  if (is.null(payload)) return(list())
  if (bundle$algorithm == "glm") {
    return(lapply(seq_along(payload$slot_idx), function(index) {
      list(beta = as.numeric(payload$data$beta_mat[index, ]),
           poly = payload$data$poly, inter = payload$data$inter)
    }))
  }
  if (bundle$algorithm == "sre") {
    return(lapply(seq_along(payload$slot_idx), function(index) {
      list(bounds = as.numeric(payload$data$bounds[index, ]))
    }))
  }
  payload$data$compiled_list
}

# nnet's connection graph supplies the pre-output-sigmoid score for factor
# designs too. Hidden units retain the upstream sigmoid's +/-15 cut-offs.
.fesm_explain_ann_link <- function(model, newdata) {
  terms <- stats::delete.response(model$terms)
  frame <- stats::model.frame(terms, newdata, na.action = stats::na.pass, xlev = model$xlevels)
  design <- stats::model.matrix(terms, frame, contrasts.arg = model$contrasts)
  design <- design[, colnames(design) != "(Intercept)", drop = FALSE]
  inputs <- model$n[1L]
  hidden <- model$n[2L]
  if (ncol(design) != inputs || model$n[3L] != 1L) stop("Unsupported ANN input/output dimensions.", call. = FALSE)
  activations <- matrix(0, nrow(design), inputs + hidden + 2L)
  activations[, 1L] <- 1
  activations[, 1L + seq_len(inputs)] <- design
  for (unit in seq.int(inputs + 1L, inputs + hidden + 1L)) {
    first <- model$nconn[unit + 1L] + 1L
    last <- model$nconn[unit + 2L]
    score <- numeric(nrow(design))
    if (first <= last) {
      for (position in seq.int(first, last)) {
        score <- score + model$wts[position] * activations[, model$conn[position] + 1L]
      }
    }
    if (unit <= inputs + hidden) {
      value <- 1 / (1 + exp(-score))
      value[score < -15] <- 0
      value[score > 15] <- 1
      activations[, unit + 1L] <- value
    } else return(score)
  }
}

.fesm_explain_native_predict <- function(model, newdata, scale) {
  if (scale == "response") return(.fesm_pred_biv_nonrf(model, newdata))
  if (model$algorithm %in% c("firth_glm", "ppm", "qda")) {
    return(.fesm_pred_biv_nonrf(model, newdata, link = TRUE))
  }
  raw <- model$raw_model
  if (is.list(raw) && !is.null(raw$.const_prob)) {
    p_c <- min(1.0 - 1e-12, max(1e-12, as.numeric(raw$.const_prob)))
    return(rep(stats::qlogis(p_c), nrow(newdata)))
  }
  # Guard unseen factor levels cleanly on link-scale native predict
  unseen <- rep(FALSE, nrow(newdata))
  nd <- newdata
  xl <- model$trained_xlevels
  if (is.list(xl) && length(xl) > 0L) {
    for (nm in names(xl)) {
      if (!(nm %in% names(nd))) next
      ch <- as.character(nd[[nm]])
      bad <- !is.na(ch) & !(ch %in% xl[[nm]])
      if (any(bad)) {
        unseen <- unseen | bad
        ch[bad] <- xl[[nm]][1L]
      }
      nd[[nm]] <- factor(ch, levels = xl[[nm]])
    }
  }
  out <- switch(model$algorithm,
    glm = as.numeric(stats::predict(raw, newdata = nd, type = "link")),
    gam = as.numeric(stats::predict(raw, newdata = nd, type = "link")),
    gbm = as.numeric(stats::predict(raw, newdata = nd, n.trees = model$n_trees, type = "link")),
    maxnet = as.numeric(stats::predict(raw, newdata = nd, clamp = model$clamp, type = "link")),
    mars = as.numeric(stats::predict(raw, newdata = nd, type = "link")),
    ann = .fesm_explain_ann_link(raw, nd),
    svm = {
      probability <- kernlab::prob.model(raw)[[1L]]
      decision <- as.numeric(kernlab::predict(raw, newdata = nd, type = "decision"))
      -(probability$A * decision + probability$B)
    },
    stop("No link-scale evaluator for this model.", call. = FALSE))
  if (any(unseen)) out[unseen] <- NA_real_
  out
}

.fesm_explain_prepare <- function(schema, background, weights, counts, scale, conditional = NULL) {
  nodes <- list()
  axes <- NULL
  if (!is.null(conditional)) {
    axes <- lapply(background, function(values) fesm_prepare_conditional_axis_cpp(
      as.numeric(values), is.factor(values), weights, counts, conditional$bw_mult))
  }
  for (member in seq_along(schema$fits)) {
    fit <- schema$fits[[member]]
    bundle <- fit$bundle
    prefix <- paste0(member, "_", fit$algorithm, "_")
    if (fit$algorithm == "rf") {
      node <- list(engine = "rf", object = bundle,
        coefficient = schema$weights[member], prefix = prefix, n_models = bundle$n_models)
      if (ncol(counts)) {
        draw_weights <- sweep(counts, 2L, colSums(counts), "/")
        node$bootstrap_baselines <- lapply(bundle$models, function(model) {
          prediction <- bivrfexact::predict_biv_rf(model, newdata = background,
            positive_class = bundle$positive_class)
          as.numeric(crossprod(draw_weights, as.numeric(prediction)))
        })
      }
      nodes[[length(nodes) + 1L]] <- node
      next
    }
    models <- .fesm_explain_compiled_models(bundle)
    pair_weights <- as.numeric(bundle$weights) / max(bundle$weights)
    pair_weights <- pair_weights / sum(pair_weights)
    for (slot in seq_len(bundle$n_models)) {
      variables <- c(bundle$var1[slot], bundle$var2[slot])
      node <- list(variables = variables, coefficient = schema$weights[member] * pair_weights[slot],
        name = paste0(prefix, slot, "_", paste(variables, collapse = ":")), n_models = 1L)
      index <- match(slot, bundle$cpp_payload$slot_idx)
      if (!is.na(index)) {
        node$engine <- "cpp"
        node$pointer <- fesm_prepare_shapley_cpp(fit$algorithm, models[[index]],
          as.matrix(background[, variables, drop = FALSE]), weights, counts, scale == "link")
        if (!is.null(conditional)) fesm_enable_conditional_cpp(node$pointer, conditional$bw_mult)
      } else {
        node$engine <- "native"
        index <- match(slot, bundle$native_payload$slot_idx)
        node$model <- bundle$native_payload$models[[index]]
        node$background_prediction <- .fesm_explain_native_predict(node$model, background[, variables, drop = FALSE], scale)
      }
      nodes[[length(nodes) + 1L]] <- node
    }
  }
  list(nodes = nodes, background = background, weights = weights, counts = counts,
       scale = scale, vars = schema$vars, conditional = conditional, axes = axes)
}
.fesm_explain_native_block <- function(node, prepared, query, interactions) {
  background <- prepared$background[, node$variables, drop = FALSE]
  weights <- matrix(prepared$weights, ncol = 1L)
  if (ncol(prepared$counts)) weights <- cbind(weights,
    sweep(prepared$counts, 2L, colSums(prepared$counts), "/"))
  baseline <- as.numeric(crossprod(weights, node$background_prediction))
  prediction <- .fesm_explain_native_predict(node$model, query[, node$variables, drop = FALSE], prepared$scale)
  n_query <- nrow(query)
  n_boot <- ncol(prepared$counts)
  shapley <- matrix(0, n_query, 2L)
  bootstrap <- array(0, c(n_query, 2L, n_boot))
  delta <- numeric(n_query)
  ess <- if (!is.null(prepared$conditional)) matrix(NA_real_, n_query, 2L) else NULL
  bw_ratio <- if (!is.null(prepared$conditional)) matrix(NA_real_, n_query, 2L) else NULL
  log_dens <- if (!is.null(prepared$conditional)) matrix(NA_real_, n_query, 2L) else NULL
  for (row in seq_len(n_query)) {
    first <- second <- background
    first[[1L]][] <- query[[node$variables[1L]]][row]
    second[[2L]][] <- query[[node$variables[2L]]][row]
    mixed_first <- .fesm_explain_native_predict(node$model, first, prepared$scale)
    mixed_second <- .fesm_explain_native_predict(node$model, second, prepared$scale)
    # Each mixed prediction vector is evaluated once, then reused by every draw.
    first_weights <- second_weights <- weights
    if (!is.null(prepared$conditional)) {
      first_support <- .fesm_explain_support(prepared, node$variables[1L], query[[node$variables[1L]]][row])
      second_support <- .fesm_explain_support(prepared, node$variables[2L], query[[node$variables[2L]]][row])
      first_weights <- first_support$weights
      second_weights <- second_support$weights
      ess[row, ] <- c(first_support$ess[1L], second_support$ess[1L])
      bw_ratio[row, ] <- c(first_support$cond_bandwidth_ratio, second_support$cond_bandwidth_ratio)
      log_dens[row, ] <- c(first_support$cond_log_density, second_support$cond_log_density)
    }
    e1 <- as.numeric(crossprod(first_weights, mixed_first))
    e2 <- as.numeric(crossprod(second_weights, mixed_second))
    first_phi <- 0.5 * ((e1 - baseline) + (prediction[row] - e2))
    second_phi <- 0.5 * ((e2 - baseline) + (prediction[row] - e1))
    shapley[row, ] <- c(first_phi[1L], second_phi[1L])
    delta[row] <- prediction[row] - e1[1L] - e2[1L] + baseline[1L]
    if (n_boot) {
      bootstrap[row, 1L, ] <- first_phi[-1L]
      bootstrap[row, 2L, ] <- second_phi[-1L]
    }
  }
  list(baseline = baseline[1L], pred = prediction, shapley = shapley,
       interactions = if (interactions) delta else NULL, bootstrap_shapley = bootstrap,
       ess = ess, cond_bandwidth_ratio = bw_ratio, cond_log_density = log_dens)
}

# Mixed consensus needs common background draws before member uncertainties
# are combined. Evaluate each RF query/mixed vector once through the public API.
.fesm_explain_rf_bootstrap <- function(node, prepared, query, n_threads) {
  bundle <- node$object
  n_boot <- ncol(prepared$counts)
  draw_weights <- sweep(prepared$counts, 2L, colSums(prepared$counts), "/")
  output <- array(0, c(nrow(query), length(prepared$vars), n_boot))
  pair_weights <- as.numeric(bundle$weights) / max(bundle$weights)
  pair_weights <- pair_weights / sum(pair_weights)
  for (index in seq_along(bundle$models)) {
    model <- bundle$models[[index]]
    variables <- model$var_names
    columns <- match(variables, prepared$vars)
    background <- prepared$background[, variables, drop = FALSE]
    predict_pair <- function(data) as.numeric(bivrfexact::predict_biv_rf(model,
      newdata = data, positive_class = bundle$positive_class, n_threads = n_threads))
    prediction <- predict_pair(query[, variables, drop = FALSE])
    baseline <- node$bootstrap_baselines[[index]]
    for (row in seq_len(nrow(query))) {
      first <- second <- background
      first[[1L]][] <- query[[variables[1L]]][row]
      second[[2L]][] <- query[[variables[2L]]][row]
      first_weights <- second_weights <- draw_weights
      if (!is.null(prepared$conditional)) {
        first_weights <- .fesm_explain_support(prepared, variables[1L], query[[variables[1L]]][row])$weights[, -1L, drop = FALSE]
        second_weights <- .fesm_explain_support(prepared, variables[2L], query[[variables[2L]]][row])$weights[, -1L, drop = FALSE]
      }
      e1 <- as.numeric(crossprod(first_weights, predict_pair(first)))
      e2 <- as.numeric(crossprod(second_weights, predict_pair(second)))
      output[row, columns[1L], ] <- output[row, columns[1L], ] + pair_weights[index] *
        0.5 * ((e1 - baseline) + (prediction[row] - e2))
      output[row, columns[2L], ] <- output[row, columns[2L], ] + pair_weights[index] *
        0.5 * ((e2 - baseline) + (prediction[row] - e1))
    }
  }
  output
}

.fesm_explain_block <- function(prepared, query, interactions, n_threads) {
  variables <- prepared$vars
  count <- length(variables)
  n_query <- nrow(query)
  n_boot <- ncol(prepared$counts)
  valid <- stats::complete.cases(query)
  if (!any(valid)) {
    prototype <- .fesm_explain_block(prepared, prepared$background[1L, , drop = FALSE],
      interactions, n_threads)
    prototype$shapley <- matrix(NA_real_, n_query, count, dimnames = list(NULL, variables))
    prototype$pred <- rep(NA_real_, n_query)
    if (!is.null(prepared$conditional)) {
      prototype$ess <- prototype$shapley
      prototype$cond_bandwidth_ratio <- prototype$shapley
      prototype$cond_log_density <- prototype$shapley
    }
    prototype$bootstrap_shapley <- array(NA_real_, c(n_query, count, n_boot))
    if (interactions) prototype$interactions <- matrix(NA_real_, n_query,
      ncol(prototype$interactions), dimnames = list(NULL, colnames(prototype$interactions)))
    return(prototype)
  }
  selected <- query[valid, , drop = FALSE]
  shapley <- matrix(0, n_query, count, dimnames = list(NULL, variables))
  prediction <- numeric(n_query)
  ess <- if (!is.null(prepared$conditional)) matrix(Inf, n_query, count, dimnames = list(NULL, variables)) else NULL
  bw_ratio <- if (!is.null(prepared$conditional)) matrix(-Inf, n_query, count, dimnames = list(NULL, variables)) else NULL
  log_dens <- if (!is.null(prepared$conditional)) matrix(Inf, n_query, count, dimnames = list(NULL, variables)) else NULL
  bootstrap <- array(0, c(n_query, count, n_boot))
  baseline <- 0
  pair_results <- list()
  for (node in prepared$nodes) {
    if (node$engine == "rf") {
      arguments <- list(object = node$object, background = prepared$background,
        newdata = selected, background_weights = prepared$weights,
        return_interactions = interactions, n_threads = n_threads)
      if (!is.null(prepared$conditional)) arguments <- c(arguments,
        list(type = "conditional"), prepared$conditional)
      raw <- do.call(bivrfexact::bivrf_shapley, arguments)
      columns <- match(colnames(raw$shapley), variables)
      if (n_boot) {
        all_draws <- .fesm_explain_rf_bootstrap(node, prepared, selected, n_threads)
        raw$bootstrap_shapley <- all_draws[, columns, , drop = FALSE]
      }
      if (interactions) colnames(raw$interactions) <- paste0(node$prefix, colnames(raw$interactions))
    } else {
      columns <- match(node$variables, variables)
      raw <- if (node$engine == "cpp") {
        if (is.null(prepared$conditional)) {
          fesm_query_shapley_cpp(node$pointer,
            as.matrix(selected[, node$variables, drop = FALSE]), interactions, n_threads)
        } else {
          config <- prepared$conditional
          fesm_query_conditional_cpp(node$pointer,
            as.matrix(selected[, node$variables, drop = FALSE]), interactions,
            config$k_min, config$k_nn, config$cond_method == "knn", n_threads)
        }
      } else .fesm_explain_native_block(node, prepared, selected, interactions)
      if (interactions) raw$interactions <- matrix(raw$interactions, nrow(selected), 1L,
        dimnames = list(NULL, node$name))
    }
    coefficient <- node$coefficient
    if (!is.null(ess) && coefficient > 0) {
      ess[valid, columns] <- pmin(ess[valid, columns, drop = FALSE], raw$ess, na.rm = TRUE)
      bw_ratio[valid, columns] <- pmax(bw_ratio[valid, columns, drop = FALSE], raw$cond_bandwidth_ratio, na.rm = TRUE)
      log_dens[valid, columns] <- pmin(log_dens[valid, columns, drop = FALSE], raw$cond_log_density, na.rm = TRUE)
    }
    baseline <- baseline + coefficient * raw$baseline
    prediction[valid] <- prediction[valid] + coefficient * as.numeric(raw$pred)
    shapley[valid, columns] <- shapley[valid, columns, drop = FALSE] + coefficient * raw$shapley
    if (n_boot) {
      for (replicate in seq_len(n_boot)) {
        bootstrap[valid, columns, replicate] <- matrix(bootstrap[valid, columns, replicate],
          nrow(selected), length(columns)) + coefficient *
          matrix(raw$bootstrap_shapley[, , replicate], nrow(selected), length(columns))
      }
    }
    if (interactions) {
      value <- matrix(NA_real_, n_query, ncol(raw$interactions),
        dimnames = list(NULL, colnames(raw$interactions)))
      value[valid, ] <- coefficient * raw$interactions
      pair_results[[length(pair_results) + 1L]] <- value
    }
  }
  shapley[!valid, ] <- NA_real_
  prediction[!valid] <- NA_real_
  if (n_boot) bootstrap[!valid, , ] <- NA_real_
  if (!is.null(ess)) {
    ess[!valid, ] <- NA_real_
    ess[!is.finite(ess)] <- NA_real_
    bw_ratio[!valid, ] <- NA_real_
    bw_ratio[bw_ratio == -Inf] <- NA_real_
    log_dens[!valid, ] <- NA_real_
    log_dens[log_dens == Inf] <- NA_real_
  }
  list(shapley = shapley, pred = prediction, baseline = baseline,
       interactions = if (interactions) do.call(cbind, pair_results) else NULL,
       bootstrap_shapley = bootstrap, ess = ess,
       cond_bandwidth_ratio = bw_ratio, cond_log_density = log_dens)
}

.fesm_explain_intervals <- function(draws, ci_level) {
  output <- matrix(NA_real_, nrow(draws), 3L,
    dimnames = list(NULL, c("se", "ci_lo", "ci_hi")))
  probabilities <- c((1 - ci_level) / 2, (1 + ci_level) / 2)
  for (row in seq_len(nrow(draws))) {
    values <- draws[row, ]
    if (all(is.finite(values))) output[row, ] <- c(stats::sd(values),
      stats::quantile(values, probabilities, type = 7L, names = FALSE))
  }
  output
}

.fesm_explain_accumulator <- function(variables, n_boot) {
  list(absolute = stats::setNames(numeric(length(variables)), variables),
    signed = stats::setNames(numeric(length(variables)), variables), count = 0L,
    boot_absolute = matrix(0, length(variables), n_boot),
    boot_signed = matrix(0, length(variables), n_boot), max_efficiency_err = 0)
}

.fesm_explain_accumulate <- function(accumulator, raw) {
  valid <- is.finite(raw$pred)
  if (any(valid)) {
    accumulator$absolute <- accumulator$absolute + colSums(abs(raw$shapley[valid, , drop = FALSE]))
    accumulator$signed <- accumulator$signed + colSums(raw$shapley[valid, , drop = FALSE])
    accumulator$count <- accumulator$count + sum(valid)
    accumulator$max_efficiency_err <- max(accumulator$max_efficiency_err,
      abs(raw$baseline + rowSums(raw$shapley[valid, , drop = FALSE]) - raw$pred[valid]))
    for (replicate in seq_len(ncol(accumulator$boot_absolute))) {
      values <- matrix(raw$bootstrap_shapley[valid, , replicate], sum(valid), ncol(raw$shapley))
      accumulator$boot_absolute[, replicate] <- accumulator$boot_absolute[, replicate] + colSums(abs(values))
      accumulator$boot_signed[, replicate] <- accumulator$boot_signed[, replicate] + colSums(values)
    }
  }
  accumulator
}

.fesm_explain_global <- function(accumulator, ci_level) {
  denominator <- if (accumulator$count > 0) accumulator$count else NA_real_
  result <- data.frame(predictor = names(accumulator$absolute),
    mean_abs_shap = unname(accumulator$absolute) / denominator,
    mean_shap = unname(accumulator$signed) / denominator)
  if (ncol(accumulator$boot_absolute)) {
    for (name in c("absolute", "signed")) {
      intervals <- .fesm_explain_intervals(accumulator[[paste0("boot_", name)]] / denominator, ci_level)
      prefix <- if (name == "absolute") "mean_abs_shap" else "mean_shap"
      for (column in colnames(intervals)) result[[paste0(prefix, "_", column)]] <- intervals[, column]
    }
  }
  result <- result[order(-result$mean_abs_shap), , drop = FALSE]
  rownames(result) <- NULL
  result
}

.fesm_explain_local_extra <- function(raw, ci_level) {
  n_query <- nrow(raw$shapley)
  n_variable <- ncol(raw$shapley)
  n_boot <- dim(raw$bootstrap_shapley)[3L]
  cond_fields <- if (is.null(raw$ess)) {
    list()
  } else {
    list(ess = raw$ess, cond_bandwidth_ratio = raw$cond_bandwidth_ratio,
         cond_log_density = raw$cond_log_density)
  }
  if (!n_boot) return(cond_fields)
  intervals <- .fesm_explain_intervals(matrix(raw$bootstrap_shapley,
    n_query * n_variable, n_boot), ci_level)
  result <- lapply(seq_len(3L), function(column) matrix(intervals[, column],
    n_query, n_variable, dimnames = list(NULL, colnames(raw$shapley))))
  names(result) <- c("shapley_se", "shapley_ci_lo", "shapley_ci_hi")
  c(result, cond_fields)
}
.fesm_explain_support <- function(prepared, variable, value) {
  config <- prepared$conditional
  fesm_query_conditional_axis_cpp(prepared$axes[[variable]], as.numeric(value),
    config$k_min, config$k_nn, config$cond_method == "knn")
}

.fesm_explain_conditional_config <- function(type, cond_method, bw_mult, k_min, k_nn, n_bg) {
  if (!is.numeric(bw_mult) || length(bw_mult) != 1L || !is.finite(bw_mult) || bw_mult <= 0) {
    stop("`bw_mult` must be positive finite.", call. = FALSE)
  }
  default <- min(n_bg, max(15L, ceiling(0.02 * n_bg)))
  neighbours <- lapply(list(k_min, k_nn), function(value) {
    if (is.null(value)) return(as.integer(default))
    if (!.fesm_explain_integer(value, 1L)) stop("Neighbour counts must be positive integers.", call. = FALSE)
    as.integer(min(value, n_bg))
  })
  if (type == "interventional") return(NULL)
  list(cond_method = cond_method, bw_mult = bw_mult,
    k_min = neighbours[[1L]], k_nn = neighbours[[2L]])
}
