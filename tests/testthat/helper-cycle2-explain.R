cycle2_explain_fixture <- function(algorithm = "glm", factor_pair = FALSE) {
  package <- switch(algorithm, rf = "ranger", gam = "mgcv", ann = "nnet", gbm = "gbm",
    maxnet = "maxnet", mars = "earth", svm = "kernlab", NULL)
  if (!is.null(package)) testthat::skip_if_not_installed(package)
  set.seed(120404L)
  data <- data.frame(v1 = rnorm(84L), v2 = rnorm(84L), v3 = rnorm(84L))
  if (factor_pair) data$v3 <- factor(rep(c("a", "b", "c"), length.out = nrow(data)))
  response <- rbinom(nrow(data), 1L, plogis(0.7 * data$v1 - 0.4 * data$v2))
  dataset <- structure(list(env_data = data,
    coords = data.frame(x = seq_len(nrow(data)), y = rep(0, nrow(data))),
    y = response, pa_table = matrix(TRUE, nrow(data), 1L, dimnames = list(NULL, "PA1")),
    n_pres = sum(response == 1L), n_pa_per_rep = sum(response == 0L), n_replicates = 1L,
    provenance = list(synthetic = TRUE)), class = "esm_dataset")
  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L, seed = 120404L)
  arguments <- switch(algorithm, glm = list(poly = 1L, inter = FALSE),
    gam = list(k = 3L), ann = list(size = 2L, maxit = 40L),
    gbm = list(n_trees = 12L, n_minobsinnode = 2L, bag_fraction = 1),
    maxnet = list(classes = "l"), mars = list(degree = 1L, nprune = 3L),
    svm = list(C = 1, sigma = 0.1), list())
  fit <- esm_fit(dataset, folds = folds, algorithm = algorithm, algo_args = arguments,
    weighting = "equal", num_trees = 12L, cv_num_trees = 8L,
    keep_raw_models = TRUE, seed = 120404L)
  list(fit = fit, background = data[1:21, ], query = data[31:35, ])
}

cycle2_support_weights <- function(values, query, weights, method, k, bandwidth) {
  weights <- weights / sum(weights)
  if (is.factor(values)) {
    kernel <- as.numeric(values == query)
    if (!any(kernel > 0)) return(list(weights = weights, ess = 0))
  } else {
    distance <- abs(values - query)
    nearest <- order(distance, values, seq_along(values))
    if (method == "knn") {
      kernel <- as.numeric(seq_along(values) %in% nearest[seq_len(k)])
    } else {
      centre <- sum(weights * values)
      variance <- sum(weights * (values - centre)^2) / (1 - sum(weights^2))
      h <- max(bandwidth * 1.06 * sqrt(variance) * sum(weights^2)^0.2, distance[nearest[k]])
      kernel <- if (h == 0) as.numeric(distance == 0) else
        exp(-0.5 * (distance / h)^2) * (distance <= 4 * h)
    }
  }
  mass <- weights * kernel
  mass <- mass / sum(mass)
  list(weights = mass, ess = 1 / sum(mass^2))
}

cycle2_conditional_pair_oracle <- function(fit, background, query, weights, method, k, bandwidth) {
  variables <- fit$vars
  result <- matrix(0, nrow(query), length(variables), dimnames = list(NULL, variables))
  ess <- matrix(Inf, nrow(query), length(variables), dimnames = list(NULL, variables))
  pair_weights <- fit$bundle$weights / sum(fit$bundle$weights)
  for (slot in seq_len(fit$bundle$n_models)) {
    pair <- if (fit$algorithm == "rf") fit$bundle$models[[slot]]$var_names else
      c(fit$bundle$var1[slot], fit$bundle$var2[slot])
    isolated <- fit
    isolated$bundle$weights <- as.numeric(seq_along(pair_weights) == slot)
    if (fit$algorithm != "rf" && fit$bundle$n_native_fb == 0L) {
      isolated$bundle$cpp_payload$weights <- isolated$bundle$weights[isolated$bundle$cpp_payload$slot_idx]
    }
    evaluate <- function(data) as.numeric(fastesm:::.fesm_predict_any_chunk(isolated, data))
    baseline <- sum(weights * evaluate(background)) / sum(weights)
    for (row in seq_len(nrow(query))) {
      means <- support <- numeric(2L)
      for (axis in seq_len(2L)) {
        conditional <- cycle2_support_weights(background[[pair[axis]]], query[[pair[axis]]][row],
          weights, method, k, bandwidth)
        mixed <- background
        mixed[[pair[axis]]][] <- query[[pair[axis]]][row]
        means[axis] <- sum(conditional$weights * evaluate(mixed))
        support[axis] <- conditional$ess
      }
      prediction <- evaluate(query[row, , drop = FALSE])
      values <- c(means[1L] - baseline + prediction - means[2L],
        means[2L] - baseline + prediction - means[1L]) / 2
      result[row, pair] <- result[row, pair] + pair_weights[slot] * values
      ess[row, pair] <- pmin(ess[row, pair], support)
    }
  }
  list(shapley = result, ess = ess)
}
cycle2_esm_ale_oracle <- function(prediction, background, weights, edges, order = 1L, axis = 1L) {
  weights <- weights / sum(weights)
  bins <- lapply(seq_len(2L), function(j) pmax(1L,
    findInterval(background[[j]], edges[[j]], left.open = TRUE)))
  if (order == 1L) {
    local <- mass <- numeric(length(edges[[axis]]) - 1L)
    for (bin in seq_along(local)) {
      rows <- which(bins[[axis]] == bin)
      lower <- upper <- background[rows, , drop = FALSE]
      lower[[axis]] <- edges[[axis]][bin]
      upper[[axis]] <- edges[[axis]][bin + 1L]
      mass[bin] <- sum(weights[rows])
      local[bin] <- sum(weights[rows] * (prediction(upper) - prediction(lower))) / mass[bin]
    }
    accumulated <- c(0, cumsum(local))
    centre <- sum(mass * (head(accumulated, -1L) + tail(accumulated, -1L)) / 2)
    return(accumulated - centre)
  }
  size <- lengths(edges) - 1L
  local <- mass <- matrix(0, size[1L], size[2L])
  for (first in seq_len(size[1L])) for (second in seq_len(size[2L])) {
    rows <- which(bins[[1L]] == first & bins[[2L]] == second)
    mass[first, second] <- sum(weights[rows])
    if (!length(rows)) { local[first, second] <- NA_real_; next }
    corner <- expand.grid(x1 = edges[[1L]][first + 0:1], x2 = edges[[2L]][second + 0:1])
    names(corner) <- names(background)
    values <- prediction(corner)
    local[first, second] <- values[4L] - values[3L] - values[2L] + values[1L]
  }
  occupied <- which(mass > 0, arr.ind = TRUE)
  middle <- lapply(edges, function(z) (head(z, -1L) + tail(z, -1L)) / 2)
  span <- vapply(edges, function(z) diff(range(z)), numeric(1))
  for (cell in which(is.na(local))) {
    index <- arrayInd(cell, dim(local))
    distance <- ((middle[[1L]][occupied[, 1L]] - middle[[1L]][index[1L]]) / span[1L]) ^ 2 +
      ((middle[[2L]][occupied[, 2L]] - middle[[2L]][index[2L]]) / span[2L]) ^ 2
    local[cell] <- local[occupied[which.min(distance), , drop = FALSE]]
  }
  accumulated <- matrix(0, size[1L] + 1L, size[2L] + 1L)
  for (row in seq_len(size[1L])) for (column in seq_len(size[2L])) {
    accumulated[row + 1L, column + 1L] <- sum(local[seq_len(row), seq_len(column), drop = FALSE])
  }
  first <- second <- numeric()
  for (row in seq_len(size[1L])) {
    difference <- (accumulated[row + 1L, ] - accumulated[row, ])
    first[row] <- sum(mass[row, ] * (head(difference, -1L) + tail(difference, -1L)) / 2) / sum(mass[row, ])
  }
  for (column in seq_len(size[2L])) {
    difference <- (accumulated[, column + 1L] - accumulated[, column])
    second[column] <- sum(mass[, column] * (head(difference, -1L) + tail(difference, -1L)) / 2) / sum(mass[, column])
  }
  pure <- accumulated - outer(c(0, cumsum(first)), rep(1, size[2L] + 1L)) -
    outer(rep(1, size[1L] + 1L), c(0, cumsum(second)))
  midpoint <- (pure[-1L, -1L] + pure[-nrow(pure), -1L] +
                 pure[-1L, -ncol(pure)] + pure[-nrow(pure), -ncol(pure)]) / 4
  pure - sum(mass * midpoint)
}
