# Shared weighted finite-bin geometry follows bivrfexact's public ALE contract.
.fesm_ale_edges <- function(values, weights, n_bins) {
  ordering <- order(values)
  values <- values[ordering]
  cumulative <- cumsum(weights[ordering])
  cumulative <- cumulative / cumulative[length(cumulative)]
  probabilities <- seq(0, 1, length.out = n_bins + 1L)
  # Count cumulative weights strictly below each probability, so exact
  # ties still select the first row at or above the quantile threshold.
  positions <- findInterval(probabilities, cumulative, left.open = TRUE) + 1L
  unique(values[positions])
}

.fesm_ale_mass <- function(weights, index, size) {
  # The public entry point filters incomplete rows. Preserve the previous
  # semantics for missing indices and unusual weight classes as well.
  if (anyNA(index) || is.object(weights) || size <= 1L) {
    return(vapply(seq_len(size), function(bin) sum(weights[index == bin]), numeric(1)))
  }
  # A single stable partition retains the original within-bin order for
  # sum(). Out-of-range IDs are omitted, just as in tabulate().
  ids <- seq_len(size)
  group <- structure(match(index, ids), levels = as.character(ids), class = "factor")
  vapply(split(weights, group, drop = FALSE), sum, numeric(1), USE.NAMES = FALSE)
}

.fesm_ale_zero <- function(background, weights, edges, variables) {
  if (length(variables) == 1L) {
    x <- edges[[variables]]
    bins <- pmax(1L, findInterval(background[[variables]], x, left.open = TRUE))
    size <- max(1L, length(x) - 1L)
    return(list(x = x, ale = numeric(length(x)), local_effect = numeric(size),
      bin_weight = .fesm_ale_mass(weights, bins, size),
      bin_count = tabulate(bins, nbins = size), imputed = rep(FALSE, size)))
  }
  x <- edges[variables]
  size <- pmax(1L, lengths(x) - 1L)
  bins <- lapply(variables, function(variable) pmax(1L,
    findInterval(background[[variable]], edges[[variable]], left.open = TRUE)))
  index <- bins[[1L]] + (bins[[2L]] - 1L) * size[1L]
  mass <- .fesm_ale_mass(weights, index, prod(size))
  list(x = unname(x), ale = matrix(0, length(x[[1L]]), length(x[[2L]])),
    local_effect = matrix(0, size[1L], size[2L]), bin_weight = matrix(mass, size[1L], size[2L]),
    bin_count = matrix(tabulate(index, nbins = prod(size)), size[1L], size[2L]),
    imputed = matrix(mass == 0, size[1L], size[2L]))
}

.fesm_ale_transpose <- function(value) {
  value$x <- rev(value$x)
  for (field in c("ale", "local_effect", "bin_weight", "bin_count", "imputed")) value[[field]] <- t(value[[field]])
  if (!is.null(value$imputation_source)) {
    source <- value$imputation_source
    old_rows <- nrow(source)
    mapped <- (source - 1L) %/% old_rows + 1L + ((source - 1L) %% old_rows) * ncol(source)
    value$imputation_source <- t(mapped)
  }
  value
}

.fesm_ale_nodes <- function(schema) {
  nodes <- list()
  for (member in seq_along(schema$fits)) {
    fit <- schema$fits[[member]]
    bundle <- fit$bundle
    if (fit$algorithm == "rf") {
      nodes[[length(nodes) + 1L]] <- list(engine = "rf", bundle = bundle,
        coefficient = schema$weights[member], pairs = lapply(bundle$models, function(model) model$var_names))
      next
    }
    compiled <- .fesm_explain_compiled_models(bundle)
    pair_weights <- as.numeric(bundle$weights) / max(bundle$weights)
    pair_weights <- pair_weights / sum(pair_weights)
    for (slot in seq_len(bundle$n_models)) {
      index <- match(slot, bundle$cpp_payload$slot_idx)
      node <- list(algorithm = fit$algorithm, variables = c(bundle$var1[slot], bundle$var2[slot]),
        coefficient = schema$weights[member] * pair_weights[slot])
      if (!is.na(index)) {
        node$engine <- "cpp"
        node$model <- compiled[[index]]
      } else {
        node$engine <- "native"
        node$model <- bundle$native_payload$models[[match(slot, bundle$native_payload$slot_idx)]]
      }
      nodes[[length(nodes) + 1L]] <- node
    }
  }
  nodes
}

# Delegate once per eligible RF bundle. Never cache across esm_ale() calls.
# The same bundle, background rows and raw reference weights go to bivrf_ale().
.fesm_ale_rf_batch <- function(node, targets, edges, order, data, weights, n_bins,
                               n_threads, budget) {
  axes <- names(edges)
  if (length(targets) < 2L || length(axes) > 2^26 || anyDuplicated(axes) ||
      !inherits(node$bundle, "biv_esm_bundle") ||
      !all(vapply(node$pairs, function(v) is.character(v) && length(v) == 2L &&
        !anyNA(v) && !anyDuplicated(v), logical(1)))) return(NULL)
  active <- axes[lengths(edges) > 1L]
  if (order == 1L) {
    requested <- as.list(intersect(active, unlist(node$pairs, use.names = FALSE)))
  } else {
    requested <- Filter(function(v) all(v %in% active), node$pairs)
  }
  if (length(requested) < 2L) return(NULL)
  # Integer coordinates in the selected schema. Pair IDs are exactly
  # representable for the axis bound above, regardless of separator text.
  id <- function(v) {
    if (!is.character(v) || length(v) != order) return(NA_real_)
    i <- match(v, axes)
    if (anyNA(i) || anyDuplicated(i)) return(NA_real_)
    if (order == 1L) return(as.double(i))
    min(i) + as.double(length(axes)) * (max(i) - 1L)
  }
  wanted <- unique(vapply(requested, id, numeric(1)))
  dest <- vapply(targets, id, numeric(1))
  if (length(wanted) < 2L || anyNA(dest) || anyDuplicated(dest) ||
      !all(wanted %in% dest)) return(NULL)
  # Estimate extra retained surfaces, including boundaries and list overhead.
  size <- 4096 + 64 * (1 + as.double(n_bins))^order
  if (size * length(wanted) + 16 * length(targets) > budget) return(NULL)
  selected <- unique(unlist(requested, use.names = FALSE))
  values <- bivrfexact::bivrf_ale(node$bundle, data, vars = selected, order = order,
    n_bins = n_bins, background_weights = weights, n_threads = n_threads)$effects
  if (length(values) != length(wanted)) return(NULL)
  ids <- vapply(values, function(x) id(x$variables), numeric(1))
  if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, wanted)) return(NULL)
  # NA lookups yield NULL for targets that belong to other ensemble members.
  unname(values[match(dest, ids)])
}

.fesm_ale_native_differences <- function(node, background, bins, order, axis, scale) {
  data <- background[, node$variables, drop = FALSE]
  predict_pair <- function(query) .fesm_explain_native_predict(node$model, query, scale)
  if (order == 1L) {
    position <- pmax(1L, findInterval(data[[axis + 1L]], bins[[axis + 1L]], left.open = TRUE))
    lower <- upper <- data
    lower[[axis + 1L]] <- bins[[axis + 1L]][position]
    upper[[axis + 1L]] <- bins[[axis + 1L]][position + 1L]
    return(predict_pair(upper) - predict_pair(lower))
  }
  dimensions <- lengths(bins) - 1L
  positions <- lapply(seq_len(2L), function(index) pmax(1L,
    findInterval(data[[index]], bins[[index]], left.open = TRUE)))
  cells <- positions[[1L]] + (positions[[2L]] - 1L) * dimensions[1L]
  occupied <- sort(unique(cells))
  row <- (occupied - 1L) %% dimensions[1L] + 1L
  column <- (occupied - 1L) %/% dimensions[1L] + 1L
  corner <- function(dx, dy) {
    query <- data[rep(1L, length(occupied)), , drop = FALSE]
    query[[1L]] <- bins[[1L]][row + dx]
    query[[2L]] <- bins[[2L]][column + dy]
    predict_pair(query)
  }
  result <- rep(NA_real_, prod(dimensions))
  result[occupied] <- corner(1L, 1L) - corner(1L, 0L) - corner(0L, 1L) + corner(0L, 0L)
  result
}

#' Accumulated Local Effects for Small-Model Ensembles
#'
#' Weighted finite-bin main effects and pure pairwise interaction surfaces for all
#' nine algorithms and linear consensus ensembles.
#' @param object An `esm_fit` or linear `esm_ensemble`.
#' @param background Reference `data.frame` or `SpatRaster`. Raster backgrounds
#'   are read in full; complete positive-weight rows define the reference.
#' @param vars Numeric predictor names, or `NULL` for all model predictors.
#'   Categorical partners retain their observed levels in first-order differences.
#'   Categorical axes are rejected because no scientific ordering is specified.
#' @param order `1L` for main effects, `2L` for interactions on modelled pairs.
#' @param n_bins Positive number of weighted quantile intervals. Duplicate edges
#'   collapse; constant axes have zero effects.
#' @param scale Response or link scale, with the same guards as [esm_shapley()].
#' @param background_weights Optional finite non-negative weights aligned to rows
#'   or raster cells.
#' @param n_threads Positive number of OpenMP threads.
#' @param clamp Extrapolation clamping mode (`"none"`, `"univariate"`, or
#'   `"unconstrained"`), matching [esm_project()] so ALE explanations align
#'   with projected model semantics (including disabling `maxnet` internal
#'   feature clamping when `"unconstrained"`).
#' @details Bin edges use the inverse weighted empirical distribution
#'   (`quantile(type = 1)` without weights). Intervals are right-closed, including
#'   the minimum in the first bin. Centring follows ALEPlot's bin-corner averaging
#'   convention. Pure second-order surfaces remove both first-order effects.
#'   Empty two-dimensional bins inherit the local difference of the nearest
#'   occupied range-normalised bin centre; ties use displayed column-major order.
#'   `imputed` and `imputation_source` expose this estimated support explicitly.
#'
#'   Finite differences evaluate bin boundaries and corners, which can leave the
#'   observed data manifold. Exactness refers to this finite-bin estimator, subject
#'   to floating-point arithmetic. RF contributions delegate to
#'   [bivrfexact::bivrf_ale()]; other algorithms use compiled differences and
#'   centring, with native predictions for factor-containing pairs.
#' @return An `esm_ale` list with `order`, `vars`, named `effects` and `metadata`.
#'   Each effect contains `x` (edges), `ale`, `local_effect`, `bin_weight`,
#'   `bin_count`, `imputed` and, for non-constant 2D effects, `imputation_source`.
#'   Matrix rows index the first displayed axis. `plot()` displays 2D bin-corner
#'   averages over the actual quantile rectangles and outlines imputed bins.
#' @references
#' Apley, D. W. & Zhu, J. (2020). Visualizing the effects of predictor
#' variables in black box supervised learning models. *Journal of the Royal
#' Statistical Society Series B: Statistical Methodology*, 82(4), 1059-1086.
#' <https://doi.org/10.1111/rssb.12377>.
#' @export
esm_ale <- function(object, background, vars = NULL, order = 1L, n_bins = 20L,
                    scale = c("response", "link"), background_weights = NULL,
                    n_threads = 1L,
                    clamp = c("none", "univariate", "unconstrained")) {
  scale <- match.arg(scale)
  clamp <- match.arg(clamp)
  schema <- .fesm_explain_object(object, scale, clamp = clamp)
  if (!.fesm_explain_integer(order, 1L) || !order %in% c(1L, 2L)) stop("`order` must be 1L or 2L.", call. = FALSE)
  if (!.fesm_explain_integer(n_bins, 1L) || !.fesm_explain_integer(n_threads, 1L)) {
    stop("`n_bins` and `n_threads` must be positive integers.", call. = FALSE)
  }
  n_threads <- .fesm_resolve_threads(n_threads)
  if (is.null(vars)) vars <- schema$vars
  if (!is.character(vars) || !length(vars) || anyNA(vars) || anyDuplicated(vars) ||
      any(!vars %in% schema$vars)) stop("`vars` must contain unique model predictor names.", call. = FALSE)
  if (order == 2L && length(vars) < 2L) stop("Second-order ALE needs at least two predictors.", call. = FALSE)
  reference <- .fesm_explain_background(background, background_weights, schema)
  data <- .fesm_explain_clamp_df(reference$data, schema)
  if (any(!vapply(data[vars], is.numeric, logical(1)))) stop("ALE axes must be numeric; select numeric predictors with `vars`.", call. = FALSE)
  # Match the public RF delegate's normalisation before selecting quantile edges.
  weights <- reference$weights / max(reference$weights)
  weights <- weights / sum(weights)
  n_bins <- min(as.integer(n_bins), nrow(data))
  edges <- lapply(data[vars], .fesm_ale_edges, weights = weights, n_bins = n_bins)
  nodes <- .fesm_ale_nodes(schema)
  pairs <- unlist(lapply(nodes, function(node) if (node$engine == "rf") node$pairs else list(node$variables)), recursive = FALSE)
  if (order == 1L) {
    targets <- lapply(vars, identity)
    names(targets) <- vars
  } else {
    pairs <- pairs[vapply(pairs, function(pair) all(pair %in% vars), logical(1))]
    if (!length(pairs)) stop("No modelled pair is contained in the selected variables.", call. = FALSE)
    indices <- lapply(pairs, function(pair) sort(match(pair, schema$vars)))
    keys <- vapply(indices, paste, character(1), collapse = ":")
    targets <- lapply(indices[!duplicated(keys)], function(index) schema$vars[index])
    names(targets) <- make.unique(vapply(targets, paste, character(1), collapse = "__"))
  }
  rf <- which(vapply(nodes, function(node) node$engine == "rf", logical(1)))
  for (j in rf) {
    nodes[[j]]$ale_batch <- .fesm_ale_rf_batch(nodes[[j]], targets, edges, order, data,
      reference$weights, n_bins, n_threads, budget = 32 * 1024^2 / length(rf))
  }
  effects <- lapply(seq_along(targets), function(target) {
    selected <- targets[[target]]
    total <- .fesm_ale_zero(data, weights, edges, selected)
    constant <- any(lengths(edges[selected]) < 2L)
    if (!constant) for (node in nodes) {
      if (node$engine == "rf") {
        if (is.null(node$ale_batch)) {
          relevant <- any(vapply(node$pairs, function(pair) all(selected %in% pair), logical(1)))
          if (!relevant) next
          value <- bivrfexact::bivrf_ale(node$bundle, data, vars = selected, order = order,
            n_bins = n_bins, background_weights = reference$weights, n_threads = n_threads)$effects[[1L]]
        } else {
          value <- node$ale_batch[[target]]
          if (is.null(value)) next
        }
        if (order == 2L && !identical(value$variables, selected)) value <- .fesm_ale_transpose(value)
      } else {
        if (!all(selected %in% node$variables)) next
        bins <- lapply(node$variables, function(variable) if (variable %in% selected) edges[[variable]] else c(0, 1))
        axis <- if (order == 1L) match(selected, node$variables) - 1L else 0L
        reverse_axes <- order == 2L && !identical(node$variables, selected)
        first <- as.numeric(data[[node$variables[1L]]])
        second <- as.numeric(data[[node$variables[2L]]])
        if (node$engine == "cpp") {
          value <- fesm_ale_pair_cpp(node$algorithm, node$model, first, second, weights,
            bins[[1L]], bins[[2L]], as.integer(order), as.integer(axis),
            as.integer(n_threads), reverse_axes, scale == "link")
        } else {
          differences <- .fesm_ale_native_differences(node, data, bins, order, axis, scale)
          value <- fesm_ale_differences_cpp(first, second, weights, bins[[1L]], bins[[2L]],
            differences, as.integer(order), as.integer(axis), reverse_axes)
        }
        if (reverse_axes) value <- .fesm_ale_transpose(value)
      }
      total$ale <- total$ale + node$coefficient * value$ale
      total$local_effect <- total$local_effect + node$coefficient * value$local_effect
      total$imputed <- value$imputed
      if (!is.null(value$imputation_source)) total$imputation_source <- value$imputation_source
    }
    total$variables <- selected
    total
  })
  names(effects) <- names(targets)
  out_ale <- structure(list(order = as.integer(order), vars = vars, effects = effects,
    metadata = list(n_bg = nrow(data), background_rows = reference$rows,
      n_models = sum(vapply(schema$fits, function(fit) fit$bundle$n_models, integer(1))),
      n_bins = n_bins, scale = scale, clamp = clamp, algorithm = schema$algorithms,
      centring = "bin_corner_average", empty_bins = "nearest_range_normalised_bin_centre")), class = "esm_ale")
  .fesm_attach_meta(
    out_ale,
    function_name = "esm_ale",
    algorithm     = schema$algorithms,
    engine_used   = paste0("ale_order", as.integer(order)),
    n_threads     = as.integer(n_threads),
    seed          = NA_integer_,
    parity_ref    = "Apley & Zhu (2020) ALE"
  )
}

#' @export
print.esm_ale <- function(x, ...) {
  cat(sprintf("<esm_ale> order %d | %s scale | %d effects | %d background rows\n",
    x$order, x$metadata$scale, length(x$effects), x$metadata$n_bg))
  cat(paste(names(x$effects), collapse = ", "), "\n")
  invisible(x)
}

#' @rdname esm_ale
#' @param x An `esm_ale` result.
#' @param effect Name of one effect to display; defaults to the first.
#' @param base_size Base font size.
#' @param ... Additional arguments reserved for S3 compatibility.
#' @export
plot.esm_ale <- function(x, ..., effect = NULL, base_size = 11) {
  .need_ggplot2()
  if (is.null(effect)) effect <- names(x$effects)[1L]
  if (length(effect) != 1L || !effect %in% names(x$effects)) stop("Unknown ALE effect.", call. = FALSE)
  value <- x$effects[[effect]]
  .data <- ggplot2::.data
  if (x$order == 1L) {
    data <- data.frame(value = value$x, ale = value$ale)
    return(ggplot2::ggplot(data, ggplot2::aes(x = .data[["value"]], y = .data[["ale"]])) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey75") +
      (if (nrow(data) > 1L) ggplot2::geom_line(colour = "#315E77")) +
      ggplot2::geom_point(colour = "#315E77", size = 1.5) +
      ggplot2::labs(x = value$variables, y = paste0("ALE (", x$metadata$scale, ")")) +
      ggplot2::theme_minimal(base_size = base_size))
  }
  if (any(lengths(value$x) < 2L)) stop("A constant axis has no two-dimensional display interval.", call. = FALSE)
  first <- value$x[[1L]]
  second <- value$x[[2L]]
  data <- expand.grid(first = seq_len(length(first) - 1L), second = seq_len(length(second) - 1L))
  data$xmin <- first[data$first]
  data$xmax <- first[data$first + 1L]
  data$ymin <- second[data$second]
  data$ymax <- second[data$second + 1L]
  z <- value$ale
  data$ale <- as.vector((z[-nrow(z), -ncol(z), drop = FALSE] + z[-1L, -ncol(z), drop = FALSE] +
    z[-nrow(z), -1L, drop = FALSE] + z[-1L, -1L, drop = FALSE]) / 4)
  data$imputed <- as.vector(value$imputed)
  ggplot2::ggplot(data, ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]],
    ymin = .data[["ymin"]], ymax = .data[["ymax"]], fill = .data[["ale"]])) +
    ggplot2::geom_rect() +
    ggplot2::geom_rect(data = data[data$imputed, , drop = FALSE], fill = NA, colour = "grey25", linewidth = 0.3) +
    ggplot2::scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 0,
      name = paste0("ALE\n(", x$metadata$scale, ")")) +
    ggplot2::labs(x = value$variables[1L], y = value$variables[2L],
      caption = "Quantile-bin corner averages; outlines mark interpolated empty bins.") +
    ggplot2::theme_minimal(base_size = base_size)
}