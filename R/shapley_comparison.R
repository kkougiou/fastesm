.fesm_shapley_contrast <- function(first, second, from, to, chunk_rows) {
  variables <- if (inherits(first$shapley, "SpatRaster")) names(first$shapley) else colnames(first$shapley)
  importance_first <- first$global_importance$mean_abs_shap[
    match(variables, first$global_importance$predictor)]
  importance_second <- second$global_importance$mean_abs_shap[
    match(variables, second$global_importance$predictor)]
  correlation <- function(method) {
    if (length(variables) < 2L || !all(is.finite(c(importance_first, importance_second))) ||
        length(unique(importance_first)) == 1L || length(unique(importance_second)) == 1L) return(NA_real_)
    stats::cor(importance_first, importance_second, method = method)
  }
  absolute <- stats::setNames(numeric(length(variables)), variables)
  count <- flips <- 0L
  accumulate <- function(left, right) {
    valid <- stats::complete.cases(left) & stats::complete.cases(right)
    if (!any(valid)) return(invisible(NULL))
    left <- left[valid, , drop = FALSE]
    right <- right[valid, , drop = FALSE]
    absolute <<- absolute + colSums(abs(right - left))
    flips <<- flips + sum(max.col(abs(left), ties.method = "first") !=
                           max.col(abs(right), ties.method = "first"))
    count <<- count + nrow(left)
    invisible(NULL)
  }
  if (inherits(first$shapley, "SpatRaster")) {
    left <- first$shapley[[variables]]
    right <- second$shapley[[variables]]
    if (!isTRUE(terra::compareGeom(left, right, stopOnError = FALSE))) {
      stop("Comparison query raster geometries differ.", call. = FALSE)
    }
    terra::readStart(left)
    on.exit(try(terra::readStop(left), silent = TRUE), add = TRUE)
    terra::readStart(right)
    on.exit(try(terra::readStop(right), silent = TRUE), add = TRUE)
    for (row in seq.int(1L, terra::nrow(left), by = chunk_rows)) {
      rows <- min(chunk_rows, terra::nrow(left) - row + 1L)
      accumulate(terra::readValues(left, row = row, nrows = rows, mat = TRUE),
        terra::readValues(right, row = row, nrows = rows, mat = TRUE))
    }
  } else {
    accumulate(first$shapley[, variables, drop = FALSE], second$shapley[, variables, drop = FALSE])
  }
  rank_first <- rank(-importance_first, ties.method = "average", na.last = "keep")
  rank_second <- rank(-importance_second, ties.method = "average", na.last = "keep")
  data.frame(background_from = from, background_to = to, predictor = variables,
    rank_from = rank_first, rank_to = rank_second, rank_shift = rank_second - rank_first,
    mean_abs_delta = unname(absolute) / if (count) count else NA_real_,
    spearman = correlation("spearman"), kendall = correlation("kendall"),
    driver_flip_rate = if (count) flips / count else NA_real_, n_valid = count,
    row.names = NULL)
}

.fesm_shapley_comparison <- function(object, backgrounds, query, weights, arguments) {
  labels <- names(backgrounds)
  if (length(backgrounds) < 2L || is.null(labels) || anyNA(labels) ||
      any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Comparison backgrounds need at least two unique non-empty names.", call. = FALSE)
  }
  if (is.null(query)) query <- backgrounds[[1L]]
  if (is.list(weights) && (is.null(names(weights)) || !setequal(names(weights), labels))) {
    stop("Background weight lists must be named to match the references.", call. = FALSE)
  }
  filename <- arguments$filename
  safe_labels <- gsub("[^A-Za-z0-9._-]", "_", labels)
  if (!is.null(filename) && anyDuplicated(safe_labels)) {
    stop("Background names collide after conversion to output filenames.", call. = FALSE)
  }
  results <- lapply(seq_along(backgrounds), function(index) {
    current <- arguments
    if (!is.null(filename)) {
      extension <- tools::file_ext(filename)
      stem <- if (nzchar(extension)) substr(filename, 1L, nchar(filename) - nchar(extension) - 1L) else filename
      current$filename <- paste0(stem, "_", safe_labels[index], if (nzchar(extension)) paste0(".", extension) else ".tif")
    }
    current_weights <- if (is.list(weights)) weights[[labels[index]]] else weights
    do.call(esm_shapley, c(list(object = object, background = backgrounds[[index]],
      newdata = query, background_weights = current_weights), current))
  })
  names(results) <- labels
  pairs <- utils::combn(seq_along(results), 2L)
  contrasts <- lapply(seq_len(ncol(pairs)), function(index) {
    pair <- pairs[, index]
    .fesm_shapley_contrast(results[[pair[1L]]], results[[pair[2L]]],
      labels[pair[1L]], labels[pair[2L]], arguments$chunk_rows)
  })
  structure(list(by_background = results, contrast = do.call(rbind, contrasts),
    metadata = list(backgrounds = labels, scale = arguments$scale)),
    class = c("esm_shapley_comparison", "esm_shapley"))
}