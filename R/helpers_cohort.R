##============================================================================##
# 1. Retain the declared hypotheses, including failures and absent rows ----
##============================================================================##

.cohort_fields <- c("species", "design", "algorithm", "test", "variable")

# Length prefixes separate identifiers even when labels contain punctuation.
.cohort_key <- function(x) {
  parts <- lapply(x, function(v) paste0(nchar(v), ":", v))
  do.call(paste, c(unname(parts), sep = "|"))
}

.cohort_id <- function(value) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(trimws(value))) {
    stop("Supply non-empty species and design_id strings.", call. = FALSE)
  }
  value
}

#' Adjust prespecified hypothesis families across taxa
#'
#' @param plan Data frame with one row per planned hypothesis. Character columns
#'   `species`, `design`, `algorithm`, `test` and `variable` identify each row.
#'   Use distinct design IDs for different sampling or analysis protocols.
#'   For `null` tests, variable is the metric. For `mean` and `breadth` it is
#'   the predictor. Use `all` for `permanova`.
#' @param components One raw component table or a list of tables from
#'   [esm_null_models()] or [esm_niche_signal()]. Supply `p_high` for nulls
#'   and `p_value` for niche tests. Combine raw shards once against the full plan.
#' @return Plan rows with family IDs, raw and BH-adjusted probabilities, status
#'   and planned, evaluable and failed counts. Absent tests stay in the denominator.
#'   A single submitted taxon in a family gives no across-taxon adjustment.
#' @details Lifecycle: experimental (added in v2.4.0).
#' @examples
#' plan <- data.frame(
#'   species = c("a", "b"), design = "survey", algorithm = "rf",
#'   test = "null", variable = "AUC"
#' )
#' esm_cohort_bh(plan, transform(plan, p_high = c(.01, .08)))
#' @export
esm_cohort_bh <- function(plan, components) {
  validate <- function(x) {
    if (!is.data.frame(x) || !all(.cohort_fields %in% names(x)) || anyDuplicated(names(x))) {
      stop("Missing or repeated hypothesis columns.", call. = FALSE)
    }
    id <- x[.cohort_fields]
    if (!all(vapply(id, is.character, logical(1))) || anyNA(id) ||
        any(!nzchar(trimws(unlist(id, use.names = FALSE)))) ||
        any(!id$test %in% c("null", "mean", "breadth", "permanova")) ||
        any(id$test == "permanova" & id$variable != "all")) {
      stop("Invalid hypothesis identifiers.", call. = FALSE)
    }
    if (anyDuplicated(id)) stop("Found duplicate hypotheses.", call. = FALSE)
    id
  }
  out <- validate(plan)
  if (!nrow(out)) stop("Empty plan.", call. = FALSE)
  if (is.data.frame(components)) components <- list(components)
  if (!is.list(components)) stop("Expected raw component tables.", call. = FALSE)
  keys <- .cohort_key(out)
  out$family_id <- .cohort_key(out[.cohort_fields[-1]])
  out$p_raw <- NA_real_
  out$status <- "missing"
  for (part in components) {
    id <- validate(part)
    if (any(grepl("^p_(adj|bh)|_bh$", names(part)))) {
      stop("Cannot pool adjusted shards.", call. = FALSE)
    }
    rows <- match(.cohort_key(id), keys)
    if (anyNA(rows)) stop("Found undeclared hypotheses.", call. = FALSE)
    if (any(out$status[rows] != "missing")) stop("Found duplicate members.", call. = FALSE)
    for (field in c("p_high", "p_value")) {
      take <- (id$test == "null") == (field == "p_high")
      if (!any(take)) next
      p <- part[[field]][take]
      if (!is.numeric(p) || any(is.nan(p)) || any(p < 0 | p > 1, na.rm = TRUE)) {
        stop("Invalid or absent raw probabilities in ", field, ".", call. = FALSE)
      }
      out$p_raw[rows[take]] <- p
      out$status[rows[take]] <- ifelse(is.na(p), "failed", "evaluated")
    }
  }
  out$n_planned <- out$n_evaluable <- out$n_failed <- 0L
  out$p_bh_across <- NA_real_
  for (idx in split(seq_len(nrow(out)), out$family_id)) {
    ok <- idx[is.finite(out$p_raw[idx])]
    out$n_planned[idx] <- length(idx)
    out$n_evaluable[idx] <- length(ok)
    out$n_failed[idx] <- length(idx) - length(ok)
    if (length(ok) && sum(out$status[idx] != "missing") > 1L) {
      out$p_bh_across[ok] <- stats::p.adjust(out$p_raw[ok], "BH", n = length(idx))
    }
  }
  meta <- .fesm_make_meta("esm_cohort_bh")
  meta$timestamp_utc <- NA_character_
  attr(out, "esmverse_meta") <- meta
  out
}

##============================================================================##
# 2. Collect raw null results before any across-taxon adjustment ----
##============================================================================##

# Count failed draws as extreme, using the same inclusive tails as esm_null_study.
.null_components <- function(result, species, design_id, metric = NULL) {
  if (length(result$by_algorithm)) {
    parts <- lapply(result$by_algorithm, .null_components, species, design_id, metric)
    return(do.call(rbind, parts))
  }
  info <- result$provenance
  tab <- result$summary
  if (!is.null(metric)) tab <- tab[tab$metric == metric, , drop = FALSE]
  high <- vapply(seq_len(nrow(tab)), function(i) {
    values <- result$null_dist[[tab$metric[i]]]
    values <- values[is.finite(values)]
    obs <- tab$observed[i]
    if (!length(values) || !is.finite(obs)) return(NA_real_)
    hits <- if (tab$metric[i] == "OR10") values <= obs + 1e-12 else values >= obs - 1e-12
    (1 + sum(hits) + tab$n_failed[i]) / (1 + tab$n_requested[i])
  }, numeric(1))
  design <- paste(design_id, info$method, info$partition_mode, info$null_pool,
                  info$model_scope %||% "esm", info$fold_method, sep = "/")
  data.frame(species = species, design = design, algorithm = paste(info$algorithm, collapse = "+"),
             test = "null", variable = tab$metric, p_value = tab$p_value, p_high = high)
}
