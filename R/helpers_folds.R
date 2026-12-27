# Bind records in order, including environmental strata and spatial support.
# Serialise values rather than external pointers to allow reuse after readRDS.
.fold_validation <- function(dataset, folds) {
  records <- list(
    dataset$y, dataset$coords, dataset$env_data, dataset$pa_table,
    dataset$n_pres, dataset$n_pa_per_rep, dataset$n_replicates,
    dataset$record_id, dataset$cell_id, dataset$provenance
  )
  if (identical(folds$method_requested, "knndm") && is.null(folds$provenance$pred_coords)) {
    records$domain <- .study_settings(dataset$accessible_area)
  }
  design <- folds[c("method_requested", "method_used", "branched_small_n",
                    "n_splits", "n_replicates", "provenance", "block_grid")]
  list(
    records = .study_hash(records),
    design = .study_hash(design),
    membership = .study_hash(list(folds$calib_list, folds$state_list))
  )
}

# The fold seed belongs to the design. Model and simulation seeds are independent.
.resolve_folds <- function(dataset, folds, precomputed_folds) {
  if (is.null(precomputed_folds)) return(folds)
  if (!is.null(folds)) stop("Cannot supply both folds and precomputed_folds.", call. = FALSE)
  f <- precomputed_folds
  if (!inherits(f, "esm_folds") || !is.list(f$validation) || !length(f$validation)) {
    stop("Missing fold validation evidence. Rebuild with esm_make_folds().", call. = FALSE)
  }
  current <- .fold_validation(dataset, f)
  for (field in names(current)) {
    if (!identical(current[[field]], f$validation[[field]])) {
      stop("Precomputed fold ", field, " mismatch.", call. = FALSE)
    }
  }
  f
}

# A refit callback must build new assignments for the simulated records.
.null_rebuild_folds <- function(payload, dataset, seed) {
  f <- payload$fold_builder(dataset, seed)
  if (isTRUE(payload$validate_folds)) {
    f <- .resolve_folds(dataset, NULL, f)
    if (!identical(f$provenance$seed, as.integer(seed))) stop("Unexpected refit fold seed.")
  }
  f
}

#' Run a null test or a named multi-species null study
#'
#' @param dataset One observed dataset for [esm_null_test()].
#' @param ... Additional arguments passed to the selected function.
#' @param species_inputs Named inputs for [esm_null_study()]. Supply validated
#'   folds separately in each input as `precomputed_folds`.
#' @param cohort_bh Collect raw components for [esm_cohort_bh()]. The named
#'   study declares its full set of taxa and primary metric. For a split study
#'   use only raw components with the complete external plan.
#' @param species Taxon ID for a single test when collecting components.
#' @param design_id Prespecified analysis identifier. Distinguish different
#'   designs, including any method-specific settings and fold policies.
#' @return An `esm_null_test` or `esm_null_study` result. With `cohort_bh`,
#'   `components` holds raw probabilities. Multi-taxon studies also return
#'   `across_taxa` with BH adjustment of conservative `p_high`.
#' @details Lifecycle: experimental (added in v2.4.0).
#' @examples
#' names(formals(esm_null_models))
#' @export
esm_null_models <- function(dataset = NULL, ..., species_inputs = NULL, cohort_bh = FALSE,
                            species = NULL, design_id = NULL) {
  if (is.null(dataset) == is.null(species_inputs)) {
    stop("Supply exactly one of dataset and species_inputs.", call. = FALSE)
  }
  if (!is.logical(cohort_bh) || length(cohort_bh) != 1L || is.na(cohort_bh)) {
    stop("cohort_bh must be TRUE or FALSE.", call. = FALSE)
  }
  if (cohort_bh) .cohort_id(design_id)
  if (!is.null(dataset)) {
    if (cohort_bh) .cohort_id(species)
    result <- esm_null_test(dataset, ...)
    if (cohort_bh) result$components <- .null_components(result, species, design_id)
    return(result)
  }
  taxa <- names(species_inputs)
  result <- esm_null_study(species_inputs, ...)
  if (cohort_bh) {
    parts <- lapply(taxa, function(id) {
      .null_components(result$species_results[[id]], id, design_id, result$provenance$primary_metric)
    })
    raw <- do.call(rbind, parts)
    stopifnot(identical(raw$p_high, result$summary$p_high), setequal(raw$species, taxa))
    result$components <- raw
    if (length(taxa) > 1L) result$across_taxa <- esm_cohort_bh(raw[.cohort_fields], raw)
  }
  result
}
