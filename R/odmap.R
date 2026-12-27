# Canonical 65-element ODMAP v1.0 schema (Zurell et al., 2020)
.odmap_schema_65 <- function() {
  rows <- list(
    c("Overview",   "Authorship",                               "Study title"),
    c("Overview",   "Authorship",                               "Author names"),
    c("Overview",   "Authorship",                               "Contact"),
    c("Overview",   "Authorship",                               "DOI / reference"),
    c("Overview",   "Model objective",                          "Model objective"),
    c("Overview",   "Model objective",                          "Target output"),
    c("Overview",   "Taxon",                                    "Focal taxon"),
    c("Overview",   "Location",                                 "Location"),
    c("Overview",   "Scale of analysis",                        "Spatial extent"),
    c("Overview",   "Scale of analysis",                        "Spatial resolution"),
    c("Overview",   "Scale of analysis",                        "Temporal extent"),
    c("Overview",   "Scale of analysis",                        "Temporal resolution"),
    c("Overview",   "Scale of analysis",                        "Boundary"),
    c("Overview",   "Biodiversity data overview",               "Observation type"),
    c("Overview",   "Biodiversity data overview",               "Response data type"),
    c("Overview",   "Predictors overview",                      "Predictor types"),
    c("Overview",   "Hypotheses",                               "Hypotheses"),
    c("Overview",   "Assumptions",                              "Model assumptions"),
    c("Overview",   "SDM algorithms",                           "Algorithms"),
    c("Overview",   "SDM algorithms",                           "Model complexity / rationale"),
    c("Overview",   "SDM algorithms",                           "Ensemble / model averaging"),
    c("Overview",   "Software",                                 "Software / packages"),
    c("Overview",   "Software",                                 "Code availability"),
    c("Overview",   "Software",                                 "Data availability"),
    c("Data",       "Biodiversity data",                        "Taxonomy / data sources"),
    c("Data",       "Biodiversity data",                        "Sampling design"),
    c("Data",       "Biodiversity data",                        "Sample size"),
    c("Data",       "Biodiversity data",                        "Data cleaning"),
    c("Data",       "Biodiversity data",                        "Scaling"),
    c("Data",       "Biodiversity data",                        "Background / absence data"),
    c("Data",       "Biodiversity data",                        "Errors and biases"),
    c("Data",       "Predictor variables",                      "Predictor variables"),
    c("Data",       "Predictor variables",                      "Data sources"),
    c("Data",       "Predictor variables",                      "Spatial/temporal resolution & extent"),
    c("Data",       "Predictor variables",                      "Data processing"),
    c("Data",       "Predictor variables",                      "Errors and biases"),
    c("Data",       "Predictor variables",                      "Dimension reduction / collinearity"),
    c("Data",       "Predictor variables",                      "Post-selection augmentation"),
    c("Data",       "Transfer data",                            "Transfer environment"),
    c("Data",       "Transfer data",                            "Scenarios"),
    c("Data",       "Transfer data",                            "Data processing (transfer)"),
    c("Model",      "Variable pre-selection",                   "Variable pre-selection"),
    c("Model",      "Multicollinearity",                        "Multicollinearity"),
    c("Model",      "Model settings",                           "Model settings (fitting)"),
    c("Model",      "Model settings",                           "Model settings (extrapolation)"),
    c("Model",      "Model estimates",                          "Variable importance"),
    c("Model",      "Model estimates",                          "Response curves"),
    c("Model",      "Model estimates",                          "Coefficients / parameters"),
    c("Model",      "Model selection",                          "Model selection"),
    c("Model",      "Model selection",                          "Model averaging / ensemble"),
    c("Model",      "Analysis and correction of non-independence", "Spatial autocorrelation"),
    c("Model",      "Analysis and correction of non-independence", "Non-independence correction"),
    c("Model",      "Threshold selection",                      "Threshold"),
    c("Assessment", "Performance statistics",                   "Performance metrics"),
    c("Assessment", "Performance statistics",                   "Threshold-dependent vs independent"),
    c("Assessment", "Plausibility check",                       "Plausibility / expert evaluation"),
    c("Assessment", "Validation",                               "Validation method"),
    c("Assessment", "Validation",                               "Data partitioning"),
    c("Assessment", "Validation",                               "Retention criterion"),
    c("Assessment", "Validation",                               "Independent evaluation data"),
    c("Prediction", "Prediction output",                        "Prediction unit / type"),
    c("Prediction", "Prediction output",                        "Prediction extent"),
    c("Prediction", "Uncertainty quantification",               "Uncertainty"),
    c("Prediction", "Uncertainty quantification",               "Uncertainty sources"),
    c("Prediction", "Post-processing",                          "Post-processing")
  )
  mat <- do.call(rbind, rows)
  data.frame(
    Section    = mat[, 1L],
    Subsection = mat[, 2L],
    Element    = mat[, 3L],
    Content    = rep("[USER_TO_FILL]", nrow(mat)),
    stringsAsFactors = FALSE
  )
}

# Recursively harvest stage provenance lists into a flat map by stage name
.harvest_provenance <- function(p, acc = list()) {
  if (!is.list(p)) return(acc)
  if (!is.null(p$stage) && is.character(p$stage) && length(p$stage) == 1L) {
    acc[[p$stage]] <- p
  }
  if (!is.null(p$upstream) && is.list(p$upstream)) {
    if (!is.null(p$upstream$stage)) {
      acc <- .harvest_provenance(p$upstream, acc)
    } else {
      for (el in p$upstream) acc <- .harvest_provenance(el, acc)
    }
  }
  acc
}

#' Automatically Extract a 65-Element ODMAP v1.0 Protocol Table
#'
#' Returns all 65 canonical elements of the ODMAP v1.0 reporting protocol
#' (Zurell et al., 2020). The extraction uses the stages recorded in the
#' supplied `fastesm` object. Fields whose status is unknown are marked
#' `"[USER_TO_FILL]"`. Explicit omissions can be recorded as
#' `"[NOT_PERFORMED]"` in `study_meta` or inferred from a recorded setting that
#' disabled the step.
#'
#' @param obj A `fastesm` object (`"esm_study"`, `"esm_projection"`,
#'   `"esm_eval"`, `"esm_fit"`, or `"esm_dataset"`).
#' @param study_meta Optional named list of narrative or study-specific metadata
#'   overrides matching ODMAP element names (e.g., `"Study title"`,
#'   `"Author names"`, `"Contact"`, `"Location"`, `"Hypotheses"`).
#'   Supply the recorded method or omission and its source when documenting a
#'   stage carried out outside the supplied object.
#'   The optional `license` entry records the study licence separately within
#'   "Data availability". An unspecified licence is marked `"[USER_TO_FILL]"`.
#'   In RMM output the corresponding field remains `NULL` until supplied.
#'   A complete base RMM record requires an explicit licence.
#'
#' @param file Optional destination path. `NULL` extracts without writing (for
#'   `format = "rmm"`, returns the populated `RMM` object in memory, or writes
#'   CSV via `rangeModelMetadata::rmmToCSV()` when `file` is supplied).
#' @param format Optional `"data.frame"`, `"csv"`, `"md"`, `"xlsx"`, `"rmm"`,
#'   or `"auto"`. `NULL` infers the format from `file` (or returns the 65-row
#'   ODMAP `data.frame` when `file` is `NULL`). Excel export requires `openxlsx`;
#'   `"rmm"` export requires the suggested package `rangeModelMetadata`
#'   (Merow et al., 2019).
#'
#' @return A 65-row `data.frame` of class `c("esm_odmap", "data.frame")` with
#'   columns `Section`, `Subsection`, `Element`, and `Content`, or (when
#'   `format = "rmm"`) a populated `RMM` object from `rangeModelMetadata`.
#' @references
#' Zurell, D., Franklin, J., König, C., Bouchet, P. J., Dormann, C. F., Elith,
#' J., Fandos, G., Feng, X., Guillera-Arroita, G., Guisan, A., Lahoz-Monfort,
#' J. J., Leitão, P. J., Park, D. S., Peterson, A. T., Rapacciuolo, G.,
#' Schmatz, D. R., Schröder, B., Serra-Diaz, J. M., Thuiller, W., Yates, K. L.,
#' Zimmermann, N. E. & Merow, C. (2020). A standard protocol for reporting
#' species distribution models. *Ecography*, 43(9), 1261-1277.
#' <https://doi.org/10.1111/ecog.04960>. (ODMAP v1.0.)
#'
#' Merow, C., Maitner, B. S., Owens, H. L., Kass, J. M., Enquist, B. J.,
#' Jetz, W. & Guralnick, R. (2019). Species' range model metadata standards:
#' RMMS. *Global Ecology and Biogeography*, 28(12), 1912-1924.
#' <https://doi.org/10.1111/geb.12993>. (R package `rangeModelMetadata`.)
#' @export
esm_extract_odmap <- function(obj, study_meta = list(), file = NULL, format = NULL) {
  if (is.null(file) && !is.null(format)) {
    format <- match.arg(format, c("data.frame", "rmm", "csv", "md", "xlsx", "auto"))
    if (!(format %in% c("data.frame", "rmm"))) {
      stop("`format` requires a destination `file`.", call. = FALSE)
    }
  }
  if (!is.null(file)) {
    if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
      stop("`file` must be one non-empty destination path.", call. = FALSE)
    }
    format <- if (is.null(format)) "auto" else match.arg(format, c("auto", "data.frame", "csv", "md", "xlsx", "rmm"))
  }
  od <- .odmap_schema_65()
  set_el <- function(element, text, subsection = NULL) {
    idx <- if (is.null(subsection)) {
      which(od$Element == element)
    } else {
      which(od$Element == element & od$Subsection == subsection)
    }
    if (length(idx) > 0L && !is.null(text) && length(text) == 1L && !is.na(text) && nzchar(text)) {
      od$Content[idx[1L]] <<- as.character(text)
    }
  }

  # Gather provenance from single object or multi-species study
  pr_map <- list()
  eval_df <- NULL
  grid_meta <- NULL
  n_taxa_tot <- 1L
  n_taxa_pass <- NA_integer_
  sp_names <- character(0)

  if (inherits(obj, "esm_study")) {
    pr_map <- obj$provenance
    eval_df <- obj$eval_summary
    grid_meta <- if (!is.null(obj$cube)) obj$cube$grid else obj$provenance$grid_meta
    sp_names <- names(obj$species_results)
    n_taxa_tot <- length(sp_names)
    if (!is.null(eval_df) && "passed_filter" %in% names(eval_df)) {
      n_taxa_pass <- sum(eval_df$passed_filter, na.rm = TRUE)
    }
    # Merge first successful taxon's detailed stage provenance
    for (sr in obj$species_results) {
      if (is.list(sr) && !is.null(sr$provenance)) {
        sub_m <- .harvest_provenance(sr$provenance)
        for (k in names(sub_m)) if (is.null(pr_map[[k]])) pr_map[[k]] <- sub_m[[k]]
        break
      }
    }
  } else {
    if (!is.null(obj$provenance)) pr_map <- .harvest_provenance(obj$provenance)
    if (inherits(obj, "esm_eval")) eval_df <- obj$metrics
    if (inherits(obj, "esm_projection")) grid_meta <- obj$grid_meta
  }

  p_clean <- pr_map$clean_occurrences
  p_pa    <- pr_map$sample_pseudoabs
  p_vs    <- pr_map$select_predictors
  p_fold  <- pr_map$make_folds
  p_fit   <- pr_map$fit_esm
  p_ens   <- pr_map$fit_esm_ensemble
  p_eval  <- pr_map$evaluate_esm
  p_proj  <- pr_map$project_esm
  dataset_only <- inherits(obj, "esm_dataset")
  if (dataset_only) {
    # A dataset records data preparation. Later procedures require their own
    # output provenance or explicit study metadata.
    p_fold <- p_fit <- p_ens <- p_eval <- p_proj <- NULL
    pr_map <- pr_map[c("clean_occurrences", "sample_pseudoabs", "select_predictors")]
  }

  # Populate technical ODMAP fields automatically from actual recorded provenance
  if (!is.null(p_ens)) {
    set_el("Model objective", sprintf(
      "Multi-algorithm consensus of Ensembles of Small Models (%s; rule='%s').",
      paste(toupper(p_ens$algorithms_retained), collapse = ", "), p_ens$method
    ))
    set_el("Algorithms", sprintf(
      "Multi-algorithm bivariate ESM consensus combining %d algorithm(s): %s (compiled C++17 OpenMP bundles).",
      length(p_ens$algorithms_retained), paste(toupper(p_ens$algorithms_retained), collapse = ", ")
    ))
    set_el("Ensemble / model averaging", sprintf(
      "Second-stage consensus rule='%s' across %s (weighting='%s', min_weight=%g).",
      p_ens$method, paste(toupper(p_ens$algorithms_retained), collapse = ", "),
      p_ens$weighting, p_ens$min_weight
    ))
    set_el("Predictor variables", paste(p_ens$predictors, collapse = ", "))
    set_el("Variable importance",
           "Algorithm-weighted ensemble variable contribution shares (`$var_contrib`) and permutation importance via `esm_varimp_perm()`.")
    set_el("Response curves",
           "Exact marginal 1D/2D partial dependence surfaces recoverable from the compiled multi-algorithm ensemble via `plot(fit, type = 'pdp')` and `plot(fit, type = 'bpdp')`.")
    set_el("Coefficients / parameters", sprintf(
      "Multi-algorithm bivariate ESM consensus (%s; rule='%s'); per-algorithm weights and thresholds stored in `$alg_table`.",
      paste(toupper(p_ens$algorithms_retained), collapse = ", "), p_ens$method
    ))
  } else if (!is.null(p_fit)) {
    set_el("Model objective", "Fit a bivariate Ensemble of Small Models (ESM).")
  }
  set_el("Response data type", "Presence / pseudo-absence.")

  esm_label <- if (!is.null(p_ens)) {
    sprintf("multi-algorithm ESM consensus (%s)", paste(toupper(p_ens$algorithms_retained), collapse = ", "))
  } else if (!is.null(p_fit)) {
    sprintf("%s-ESM", toupper(if (!is.null(p_fit$algorithm)) p_fit$algorithm else "rf"))
  } else {
    "ESM"
  }

  if (!is.null(p_proj)) {
    reg_desc <- paste(vapply(names(p_proj$regimes), function(nm) {
      r <- p_proj$regimes[[nm]]
      sprintf("%s (thr=%.4f on [0,1], Shape<=%s)", nm, r$threshold,
              if (is.finite(r$shape_cutoff)) as.character(r$shape_cutoff) else "Inf")
    }, character(1)), collapse = "; ")
    set_el("Target output", sprintf(
      "Continuous %s suitability (scale=%g) converted to binary presence/absence across %d regime(s): %s; plus range-size change (SRC) and bit-packed binary range cubes.",
      esm_label, p_proj$scale, length(p_proj$regimes), reg_desc
    ))
    set_el("Prediction unit / type", sprintf(
      "Continuous suitability (scale=%g, canonical internal [0,1]) and binary presence/absence across regimes: %s.",
      p_proj$scale, paste(names(p_proj$regimes), collapse = ", ")
    ))
    set_el("Scenarios", sprintf(
      "%d scenario(s) (baseline='%s'): %s.",
      p_proj$n_scenarios, p_proj$baseline, paste(p_proj$scenarios, collapse = ", ")
    ))
    set_el("Transfer environment", sprintf(
      "Input mode='%s', %d valid transfer cells across %d scenario(s), exact chunked streaming (chunk_cells=%d, engine='%s').",
      p_proj$input_mode, p_proj$n_valid_cells, p_proj$n_scenarios, p_proj$chunk_cells, p_proj$engine
    ))
    set_el("Data processing (transfer)",
           "Predictors aligned to calibration names and factor levels; baseline transfer range guardrail checked; unseen categorical levels sanitized to NA suitability and infinite novelty (Shape=Inf).")
    set_el("Prediction extent", sprintf(
      "Reporting masks: %s (%d valid cells).",
      paste(p_proj$reporting_masks, collapse = ", "), p_proj$n_valid_cells
    ))
  } else if (!is.null(p_fit) || !is.null(p_ens)) {
    fit_scale <- obj$prediction_scale
    if (is.null(fit_scale) && !is.null(p_fit$algorithm)) {
      if (p_fit$algorithm == "ppm") fit_scale <- "intensity"
      if (p_fit$algorithm == "qda") {
        fit_scale <- if (identical(p_fit$algo_args$mode, "posterior")) "probability" else "niche_distance"
      }
    }
    output <- switch(fit_scale %||% "probability",
                     intensity = "environmental intensity", niche_distance = "niche distance",
                     probability = "suitability on the canonical [0,1] scale")
    if (!is.null(output)) set_el("Target output", sprintf("Continuous %s %s.", esm_label, output))
  }

  if (length(sp_names) > 0L) {
    set_el("Focal taxon", sprintf(
      "%d modelled taxon/taxa%s (%s).",
      n_taxa_tot,
      if (!is.na(n_taxa_pass)) sprintf(" (%d passed retention filter)", n_taxa_pass) else "",
      paste(utils::head(sp_names, 10L), collapse = ", ")
    ))
  }

  if (!is.null(grid_meta)) {
    ext_s <- if (!is.null(grid_meta$ext)) paste(round(as.numeric(grid_meta$ext), 4), collapse = ", ") else "unspecified"
    mean_area <- if (!is.null(grid_meta$mean_cell_area_km2)) {
      as.numeric(grid_meta$mean_cell_area_km2)[1L]
    } else if (!is.null(grid_meta$cell_area_km2)) {
      mean(as.numeric(grid_meta$cell_area_km2), na.rm = TRUE)
    } else NA_real_
    am_txt <- if (!is.null(grid_meta$area_mode)) sprintf(" [%s]", grid_meta$area_mode) else ""
    set_el("Spatial extent", sprintf("Grid extent [xmin, xmax, ymin, ymax] = [%s]; %d valid cells.", ext_s, length(grid_meta$valid_cells)))
    set_el("Spatial resolution", sprintf("%d x %d grid (mean cell area ~ %.4f km^2%s).",
                                         grid_meta$nrow, grid_meta$ncol, mean_area, am_txt))
    set_el("Spatial/temporal resolution & extent", sprintf("%d x %d cells (~%.4f km^2/cell%s); extent [%s].",
                                                           grid_meta$nrow, grid_meta$ncol, mean_area, am_txt, ext_s))
  }

  if (!is.null(p_pa)) {
    acc_m <- if (!is.null(p_pa$accessible_area$method)) p_pa$accessible_area$method else "full_raster"
    acc_b <- if (!is.null(p_pa$accessible_area$buffer_m) && length(p_pa$accessible_area$buffer_m) == 1L &&
                 is.finite(p_pa$accessible_area$buffer_m)) {
      sprintf(" (buffer=%.0f m)", p_pa$accessible_area$buffer_m)
    } else ""
    set_el("Boundary", sprintf("Accessible area M delineated via '%s'%s.", acc_m, acc_b))
    if (!is.null(p_pa$method) && !is.null(p_pa$n_pa_per_rep)) {
      md_txt <- if (!is.null(p_pa$min_dist_m) && length(p_pa$min_dist_m) == 1L && is.finite(p_pa$min_dist_m)) {
        sprintf("; min_dist_m=%.0f", p_pa$min_dist_m)
      } else ""
      set_el("Background / absence data", sprintf(
        "Method='%s'; %d pseudo-absences per replicate across %d replicate(s) (%d unique union PAs; seed=%d)%s.",
        p_pa$method, p_pa$n_pa_per_rep, p_pa$n_replicates %||% 1L, p_pa$n_pa_union %||% p_pa$n_pa_per_rep,
        p_pa$seed %||% 1L, md_txt
      ))
    }
  }

  fmt_opt <- function(x) {
    if (is.null(x) || length(x) == 0L || all(is.na(x))) "none" else as.character(x[1L])
  }

  if (!is.null(p_clean)) {
    set_el("Data cleaning", sprintf(
      "Removed non-finite/out-of-extent/NA-predictor records; zero-coord and equal-lon/lat checks; deduplication='%s'; CoordinateCleaner=%s; min_occ=%s.",
      fmt_opt(p_clean$dedup), fmt_opt(p_clean$use_coordinate_cleaner), fmt_opt(p_clean$min_occ)
    ))
    set_el("Scaling", sprintf("Occurrences deduplicated using mode='%s' aligned to the baseline environmental grid.", fmt_opt(p_clean$dedup)))
    thin_on <- !is.null(p_clean$thin_dist_m) && length(p_clean$thin_dist_m) == 1L &&
               is.finite(p_clean$thin_dist_m) && p_clean$thin_dist_m > 0
    set_el("Errors and biases", sprintf(
      "Conditional spatial thinning: %s (thin_dist_m=%s, min_thin_n=%s, method='%s').",
      if (thin_on) "enabled" else "disabled",
      fmt_opt(p_clean$thin_dist_m), fmt_opt(p_clean$min_thin_n), fmt_opt(p_clean$thin_method)
    ), subsection = "Biodiversity data")
  }

  if (!is.null(p_vs)) {
    set_el("Dimension reduction / collinearity", sprintf(
      "Method='%s'; continuous predictors screened at |r| <= %s (%s) and stepwise VIF <= %s (categorical predictors preserved); selected %d/%d predictors%s.",
      p_vs$method, as.character(p_vs$cor_max), p_vs$cor_method, as.character(p_vs$vif_max),
      p_vs$n_selected, p_vs$n_input_vars,
      if (p_vs$method == "ffs") sprintf(" (FFS metric='%s', min_gain=%g, class_balance='%s')",
                                         p_vs$ffs_metric, p_vs$ffs_min_gain, p_vs$class_balance) else ""
    ))
    set_el("Multicollinearity", sprintf(
      "Pairwise %s |r| <= %s and iterative stepwise VIF <= %s on continuous predictors.",
      p_vs$cor_method, as.character(p_vs$cor_max), as.character(p_vs$vif_max)
    ))
    set_el("Variable pre-selection", sprintf("Selected %d/%d candidate predictors: %s.",
                                             p_vs$n_selected, p_vs$n_input_vars, paste(p_vs$selected_vars, collapse = ", ")))
    set_el("Post-selection augmentation", "Block minimums enforced cleanly during collinearity pruning when `min_per_block > 0`.")
  }

  if (!is.null(p_fit)) {
    set_el("Predictor types", sprintf(
      "%d predictors (%d continuous entering Shape novelty; %d categorical excluded from Euclidean Shape: %s).",
      p_fit$n_predictors, length(p_fit$shape_vars), length(p_fit$shape_excluded_categorical),
      if (length(p_fit$shape_excluded_categorical) > 0L) paste(p_fit$shape_excluded_categorical, collapse = ", ") else "none"
    ))
    set_el("Predictor variables", paste(p_fit$predictors, collapse = ", "))
    alg_nm <- toupper(if (!is.null(p_fit$algorithm)) p_fit$algorithm else "rf")
    if (identical(alg_nm, "RF")) {
      set_el("Algorithms", sprintf(
        "Bivariate Random Forest Ensemble of Small Models (RF-ESM) via `%s` v%s compiled into exact `bivrfexact` v%s bundle (zero split-threshold thinning).",
        p_fit$backend, p_fit$backend_version, p_fit$bivrfexact_version
      ))
      set_el("Model settings (fitting)", sprintf(
        "algorithm='rf', backend='%s', num_trees=%d (cv_num_trees=%d), mtry=%d, min_node_size=%d, class_balance='%s', unordered factor splitting='partition', seed=%d.",
        p_fit$backend, p_fit$num_trees, p_fit$cv_num_trees, p_fit$mtry, p_fit$min_node_size,
        p_fit$class_balance, p_fit$seed
      ))
    } else {
      set_el("Algorithms", sprintf(
        "Bivariate %s Ensemble of Small Models (%s-ESM) via `%s` v%s compiled into exact `fastesm` C++17 OpenMP bundle (%d cpp_exact, %d native_factor_fallback).",
        alg_nm, alg_nm, p_fit$backend, p_fit$backend_version,
        p_fit$n_cpp_exact %||% p_fit$n_retained_biv_models,
        p_fit$n_native_factor_fallback %||% 0L
      ))
      set_el("Model settings (fitting)", sprintf(
        "algorithm='%s', class_balance_effective='%s', weighting='%s', seed=%d; algo_args=%s. %s",
        tolower(alg_nm), p_fit$class_balance_effective %||% p_fit$class_balance,
        p_fit$weighting, p_fit$seed,
        paste(utils::capture.output(dput(p_fit$algo_args %||% list())), collapse = " "),
        switch(alg_nm,
          MARS = "earth fits a hinge-product basis with a binomial GLM response; fastesm evaluates the retained basis.",
          SVM = "kernlab fits a binary RBF C-SVC and sigmoid probability calibration; fastesm evaluates the support vectors with the stored scaling.",
          "")
      ))
    }
    set_el("Model complexity / rationale",
           sprintf("Bivariate %s ESMs fit all pairwise predictor combinations to constrain predictor-to-occurrence ratios and mitigate overfitting for small-sample taxa.", alg_nm))
    set_el("Ensemble / model averaging", sprintf(
      "Weighted average across %d/%d positively weighted bivariate models across %d PA replicate(s); weighting='%s', min_weight=%g.",
      p_fit$n_retained_biv_models, p_fit$n_total_biv_models, p_fit$n_replicates, p_fit$weighting, p_fit$min_weight
    ))
    if (!is.null(p_proj) && length(p_fit$shape_vars) > 0L) {
      set_el("Model settings (extrapolation)", sprintf(
        "Projection used Euclidean Shape novelty (Velazco et al., 2024) relative to the calibration union (%s predictors: %s).",
        p_fit$shape_vars_policy, paste(p_fit$shape_vars, collapse = ", ")
      ))
    }
    if (identical(alg_nm, "RF")) {
      set_el("Variable importance",
             "Ensemble-weighted normalized impurity/Gini variable importance shares computed across all retained bivariate RF models (`$var_contrib`) and optional permutation importance (`esm_varimp_perm()`).")
      set_el("Response curves",
             "Exact bivariate response surfaces recoverable directly from compiled `$bundle` via `bivrfexact::predict_biv_esm()`, `esm_plot_pdp()`, and `esm_plot_bpdp()`.")
      set_el("Coefficients / parameters",
             "Non-parametric bivariate Random Forest ensembles; no parametric regression coefficients.")
    } else {
      set_el("Variable importance", sprintf(
        "Ensemble-weighted bivariate pair-contribution shares across retained %s models (`$var_contrib`) and permutation importance via `esm_varimp_perm()`.",
        alg_nm
      ))
      set_el("Response curves", sprintf(
        "Exact bivariate response surfaces recoverable directly from compiled `fastesm` C++17 %s `$bundle` via `plot(fit, type = 'pdp')` and `plot(fit, type = 'bpdp')`.",
        alg_nm
      ))
      coef_desc <- if (alg_nm %in% c("GLM", "MAXNET")) {
        sprintf("Compiled bivariate %s model coefficients/feature weights stored in `$bundle`.", alg_nm)
      } else if (alg_nm == "GAM") {
        "Compiled piecewise-cubic 1D smooth spline coefficients stored in `$bundle`."
      } else if (alg_nm == "ANN") {
        "Compiled single-hidden-layer neural network weights (`nnet`) stored in `$bundle`."
      } else if (alg_nm == "GBM") {
        "Compiled boosted decision-tree ensemble (2D IMOS / flat tree walk) stored in `$bundle`."
      } else {
        "Non-parametric bivariate quantile surface-range envelope (`SRE`) bounds stored in `$bundle`."
      }
      set_el("Coefficients / parameters", coef_desc)
    }
    set_el("Model selection", sprintf("All bivariate component models exceeding min_weight=%g under OOF '%s' retained (%d/%d).",
                                      p_fit$min_weight, p_fit$weighting, p_fit$n_retained_biv_models, p_fit$n_total_biv_models))
    set_el("Model averaging / ensemble", sprintf("Weighted average across all retained (pair, replicate) bivariate models (weighting='%s').", p_fit$weighting))
    set_el("Model assumptions",
           "Niche equilibrium within accessible area M; niche conservatism within the baseline-referenced Shape novelty envelope; pseudo-absences sample available background; static predictors remain time-invariant.")
    set_el("Data processing", "Baseline predictors extracted over taxon-specific accessible area M; zero-SD continuous columns guarded in Shape standardization.")
    set_el("Errors and biases", "Multicollinearity screened before ESM fitting; baseline-referenced Shape novelty isolates environmental extrapolation; unseen categorical levels masked to NA/infinite novelty.",
           subsection = "Predictor variables")
  }

  if (!is.null(p_fold)) {
    fold_methods <- unique(p_fold$rep_methods_used %||% p_fold$method_used)
    spatial_methods <- intersect(fold_methods, c(
      "spatial_block", "spatial_block_opt", "spatial_band", "knndm", "spatial_autocor"
    ))
    if (length(spatial_methods) > 0L) {
      set_el("Spatial autocorrelation", sprintf(
        "Spatial separation in validation folds using %s.", paste(spatial_methods, collapse = ", ")
      ))
      set_el("Non-independence correction", sprintf(
        "Realised CV methods: %s (%d splits per replicate; %d PA replicates; seed=%d).",
        paste(fold_methods, collapse = ", "), p_fold$n_splits, p_fold$n_replicates, p_fold$seed
      ))
    } else if (length(fold_methods) > 0L &&
               all(fold_methods %in% c("env_block", "gradient_strat", "stratified_kfold", "repeated_split", "loo"))) {
      set_el("Spatial autocorrelation", "[NOT_PERFORMED]")
      set_el("Non-independence correction", "[NOT_PERFORMED]")
    }
    set_el("Data partitioning", sprintf(
      "method_requested='%s', method_used='%s', n_splits=%d, n_replicates=%d%s.",
      p_fold$method_requested, p_fold$method_used, p_fold$n_splits, p_fold$n_replicates,
      if (!is.na(p_fold$train_prop)) sprintf(", train_prop=%.2f", p_fold$train_prop) else ""
    ))
  }

  if (!is.null(p_eval)) {
    pp <- if (!is.null(p_eval$prediction_provenance)) p_eval$prediction_provenance else "pooled_oof"
    wp <- if (!is.null(p_eval$weight_provenance)) p_eval$weight_provenance else "pooled_oof"
    tp <- if (!is.null(p_eval$threshold_provenance)) p_eval$threshold_provenance else "pooled_oof_optimization_summary"
    set_el("Threshold", sprintf(
      "Primary criterion='%s' (optimal winner='%s') selected on threshold_source='%s' (provenance='%s') on canonical [0,1] suitability scale; pooled max-over-threshold metrics are optimisation summaries rather than independently held-out binary scores.",
      p_eval$threshold_method, p_eval$optimal_criterion, p_eval$threshold_source, tp
    ))
    set_el("Validation method", sprintf(
      "Deduplicated pooled out-of-fold (OOF) cross-validation across PA replicates (prediction_provenance='%s', weight_provenance='%s', threshold_provenance='%s'; presence-PA suitability scores are relative suitability rather than calibrated occurrence probabilities).",
      pp, wp, tp
    ))
    set_el("Threshold-dependent vs independent",
           "Threshold-independent: AUC, AUC_PR, Somers' D, Brier, RMSE, Bias, LogLoss, Tjur R2, ECE, MCE, CBI, SFBI (5-basis GAM). Pooled threshold optimisation summaries: MaxTSS, MaxKappa, and thresholded Sensitivity, Specificity, Sorensen, Jaccard, FPB, Kappa, MCC, CCR, PPP, NPP, Omission Rate.")
    if (!is.null(p_eval$filter)) {
      f <- p_eval$filter
      set_el("Retention criterion", sprintf(
        "Two-stage pooled OOF filter: Stage 1 (AUC >= %s, MaxTSS >= %s, Brier <= %s) and Stage 2 (CBI >= %s).",
        as.character(f$min_auc), as.character(f$min_tss),
        if (is.null(f$max_brier)) "Inf" else as.character(f$max_brier),
        as.character(f$min_cbi)
      ))
    } else {
      set_el("Retention criterion", "No post-evaluation retention filter applied (all fitted taxa retained).")
    }
  }

  if (!is.null(eval_df) && nrow(eval_df) > 0L) {
    med_s <- function(col) if (col %in% names(eval_df) && any(is.finite(eval_df[[col]]))) {
      sprintf("%.3f", stats::median(eval_df[[col]], na.rm = TRUE))
    } else "NA"
    set_el("Sample size", sprintf(
      "n=%d taxon/taxa; median presences=%s, median unique PAs=%s.",
      nrow(eval_df), med_s("n_pres"), med_s("n_pa_unique")
    ))
    set_el("Performance metrics", sprintf(
      "Pooled OOF across n=%d taxon/taxa (medians): AUC=%s, Somers_D=%s, MaxTSS=%s, CBI=%s, SBI=%s, Brier=%s, FPB=%s.",
      nrow(eval_df), med_s("AUC"), med_s("Somers_D"), med_s("MaxTSS"),
      med_s("CBI"), med_s("SBI"), med_s("Brier"), med_s("FPB")
    ))
  }

  # Software & Uncertainty & Post-processing
  set_el("Software / packages", sprintf(
    "R %s; fastesm v%s, bivrfexact v%s, ranger v%s, terra v%s, sf v%s, Rcpp v%s.",
    paste(R.version$major, R.version$minor, sep = "."),
    as.character(utils::packageVersion("fastesm")),
    as.character(utils::packageVersion("bivrfexact")),
    as.character(utils::packageVersion("ranger")),
    as.character(utils::packageVersion("terra")),
    as.character(utils::packageVersion("sf")),
    as.character(utils::packageVersion("Rcpp"))
  ))
  if (!is.null(p_proj) && isTRUE(p_proj$return_sd)) {
    set_el("Uncertainty", "Weighted standard deviation of component predictions.")
    set_el("Uncertainty sources", "Variation among fitted ensemble components.")
  } else if (!is.null(p_proj) && identical(p_proj$return_sd, FALSE)) {
    set_el("Uncertainty", "Between-component prediction SD was omitted (`return_sd = FALSE`).")
  }
  if (!is.null(p_proj) && length(p_proj$regimes) > 0L && isTRUE(p_proj$n_scenarios > 1L)) {
    set_el("Post-processing", "Summarised binary range-size change relative to the baseline across the recorded scenarios and regimes.")
  }

  # Apply user narrative overrides cleanly
  if (is.list(study_meta) && length(study_meta) > 0L) {
    for (nm in names(study_meta)) {
      idx <- which(tolower(od$Element) == tolower(nm))
      value <- study_meta[[nm]]
      if (length(idx) > 0L && length(value) == 1L && !is.na(value) && nzchar(value)) {
        od$Content[idx] <- as.character(value)
      }
    }
  }

  # Keep the canonical 65 elements and preserve data links verbatim for RMM.
  if (!identical(format, "rmm")) {
    licence <- trimws(as.character(study_meta[["license"]])[1L])
    if (is.na(licence) || !nzchar(licence)) licence <- "[USER_TO_FILL]"
    row <- od$Element == "Data availability"
    od$Content[row] <- paste0(od$Content[row], "\nStudy licence: ", licence)
  }
  result <- structure(od, class = c("esm_odmap", "data.frame"))
  if (identical(format, "rmm")) {
    rmm_obj <- .odmap_to_rmm(result, obj = obj, pr_map = pr_map, grid_meta = grid_meta,
                             sp_names = sp_names, study_meta = study_meta)
    if (!is.null(file)) {
      dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
      rangeModelMetadata::rmmToCSV(rmm_obj, filename = file)
    }
    return(rmm_obj)
  }
  if (!is.null(file) && !identical(format, "data.frame")) {
    esm_export_odmap(result, path = file, format = format)
  }
  result
}

# Internal RMMS (rangeModelMetadata) mapper producing a base-valid RMM object
.odmap_to_rmm <- function(odmap_df, obj, pr_map, grid_meta, sp_names, study_meta) {
  if (!requireNamespace("rangeModelMetadata", quietly = TRUE)) {
    stop("Package 'rangeModelMetadata' must be installed for `format = 'rmm'`.", call. = FALSE)
  }
  get_el <- function(element, fallback = "not specified") {
    idx <- which(odmap_df$Element == element)
    if (length(idx) > 0L && !is.na(odmap_df$Content[idx[1L]]) && nzchar(odmap_df$Content[idx[1L]]) &&
        !identical(odmap_df$Content[idx[1L]], "[USER_TO_FILL]")) {
      return(as.character(odmap_df$Content[idx[1L]]))
    }
    fallback
  }

  rmm <- rangeModelMetadata::rmmTemplate(family = c("base"))

  # Authorship
  allowed_lic <- c("CC", "CC BY", "CC BY-SA", "CC BY-ND", "CC BY-NC",
                   "CC BY-NC-SA", "CC BY-NC-ND", "other")
  lic_in <- trimws(as.character(study_meta[["license"]])[1L])
  rmm$authorship$rmmName           <- get_el("Study title", "fastesm SDM workflow")
  rmm$authorship$names             <- get_el("Author names", "not specified")
  # Keep the named NULL in the template. Assigning NULL with $ would delete it.
  if (!is.na(lic_in) && nzchar(lic_in) && lic_in != "[USER_TO_FILL]") {
    rmm$authorship$license <- if (lic_in %in% allowed_lic) lic_in else "other"
  }
  rmm$authorship$contact           <- get_el("Contact", "not specified")
  rmm$authorship$relatedReferences <- get_el("DOI / reference", "Breiner et al. (2015) Methods Ecol. Evol. 6:1210-1218; Zurell et al. (2020) Ecography 43:1261-1277")
  rmm$authorship$authorNotes       <- get_el("Hypotheses", "Generated from fastesm provenance.")
  rmm$authorship$miscNotes         <- paste0("Extracted from fastesm v", as.character(utils::packageVersion("fastesm")))
  rmm$authorship$doi               <- get_el("DOI / reference", "not specified")

  dataset_only <- inherits(obj, "esm_dataset")
  # Preserve the RMMS template vocabulary for modeled objects.
  if (!dataset_only) {
    rmm$studyObjective$purpose   <- "projection"
    rmm$studyObjective$rangeType <- "potential"
    rmm$studyObjective$invasion  <- "native"
    rmm$studyObjective$transfer  <- "native"
  } else {
    rmm$studyObjective$notes <- get_el("Model objective")
  }

  # Data: occurrence
  taxa_val <- if (length(sp_names) > 0L) paste(sp_names, collapse = "; ") else get_el("Focal taxon", "not specified")
  rmm$data$occurrence$taxon           <- taxa_val
  rmm$data$occurrence$dataType        <- "presence only"
  rmm$data$occurrence$yearMin         <- "not specified"
  rmm$data$occurrence$yearMax         <- "not specified"
  rmm$data$occurrence$sources         <- get_el("Taxonomy / data sources", "not specified")
  rmm$data$occurrence$spatialAccuracy <- get_el("Spatial resolution", "not specified")

  # Data: environment (map known WorldClim bio1..bio19 names or 'other' for RMMS constrained vocabulary)
  p_fit <- pr_map$fit_esm
  p_ens <- pr_map$fit_esm_ensemble
  raw_vars <- if (!is.null(p_ens$predictors)) as.character(p_ens$predictors) else if (!is.null(p_fit$predictors)) as.character(p_fit$predictors) else character(0)
  known_bio <- paste0("bio", 1:19)
  mapped_vars <- unique(ifelse(tolower(raw_vars) %in% known_bio, tolower(raw_vars), "other"))
  if (!length(mapped_vars)) mapped_vars <- "other"
  rmm$data$environment$variableNames <- mapped_vars
  rmm$data$environment$yearMin       <- "not specified"
  rmm$data$environment$yearMax       <- "not specified"
  rmm$data$environment$extentSet     <- get_el("Spatial extent", "not specified")
  rmm$data$environment$extentRule    <- get_el("Boundary", "accessible area M")
  rmm$data$environment$resolution    <- get_el("Spatial resolution", "not specified")
  rmm$data$environment$projection    <- if (!is.null(grid_meta$crs) && nzchar(as.character(grid_meta$crs)[1L])) as.character(grid_meta$crs)[1L] else "not specified"
  rmm$data$environment$sources       <- get_el("Data sources", "not specified")
  rmm$data$environment$notes         <- if (length(raw_vars) > 0L) paste("Predictors:", paste(raw_vars, collapse = ", ")) else get_el("Predictor variables", "not specified")

  # Data: observation & notes
  rmm$data$observation$variableNames <- "not specified"
  rmm$data$observation$minVal        <- "not specified"
  rmm$data$observation$maxVal        <- "not specified"
  rmm$data$dataNotes                 <- get_el("Background / absence data", "Presence / pseudo-absence ESM calibration.")
  rmm$dataPrep$dataPrepNotes         <- get_el("Data cleaning", "Occurrence cleaning and collinearity screening via fastesm.")

  # Model (map algorithms into RMMS constrained vocabulary)
  raw_algs <- if (!is.null(p_ens$algorithms_retained)) {
    tolower(as.character(p_ens$algorithms_retained))
  } else if (!is.null(p_fit$algorithm)) {
    tolower(as.character(p_fit$algorithm))
  } else {
    "other"
  }
  alg_map <- c(
    glm    = "generalized linear model",
    gam    = "generalized additive model",
    gbm    = "boosted regression trees",
    maxnet = "maxnet"
  )
  rmm_algs <- unique(ifelse(raw_algs %in% names(alg_map), unname(alg_map[raw_algs]), "other"))
  rmm$model$algorithms         <- rmm_algs
  rmm$model$algorithmCitation  <- "Breiner et al. (2015) Methods Ecol. Evol. 6:1210-1218; Breiner et al. (2018) Methods Ecol. Evol. 9:802-808"
  rmm$model$speciesCount       <- max(1L, length(sp_names))
  rmm$model$selectionRules     <- get_el("Model selection")
  rmm$model$finalModelSettings <- get_el("Model settings (fitting)")
  rmm$model$notes              <- get_el("Ensemble / model averaging")
  rmm$model$partition$partitionSet  <- get_el("Data partitioning")
  rmm$model$partition$partitionRule <- get_el("Spatial autocorrelation")
  rmm$model$partition$notes         <- get_el("Non-independence correction")
  rmm$model$references              <- "Breiner et al. (2015) Methods Ecol. Evol. 6:1210-1218"

  # Prediction
  p_eval <- pr_map$evaluate_esm
  thr_m <- if (!is.null(p_eval$threshold_method)) tolower(as.character(p_eval$threshold_method)[1L]) else ""
  thr_rule <- if (thr_m %in% c("msss", "max_tss", "optimal")) {
    "max (sensitivity + specificity)"
  } else if (thr_m %in% c("p10", "mtp10")) {
    "10% quantile of training presences"
  } else {
    "other"
  }
  rmm$prediction$binary$thresholdSet  <- get_el("Threshold", "not specified")
  if (!dataset_only) {
    rmm$prediction$binary$thresholdRule <- thr_rule
    rmm$prediction$extrapolation        <- "extrapolate function"
    rmm$prediction$transfer$environment1$extrapolation <- "extrapolate function"
    rmm$prediction$uncertainty$units    <- "suitability [0, 1]"
    rmm$prediction$uncertainty$minVal   <- 0
    rmm$prediction$uncertainty$maxVal   <- 1
  }
  rmm$prediction$transfer$notes    <- get_el("Model settings (extrapolation)")
  rmm$prediction$uncertainty$notes <- get_el("Uncertainty")

  # Assessment
  rmm$assessment$references <- "Allouche et al. (2006) J. Appl. Ecol. 43:1223-1232; Hirzel et al. (2006) Ecol. Model. 199:142-152"
  rmm$assessment$notes      <- paste(get_el("Validation method"), get_el("Performance metrics"), sep = " | ")

  # Code / Software
  meta_attr <- attr(obj, "esmverse_meta")
  rmm$code$software$platform <- paste0("R ", as.character(getRversion()), " (", R.version$platform, ")")
  rmm$code$software$packages <- get_el("Software / packages", paste0("fastesm ", utils::packageVersion("fastesm")))
  rmm$code$demoCodeLink      <- get_el("Code availability", "not specified")
  rmm$code$vignetteCodeLink  <- "not specified"
  rmm$code$fullCodeLink      <- get_el("Code availability", "not specified")
  rmm$code$demoDataLink      <- get_el("Data availability", "not specified")
  rmm$code$vignetteDataLink  <- "not specified"
  rmm$code$fullDataLink      <- get_el("Data availability", "not specified")
  rmm$code$codeNotes         <- if (is.list(meta_attr)) {
    sprintf("schema=%s; package=%s %s; bivrfexact=%s",
            meta_attr$schema %||% "esmverse_meta_v1",
            meta_attr$package %||% "fastesm",
            meta_attr$pkg_version %||% as.character(utils::packageVersion("fastesm")),
            meta_attr$bivrfexact_version %||% as.character(utils::packageVersion("bivrfexact")))
  } else {
    paste0("fastesm ", as.character(utils::packageVersion("fastesm")))
  }
  rmm
}

#' Export an ODMAP v1.0 Protocol Table to CSV, Markdown, or Excel
#'
#' @param odmap_df A 65-row `data.frame` returned by [esm_extract_odmap()].
#' @param path Destination file path.
#' @param format Output format: `"auto"` (inferred from `path` extension),
#'   `"csv"`, `"md"`, or `"xlsx"` (requires `openxlsx`).
#' @param title Document header title used for Markdown output.
#'
#' @return Normalized output file path (invisibly).
#' @references
#' Zurell, D., Franklin, J., König, C., Bouchet, P. J., Dormann, C. F., Elith,
#' J., Fandos, G., Feng, X., Guillera-Arroita, G., Guisan, A., Lahoz-Monfort,
#' J. J., Leitão, P. J., Park, D. S., Peterson, A. T., Rapacciuolo, G.,
#' Schmatz, D. R., Schröder, B., Serra-Diaz, J. M., Thuiller, W., Yates, K. L.,
#' Zimmermann, N. E. & Merow, C. (2020). A standard protocol for reporting
#' species distribution models. *Ecography*, 43(9), 1261-1277.
#' <https://doi.org/10.1111/ecog.04960>. (ODMAP v1.0.)
#' @keywords internal
esm_export_odmap <- function(odmap_df,
                             path,
                             format = c("auto", "csv", "md", "xlsx"),
                             title = "ODMAP v1.0 Protocol") {
  format <- match.arg(format)
  if (format == "auto") {
    bn <- basename(path)
    ext <- if (grepl("\\.", bn)) tolower(sub("^.*\\.", "", bn)) else ""
    format <- if (ext %in% c("csv", "md", "xlsx")) ext else "csv"
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  if (format == "csv") {
    utils::write.csv(odmap_df, file = path, row.names = FALSE)
  } else if (format == "md") {
    esc <- function(x) gsub("\\|", "\\\\|", gsub("[\r\n]+", " ", as.character(x)))
    lines <- c(
      paste0("# ", title),
      "",
      "Prepared following the ODMAP v1.0 reporting standard (Zurell et al., 2020).",
      "",
      "| Section | Subsection | Element | Content |",
      "|---|---|---|---|",
      sprintf("| %s | %s | %s | %s |",
              esc(odmap_df$Section), esc(odmap_df$Subsection),
              esc(odmap_df$Element), esc(odmap_df$Content))
    )
    writeLines(lines, con = path, useBytes = TRUE)
  } else if (format == "xlsx") {
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      stop("Package 'openxlsx' must be installed to export `.xlsx`.", call. = FALSE)
    }
    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, "ODMAP_v1")
    openxlsx::writeData(wb, "ODMAP_v1", as.data.frame(odmap_df))
    openxlsx::setColWidths(wb, "ODMAP_v1", cols = 1:4, widths = c(14, 26, 30, 80))
    openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  }
  invisible(path)
}
