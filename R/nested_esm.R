#' Hierarchical Two-Scale Nested RF-ESM
#'
#' Addresses geographic niche truncation by coupling a **broad-extent,
#' coarse-grain Global RF-ESM** (capturing full macroclimatic niche limits) with
#' a **fine-grain Regional RF-ESM** (capturing local microclimate, topography,
#' and land-cover drivers). Supports both `antadde/N-SDM` coupling architectures:
#' - `"multiply"`: fits both scales independently and combines predictions via
#'   geometric mean \eqn{\sqrt{P_G \cdot P_R}} (`"geometric"`, default),
#'   product \eqn{P_G \cdot P_R} (`"product"`), or weighted geometric power
#'   \eqn{P_G^w P_R^{1-w}} (`"weighted"`).
#' - `"covariate"`: predicts coarse-grain global suitability on the coarse grid
#'   (substituting held-out global OOF predictions on cells overlapping global
#'   training records) and extracts/interpolates those predictions (`nsdm_global_suit`)
#'   at the regional training localities using the exact same `resample_method`
#'   order as [esm_project_nested()], reducing within-cell circularity (note:
#'   global ensemble weights use pooled global OOF scores and the global stage is
#'   not refitted inside each regional CV split). The metadata field
#'   `oof_coverage_complete` records coverage. It does not imply full nested cross-scale independence.
#'
#' @param global_dataset An `"esm_dataset"` calibrated across the full broad
#'   species range (coarse grain).
#' @param regional_dataset An `"esm_dataset"` calibrated within the focal fine-
#'   grain region.
#' @param global_vars Optional predictor vector (or `"esm_varselect"`) for the
#'   global model.
#' @param regional_vars Optional predictor vector (or `"esm_varselect"`) for the
#'   regional model.
#' @param global_env_raster Optional coarse-grain baseline `terra::SpatRaster`
#'   used to extract/interpolate global predictions at regional training points
#'   when `coupling = "covariate"` (if `NULL`, predicts directly from matching
#'   columns in `regional_dataset$env_data`).
#' @param coupling Hierarchical coupling architecture: `"multiply"` (default) or
#'   `"covariate"`.
#' @param multiply_mode Combination formula when `coupling = "multiply"`:
#'   `"geometric"` (default, \eqn{\sqrt{P_G P_R}}), `"product"`, or `"weighted"`.
#' @param global_weight Weight \eqn{w \in (0, 1)} on global suitability when
#'   `multiply_mode = "weighted"` (default `0.5`).
#' @param resample_method Raster extraction/resampling rule shared identically
#'   between `coupling = "covariate"` training extraction and
#'   [esm_project_nested()] projection: `"bilinear"` (default) or `"near"`.
#' @param regional_crs Optional CRS (WKT/EPSG string or `sf::crs`) of
#'   `regional_dataset$coords` when differing from `global_env_raster` CRS
#'   (inferred automatically from `regional_dataset$accessible_area` if present).
#' @param global_folds,regional_folds Optional `"esm_folds"` objects for global
#'   and regional cross-validation.
#' @param fit_args Named list of arguments forwarded to [esm_fit()].
#' @param n_threads Integer threads (default `1L`).
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_nested"` containing `$global_fit`,
#'   `$regional_fit`, `$global_eval`, `$regional_eval`, `$coupling`,
#'   `$multiply_mode`, `$global_weight`, `$resample_method`, and `$provenance`.
#' @references
#' Mateo, R. G., Gastón, A., Aroca-Fernández, M. J., Broennimann, O., Guisan,
#' A., Saura, S. & García-Viñas, J. I. (2019). Hierarchical species distribution
#' models in support of vegetation conservation at the landscape scale. *Journal
#' of Vegetation Science*, 30(2), 386-396. <https://doi.org/10.1111/jvs.12726>.
#' (Hierarchical multi-scale SDM coupling.)
#'
#' Adde, A., Rey, P.-L., Brun, P., Külling, N., Fopp, F., Altermatt, F.,
#' Broennimann, O., Lehmann, A., Petitpierre, B., Zimmermann, N. E., Pellissier,
#' L. & Guisan, A. (2023). N-SDM: a high-performance computing pipeline for
#' Nested Species Distribution Modelling. *Ecography*, 2023(6), e06540.
#' <https://doi.org/10.1111/ecog.06540>. (N-SDM spatially nested modelling
#' platform.)
#'
#' Guisan, A., Chevalier, M., Adde, A., Zarzo-Arias, A., Goicolea, T.,
#' Broennimann, O., Petitpierre, B., Scherrer, D., Rey, P.-L., Collart, F.,
#' Riva, F., Steen, B., & Mateo, R. G. (2025). Spatially nested species
#' distribution models (N-SDM): An effective tool to overcome niche truncation
#' for more robust inference and projections. *Journal of Ecology*, 113(7),
#' 1588-1605. <https://doi.org/10.1111/1365-2745.70063>.
#'
#' Chevalier, M., Broennimann, O., Cornuault, J. & Guisan, A. (2021). Data
#' integration methods to account for spatial niche truncation effects in
#' regional projections of species distribution. *Ecological Applications*,
#' 31(7), e02427. <https://doi.org/10.1002/eap.2427>. (Spatial niche truncation
#' and hierarchical data integration.)
#' @export
esm_fit_nested <- function(global_dataset,
                           regional_dataset,
                           global_vars = NULL,
                           regional_vars = NULL,
                           global_env_raster = NULL,
                           coupling = c("multiply", "covariate"),
                           multiply_mode = c("geometric", "product", "weighted"),
                           global_weight = 0.5,
                           resample_method = c("bilinear", "near"),
                           regional_crs = NULL,
                           global_folds = NULL,
                           regional_folds = NULL,
                           fit_args = list(num_trees = 300L, cv_num_trees = 150L),
                           n_threads = 1L,
                           seed = 1L) {
  coupling <- match.arg(coupling)
  multiply_mode <- match.arg(multiply_mode)
  resample_method <- match.arg(resample_method)
  if (!inherits(global_dataset, "esm_dataset") || !inherits(regional_dataset, "esm_dataset")) {
    stop("`global_dataset` and `regional_dataset` must both be `esm_dataset` objects.", call. = FALSE)
  }
  if (inherits(global_vars, "esm_varselect")) global_vars <- global_vars$selected_vars
  if (inherits(regional_vars, "esm_varselect")) regional_vars <- regional_vars$selected_vars
  if (is.null(global_vars)) global_vars <- names(global_dataset$env_data)
  if (is.null(regional_vars)) regional_vars <- names(regional_dataset$env_data)
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  if (is.null(global_folds)) {
    global_folds <- esm_make_folds(global_dataset, method = "spatial_block", seed = seed)
  }
  if (is.null(regional_folds)) {
    regional_folds <- esm_make_folds(regional_dataset, method = "spatial_block", seed = seed + 100L)
  }

  # 1. Fit broad-extent global RF-ESM
  fa_g <- utils::modifyList(list(
    dataset = global_dataset, vars = global_vars, folds = global_folds,
    n_threads = nt, seed = as.integer(seed)
  ), fit_args)
  g_fit  <- do.call(esm_fit, fa_g)
  g_eval <- esm_evaluate(g_fit)

  # 2. Prepare regional dataset (injecting global suitability with identical predict->resample order when coupling = "covariate")
  reg_ds_use <- regional_dataset
  reg_vars_use <- regional_vars
  oof_coverage_complete <- FALSE
  n_overlap_cells <- 0L
  n_overlap_oof_used <- 0L
  n_overlap_fallback <- 0L
  n_na_imputed <- 0L

  if (coupling == "covariate") {
    r_xy <- as.matrix(regional_dataset$coords[, c("x", "y"), drop = FALSE])
    g_xy <- as.matrix(global_dataset$coords[, c("x", "y"), drop = FALSE])

    if (!is.null(global_env_raster)) {
      if (!inherits(global_env_raster, "SpatRaster")) {
        stop("`global_env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
      }
      miss_gv <- setdiff(g_fit$vars, names(global_env_raster))
      if (length(miss_gv) > 0L) {
        stop(sprintf("`global_env_raster` is missing global predictors: %s",
                     paste(miss_gv, collapse = ", ")), call. = FALSE)
      }
      g_crs <- terra::crs(global_env_raster)
      # Infer regional CRS from explicit argument or accessible_area polygon and reproject to global CRS if differing!
      r_crs_src <- regional_crs
      if (is.null(r_crs_src) && !is.null(regional_dataset$accessible_area)) {
        if (inherits(regional_dataset$accessible_area, "sf") || inherits(regional_dataset$accessible_area, "sfc")) {
          r_crs_src <- sf::st_crs(regional_dataset$accessible_area)
        } else if (inherits(regional_dataset$accessible_area, "SpatVector")) {
          r_crs_src <- terra::crs(regional_dataset$accessible_area)
        }
      }
      if (!is.null(r_crs_src) && nzchar(g_crs)) {
        src_sf <- sf::st_crs(r_crs_src)
        tgt_sf <- sf::st_crs(g_crs)
        if (!is.na(src_sf) && !is.na(tgt_sf) && src_sf != tgt_sf) {
          pts_r <- sf::st_as_sf(data.frame(x = r_xy[, 1L], y = r_xy[, 2L]), coords = c("x", "y"), crs = src_sf)
          r_xy <- sf::st_coordinates(sf::st_transform(pts_r, tgt_sf))[, 1:2, drop = FALSE]
        }
      }

      # Match overlap by coarse GLOBAL RASTER CELL ID (not rounded xy strings!)
      g_cells <- terra::cellFromXY(global_env_raster[[1L]], g_xy)
      r_cells <- terra::cellFromXY(global_env_raster[[1L]], r_xy)
      overlap_mask <- !is.na(r_cells) & (r_cells %in% g_cells[!is.na(g_cells)])
      n_overlap_cells <- sum(overlap_mask)

      # Predict global suitability on the coarse raster FIRST (exact same predict ->
      # resample order as esm_project_nested(), preventing nonlinear f(bilinear(X)) !=
      # bilinear(f(X)) mismatch!)
      df_g_all <- as.data.frame(terra::values(global_env_raster[[g_fit$vars]], mat = TRUE))
      names(df_g_all) <- g_fit$vars
      ok_g_all <- stats::complete.cases(df_g_all)
      vals_g_out <- rep(NA_real_, nrow(df_g_all))
      if (any(ok_g_all)) {
        vals_g_out[ok_g_all] <- as.numeric(bivrfexact::predict_biv_esm(
          g_fit$bundle, env_data = df_g_all[ok_g_all, , drop = FALSE], n_threads = nt
        ))
      }

      # Substitute held-out global OOF values onto all global training cells
      # BEFORE extracting/interpolating to regional coordinates (including bilinear neighbours)
      oof_map <- stats::setNames(numeric(0), character(0))
      if (!is.null(g_fit$oof_ens)) {
        ok_go <- !is.na(g_cells) & is.finite(g_fit$oof_ens)
        if (any(ok_go)) {
          oof_by_c <- tapply(g_fit$oof_ens[ok_go], as.character(g_cells[ok_go]), mean)
          oof_map <- stats::setNames(as.numeric(oof_by_c), names(oof_by_c))
          c_ids <- as.integer(names(oof_map))
          ok_c <- !is.na(c_ids) & c_ids >= 1L & c_ids <= length(vals_g_out)
          vals_g_out[c_ids[ok_c]] <- unname(oof_map[ok_c])
        }
      }
      if (n_overlap_cells > 0L) {
        ov_idx <- which(overlap_mask)
        ov_keys <- as.character(r_cells[ov_idx])
        ov_vals <- unname(oof_map[ov_keys])
        has_oof <- is.finite(ov_vals)
        n_overlap_oof_used <- sum(has_oof)
        n_overlap_fallback <- sum(!has_oof)
        if (n_overlap_fallback > 0L) {
          warning(sprintf(
            "%d regional record(s) overlap global training cells without finite global OOF predictions; in-sample global bundle prediction used for those cells (`oof_coverage_complete = FALSE`).",
            n_overlap_fallback
          ), call. = FALSE)
        }
      }

      pg_train_r <- terra::rast(global_env_raster[[1L]])
      terra::values(pg_train_r) <- vals_g_out
      names(pg_train_r) <- "nsdm_global_suit"
      ext_method <- if (resample_method == "near") "simple" else "bilinear"
      p_glob_reg <- as.numeric(.fesm_extract_env(pg_train_r, r_xy, method = ext_method)[[1L]])
    } else {
      miss_gv <- setdiff(g_fit$vars, names(regional_dataset$env_data))
      if (length(miss_gv) > 0L) {
        stop(sprintf("Supply `global_env_raster` or include global predictors (%s) in `regional_dataset`.",
                     paste(miss_gv, collapse = ", ")), call. = FALSE)
      }
      g_at_reg <- regional_dataset$env_data[, g_fit$vars, drop = FALSE]
      g_cells <- paste0(round(g_xy[, 1L], 6), "_", round(g_xy[, 2L], 6))
      r_cells <- paste0(round(r_xy[, 1L], 6), "_", round(r_xy[, 2L], 6))
      overlap_mask <- r_cells %in% g_cells
      p_glob_reg <- as.numeric(bivrfexact::predict_biv_esm(g_fit$bundle, env_data = g_at_reg, n_threads = nt))
      n_overlap_cells <- sum(overlap_mask)

      if (n_overlap_cells > 0L) {
        oof_map <- stats::setNames(numeric(0), character(0))
        if (!is.null(g_fit$oof_ens)) {
          ok_go <- !is.na(g_cells) & is.finite(g_fit$oof_ens)
          if (any(ok_go)) {
            oof_by_c <- tapply(g_fit$oof_ens[ok_go], as.character(g_cells[ok_go]), mean)
            oof_map <- stats::setNames(as.numeric(oof_by_c), names(oof_by_c))
          }
        }
        ov_idx <- which(overlap_mask)
        ov_keys <- as.character(r_cells[ov_idx])
        ov_vals <- unname(oof_map[ov_keys])
        has_oof <- is.finite(ov_vals)
        if (any(has_oof)) {
          p_glob_reg[ov_idx[has_oof]] <- ov_vals[has_oof]
          n_overlap_oof_used <- sum(has_oof)
        }
        n_overlap_fallback <- sum(!has_oof)
        if (n_overlap_fallback > 0L) {
          warning(sprintf(
            "%d regional record(s) overlap global training cells without finite global OOF predictions; in-sample global bundle prediction used for those rows (`oof_coverage_complete = FALSE`).",
            n_overlap_fallback
          ), call. = FALSE)
        }
      }
    }

    # Impute any out-of-domain NA values with median finite prediction and record honestly
    bad_p <- !is.finite(p_glob_reg)
    n_na_imputed <- sum(bad_p)
    if (n_na_imputed > 0L) {
      p_glob_reg[bad_p] <- stats::median(p_glob_reg, na.rm = TRUE)
    }
    reg_ds_use$env_data$nsdm_global_suit <- p_glob_reg
    reg_vars_use <- unique(c(reg_vars_use, "nsdm_global_suit"))
    # Certifies complete global OOF coverage on overlapping cells (not full nested cross-scale refitting)
    oof_coverage_complete <- (n_overlap_fallback == 0L) && !is.null(g_fit$oof_ens)
  }

  # 3. Fit fine-grain regional RF-ESM
  fa_r <- utils::modifyList(list(
    dataset = reg_ds_use, vars = reg_vars_use, folds = regional_folds,
    n_threads = nt, seed = as.integer(seed + 100L)
  ), fit_args)
  r_fit  <- do.call(esm_fit, fa_r)
  r_eval <- esm_evaluate(r_fit)

  structure(list(
    global_fit      = g_fit,
    regional_fit    = r_fit,
    global_eval     = g_eval,
    regional_eval   = r_eval,
    coupling        = coupling,
    multiply_mode   = multiply_mode,
    global_weight   = as.numeric(global_weight),
    resample_method = resample_method,
    provenance      = list(
      stage = "fit_nested", coupling = coupling, multiply_mode = multiply_mode,
      global_weight = as.numeric(global_weight), resample_method = resample_method,
      oof_coverage_complete = oof_coverage_complete,
      n_overlap_cells = as.integer(n_overlap_cells),
      n_overlap_oof_used = as.integer(n_overlap_oof_used),
      n_overlap_fallback = as.integer(n_overlap_fallback),
      n_na_imputed = as.integer(n_na_imputed),
      global_vars = g_fit$vars, regional_vars = r_fit$vars
    )
  ), class = "esm_nested")
}

#' Project a Fitted Hierarchical Nested RF-ESM
#'
#' Projects a fitted `"esm_nested"` model onto aligned (or differing-resolution)
#' global and regional environmental `terra::SpatRaster` stacks (or `data.frame`s),
#' automatically resampling coarse global predictions onto the fine regional grid
#' using the fitted `resample_method` (`"bilinear"` or `"near"`) before applying
#' multiplicative or covariate coupling.
#'
#' @param nested_fit An `"esm_nested"` object returned by [esm_fit_nested()].
#' @param global_env Coarse-grain global predictor `terra::SpatRaster` (or
#'   `data.frame`).
#' @param regional_env Fine-grain regional predictor `terra::SpatRaster` (or
#'   `data.frame`).
#' @param threshold Optional binary suitability threshold in `[0, 1]`.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return A list of class `"esm_nested_projection"` with `$nested`,
#'   `$global_pred`, `$regional_pred`, optional `$binary`, and `$coupling`.
#' @references
#' Mateo, R. G., Gastón, A., Aroca-Fernández, M. J., Broennimann, O., Guisan,
#' A., Saura, S. & García-Viñas, J. I. (2019). Hierarchical species distribution
#' models in support of vegetation conservation at the landscape scale. *Journal
#' of Vegetation Science*, 30(2), 386-396. <https://doi.org/10.1111/jvs.12726>.
#'
#' Adde, A., Rey, P.-L., Brun, P., Külling, N., Fopp, F., Altermatt, F.,
#' Broennimann, O., Lehmann, A., Petitpierre, B., Zimmermann, N. E., Pellissier,
#' L. & Guisan, A. (2023). N-SDM: a high-performance computing pipeline for
#' Nested Species Distribution Modelling. *Ecography*, 2023(6), e06540.
#' <https://doi.org/10.1111/ecog.06540>.
#'
#' Guisan, A., Chevalier, M., Adde, A., Zarzo-Arias, A., Goicolea, T.,
#' Broennimann, O., Petitpierre, B., Scherrer, D., Rey, P.-L., Collart, F.,
#' Riva, F., Steen, B., & Mateo, R. G. (2025). Spatially nested species
#' distribution models (N-SDM): An effective tool to overcome niche truncation
#' for more robust inference and projections. *Journal of Ecology*, 113(7),
#' 1588-1605. <https://doi.org/10.1111/1365-2745.70063>.
#'
#' Chevalier, M., Broennimann, O., Cornuault, J. & Guisan, A. (2021). Data
#' integration methods to account for spatial niche truncation effects in
#' regional projections of species distribution. *Ecological Applications*,
#' 31(7), e02427. <https://doi.org/10.1002/eap.2427>. (Spatial niche truncation
#' and hierarchical data integration.)
#' @export
esm_project_nested <- function(nested_fit,
                               global_env,
                               regional_env,
                               threshold = NULL,
                               n_threads = 1L) {
  if (!inherits(nested_fit, "esm_nested")) stop("`nested_fit` must be an `esm_nested` object.", call. = FALSE)
  nt <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))
  is_rast <- inherits(regional_env, "SpatRaster")

  if (is_rast) {
    pred_rast <- function(fit_obj, r_stack) {
      v_req <- fit_obj$vars
      df_all <- as.data.frame(terra::values(r_stack[[v_req]], mat = TRUE))
      names(df_all) <- v_req
      ok_r <- stats::complete.cases(df_all)
      vals_out <- rep(NA_real_, nrow(df_all))
      if (any(ok_r)) {
        vals_out[ok_r] <- as.numeric(bivrfexact::predict_biv_esm(
          fit_obj$bundle, env_data = df_all[ok_r, , drop = FALSE], n_threads = nt
        ))
      }
      r_out <- terra::rast(r_stack[[1L]])
      terra::values(r_out) <- vals_out
      r_out
    }

    pg_raw <- pred_rast(nested_fit$global_fit, global_env)
    rm_use <- if (!is.null(nested_fit$resample_method)) nested_fit$resample_method else "bilinear"
    if (!terra::compareGeom(pg_raw, regional_env[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
      pg_fine <- terra::project(pg_raw, regional_env[[1L]], method = rm_use)
    } else {
      pg_fine <- pg_raw
    }
    names(pg_fine) <- "nsdm_global_suit"

    if (nested_fit$coupling == "covariate") {
      reg_in <- c(regional_env, pg_fine)
      pr_fine <- pred_rast(nested_fit$regional_fit, reg_in)
      p_nest <- pr_fine
    } else {
      pr_fine <- pred_rast(nested_fit$regional_fit, regional_env)
      vg <- terra::values(pg_fine, mat = FALSE)
      vr <- terra::values(pr_fine, mat = FALSE)
      vn <- switch(nested_fit$multiply_mode,
        geometric = sqrt(pmax(0, vg) * pmax(0, vr)),
        product   = pmax(0, vg) * pmax(0, vr),
        weighted  = pmax(0, vg)^nested_fit$global_weight * pmax(0, vr)^(1.0 - nested_fit$global_weight)
      )
      p_nest <- terra::rast(pr_fine); terra::values(p_nest) <- vn
    }
    names(p_nest) <- "nested_suitability"
    r_bin <- if (!is.null(threshold)) {
      rb <- terra::ifel(p_nest >= as.numeric(threshold), 1L, 0L); names(rb) <- "nested_binary"; rb
    } else NULL
    return(structure(list(
      nested = p_nest, global_pred = pg_fine, regional_pred = pr_fine,
      binary = r_bin, coupling = nested_fit$coupling
    ), class = "esm_nested_projection"))
  }

  # Tabular data.frame path
  pg <- as.numeric(bivrfexact::predict_biv_esm(nested_fit$global_fit$bundle, env_data = global_env, n_threads = nt))
  if (nested_fit$coupling == "covariate") {
    reg_df <- as.data.frame(regional_env)
    reg_df$nsdm_global_suit <- pg
    pr <- as.numeric(bivrfexact::predict_biv_esm(nested_fit$regional_fit$bundle, env_data = reg_df, n_threads = nt))
    pn <- pr
  } else {
    pr <- as.numeric(bivrfexact::predict_biv_esm(nested_fit$regional_fit$bundle, env_data = regional_env, n_threads = nt))
    pn <- switch(nested_fit$multiply_mode,
      geometric = sqrt(pmax(0, pg) * pmax(0, pr)),
      product   = pmax(0, pg) * pmax(0, pr),
      weighted  = pmax(0, pg)^nested_fit$global_weight * pmax(0, pr)^(1.0 - nested_fit$global_weight)
    )
  }
  bn <- if (!is.null(threshold)) as.integer(pn >= as.numeric(threshold)) else NULL
  structure(list(nested = pn, global_pred = pg, regional_pred = pr, binary = bn,
                 coupling = nested_fit$coupling), class = "esm_nested_projection")
}

#' @export
print.esm_nested <- function(x, ...) {
  cat(sprintf("<esm_nested> coupling=%s (%s) | Global AUC=%.3f | Regional AUC=%.3f\n",
              x$coupling, if (x$coupling == "multiply") x$multiply_mode else "OOF_covariate",
              x$global_eval$metrics$AUC[1L], x$regional_eval$metrics$AUC[1L]))
  invisible(x)
}
