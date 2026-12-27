#' Pre-Modeling Environmental Stack & Occurrence Preflight Check
#'
#' Runs automated diagnostic checks BEFORE spending compute fitting ESMs:
#' flags CRS/extent/resolution mismatches across scenarios, missing or extra
#' layer names, constant (zero-variance) layers, severe calibration-vs-transfer
#' baseline unit/scale mismatches (e.g. degrees vs. radians, sum vs. mean PET,
#' sign inversions like `BIO2/3/7`), and ultra-small sample counts.
#'
#' @param env_baseline Baseline calibration `terra::SpatRaster`.
#' @param scenarios Optional named list of transfer `terra::SpatRaster` stacks.
#' @param occurrences Optional occurrence `data.frame` (`species`, `lon`/`x`,
#'   `lat`/`y`).
#' @param min_occ Minimum occurrence threshold for modeling warning (default `5L`).
#' @param sample_n Random valid cells sampled per stack for distribution checks
#'   (default `20000L`).
#' @param seed Deterministic seed (default `1L`).
#'
#' @return An object of class `"esm_preflight"` with `$pass` (logical),
#'   `$issues` (`data.frame` of `severity`, `check`, `layer`, `detail`),
#'   `$layer_stats` (`data.frame`), and `$taxon_counts` (when `occurrences`
#'   supplied).
#' @references
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#'
#' Zurell, D., Franklin, J., König, C., Bouchet, P. J., Dormann, C. F., Elith,
#' J., Fandos, G., Feng, X., Guillera-Arroita, G., Guisan, A., Lahoz-Monfort,
#' J. J., Leitão, P. J., Park, D. S., Peterson, A. T., Rapacciuolo, G.,
#' Schmatz, D. R., Schröder, B., Serra-Diaz, J. M., Thuiller, W., Yates, K. L.,
#' Zimmermann, N. E. & Merow, C. (2020). A standard protocol for reporting
#' species distribution models. *Ecography*, 43(9), 1261-1277.
#' <https://doi.org/10.1111/ecog.04960>.
#' @export
esm_preflight <- function(env_baseline,
                          scenarios = NULL,
                          occurrences = NULL,
                          min_occ = 5L,
                          sample_n = 20000L,
                          seed = 1L) {
  if (!inherits(env_baseline, "SpatRaster")) {
    stop("`env_baseline` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  issues <- list()
  add_issue <- function(sev, chk, lyr, msg) {
    issues[[length(issues) + 1L]] <<- data.frame(
      severity = sev, check = chk, layer = lyr, detail = msg, stringsAsFactors = FALSE
    )
  }

  base_names <- names(env_baseline)
  if (any(is.na(base_names)) || any(!nzchar(trimws(base_names)))) {
    add_issue("ERROR", "empty_layer_names", "<stack>", "Baseline raster contains empty or NA layer name(s).")
  }
  if (anyDuplicated(base_names) > 0L) {
    dups <- unique(base_names[duplicated(base_names)])
    add_issue("ERROR", "duplicate_layer_names", paste(dups, collapse = ", "),
              sprintf("Baseline raster contains duplicate layer name(s): %s", paste(dups, collapse = ", ")))
  }
  base_crs <- terra::crs(env_baseline)
  if (is.na(base_crs) || !nzchar(trimws(base_crs))) {
    add_issue("ERROR", "crs", "<stack>", "Baseline raster has empty/undefined CRS.")
  }

  valid_base_names <- unique(base_names[!is.na(base_names) & nzchar(trimws(base_names))])
  n_samp_b <- min(as.integer(sample_n), terra::ncell(env_baseline))
  samp_b <- .fesm_with_seed(seed, terra::spatSample(env_baseline, size = n_samp_b,
                                                    method = "random", na.rm = TRUE, as.df = TRUE))
  if (nrow(samp_b) == 0L) {
    add_issue("ERROR", "all_na", "<stack>", "Baseline raster returned zero complete non-NA cells.")
  }

  stat_rows <- list()
  for (v in valid_base_names) {
    if (!(v %in% names(samp_b))) next
    col <- samp_b[[v]]
    if (is.numeric(col)) {
      vfin <- col[is.finite(col)]
      sd_v <- if (length(vfin) > 1L) stats::sd(vfin) else 0.0
      mn_v <- if (length(vfin) > 0L) min(vfin) else NA_real_
      mx_v <- if (length(vfin) > 0L) max(vfin) else NA_real_
      me_v <- if (length(vfin) > 0L) mean(vfin) else NA_real_
      if (!is.finite(sd_v) || sd_v <= 0) {
        add_issue("WARNING", "zero_variance", v, "Baseline layer has zero variance across sampled cells.")
      }
      # Catch classic bioclim sign inversions (e.g. negative diurnal range BIO2 / annual range BIO7 / isothermality BIO3!)
      if (grepl("^bio(2|3|4|7|12|13|14|15|16|17)$", v, ignore.case = TRUE) && is.finite(mn_v) && mn_v < -1e-6) {
        add_issue("WARNING", "negative_positive_only_var", v,
                  sprintf("Layer '%s' contains negative values (min=%.4g); verify sign/formula integrity.", v, mn_v))
      }
      stat_rows[[v]] <- data.frame(layer = v, type = "continuous", min = mn_v, mean = me_v,
                                   max = mx_v, sd = sd_v, stringsAsFactors = FALSE)
    } else {
      stat_rows[[v]] <- data.frame(layer = v, type = "categorical", min = NA_real_, mean = NA_real_,
                                   max = NA_real_, sd = NA_real_, stringsAsFactors = FALSE)
    }
  }
  layer_stats <- if (length(stat_rows) > 0L) {
    ls_df <- do.call(rbind, stat_rows)
    rownames(ls_df) <- NULL
    ls_df
  } else {
    data.frame(layer = character(0), type = character(0), min = numeric(0),
               mean = numeric(0), max = numeric(0), sd = numeric(0), stringsAsFactors = FALSE)
  }

  # Audit ALL transfer scenario stacks (CRS, compareGeom, layer names, and unit/scale shifts)
  if (!is.null(scenarios)) {
    if (!is.list(scenarios)) stop("`scenarios` must be a named list of `SpatRaster`s.", call. = FALSE)
    sc_nms <- names(scenarios)
    if (is.null(sc_nms)) sc_nms <- paste0("S", seq_along(scenarios))
    for (si in seq_along(scenarios)) {
      r_s <- scenarios[[si]]
      snm <- sc_nms[si]
      if (!inherits(r_s, "SpatRaster")) {
        add_issue("ERROR", "scenario_type", snm, "Scenario entry is not a SpatRaster.")
        next
      }
      s_names <- names(r_s)
      if (any(is.na(s_names)) || any(!nzchar(trimws(s_names)))) {
        add_issue("ERROR", "empty_layer_names", snm,
                  sprintf("Scenario '%s' contains empty or NA layer name(s).", snm))
      }
      if (anyDuplicated(s_names) > 0L) {
        dups_s <- unique(s_names[duplicated(s_names)])
        add_issue("ERROR", "duplicate_layer_names", snm,
                  sprintf("Scenario '%s' contains duplicate layer name(s): %s", snm, paste(dups_s, collapse = ", ")))
      }
      miss_l <- setdiff(valid_base_names, s_names)
      if (length(miss_l) > 0L) {
        add_issue("ERROR", "missing_layers", snm,
                  sprintf("Scenario '%s' missing layer(s): %s", snm, paste(miss_l, collapse = ", ")))
      }
      extra_l <- setdiff(s_names[!is.na(s_names) & nzchar(trimws(s_names))], valid_base_names)
      if (length(extra_l) > 0L) {
        add_issue("INFO", "extra_layers", snm,
                  sprintf("Scenario '%s' has extra layer(s) not in baseline: %s", snm, paste(extra_l, collapse = ", ")))
      }
      s_crs <- terra::crs(r_s)
      crs_ok <- if (!is.na(base_crs) && nzchar(trimws(base_crs)) && !is.na(s_crs) && nzchar(trimws(s_crs))) {
        isTRUE(terra::same.crs(env_baseline, r_s))
      } else {
        identical(trimws(as.character(base_crs)), trimws(as.character(s_crs)))
      }
      if (!crs_ok) {
        add_issue("ERROR", "crs_mismatch", snm,
                  sprintf("Scenario '%s' CRS differs from baseline CRS.", snm))
      }
      geom_ok <- isTRUE(terra::compareGeom(env_baseline[[1L]], r_s[[1L]], lyrs = FALSE, crs = FALSE, stopOnError = FALSE))
      if (!geom_ok) {
        add_issue("ERROR", "geometry_mismatch", snm,
                  sprintf("Scenario '%s' grid geometry (extent, resolution, or dimensions) differs from baseline.", snm))
      }

      # Sample EVERY transfer scenario for extreme scale/unit shifts (e.g. deg vs rad, x10 temperature!)
      if (length(miss_l) == 0L && anyDuplicated(s_names) == 0L && length(valid_base_names) > 0L) {
        n_samp_s <- min(10000L, as.integer(sample_n), terra::ncell(r_s))
        samp_s <- .fesm_with_seed(as.integer(seed) + si, terra::spatSample(r_s[[valid_base_names]], size = n_samp_s,
                                                                           method = "random", na.rm = TRUE, as.df = TRUE))
        if (nrow(samp_s) == 0L) {
          add_issue("WARNING", "scenario_all_na", snm,
                    sprintf("Scenario '%s' returned zero complete non-NA sampled cells.", snm))
        } else {
          for (v in valid_base_names) {
            if (!(v %in% names(samp_b)) || !(v %in% names(samp_s))) next
            if (!is.numeric(samp_b[[v]]) || !is.numeric(samp_s[[v]])) next
            st_idx <- match(v, layer_stats$layer)
            if (is.na(st_idx)) next
            b_sd <- layer_stats$sd[st_idx]
            b_me <- layer_stats$mean[st_idx]
            s_me <- mean(samp_s[[v]], na.rm = TRUE)
            s_sd <- stats::sd(samp_s[[v]], na.rm = TRUE)
            if (is.finite(b_sd) && b_sd > 0 && is.finite(s_me)) {
              if (abs(s_me - b_me) / b_sd > 8.0 || (is.finite(s_sd) && s_sd > 0 && (s_sd / b_sd > 8.0 || b_sd / s_sd > 8.0))) {
                add_issue("WARNING", "unit_scale_mismatch", v,
                          sprintf("Severe distribution shift vs baseline in '%s': base mean=%.3g (sd=%.3g), transfer '%s' mean=%.3g (sd=%.3g).",
                                  v, b_me, b_sd, snm, s_me, s_sd))
              }
            }
          }
        }
      }
    }
  }

  # Audit occurrence counts if supplied
  taxon_counts <- NULL
  if (!is.null(occurrences) && is.data.frame(occurrences)) {
    sp_c <- if ("species" %in% names(occurrences)) "species" else NULL
    if (!is.null(sp_c)) {
      tb <- table(occurrences[[sp_c]])
      taxon_counts <- data.frame(species = names(tb), n_raw = as.integer(tb),
                                 below_min_occ = as.integer(tb) < as.integer(min_occ),
                                 stringsAsFactors = FALSE)
      n_low <- sum(taxon_counts$below_min_occ)
      if (n_low > 0L) {
        add_issue("INFO", "low_sample_taxa", "<occurrences>",
                  sprintf("%d/%d taxa have fewer than min_occ=%d raw records.", n_low, nrow(taxon_counts), min_occ))
      }
    }
  }

  issues_df <- if (length(issues) > 0L) do.call(rbind, issues) else data.frame(
    severity = character(0), check = character(0), layer = character(0),
    detail = character(0), stringsAsFactors = FALSE
  )
  passed <- !any(issues_df$severity == "ERROR")

  structure(
    list(pass = passed, issues = issues_df, layer_stats = layer_stats, taxon_counts = taxon_counts),
    class = "esm_preflight"
  )
}

#' @export
print.esm_preflight <- function(x, ...) {
  n_err <- sum(x$issues$severity == "ERROR")
  n_wrn <- sum(x$issues$severity == "WARNING")
  cat(sprintf("<esm_preflight> pass=%s | %d ERROR(s), %d WARNING(s) | %d baseline layer(s)\n",
              x$pass, n_err, n_wrn, nrow(x$layer_stats)))
  if (nrow(x$issues) > 0L) {
    for (i in seq_len(min(10L, nrow(x$issues)))) {
      cat(sprintf("  [%s] %s (%s): %s\n",
                  x$issues$severity[i], x$issues$check[i], x$issues$layer[i], x$issues$detail[i]))
    }
  }
  invisible(x)
}
