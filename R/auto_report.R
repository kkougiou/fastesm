# Pure-R base64 encoder for self-contained HTML5 PNG embedding (zero external deps)
.fesm_raw_to_base64 <- function(raw_bytes) {
  n <- length(raw_bytes)
  if (n == 0L) return("")
  b64 <- c(LETTERS, letters, as.character(0:9), "+", "/")
  ints <- as.integer(raw_bytes)
  pad <- (3L - (n %% 3L)) %% 3L
  if (pad > 0L) ints <- c(ints, rep(0L, pad))
  m <- matrix(ints, nrow = 3L)
  b1 <- m[1L, ]
  b2 <- m[2L, ]
  b3 <- m[3L, ]
  c1 <- bitwShiftR(b1, 2L)
  c2 <- bitwOr(bitwShiftL(bitwAnd(b1, 3L), 4L), bitwShiftR(b2, 4L))
  c3 <- bitwOr(bitwShiftL(bitwAnd(b2, 15L), 2L), bitwShiftR(b3, 6L))
  c4 <- bitwAnd(b3, 63L)
  out_idx <- as.integer(rbind(c1, c2, c3, c4)) + 1L
  chars <- b64[out_idx]
  if (pad == 1L) {
    chars[length(chars)] <- "="
  } else if (pad == 2L) {
    chars[(length(chars) - 1L):length(chars)] <- "="
  }
  paste0(chars, collapse = "")
}

.fesm_html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

.fesm_df_to_html <- function(df, max_rows = 100L) {
  if (!is.data.frame(df) || nrow(df) == 0L) return("<p><em>No rows.</em></p>")
  trunc_note <- ""
  if (nrow(df) > max_rows) {
    trunc_note <- sprintf("<p class=\"note\">Showing first %d of %d rows (full table in CSV).</p>",
                          max_rows, nrow(df))
    df <- df[seq_len(max_rows), , drop = FALSE]
  }
  hdr <- paste0("<tr>", paste0("<th>", .fesm_html_escape(names(df)), "</th>", collapse = ""), "</tr>")
  rows <- vapply(seq_len(nrow(df)), function(i) {
    vals <- vapply(df[i, , drop = FALSE], function(v) {
      if (is.numeric(v)) {
        ifelse(is.na(v), "NA", formatC(v, digits = 4, format = "fg"))
      } else {
        ifelse(is.na(v), "NA", as.character(v))
      }
    }, character(1))
    paste0("<tr>", paste0("<td>", .fesm_html_escape(vals), "</td>", collapse = ""), "</tr>")
  }, character(1))
  paste0(
    "<div class=\"tbl-wrap\"><table><thead>", hdr, "</thead><tbody>",
    paste0(rows, collapse = "\n"), "</tbody></table></div>", trunc_note
  )
}

.fesm_file_sha256 <- function(path) {
  sha_fn <- get0("sha256sum", envir = asNamespace("tools"), mode = "function")
  if (is.function(sha_fn)) {
    return(unname(as.character(sha_fn(path))))
  }
  paste0("md5:", unname(as.character(tools::md5sum(path))))
}

#' Export Reproducible HTML Reports, Figures, Tables & Self-Contained Replay Bundles
#'
#' Exports publication-ready diagnostic plots, structured summary tables (CSVs,
#' ODMAP v1.0 protocol table, optional Excel workbook), a self-contained HTML5
#' report (via `rmarkdown`/Pandoc when available, or an offline zero-dependency
#' HTML5 + base64 PNG renderer when `use_pandoc = "never"` or Pandoc is absent),
#' and self-contained reproducible `.R` / `.Rmd` replay bundles with serialized
#' RDS inputs and SHA-256 integrity manifests.
#'
#' @details
#' - **Self-contained replay (`format %in% c("r_script", "rmd", "bundle")`):**
#'   Serializes the exact `dataset` and `folds` along with `fit$refit_args`,
#'   `ensemble` constituent `refit_args` + consensus settings, and `eval`
#'   specifications into `inputs/replay_bundle.rds` accompanied by
#'   `inputs/replay_manifest_sha256.csv`. Executing the generated `esm_replay.R`
#'   verifies the SHA-256 hash, re-fits `esm_fit()` / `esm_ensemble()`,
#'   re-evaluates `esm_evaluate()`, and confirms numerical agreement with the
#'   recorded metrics and selected threshold.
#' - **Zero-Pandoc fallback:** Setting `use_pandoc = "never"` (or running on a
#'   machine without Pandoc) produces a complete standalone `esm_report.html`
#'   with inline CSS, formatted tables, and base64-embedded PNG figures.
#'
#' @param out_dir Output directory path (created recursively if needed).
#' @param study Optional `"esm_study"` object from [esm_run_study()].
#' @param fit Optional `"esm_fit"` object from [esm_fit()].
#' @param ensemble Optional `"esm_ensemble"` object from [esm_ensemble()].
#' @param eval Optional `"esm_eval"` object from [esm_evaluate()].
#' @param dataset Optional `"esm_dataset"` (used for fold plots and exact replay).
#' @param folds Optional `"esm_folds"` object from [esm_make_folds()].
#' @param projection Optional `"esm_projection"` object from [esm_project()].
#' @param eval_strip Optional `"esm_eval_strip"` object from [esm_eval_strip()].
#' @param shapley Optional `"esm_shapley"` object from [esm_shapley()].
#' @param ale Optional `"esm_ale"` object from [esm_ale()].
#' @param explain_shift Optional `"esm_explain_shift"` object from
#'   [esm_explain_shift()].
#' @param niche Optional `"esm_niche_overlap"` object from [esm_niche_overlap()].
#' @param variance Optional `data.frame` from [esm_variance_partition()].
#' @param odmap Optional ODMAP v1.0 `data.frame` from [esm_extract_odmap()]
#'   (auto-generated when `NULL` and `fit`, `ensemble`, `projection`, or `study`
#'   is supplied).
#' @param habitat_mask Optional `"esm_habitat_mask"` object from
#'   [esm_mask_habitat()].
#' @param connectivity Optional duck-typed `"biodiv_connectivity"` object from
#'   \pkg{fastbiodiv}.
#' @param cnfa Optional `"esm_cnfa"` object from [esm_cnfa()].
#' @param niche_truncation Optional `"esm_niche_truncation"` object from
#'   [esm_niche_truncation()].
#' @param dispersal Optional `"esm_dispersal_sim"` object from
#'   [esm_simulate_dispersal()].
#' @param proc Optional `"esm_proc"` object from [esm_proc()].
#' @param jackknife Optional `"esm_jackknife"` object from [esm_jackknife()].
#' @param null_test Optional `"esm_null_test"` object from [esm_null_test()].
#' @param format Output format: `"html"` (default; standalone HTML5 report +
#'   plots/tables), `"rmd"` (R Markdown source + replay bundle), `"r_script"`
#'   (executable replay `.R` script + replay bundle), or `"bundle"` (all of the
#'   above: HTML + Rmd + replay `.R` + RDS/SHA-256 inputs + plots + tables).
#' @param use_pandoc Pandoc control for HTML generation: `"auto"` (default; uses
#'   `rmarkdown::render()` if Pandoc is available and the built-in HTML renderer otherwise)
#'   or `"never"` (always uses the built-in HTML renderer).
#' @param title Report heading (default `"ESM-verse Analysis Report"`).
#' @param write_xlsx Logical; if `TRUE` (default) and `openxlsx` is installed,
#'   writes a combined multi-sheet `esm_summary_tables.xlsx` workbook.
#' @param dpi Output raster DPI for exported PNG figures (default `300L`).
#'
#' @return Invisibly returns an object of class `"esm_report"` (a list with
#'   `$out_dir`, `$format`, `$renderer`, `$plots`, `$tables`, `$html`, `$rmd`,
#'   `$r_script`, `$replay_bundle`, and `$manifest_sha256`).
#' @references
#' Zurell, D., Franklin, J., König, C., Bouchet, P. J., Dormann, C. F., Elith,
#' J., Fandos, G., Feng, X., Guillera-Arroita, G., Guisan, A., Lahoz-Monfort,
#' J. J., Leitão, P. J., Park, D. S., Peterson, A. T., Rapacciuolo, G.,
#' Schmatz, D. R., Schröder, B., Serra-Diaz, J. M., Thuiller, W., Yates, K. L.,
#' Zimmermann, N. E. & Merow, C. (2020). A standard protocol for reporting
#' species distribution models. *Ecography*, 43(9), 1261-1277.
#' <https://doi.org/10.1111/ecog.04960>.
#'
#' Merow, C., Maitner, B. S., Owens, H. L., Kass, J. M., Enquist, B. J.,
#' Jetz, W. & Guralnick, R. (2019). Species' range model metadata standards:
#' RMMS. *Global Ecology and Biogeography*, 28(12), 1912-1924.
#' <https://doi.org/10.1111/geb.12993>.
#' @export
esm_report <- function(out_dir,
                       study = NULL,
                       fit = NULL,
                       ensemble = NULL,
                       eval = NULL,
                       dataset = NULL,
                       folds = NULL,
                       projection = NULL,
                       eval_strip = NULL,
                       shapley = NULL,
                       ale = NULL,
                       explain_shift = NULL,
                       niche = NULL,
                       variance = NULL,
                       odmap = NULL,
                       habitat_mask = NULL,
                       connectivity = NULL,
                       cnfa = NULL,
                       niche_truncation = NULL,
                       dispersal = NULL,
                       proc = NULL,
                       jackknife = NULL,
                       null_test = NULL,
                       format = c("html", "rmd", "r_script", "bundle"),
                       use_pandoc = c("auto", "never"),
                       title = "ESM-verse Analysis Report",
                       write_xlsx = TRUE,
                       dpi = 300L) {
  if (!is.character(out_dir) || length(out_dir) != 1L || !nzchar(out_dir)) {
    stop("`out_dir` must be a non-empty directory path.", call. = FALSE)
  }
  format     <- match.arg(format)
  use_pandoc <- match.arg(use_pandoc)
  if (!is.character(title) || length(title) != 1L) title <- "ESM-verse Analysis Report"

  plot_dir  <- file.path(out_dir, "plots")
  table_dir <- file.path(out_dir, "tables")
  dir.create(plot_dir,  recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  written_plots  <- character(0)
  written_tables <- character(0)
  xlsx_sheets    <- list()
  table_cache    <- list()

  save_png <- function(p, nm, width = 7.0, height = 5.0) {
    if (is.null(p) || !requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
    fp <- file.path(plot_dir, paste0(nm, ".png"))
    if (requireNamespace("ragg", quietly = TRUE)) {
      ggplot2::ggsave(fp, plot = p, device = ragg::agg_png, width = width, height = height,
                      units = "in", dpi = as.integer(dpi), bg = "white")
    } else {
      ggplot2::ggsave(fp, plot = p, width = width, height = height,
                      units = "in", dpi = as.integer(dpi), bg = "white")
    }
    written_plots[nm] <<- fp
  }

  save_tbl <- function(df, nm) {
    if (!is.data.frame(df) || nrow(df) == 0L) return(invisible(NULL))
    fp <- file.path(table_dir, paste0(nm, ".csv"))
    utils::write.csv(df, fp, row.names = FALSE)
    written_tables[nm] <<- fp
    table_cache[[nm]]  <<- df
    xlsx_sheets[[substr(nm, 1L, 31L)]] <<- df
  }

  # 1. Tables & plots across v1.0.x + v1.1.0 objects
  if (!is.null(study) && inherits(study, "esm_study")) {
    if (!is.null(study$eval_summary)) save_tbl(study$eval_summary, "eval_summary")
    if (!is.null(study$src_summary))  save_tbl(study$src_summary,  "src_summary")
    if (!is.null(study$var_contrib))  save_tbl(study$var_contrib,  "var_importance")
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      try(save_png(esm_plot_eval(study), "01_eval_summary", 7.0, 4.8), silent = TRUE)
      try(save_png(esm_plot_vi(study),   "02_var_importance", 7.0, 5.2), silent = TRUE)
      try(save_png(esm_plot_src(study),  "03_src_summary", 8.0, 5.5), silent = TRUE)
    }
  }

  if (!is.null(eval) && inherits(eval, "esm_eval")) {
    save_tbl(eval$metrics, "eval_metrics")
    if (!is.null(eval$calibration_bins)) save_tbl(eval$calibration_bins, "calibration_bins")
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      try(save_png(esm_plot_eval(eval), "eval_metrics", 6.5, 4.5), silent = TRUE)
      try(save_png(esm_plot_calibration(eval), "calibration_reliability", 5.5, 5.5), silent = TRUE)
    }
  }

  if (!is.null(fit) && inherits(fit, "esm_fit")) {
    save_tbl(fit$var_contrib,  "var_contrib")
    save_tbl(fit$pair_weights, "pair_weights")
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      try(save_png(esm_plot_vi(fit), "var_contrib", 6.5, 4.8), silent = TRUE)
    }
  }

  if (!is.null(ensemble) && inherits(ensemble, "esm_ensemble")) {
    if (!is.null(ensemble$alg_table))   save_tbl(ensemble$alg_table,   "ensemble_algorithms")
    if (!is.null(ensemble$var_contrib)) save_tbl(ensemble$var_contrib, "ensemble_var_contrib")
  }

  if (!is.null(projection) && inherits(projection, "esm_projection")) {
    save_tbl(projection$src_summary, "projection_src")
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      try(save_png(esm_plot_src(projection), "projection_src", 7.5, 5.0), silent = TRUE)
    }
  }

  if (!is.null(eval_strip) && inherits(eval_strip, "esm_eval_strip")) {
    if (is.data.frame(eval_strip$curves)) save_tbl(eval_strip$curves, "eval_strip_curves")
    if (!is.null(eval_strip$plot) && inherits(eval_strip$plot, "ggplot")) {
      try(save_png(eval_strip$plot, "eval_strip_response_curves", 8.0, 5.5), silent = TRUE)
    }
  }

  if (!is.null(shapley) && inherits(shapley, "esm_shapley")) {
    if (is.data.frame(shapley$importance)) save_tbl(shapley$importance, "shapley_importance")
    else if (is.data.frame(shapley$summary)) save_tbl(shapley$summary, "shapley_summary")
  }

  if (!is.null(ale) && inherits(ale, "esm_ale")) {
    if (is.data.frame(ale$curves)) save_tbl(ale$curves, "ale_curves")
    else if (is.data.frame(ale$summary)) save_tbl(ale$summary, "ale_summary")
  }

  if (!is.null(explain_shift) && inherits(explain_shift, "esm_explain_shift")) {
    if (is.data.frame(explain_shift$summary)) save_tbl(explain_shift$summary, "explain_shift_summary")
  }

  if (!is.null(folds) && !is.null(dataset)) {
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      try(save_png(esm_plot_folds(folds, dataset), "cv_folds_geodist", 9.0, 4.5), silent = TRUE)
    }
  }

  if (!is.null(niche) && inherits(niche, "esm_niche_overlap")) {
    nd_df <- data.frame(
      Schoener_D  = niche$D,
      Hellinger_I = niche$I,
      Unfilling   = unname(niche$coue["unfilling"]),
      Stability   = unname(niche$coue["stability"]),
      Expansion   = unname(niche$coue["expansion"]),
      stringsAsFactors = FALSE
    )
    if (!is.null(niche$niche_dyn)) {
      nd_df$Abandonment <- unname(niche$niche_dyn["abandonment"])
      nd_df$Pioneering  <- unname(niche$niche_dyn["pioneering"])
    }
    save_tbl(nd_df, "niche_overlap_summary")
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      try(save_png(esm_plot_niche(niche), "niche_overlap_coue", 6.2, 5.8), silent = TRUE)
    }
  }

  if (!is.null(habitat_mask) && inherits(habitat_mask, "esm_habitat_mask")) {
    save_tbl(habitat_mask$summary, "habitat_mask_aoh_summary")
  }

  if (!is.null(connectivity) && (inherits(connectivity, "biodiv_connectivity") || is.list(connectivity))) {
    if (is.data.frame(connectivity[["patches"]])) save_tbl(connectivity[["patches"]], "connectivity_patches")
    if (is.list(connectivity[["circuit"]])) {
      if (is.data.frame(connectivity[["circuit"]][["diagnostics"]])) {
        save_tbl(connectivity[["circuit"]][["diagnostics"]], "connectivity_circuit_diagnostics")
      }
      if (is.matrix(connectivity[["circuit"]][["effective_resistance"]])) {
        rm_df <- as.data.frame(connectivity[["circuit"]][["effective_resistance"]])
        rm_df <- cbind(source = rownames(connectivity[["circuit"]][["effective_resistance"]]), rm_df)
        save_tbl(rm_df, "connectivity_effective_resistance")
      }
    }
  }

  if (!is.null(variance) && is.data.frame(variance)) {
    save_tbl(variance, "variance_partition")
  }

  if (!is.null(cnfa) && inherits(cnfa, "esm_cnfa")) {
    fac_df <- data.frame(
      variable = names(cnfa$s_factor),
      m_factor = as.numeric(cnfa$m_factor),
      s_factor = as.numeric(cnfa$s_factor),
      d_factor = if (!is.null(cnfa$d_factor)) as.numeric(cnfa$d_factor) else NA_real_,
      v_factor = if (!is.null(cnfa$v_factor)) as.numeric(cnfa$v_factor) else NA_real_,
      stringsAsFactors = FALSE
    )
    save_tbl(fac_df, "cnfa_factors")
    save_tbl(data.frame(
      marginality   = cnfa$marginality,
      sensitivity   = cnfa$sensitivity,
      departure     = cnfa$departure,
      vulnerability = cnfa$vulnerability,
      stringsAsFactors = FALSE
    ), "cnfa_summary")
  } else if (!is.null(cnfa) && inherits(cnfa, "esm_cnfa_batch") && is.data.frame(cnfa$summary)) {
    save_tbl(cnfa$summary, "cnfa_batch_summary")
  }

  if (!is.null(niche_truncation) && inherits(niche_truncation, "esm_niche_truncation")) {
    save_tbl(data.frame(
      PNTI        = niche_truncation$PNTI,
      risk_tier   = niche_truncation$risk_tier,
      n_occ_input = niche_truncation$n_occ_input,
      n_occ_used  = niche_truncation$n_occ_used,
      stringsAsFactors = FALSE
    ), "niche_truncation_pnti")
  }

  if (!is.null(dispersal) && inherits(dispersal, "esm_dispersal_sim")) {
    save_tbl(dispersal$trajectory, "dispersal_trajectory")
  }

  if (!is.null(proc) && inherits(proc, "esm_proc")) {
    save_tbl(data.frame(
      ratio_full = proc$ratio_full,
      mean_ratio = proc$mean_ratio,
      sd_ratio   = proc$sd_ratio,
      p_value    = proc$p_value,
      omission_E = proc$omission_E,
      stringsAsFactors = FALSE
    ), "proc_summary")
  }

  if (!is.null(jackknife) && inherits(jackknife, "esm_jackknife")) {
    save_tbl(jackknife$table, "jackknife_summary")
  }

  if (!is.null(null_test) && inherits(null_test, "esm_null_test")) {
    save_tbl(null_test$summary, "null_test_summary")
  }

  # Auto-export ODMAP v1.0 protocol table when possible
  if (is.null(odmap)) {
    obj_od <- if (!is.null(projection)) projection else if (!is.null(fit)) fit else if (!is.null(ensemble)) ensemble else if (!is.null(study)) study else NULL
    if (!is.null(obj_od)) {
      odmap <- tryCatch(esm_extract_odmap(obj_od), error = function(e) NULL)
    }
  }
  if (!is.null(odmap) && is.data.frame(odmap)) {
    save_tbl(odmap, "odmap_v1")
  }

  if (isTRUE(write_xlsx) && length(xlsx_sheets) > 0L && requireNamespace("openxlsx", quietly = TRUE)) {
    xf <- file.path(table_dir, "esm_summary_tables.xlsx")
    wb <- openxlsx::createWorkbook()
    for (sn in names(xlsx_sheets)) {
      openxlsx::addWorksheet(wb, sn)
      openxlsx::writeData(wb, sn, xlsx_sheets[[sn]])
    }
    openxlsx::saveWorkbook(wb, xf, overwrite = TRUE)
    written_tables["xlsx_workbook"] <- xf
  }

  # 2. Self-contained replay bundle (Audit I1): serialize dataset, folds, refit_args, ensemble & eval specs + SHA-256
  replay_bundle_path   <- NULL
  manifest_sha256_path <- NULL
  r_script_path        <- NULL
  rmd_path             <- NULL
  html_path            <- NULL
  renderer_used        <- "none"

  need_replay <- format %in% c("r_script", "rmd", "bundle")
  if (need_replay) {
    inputs_dir <- file.path(out_dir, "inputs")
    dir.create(inputs_dir, recursive = TRUE, showWarnings = FALSE)

    fit_spec <- NULL
    if (!is.null(fit) && inherits(fit, "esm_fit")) {
      fit_spec <- list(
        refit_args = fit$refit_args,
        seed       = if (!is.null(fit$provenance$seed)) as.integer(fit$provenance$seed) else 1L
      )
    }

    ensemble_spec <- NULL
    if (!is.null(ensemble) && inherits(ensemble, "esm_ensemble")) {
      m_fits <- if (!is.null(ensemble$input_fits)) ensemble$input_fits else ensemble$fits
      ensemble_spec <- list(
        member_specs = lapply(m_fits, function(fi) {
          list(
            refit_args = fi$refit_args,
            seed       = if (!is.null(fi$provenance$seed)) as.integer(fi$provenance$seed) else 1L
          )
        }),
        ens_args = list(
          method             = ensemble$provenance$method,
          weighting          = ensemble$provenance$weighting,
          min_weight         = ensemble$provenance$min_weight,
          threshold_method   = ensemble$provenance$threshold_method,
          zero_weight_policy = ensemble$provenance$zero_weight_policy
        )
      )
    }

    eval_spec <- NULL
    if (!is.null(eval) && inherits(eval, "esm_eval")) {
      up_stage <- if (!is.list(eval$provenance$upstream)) "" else as.character(eval$provenance$upstream$stage %||% "")
      target_kind <- if (identical(up_stage, "fit_esm_ensemble") || (is.null(fit) && !is.null(ensemble))) {
        "ensemble"
      } else {
        "fit"
      }
      eval_spec <- list(
        target             = target_kind,
        eval_args          = list(
          threshold_source = eval$provenance$threshold_source,
          threshold_method = eval$provenance$threshold_method,
          boyce_window     = eval$provenance$boyce_window,
          boyce_steps      = eval$provenance$boyce_steps,
          sfbi_method      = eval$provenance$sfbi_method_requested,
          sfbi_ktry        = eval$provenance$sfbi_ktry,
          n_cal_bins       = eval$provenance$n_cal_bins,
          eval_design      = eval$provenance$eval_design_requested
        ),
        recorded_metrics   = eval$metrics,
        recorded_threshold = eval$thresholds$selected
      )
    }

    replay_payload <- list(
      schema          = "fastesm_replay_bundle_v1",
      created_utc     = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      fastesm_version = as.character(utils::packageVersion("fastesm")),
      r_version       = as.character(getRversion()),
      dataset         = dataset,
      folds           = folds,
      fit_spec        = fit_spec,
      ensemble_spec   = ensemble_spec,
      eval_spec       = eval_spec,
      clamping_mode   = if (!is.null(projection) && is.list(projection$provenance)) projection$provenance$clamp else NULL
    )

    replay_bundle_path <- file.path(inputs_dir, "replay_bundle.rds")
    saveRDS(replay_payload, replay_bundle_path)
    bundle_sha <- .fesm_file_sha256(replay_bundle_path)
    manifest_df <- data.frame(
      file   = "inputs/replay_bundle.rds",
      sha256 = bundle_sha,
      bytes  = as.numeric(file.info(replay_bundle_path)$size),
      stringsAsFactors = FALSE
    )
    manifest_sha256_path <- file.path(inputs_dir, "replay_manifest_sha256.csv")
    utils::write.csv(manifest_df, manifest_sha256_path, row.names = FALSE)

    replay_code <- c(
      "# Self-Contained Reproducible Replay Script generated by fastesm::esm_report()",
      sprintf("# Created UTC: %s | fastesm %s | R %s",
              replay_payload$created_utc, replay_payload$fastesm_version, replay_payload$r_version),
      "",
      "suppressPackageStartupMessages(library(fastesm))",
      "",
      "replay_dir <- if (exists('ESM_REPLAY_DIR', inherits = FALSE)) ESM_REPLAY_DIR else '.'",
      "bundle_file   <- file.path(replay_dir, 'inputs', 'replay_bundle.rds')",
      "manifest_file <- file.path(replay_dir, 'inputs', 'replay_manifest_sha256.csv')",
      "stopifnot(file.exists(bundle_file), file.exists(manifest_file))",
      "",
      "# 1. Verify SHA-256 integrity of serialized input bundle",
      "manifest <- utils::read.csv(manifest_file, stringsAsFactors = FALSE)",
      "sha_fn <- get0('sha256sum', envir = asNamespace('tools'), mode = 'function')",
      "got_sha <- if (is.function(sha_fn)) unname(as.character(sha_fn(bundle_file))) else paste0('md5:', unname(as.character(tools::md5sum(bundle_file))))",
      "if (!identical(got_sha, manifest$sha256[1L])) {",
      "  stop('SHA-256 mismatch for inputs/replay_bundle.rds: expected ', manifest$sha256[1L], ', got ', got_sha)",
      "}",
      "",
      "bundle <- readRDS(bundle_file)",
      "fit_replayed <- NULL",
      "ensemble_replayed <- NULL",
      "eval_replayed <- NULL",
      "",
      "# 2. Replay esm_fit() when serialized dataset, folds, and fit_spec are present",
      "if (!is.null(bundle$dataset) && !is.null(bundle$folds) && !is.null(bundle$fit_spec)) {",
      "  fargs <- bundle$fit_spec$refit_args",
      "  fargs$dataset   <- bundle$dataset",
      "  fargs$folds     <- bundle$folds",
      "  fargs$seed      <- bundle$fit_spec$seed",
      "  fargs$n_threads <- 1L",
      "  fit_replayed <- do.call(fastesm::esm_fit, fargs)",
      "}",
      "",
      "# 3. Replay esm_ensemble() when serialized dataset, folds, and ensemble_spec are present",
      "if (!is.null(bundle$dataset) && !is.null(bundle$folds) && !is.null(bundle$ensemble_spec)) {",
      "  mem_fits <- lapply(bundle$ensemble_spec$member_specs, function(ms) {",
      "    fargs <- ms$refit_args",
      "    fargs$dataset   <- bundle$dataset",
      "    fargs$folds     <- bundle$folds",
      "    fargs$seed      <- ms$seed",
      "    fargs$n_threads <- 1L",
      "    do.call(fastesm::esm_fit, fargs)",
      "  })",
      "  eargs <- bundle$ensemble_spec$ens_args",
      "  eargs$multi_fit <- mem_fits",
      "  ensemble_replayed <- do.call(fastesm::esm_ensemble, eargs)",
      "}",
      "",
      "# 4. Replay esm_evaluate() and verify recorded metrics & selected threshold",
      "if (!is.null(bundle$eval_spec)) {",
      "  tgt <- if (identical(bundle$eval_spec$target, 'ensemble')) ensemble_replayed else fit_replayed",
      "  if (!is.null(tgt)) {",
      "    ev_args <- bundle$eval_spec$eval_args",
      "    ev_args$fit <- tgt",
      "    eval_replayed <- do.call(fastesm::esm_evaluate, ev_args)",
      "    rec_m <- bundle$eval_spec$recorded_metrics",
      "    new_m <- eval_replayed$metrics",
      "    num_cols <- names(rec_m)[vapply(rec_m, is.numeric, logical(1))]",
      "    for (cn in num_cols) {",
      "      a <- rec_m[[cn]][1L]; b <- new_m[[cn]][1L]",
      "      if (is.na(a) && is.na(b)) next",
      "      if (!is.finite(a) || !is.finite(b) || abs(a - b) > 1e-8) {",
      "        stop(sprintf('Replay metric drift on %s: recorded=%.8g vs replayed=%.8g', cn, a, b))",
      "      }",
      "    }",
      "    thr_rec <- bundle$eval_spec$recorded_threshold",
      "    thr_new <- eval_replayed$thresholds$selected",
      "    if (abs(thr_rec - thr_new) > 1e-8) {",
      "      stop(sprintf('Replay threshold drift: recorded=%.8g vs replayed=%.8g', thr_rec, thr_new))",
      "    }",
      "  }",
      "}",
      "",
      "replay_result <- list(fit = fit_replayed, ensemble = ensemble_replayed, eval = eval_replayed, sha256 = got_sha)"
    )

    if (format %in% c("r_script", "bundle")) {
      r_script_path <- file.path(out_dir, "esm_replay.R")
      writeLines(replay_code, con = r_script_path, useBytes = TRUE)
    }
  }

  # 3. R Markdown document (for format = "rmd", "bundle", or Pandoc-enabled "html")
  if (format %in% c("rmd", "bundle") || (format == "html" && use_pandoc == "auto")) {
    rmd_lines <- c(
      "---",
      sprintf("title: \"%s\"", gsub("\"", "\\\\\"", title)),
      sprintf("date: \"%s\"", format(Sys.Date(), "%Y-%m-%d")),
      "output:",
      "  html_document:",
      "    self_contained: true",
      "    theme: flatly",
      "    toc: true",
      "---",
      "",
      "```{r setup, include=FALSE}",
      "knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)",
      "```",
      "",
      "## Session & Provenance Summary",
      "",
      sprintf("- **Package:** `fastesm` %s (R %s)", as.character(utils::packageVersion("fastesm")), as.character(getRversion())),
      sprintf("- **Generated (UTC):** %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC")),
      sprintf("- **Tables exported:** %d | **Plots exported:** %d", length(table_cache), length(written_plots)),
      ""
    )
    if (!is.null(manifest_sha256_path)) {
      rmd_lines <- c(
        rmd_lines,
        "## Reproducible Input Bundle",
        "",
        "Input dataset, folds, and model specifications are archived in `inputs/replay_bundle.rds` with SHA-256 verification in `inputs/replay_manifest_sha256.csv`.",
        ""
      )
    }
    if (length(table_cache) > 0L) {
      rmd_lines <- c(rmd_lines, "## Summary Tables", "")
      for (tn in names(table_cache)) {
        rmd_lines <- c(
          rmd_lines,
          sprintf("### %s", tn),
          "",
          sprintf("```{r tbl_%s}", gsub("[^A-Za-z0-9_]", "_", tn)),
          sprintf("df_tmp <- utils::read.csv(%s, stringsAsFactors = FALSE)", deparse(written_tables[[tn]])),
          "knitr::kable(utils::head(df_tmp, 50L))",
          "```",
          ""
        )
      }
    }
    if (length(written_plots) > 0L) {
      rmd_lines <- c(rmd_lines, "## Diagnostic Figures", "")
      for (pn in names(written_plots)) {
        rmd_lines <- c(
          rmd_lines,
          sprintf("### %s", pn),
          "",
          sprintf("![](%s)", normalizePath(written_plots[[pn]], winslash = "/", mustWork = FALSE)),
          ""
        )
      }
    }
    if (format %in% c("rmd", "bundle")) {
      rmd_path <- file.path(out_dir, "esm_report.Rmd")
      writeLines(rmd_lines, con = rmd_path, useBytes = TRUE)
    }
  }

  # 4. Self-contained HTML rendering (Pandoc if allowed & available, else pure zero-dependency HTML5)
  if (format %in% c("html", "bundle")) {
    html_path <- file.path(out_dir, "esm_report.html")
    tried_pandoc <- FALSE
    if (use_pandoc == "auto" &&
        requireNamespace("rmarkdown", quietly = TRUE) &&
        isTRUE(tryCatch(rmarkdown::pandoc_available(), error = function(e) FALSE))) {
      tmp_rmd <- if (!is.null(rmd_path)) rmd_path else file.path(out_dir, "_esm_report_tmp.Rmd")
      if (is.null(rmd_path)) writeLines(rmd_lines, con = tmp_rmd, useBytes = TRUE)
      ok_p <- tryCatch({
        rmarkdown::render(tmp_rmd, output_file = basename(html_path), output_dir = out_dir, quiet = TRUE)
        file.exists(html_path)
      }, error = function(e) FALSE)
      if (is.null(rmd_path) && file.exists(tmp_rmd)) unlink(tmp_rmd)
      if (isTRUE(ok_p)) {
        tried_pandoc <- TRUE
        renderer_used <- "pandoc_rmarkdown"
      }
    }

    if (!tried_pandoc) {
      renderer_used <- "pure_html5"
      sections <- character(0)
      meta_df <- data.frame(
        Field = c("Package", "R Version", "Generated (UTC)", "Exported Tables", "Exported Figures", "Replay Bundle"),
        Value = c(
          paste("fastesm", as.character(utils::packageVersion("fastesm"))),
          as.character(getRversion()),
          format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"),
          as.character(length(table_cache)),
          as.character(length(written_plots)),
          if (!is.null(replay_bundle_path)) basename(replay_bundle_path) else "none"
        ),
        stringsAsFactors = FALSE
      )
      sections <- c(sections, "<h2>Session &amp; Provenance</h2>", .fesm_df_to_html(meta_df))

      if (length(table_cache) > 0L) {
        sections <- c(sections, "<h2>Summary Tables</h2>")
        for (tn in names(table_cache)) {
          sections <- c(sections,
                        sprintf("<h3>%s</h3>", .fesm_html_escape(tn)),
                        .fesm_df_to_html(table_cache[[tn]]))
        }
      }
      if (length(written_plots) > 0L) {
        sections <- c(sections, "<h2>Diagnostic Figures</h2>")
        for (pn in names(written_plots)) {
          fp <- written_plots[[pn]]
          if (file.exists(fp)) {
            sz <- file.info(fp)$size
            raw_b <- readBin(fp, what = "raw", n = sz)
            b64 <- .fesm_raw_to_base64(raw_b)
            sections <- c(
              sections,
              sprintf("<figure><figcaption>%s</figcaption><img src=\"data:image/png;base64,%s\" alt=\"%s\"/></figure>",
                      .fesm_html_escape(pn), b64, .fesm_html_escape(pn))
            )
          }
        }
      }

      html_doc <- c(
        "<!DOCTYPE html>",
        "<html lang=\"en\">",
        "<head>",
        "<meta charset=\"UTF-8\"/>",
        sprintf("<title>%s</title>", .fesm_html_escape(title)),
        "<style>",
        "body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;max-width:1080px;margin:2rem auto;padding:0 1.25rem;color:#111827;background:#ffffff;line-height:1.5;}",
        "h1{border-bottom:2px solid #1f2937;padding-bottom:0.4rem;}",
        "h2{margin-top:2rem;color:#1f2937;border-bottom:1px solid #e5e7eb;padding-bottom:0.25rem;}",
        "h3{margin-top:1.25rem;color:#374151;}",
        ".tbl-wrap{overflow-x:auto;margin:0.75rem 0;}",
        "table{border-collapse:collapse;width:100%;font-size:0.9rem;}",
        "th,td{border:1px solid #d1d5db;padding:0.4rem 0.6rem;text-align:left;}",
        "th{background:#f3f4f6;font-weight:600;}",
        "figure{margin:1.25rem 0;padding:0.75rem;border:1px solid #e5e7eb;border-radius:6px;background:#ffffff;}",
        "figcaption{font-weight:600;margin-bottom:0.5rem;color:#374151;}",
        "img{max-width:100%;height:auto;display:block;}",
        ".note{font-size:0.85rem;color:#6b7280;}",
        "</style>",
        "</head>",
        "<body>",
        sprintf("<h1>%s</h1>", .fesm_html_escape(title)),
        sections,
        "</body>",
        "</html>"
      )
      writeLines(html_doc, con = html_path, useBytes = TRUE)
    }
  }

  out_rep <- structure(
    list(
      out_dir         = out_dir,
      format          = format,
      renderer        = renderer_used,
      plots           = written_plots,
      tables          = written_tables,
      html            = html_path,
      rmd             = rmd_path,
      r_script        = r_script_path,
      replay_bundle   = replay_bundle_path,
      manifest_sha256 = manifest_sha256_path
    ),
    class = "esm_report"
  )
  invisible(.fesm_attach_meta(
    out_rep,
    function_name = "esm_report",
    algorithm     = format,
    engine_used   = renderer_used,
    n_threads     = 1L,
    seed          = NA_integer_,
    parity_ref    = "Zurell2020;Merow2019"
  ))
}

#' @noRd
esm_auto_report <- function(out_dir,
                            study = NULL,
                            fit = NULL,
                            eval = NULL,
                            dataset = NULL,
                            folds = NULL,
                            projection = NULL,
                            niche = NULL,
                            variance = NULL,
                            odmap = NULL,
                            cnfa = NULL,
                            niche_truncation = NULL,
                            dispersal = NULL,
                            proc = NULL,
                            jackknife = NULL,
                            null_test = NULL,
                            write_xlsx = TRUE,
                            dpi = 600L) {
  esm_report(
    out_dir          = out_dir,
    study            = study,
    fit              = fit,
    eval             = eval,
    dataset          = dataset,
    folds            = folds,
    projection       = projection,
    niche            = niche,
    variance         = variance,
    odmap            = odmap,
    cnfa             = cnfa,
    niche_truncation = niche_truncation,
    dispersal        = dispersal,
    proc             = proc,
    jackknife        = jackknife,
    null_test        = null_test,
    format           = "bundle",
    use_pandoc       = "never",
    write_xlsx       = write_xlsx,
    dpi              = dpi
  )
}
