#' Paired Multi-Formulation RF-ESM Comparison on Identical Folds
#'
#' Automates multi-formulation ESM experiments (e.g., `CC_LULC` vs. `CC_only`
#' vs. `LULC_only`) from a named predictor `blocks` list on the **exact same
#' `dataset` and `folds`** so paired comparisons have zero fold-split noise.
#'
#' @param dataset An `"esm_dataset"` object.
#' @param blocks Named list of character vectors assigning predictors to blocks
#'   (e.g., `list(climate = ..., lulc = ..., static = ...)`).
#' @param formulations Optional named list mapping formulation names to block
#'   names in `blocks`. Defaults to one combined formulation (`All`) plus each
#'   block paired with any `"static"` block.
#' @param folds Optional shared `"esm_folds"` object (created once if `NULL`).
#' @param varselect_args Named list of arguments forwarded to
#'   [esm_select_predictors()] (or `NULL` to skip variable selection and use all
#'   formulation predictors directly).
#' @param fit_args Named list of arguments forwarded to [esm_fit()].
#' @param eval_args Named list of arguments forwarded to [esm_evaluate()].
#' @param seed Deterministic integer seed (default `1L`).
#'
#' @return An object of class `"esm_formulations"` with `$fits`, `$evals`,
#'   `$varselects`, `$folds`, and `$comparison` (`data.frame` of paired OOF
#'   metrics across formulations).
#' @references
#' Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming
#' limitations of modelling rare species by using ensembles of small models.
#' *Methods in Ecology and Evolution*, 6(10), 1210-1218.
#' <https://doi.org/10.1111/2041-210X.12403>.
#' @keywords internal
esm_run_formulations <- function(dataset,
                                 blocks,
                                 formulations = NULL,
                                 folds = NULL,
                                 varselect_args = list(method = "vif_only"),
                                 fit_args = list(),
                                 eval_args = list(),
                                 seed = 1L) {
  if (!inherits(dataset, "esm_dataset")) stop("`dataset` must be an `esm_dataset` object.", call. = FALSE)
  if (!is.list(blocks) || is.null(names(blocks)) || length(blocks) == 0L) {
    stop("`blocks` must be a non-empty named list of predictor character vectors.", call. = FALSE)
  }

  if (is.null(formulations)) {
    bnames <- names(blocks)
    formulations <- list(All = bnames)
    non_static <- setdiff(bnames, "static")
    for (bn in non_static) {
      formulations[[bn]] <- unique(c(bn, intersect("static", bnames)))
    }
  }
  if (is.null(folds)) {
    folds <- esm_make_folds(dataset, method = "spatial_block", seed = seed)
  }

  fits <- list(); evals <- list(); vss <- list(); rows <- list()
  for (fn in names(formulations)) {
    blk_sel <- intersect(as.character(formulations[[fn]]), names(blocks))
    cand_v <- unique(unlist(blocks[blk_sel], use.names = FALSE))
    cand_v <- intersect(cand_v, names(dataset$env_data))
    if (length(cand_v) < 2L) {
      warning(sprintf("Formulation '%s' has fewer than 2 available predictors; skipping.", fn), call. = FALSE)
      next
    }

    if (!is.null(varselect_args)) {
      va <- utils::modifyList(list(data = dataset, vars = cand_v, blocks = blocks[blk_sel],
                                   folds = folds, seed = seed), varselect_args)
      vs_f <- do.call(esm_select_predictors, va)
      use_v <- vs_f$selected_vars
      if (length(use_v) < 2L) use_v <- cand_v[seq_len(min(2L, length(cand_v)))]
      vss[[fn]] <- vs_f
    } else {
      use_v <- cand_v
    }

    fa <- utils::modifyList(list(dataset = dataset, vars = use_v, folds = folds, seed = seed), fit_args)
    ft <- suppressWarnings(do.call(esm_fit, fa))
    ea <- utils::modifyList(list(fit = ft), eval_args)
    ev <- do.call(esm_evaluate, ea)

    fits[[fn]]  <- ft
    evals[[fn]] <- ev
    m <- ev$metrics
    m$formulation <- fn
    m$n_vars      <- length(use_v)
    m$vars        <- paste(use_v, collapse = ", ")
    rows[[fn]] <- m
  }

  comp_df <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
  rownames(comp_df) <- NULL
  if (nrow(comp_df) > 0L) {
    comp_df$delta_AUC_vs_first <- comp_df$AUC - comp_df$AUC[1L]
    front <- c("formulation", "n_vars", "AUC", "delta_AUC_vs_first", "AUC_PR", "MaxTSS", "CBI", "Brier", "ECE")
    rest  <- setdiff(names(comp_df), front)
    comp_df <- comp_df[, c(intersect(front, names(comp_df)), rest), drop = FALSE]
  }

  structure(
    list(
      fits       = fits,
      evals      = evals,
      varselects = vss,
      folds      = folds,
      comparison = comp_df
    ),
    class = "esm_formulations"
  )
}

#' @export
print.esm_formulations <- function(x, ...) {
  cat(sprintf("<esm_formulations> %d formulation(s) on identical folds\n", nrow(x$comparison)))
  if (nrow(x$comparison) > 0L) {
    for (i in seq_len(nrow(x$comparison))) {
      r <- x$comparison[i, ]
      cat(sprintf("  %-14s (p=%2d): AUC=%.3f (%+.3f) | MaxTSS=%.3f | CBI=%.3f | Brier=%.3f\n",
                  r$formulation, r$n_vars, r$AUC, r$delta_AUC_vs_first, r$MaxTSS, r$CBI, r$Brier))
    }
  }
  invisible(x)
}

#' Multi-Factor Projection Uncertainty & Per-Cell Raster Variance Partitioning
#'
#' Quantifies the exact share of projection variance attributable to each
#' modeling/scenario uncertainty source (such as `gcm`, `ssp`, `period`,
#' `algorithm`, `pair` for between-bivariate-pair ESM epistemic variance,
#' `regime`, `seed`, `species`, or `formulation`) on either:
#' 1. a scalar summary `data.frame` / `"esm_projection"` / `"esm_study"` via
#'    sequential (Type I) and drop-one partial (Type II) ANOVA sum-of-squares
#'    decomposition; or
#' 2. a multi-layer `terra::SpatRaster`, named list of `SpatRaster`s, or
#'    `"esm_cube"` paired with a `design` factor table via compiled C++17
#'    OpenMP orthonormal QR subspace projection (`anova_type2`, `anova_type1`,
#'    or zero-dependency Henderson/ANOVA Method-of-Moments random-effects
#'    variance components `vc_mom`), with chunked GeoTIFF streaming and
#'    bit-identical `1T == 8T` parallelism.
#'
#' @param df A `data.frame` (e.g., `proj$src_summary` or `study$src_summary`),
#'   a multi-layer `terra::SpatRaster`, a list of `SpatRaster`s with matching
#'   geometry, or an `"esm_cube"` object.
#' @param response Character name of the numeric response column in scalar mode
#'   (default `"SRC_FullDisp"`). Ignored in raster mode.
#' @param factors Character vector of factor column names present in `df`
#'   (scalar mode) or `design` (raster mode; supports `"pair"`, `"gcm"`,
#'   `"ssp"`, `"period"`, `"algorithm"`, `"seed"`, etc.).
#' @param include_interactions Logical; if `TRUE`, includes all 2-way
#'   interactions (`^2`) among `factors` (default `FALSE`).
#' @param design Required `data.frame` in raster mode with `nrow(design)`
#'   matching the number of input raster layers and columns naming `factors`.
#' @param interactions Optional explicit 2-way interactions for raster mode
#'   supplied either as a character vector (e.g., `c("gcm:ssp")`) or a list of
#'   length-2 character vectors (e.g., `list(c("gcm", "ssp"))`).
#' @param method Raster partitioning method: `"anova_type2"` (default;
#'   marginality-respecting drop-one partial SS matching `stats::drop1(lm)` on
#'   additive models to `<= 1e-12`), `"anova_type1"` (sequential SS matching
#'   `stats::anova(lm)` to `<= 1e-12`), or `"vc_mom"` (zero-dependency unbiased
#'   Henderson/ANOVA Method-of-Moments random-effects variance components
#'   clamped at `>= 0` and normalized to `100%`).
#' @param na_action Handling of cells containing missing or non-finite layers in
#'   raster mode: `"omit_cell"` (default; emits `NA` shares for any cell with
#'   non-finite layer values) or `"refit_cell"` (solves cell-specific QR on the
#'   finite layers when all requested terms remain estimable).
#' @param var_tol Non-negative variance threshold below which a cell is treated
#'   as constant. The function returns `NA` variance shares and `NA` dominant source
#'   to avoid `0/0` (`NaN`). The default threshold is `1e-24`.
#' @param chunk_rows Positive integer number of raster rows processed per chunk
#'   (default `256L`).
#' @param filename Optional GeoTIFF path for chunked disk streaming in raster
#'   mode (written in `FLT8S` double precision; default `NULL` = in-memory).
#' @param overwrite Logical; allow overwriting an existing `filename`
#'   (default `FALSE`).
#' @param n_threads Integer OpenMP threads in raster mode (default `1L`).
#' @param cube_regime,cube_scenario,cube_species,cube_mode Optional selectors
#'   used when `df` is an `"esm_cube"` (`cube_mode = "species"` extracts binary
#'   species layers for a single `(cube_regime, cube_scenario)`; `cube_mode =
#'   "richness"` extracts one richness raster per `(regime, scenario)` row in
#'   `design`).
#'
#' @return An object of class `"esm_variance_partition"`. In scalar mode,
#'   returns `$table`, `$r_squared`, `$n`, `$response`, and `$factors`. In
#'   raster mode, returns `$raster` (multi-layer `SpatRaster` with
#'   `pct_<term>`, `pct_residual`, `total_var`, `total_sd`, `r_squared`, and
#'   `dominant_source`), `$table` (landscape mean, median, quartiles, IQR, and
#'   dominant-cell counts across valid cells), `$design`, `$r_squared` (median
#'   cell `R^2`), `$n` (number of valid non-constant cells), `$response`,
#'   `$factors`, and `$metadata`.
#' @references
#' Diniz-Filho, J. A. F., Bini, L. M., Rangel, T. F., Loyola, R. D., Hof, C.,
#' Nogués-Bravo, D. & Araújo, M. B. (2009). Partitioning and mapping
#' uncertainties in ensembles of forecasts of species turnover under climate
#' change. *Ecography*, 32(6), 897-906.
#' <https://doi.org/10.1111/j.1600-0587.2009.06196.x>.
#'
#' Buisson, L., Thuiller, W., Casajus, N., Lek, S. & Grenouillet, G. (2010).
#' Uncertainty in ensemble forecasting of species distribution. *Global Change
#' Biology*, 16(4), 1145-1157.
#' <https://doi.org/10.1111/j.1365-2486.2009.02000.x>.
#'
#' Thuiller, W., Guéguen, M., Renaud, J., Karger, D. N. & Zimmermann, N. E.
#' (2019). Uncertainty in ensembles of global biodiversity scenarios. *Nature
#' Communications*, 10(1), 1446.
#' <https://doi.org/10.1038/s41467-019-09519-w>.
#' @export
esm_variance_partition <- function(df,
                                   response = "SRC_FullDisp",
                                   factors = c("gcm", "ssp", "period", "regime"),
                                   include_interactions = FALSE,
                                   design = NULL,
                                   interactions = NULL,
                                   method = c("anova_type2", "anova_type1", "vc_mom"),
                                   na_action = c("omit_cell", "refit_cell"),
                                   var_tol = 1e-24,
                                   chunk_rows = 256L,
                                   filename = NULL,
                                   overwrite = FALSE,
                                   n_threads = 1L,
                                   cube_regime = NULL,
                                   cube_scenario = NULL,
                                   cube_species = NULL,
                                   cube_mode = c("species", "richness")) {
  is_raster_in <- inherits(df, "SpatRaster") ||
    inherits(df, "esm_cube") ||
    (is.list(df) && !is.data.frame(df) && length(df) > 0L &&
       all(vapply(df, inherits, logical(1), "SpatRaster")))

  if (is_raster_in) {
    return(.esm_variance_partition_raster(
      x                    = df,
      design               = design,
      factors              = factors,
      include_interactions = include_interactions,
      interactions         = interactions,
      method               = match.arg(method),
      na_action            = match.arg(na_action),
      var_tol              = var_tol,
      chunk_rows           = chunk_rows,
      filename             = filename,
      overwrite            = overwrite,
      n_threads            = n_threads,
      cube_regime          = cube_regime,
      cube_scenario        = cube_scenario,
      cube_species         = cube_species,
      cube_mode            = match.arg(cube_mode)
    ))
  }

  if (inherits(df, "esm_projection") || inherits(df, "esm_study")) df <- df$src_summary
  df <- as.data.frame(df)
  if (!(response %in% names(df))) stop(sprintf("Response column '%s' not found.", response), call. = FALSE)
  facs <- intersect(as.character(factors), names(df))
  if (length(facs) == 0L) stop("None of the requested `factors` columns were found in `df`.", call. = FALSE)

  sub <- df[is.finite(as.numeric(df[[response]])), c(response, facs), drop = FALSE]
  sub[[response]] <- as.numeric(sub[[response]])
  keep_f <- character(0)
  for (fc in facs) {
    sub[[fc]] <- as.factor(sub[[fc]])
    if (nlevels(droplevels(sub[[fc]])) >= 2L) {
      sub[[fc]] <- droplevels(sub[[fc]])
      keep_f <- c(keep_f, fc)
    }
  }
  if (length(keep_f) == 0L) stop("No factors have >= 2 non-empty levels in `df`.", call. = FALSE)

  rhs <- if (isTRUE(include_interactions) && length(keep_f) >= 2L) {
    sprintf("(%s)^2", paste(keep_f, collapse = " + "))
  } else {
    paste(keep_f, collapse = " + ")
  }
  fml <- stats::as.formula(sprintf("`%s` ~ %s", response, rhs))
  mod <- stats::lm(fml, data = sub)
  an1 <- stats::anova(mod)
  tot_ss <- sum(an1[["Sum Sq"]], na.rm = TRUE)

  # Type-II drop-one partial SS for main effects / highest-order terms
  dr1 <- tryCatch(stats::drop1(mod, test = "F"), error = function(e) NULL)
  terms <- rownames(an1)
  ss_t2 <- rep(NA_real_, length(terms))
  if (!is.null(dr1)) {
    for (i in seq_along(terms)) {
      if (terms[i] %in% rownames(dr1)) ss_t2[i] <- dr1[terms[i], "Sum of Sq"]
    }
  }
  # Residual row gets residual SS
  res_i <- which(terms == "Residuals")
  if (length(res_i) == 1L) ss_t2[res_i] <- an1[res_i, "Sum Sq"]
  tot_t2 <- sum(ss_t2, na.rm = TRUE)

  tab <- data.frame(
    term      = terms,
    df        = as.integer(an1[["Df"]]),
    ss_seq    = as.numeric(an1[["Sum Sq"]]),
    pct_seq   = if (tot_ss > 0) 100 * as.numeric(an1[["Sum Sq"]]) / tot_ss else NA_real_,
    ss_type2  = ss_t2,
    pct_type2 = if (is.finite(tot_t2) && tot_t2 > 0) 100 * ss_t2 / tot_t2 else NA_real_,
    f_value   = as.numeric(an1[["F value"]]),
    p_value   = as.numeric(an1[["Pr(>F)"]]),
    stringsAsFactors = FALSE
  )

  out_vp <- structure(
    list(
      table     = tab,
      r_squared = summary(mod)$r.squared,
      n         = nrow(sub),
      response  = response,
      factors   = keep_f
    ),
    class = "esm_variance_partition"
  )
  .fesm_attach_meta(
    out_vp,
    function_name  = "esm_variance_partition",
    engine_used    = "lm_tabular",
    n_threads      = 1L,
    seed           = NA_integer_,
    partition_mode = "tabular",
    parity_ref     = "stats::lm; Thuiller et al. (2019)"
  )
}

# Internal orthonormal basis extractor via base R rank-revealing QR
.fesm_vp_orth_basis <- function(M, tol = 1e-11) {
  M <- as.matrix(M)
  if (nrow(M) == 0L || ncol(M) == 0L) return(matrix(0.0, nrow = nrow(M), ncol = 0L))
  cn <- sqrt(colSums(M * M))
  mx <- max(cn, 0.0)
  if (!is.finite(mx) || mx <= 0.0) return(matrix(0.0, nrow = nrow(M), ncol = 0L))
  keep <- which(cn > tol * mx)
  if (length(keep) == 0L) return(matrix(0.0, nrow = nrow(M), ncol = 0L))
  M <- M[, keep, drop = FALSE]
  qr_m <- qr(M, tol = tol)
  rk <- qr_m$rank
  if (rk <= 0L) return(matrix(0.0, nrow = nrow(M), ncol = 0L))
  qr.Q(qr_m)[, seq_len(rk), drop = FALSE]
}

.fesm_vp_orth_complement <- function(Q0, A, tol = 1e-11) {
  A <- as.matrix(A)
  if (ncol(A) == 0L) return(matrix(0.0, nrow = nrow(A), ncol = 0L))
  rem <- A
  if (ncol(Q0) > 0L) {
    rem <- rem - Q0 %*% crossprod(Q0, rem)
    rem <- rem - Q0 %*% crossprod(Q0, rem)
  }
  .fesm_vp_orth_basis(rem, tol = tol)
}

.fesm_vp_resolve_raster_input <- function(x, design, cube_regime, cube_scenario, cube_species, cube_mode) {
  if (inherits(x, "SpatRaster")) return(x)
  if (inherits(x, "esm_cube")) {
    if (cube_mode == "richness") {
      if (!is.data.frame(design) || !all(c("regime", "scenario") %in% names(design))) {
        stop("For `esm_cube` with `cube_mode = 'richness'`, `design` must contain `regime` and `scenario` columns.", call. = FALSE)
      }
      lyrs <- lapply(seq_len(nrow(design)), function(i) {
        esm_cube_to_raster(x, regime = as.character(design$regime[i]),
                           scenario = as.character(design$scenario[i]),
                           species = cube_species, mode = "richness")
      })
      return(terra::rast(lyrs))
    }
    reg <- if (!is.null(cube_regime)) as.character(cube_regime)[1L] else as.character(x$regimes[1L])
    sc  <- if (!is.null(cube_scenario)) as.character(cube_scenario)[1L] else as.character(x$scenarios[1L])
    return(esm_cube_to_raster(x, regime = reg, scenario = sc, species = cube_species, mode = "species"))
  }
  # List of SpatRasters
  r0 <- x[[1L]]
  for (k in seq_along(x)) {
    if (!terra::compareGeom(r0, x[[k]], stopOnError = FALSE)) {
      stop(sprintf("Element %d of `df` raster list does not match the geometry of element 1.", k), call. = FALSE)
    }
  }
  terra::rast(x)
}

.esm_variance_partition_raster <- function(x,
                                           design,
                                           factors,
                                           include_interactions,
                                           interactions,
                                           method,
                                           na_action,
                                           var_tol,
                                           chunk_rows,
                                           filename,
                                           overwrite,
                                           n_threads,
                                           cube_regime,
                                           cube_scenario,
                                           cube_species,
                                           cube_mode) {
  if (is.null(design) || !is.data.frame(design)) {
    stop("Raster `esm_variance_partition()` requires a `design` data.frame matching raster layers.", call. = FALSE)
  }
  if (!is.numeric(var_tol) || length(var_tol) != 1L || !is.finite(var_tol) || var_tol < 0) {
    stop("`var_tol` must be a single finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(chunk_rows) || length(chunk_rows) != 1L || !is.finite(chunk_rows) || chunk_rows < 1) {
    stop("`chunk_rows` must be a positive integer.", call. = FALSE)
  }
  chunk_rows <- as.integer(chunk_rows)
  n_threads <- .fesm_resolve_threads(n_threads)

  if (!is.null(filename)) {
    if (!is.character(filename) || length(filename) != 1L || !nzchar(filename)) {
      stop("`filename` must be NULL or a single non-empty file path.", call. = FALSE)
    }
    if (file.exists(filename) && !isTRUE(overwrite)) {
      stop(sprintf("Output file already exists and `overwrite = FALSE`: %s", filename), call. = FALSE)
    }
    dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  }

  r_in <- .fesm_vp_resolve_raster_input(x, design, cube_regime, cube_scenario, cube_species, cube_mode)
  L <- terra::nlyr(r_in)
  if (L < 2L) stop("Raster `esm_variance_partition()` requires at least 2 layers.", call. = FALSE)
  if (nrow(design) != L) {
    stop(sprintf("`nrow(design)` (%d) must equal number of raster layers (%d).", nrow(design), L), call. = FALSE)
  }

  fac_req <- as.character(factors)
  facs <- intersect(fac_req, names(design))
  if (length(facs) == 0L) {
    stop("None of the requested `factors` columns were found in `design`.", call. = FALSE)
  }

  des_df <- design[, facs, drop = FALSE]
  keep_f <- character(0)
  for (fc in facs) {
    if (anyNA(des_df[[fc]])) {
      stop(sprintf("Factor column '%s' in `design` contains NA values.", fc), call. = FALSE)
    }
    des_df[[fc]] <- droplevels(as.factor(des_df[[fc]]))
    if (nlevels(des_df[[fc]]) >= 2L) keep_f <- c(keep_f, fc)
  }
  if (length(keep_f) == 0L) {
    stop("No factors in `design` have >= 2 non-empty levels.", call. = FALSE)
  }

  # Parse interactions
  inter_terms <- character(0)
  if (!is.null(interactions)) {
    if (is.character(interactions)) {
      inter_terms <- interactions
    } else if (is.list(interactions)) {
      inter_terms <- vapply(interactions, function(pair) {
        p <- as.character(pair)
        if (length(p) != 2L) stop("Each element of `interactions` list must have length 2.", call. = FALSE)
        paste(p, collapse = ":")
      }, character(1))
    } else {
      stop("`interactions` must be NULL, a character vector of 'a:b' strings, or a list of length-2 pairs.", call. = FALSE)
    }
    for (it in inter_terms) {
      parts <- strsplit(it, ":", fixed = TRUE)[[1L]]
      if (length(parts) != 2L || !all(parts %in% keep_f) || identical(parts[1L], parts[2L])) {
        stop(sprintf("Invalid interaction term '%s': factors must be distinct entries in `factors`.", it), call. = FALSE)
      }
    }
    inter_terms <- unique(inter_terms)
  } else if (isTRUE(include_interactions) && length(keep_f) >= 2L) {
    cmb <- utils::combn(keep_f, 2L, simplify = FALSE)
    inter_terms <- vapply(cmb, function(p) paste(p, collapse = ":"), character(1))
  }

  rhs_terms <- c(keep_f, inter_terms)
  fml <- stats::as.formula(paste0("~ ", paste(rhs_terms, collapse = " + ")))
  tt  <- stats::terms(fml, data = des_df)
  term_labels <- attr(tt, "term.labels")
  n_terms <- length(term_labels)
  term_vars <- lapply(term_labels, function(tl) strsplit(tl, ":", fixed = TRUE)[[1L]])

  X_full <- stats::model.matrix(tt, data = des_df)
  storage.mode(X_full) <- "double"
  x_assign <- as.integer(attr(X_full, "assign"))

  Q_full <- .fesm_vp_orth_basis(X_full)
  r_full <- ncol(Q_full)
  df_resid <- as.integer(L - r_full)

  # Build marginality mask m0_mask (n_terms x (n_terms + 1)) for Type II / vc_mom:
  # col j corresponds to assign == (j - 1); term k's baseline M0(k) includes intercept (0)
  # and every term l != k whose factor set does NOT contain term k's factor set.
  m0_mask <- matrix(0L, nrow = n_terms, ncol = n_terms + 1L)
  for (k in seq_len(n_terms)) {
    m0_mask[k, 1L] <- 1L
    vk <- term_vars[[k]]
    for (l in seq_len(n_terms)) {
      if (l == k) next
      vl <- term_vars[[l]]
      if (!all(vk %in% vl)) m0_mask[k, l + 1L] <- 1L
    }
  }

  # Precompute orthonormal subspace projector blocks Q_terms for each term
  q_blocks <- vector("list", n_terms)
  term_df  <- integer(n_terms)
  for (k in seq_len(n_terms)) {
    if (method == "anova_type1") {
      base_cols <- which(x_assign < k)
    } else {
      allowed_asg <- which(m0_mask[k, ] != 0L) - 1L
      base_cols <- which(x_assign %in% allowed_asg)
    }
    focal_cols <- which(x_assign == k)
    Q_base <- .fesm_vp_orth_basis(X_full[, base_cols, drop = FALSE])
    Q_dk   <- .fesm_vp_orth_complement(Q_base, X_full[, focal_cols, drop = FALSE])
    if (ncol(Q_dk) < 1L) {
      stop(sprintf("Term '%s' is completely confounded / rank-deficient in `design`.", term_labels[k]), call. = FALSE)
    }
    q_blocks[[k]] <- Q_dk
    term_df[k] <- as.integer(ncol(Q_dk))
  }
  Q_terms <- do.call(cbind, q_blocks)
  storage.mode(Q_terms) <- "double"
  term_col_len   <- as.integer(term_df)
  term_col_start <- as.integer(c(0L, utils::head(cumsum(term_col_len), -1L)))

  # Precompute exact Henderson/ANOVA EMS inverse matrix C_inv for vc_mom
  C_inv <- matrix(0.0, nrow = 0L, ncol = 0L)
  Z_all <- matrix(0.0, nrow = 0L, ncol = 0L)
  z_col_start <- integer(0)
  z_col_len   <- integer(0)
  if (method == "vc_mom") {
    z_list <- lapply(seq_len(n_terms), function(k) {
      vk <- term_vars[[k]]
      grp <- if (length(vk) == 1L) {
        des_df[[vk]]
      } else {
        interaction(des_df[, vk, drop = FALSE], drop = TRUE, sep = ":")
      }
      Z <- stats::model.matrix(~ 0 + grp)
      storage.mode(Z) <- "double"
      Z
    })
    Z_all <- do.call(cbind, z_list)
    storage.mode(Z_all) <- "double"
    z_col_len   <- vapply(z_list, ncol, integer(1))
    z_col_start <- as.integer(c(0L, utils::head(cumsum(z_col_len), -1L)))

    K1 <- n_terms + 1L
    C_mat <- matrix(0.0, nrow = K1, ncol = K1)
    for (j in seq_len(n_terms)) {
      Qj <- q_blocks[[j]]
      for (k in seq_len(n_terms)) {
        Mjk <- crossprod(Qj, z_list[[k]])
        C_mat[j, k] <- sum(Mjk * Mjk)
      }
      C_mat[j, K1] <- as.numeric(term_df[j])
    }
    C_mat[K1, K1] <- as.numeric(df_resid)

    if (df_resid > 0L) {
      C_inv <- tryCatch(solve(C_mat), error = function(e) {
        stop("`design` EMS matrix is singular for `method = 'vc_mom'`.", call. = FALSE)
      })
    } else {
      C_sub_inv <- tryCatch(solve(C_mat[seq_len(n_terms), seq_len(n_terms), drop = FALSE]), error = function(e) {
        stop("Saturated `design` EMS matrix is singular for `method = 'vc_mom'`.", call. = FALSE)
      })
      C_inv <- matrix(0.0, nrow = K1, ncol = K1)
      C_inv[seq_len(n_terms), seq_len(n_terms)] <- C_sub_inv
    }
    storage.mode(C_inv) <- "double"
  }

  method_code    <- switch(method, anova_type2 = 0L, anova_type1 = 1L, vc_mom = 2L)
  na_action_code <- if (na_action == "omit_cell") 0L else 1L

  out_names <- c(paste0("pct_", term_labels), "pct_residual",
                 "total_var", "total_sd", "r_squared", "dominant_source")
  n_out <- length(out_names)
  nr_tot <- terra::nrow(r_in)
  nc_tot <- terra::ncol(r_in)
  ncell_tot <- nr_tot * nc_tot

  r_out <- terra::rast(r_in, nlyrs = n_out)
  names(r_out) <- out_names

  # Bounded-memory streaming summary collectors across chunks
  # Always accumulate exact sums and fixed-bin histograms (O(1) RAM); retain
  # exact cell vectors only while n_valid_cells <= exact_cap for exact quantiles
  # on small/medium rasters, releasing them immediately above exact_cap.
  exact_cap <- 100000L
  use_exact_q <- TRUE
  valid_pct_chunks <- list()
  valid_r2_chunks  <- list()
  pct_sum <- numeric(n_terms + 1L)
  n_hist_bins <- 10001L
  hist_pct <- matrix(0.0, nrow = n_hist_bins, ncol = n_terms + 1L)
  hist_r2  <- numeric(n_hist_bins)
  dom_counts <- integer(n_terms + 1L)
  n_valid_cells <- 0L
  n_const_cells <- 0L

  terra::readStart(r_in)
  on.exit(try(terra::readStop(r_in), silent = TRUE), add = TRUE)

  writing_disk <- !is.null(filename)
  if (writing_disk) {
    terra::writeStart(r_out, filename = filename, overwrite = isTRUE(overwrite), datatype = "FLT8S")
    write_open <- TRUE
    on.exit(if (write_open) try(terra::writeStop(r_out), silent = TRUE), add = TRUE)
  } else {
    all_out <- matrix(NA_real_, nrow = ncell_tot, ncol = n_out)
  }

  row_starts <- seq.int(1L, nr_tot, by = chunk_rows)
  for (ci in seq_along(row_starts)) {
    r0 <- row_starts[ci]
    nr <- min(chunk_rows, nr_tot - r0 + 1L)
    Y_chk <- terra::readValues(r_in, row = r0, nrows = nr, mat = TRUE)
    storage.mode(Y_chk) <- "double"

    res_chk <- varpart_raster_chunk_cpp(
      Y              = Y_chk,
      Q_full         = Q_full,
      Q_terms        = Q_terms,
      term_col_start = term_col_start,
      term_col_len   = term_col_len,
      C_inv          = C_inv,
      method_code    = method_code,
      na_action_code = na_action_code,
      var_tol        = as.numeric(var_tol),
      X_full         = if (na_action_code == 1L) X_full else matrix(0.0, 0L, 0L),
      x_assign       = if (na_action_code == 1L) x_assign else integer(0),
      m0_mask        = if (na_action_code == 1L) m0_mask else matrix(0L, 0L, 0L),
      Z_all          = Z_all,
      z_col_start    = z_col_start,
      z_col_len      = z_col_len,
      n_threads      = n_threads
    )

    if (writing_disk) {
      terra::writeValues(r_out, res_chk, start = r0, nrows = nr)
    } else {
      c0 <- (r0 - 1L) * nc_tot + 1L
      c1 <- c0 + nr * nc_tot - 1L
      all_out[c0:c1, ] <- res_chk
    }

    dom_col <- res_chk[, n_terms + 5L]
    ok_idx  <- which(is.finite(dom_col))
    tv_col  <- res_chk[, n_terms + 2L]
    n_const_cells <- n_const_cells + sum(is.finite(tv_col) & !is.finite(dom_col))
    if (length(ok_idx) > 0L) {
      n_valid_cells <- n_valid_cells + length(ok_idx)
      sub_pct <- res_chk[ok_idx, seq_len(n_terms + 1L), drop = FALSE]
      sub_r2  <- res_chk[ok_idx, n_terms + 4L]
      pct_sum <- pct_sum + colSums(sub_pct)
      for (k in seq_len(n_terms + 1L)) {
        bk <- pmin(n_hist_bins, pmax(1L, as.integer(round(sub_pct[, k] * 100.0)) + 1L))
        hist_pct[, k] <- hist_pct[, k] + tabulate(bk, nbins = n_hist_bins)
      }
      fin_r2 <- sub_r2[is.finite(sub_r2)]
      if (length(fin_r2) > 0L) {
        br2 <- pmin(n_hist_bins, pmax(1L, as.integer(round(fin_r2 * 10000.0)) + 1L))
        hist_r2 <- hist_r2 + tabulate(br2, nbins = n_hist_bins)
      }
      if (use_exact_q) {
        if (n_valid_cells <= exact_cap) {
          valid_pct_chunks[[length(valid_pct_chunks) + 1L]] <- sub_pct
          valid_r2_chunks[[length(valid_r2_chunks) + 1L]]   <- sub_r2
        } else {
          use_exact_q <- FALSE
          valid_pct_chunks <- list()
          valid_r2_chunks  <- list()
        }
      }
      dom_counts <- dom_counts + tabulate(as.integer(dom_col[ok_idx]), nbins = n_terms + 1L)
    }
  }

  if (writing_disk) {
    r_out <- terra::writeStop(r_out)
    write_open <- FALSE
    names(r_out) <- out_names
  } else {
    terra::values(r_out) <- all_out
    names(r_out) <- out_names
  }

  hist_quantile <- function(counts, probs, scale_div) {
    tot <- sum(counts)
    if (tot <= 0) return(rep(NA_real_, length(probs)))
    cs <- cumsum(counts)
    vapply(probs, function(pr) {
      idx <- which(cs >= pr * tot)[1L]
      (idx - 1L) / scale_div
    }, numeric(1))
  }

  all_terms_out <- c(term_labels, "Residuals")
  all_df_out    <- c(term_df, df_resid)
  mean_pct <- median_pct <- q25_pct <- q75_pct <- iqr_pct <- rep(NA_real_, n_terms + 1L)
  med_r2 <- NA_real_
  if (n_valid_cells > 0L) {
    mean_pct <- pct_sum / n_valid_cells
    if (use_exact_q) {
      pct_mat <- do.call(rbind, valid_pct_chunks)
      for (k in seq_len(n_terms + 1L)) {
        vk <- pct_mat[, k]
        qs <- stats::quantile(vk, probs = c(0.25, 0.50, 0.75), names = FALSE)
        q25_pct[k]    <- qs[1L]
        median_pct[k] <- qs[2L]
        q75_pct[k]    <- qs[3L]
        iqr_pct[k]    <- qs[3L] - qs[1L]
      }
      med_r2 <- stats::median(unlist(valid_r2_chunks, use.names = FALSE))
    } else {
      for (k in seq_len(n_terms + 1L)) {
        qs <- hist_quantile(hist_pct[, k], c(0.25, 0.50, 0.75), 100.0)
        q25_pct[k]    <- qs[1L]
        median_pct[k] <- qs[2L]
        q75_pct[k]    <- qs[3L]
        iqr_pct[k]    <- qs[3L] - qs[1L]
      }
      med_r2 <- hist_quantile(hist_r2, 0.50, 10000.0)
    }
  }

  tab <- data.frame(
    term           = all_terms_out,
    df             = as.integer(all_df_out),
    mean_pct       = mean_pct,
    median_pct     = median_pct,
    q25_pct        = q25_pct,
    q75_pct        = q75_pct,
    iqr_pct        = iqr_pct,
    pct_seq        = if (method == "anova_type1") mean_pct else rep(NA_real_, n_terms + 1L),
    pct_type2      = if (method == "anova_type2") mean_pct else rep(NA_real_, n_terms + 1L),
    pct_vc_mom     = if (method == "vc_mom")      mean_pct else rep(NA_real_, n_terms + 1L),
    dominant_cells = as.integer(dom_counts),
    dominant_pct   = if (n_valid_cells > 0L) 100.0 * dom_counts / n_valid_cells else rep(NA_real_, n_terms + 1L),
    stringsAsFactors = FALSE
  )

  out_vpr <- structure(
    list(
      raster    = r_out,
      table     = tab,
      design    = design,
      r_squared = med_r2,
      n         = as.integer(n_valid_cells),
      response  = "raster",
      factors   = keep_f,
      metadata  = list(
        is_raster              = TRUE,
        method                 = method,
        na_action              = na_action,
        var_tol                = as.numeric(var_tol),
        chunk_rows             = chunk_rows,
        filename               = filename,
        n_layers               = as.integer(L),
        n_cells_total          = as.integer(ncell_tot),
        n_cells_valid          = as.integer(n_valid_cells),
        n_cells_constant       = as.integer(n_const_cells),
        terms                  = term_labels,
        dominant_source_levels = all_terms_out,
        n_threads              = n_threads
      )
    ),
    class = "esm_variance_partition"
  )
  .fesm_attach_meta(
    out_vpr,
    function_name  = "esm_variance_partition",
    engine_used    = paste0("raster_cpp_", method),
    n_threads      = as.integer(n_threads),
    seed           = NA_integer_,
    partition_mode = na_action,
    parity_ref     = "stats::lm; Thuiller et al. (2019)"
  )
}

#' @export
print.esm_variance_partition <- function(x, ...) {
  if (isTRUE(x$metadata$is_raster)) {
    cat(sprintf("<esm_variance_partition [raster]> method='%s' | valid_cells=%d/%d | median R2=%s\n",
                x$metadata$method, x$n, x$metadata$n_cells_total,
                if (is.finite(x$r_squared)) sprintf("%.3f", x$r_squared) else "NA"))
    for (i in seq_len(nrow(x$table))) {
      r <- x$table[i, ]
      cat(sprintf("  %-20s: mean=%s | median=%s (IQR=%s) | dom=%.1f%% | df=%d\n",
                  r$term,
                  if (is.finite(r$mean_pct)) sprintf("%.1f%%", r$mean_pct) else "NA",
                  if (is.finite(r$median_pct)) sprintf("%.1f%%", r$median_pct) else "NA",
                  if (is.finite(r$iqr_pct)) sprintf("%.1f%%", r$iqr_pct) else "NA",
                  if (is.finite(r$dominant_pct)) r$dominant_pct else 0.0,
                  r$df))
    }
    return(invisible(x))
  }
  cat(sprintf("<esm_variance_partition> response='%s' | n=%d | R2=%.3f\n",
              x$response, x$n, x$r_squared))
  for (i in seq_len(nrow(x$table))) {
    r <- x$table[i, ]
    cat(sprintf("  %-20s: seq=%.1f%% | type2=%s | df=%d\n",
                r$term, r$pct_seq,
                if (is.finite(r$pct_type2)) sprintf("%.1f%%", r$pct_type2) else "NA",
                r$df))
  }
  invisible(x)
}

#' Plot Projection Uncertainty Variance Partitioning
#'
#' @param vp_obj An `"esm_variance_partition"` object from
#'   [esm_variance_partition()].
#' @param type `"sequential"` (default; Type-I exact additive %) or `"type2"`
#'   (normalized drop-one partial %).
#' @param base_size Base font size (default `11`).
#' @return A `ggplot` object.
#' @references
#' Thuiller, W., Guéguen, M., Renaud, J., Karger, D. N. & Zimmermann, N. E.
#' (2019). Uncertainty in ensembles of global biodiversity scenarios. *Nature
#' Communications*, 10(1), 1446.
#' <https://doi.org/10.1038/s41467-019-09519-w>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @keywords internal
esm_plot_variance <- function(vp_obj, type = c("sequential", "type2"), base_size = 11) {
  .need_ggplot2()
  if (!inherits(vp_obj, "esm_variance_partition")) {
    stop("`vp_obj` must be an `esm_variance_partition` object.", call. = FALSE)
  }
  type <- match.arg(type)
  col_p <- if (isTRUE(vp_obj$metadata$is_raster)) {
    "mean_pct"
  } else if (type == "sequential") {
    "pct_seq"
  } else {
    "pct_type2"
  }
  df <- vp_obj$table[is.finite(vp_obj$table[[col_p]]), , drop = FALSE]
  df$term <- factor(df$term, levels = rev(df$term))
  .data <- ggplot2::.data
  ggplot2::ggplot(df, ggplot2::aes(x = .data[["term"]], y = .data[[col_p]], fill = .data[["term"]])) +
    ggplot2::geom_col(width = 0.68, show.legend = FALSE) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = NULL,
      y = "Variance Share (%)",
      title = if (isTRUE(vp_obj$metadata$is_raster)) {
        sprintf("Raster Uncertainty Partitioning (%s)", vp_obj$metadata$method)
      } else {
        sprintf("Projection Uncertainty Partitioning (%s)", vp_obj$response)
      },
      subtitle = if (isTRUE(vp_obj$metadata$is_raster)) {
        sprintf("Median R2 = %.3f (valid cells = %d)", vp_obj$r_squared, vp_obj$n)
      } else {
        sprintf("Model R2 = %.3f (n = %d)", vp_obj$r_squared, vp_obj$n)
      }
    ) +
    ggplot2::theme_minimal(base_size = base_size)
}

#' Exact 1D and 2D RF-ESM Response Curves with Optional `ggplot2` Facets
#'
#' Evaluates exact evaluation-strip or Friedman Partial Dependence response
#' curves from a fitted `"esm_fit"` object via [bivrfexact::bivrf_response_curve()],
#' including streaming between-pair uncertainty ribbons (`+/- 1 SD`).
#'
#' @param fit An `"esm_fit"` object from [esm_fit()].
#' @param env_data Optional calibration `data.frame` containing all `fit$vars`
#'   (automatically reconstructed from `fit$cal_env` when all predictors are
#'   continuous; supply `dataset$env_data` if `fit` includes categorical
#'   predictors).
#' @param vars Optional focal predictor names (defaults to all `fit$vars` for
#'   `type = "1d"`; pass exactly 2 names for `type = "2d"`).
#' @param type `"1d"` (default) or `"2d"`.
#' @param n_grid Grid points per continuous predictor (`100L` for 1D, `50L` for 2D).
#' @param fixed_method `"median"` (default), `"mean"`, or `"pdp"`.
#' @param pdp_sample_n Max reference rows averaged when `fixed_method = "pdp"`.
#' @param scale Output suitability scale (default `1.0`).
#' @param agg Ensemble aggregation mode (`"mean"`, `"committee"`, `"median"`).
#' @param return_sd Logical; compute between-pair epistemic SD (default `TRUE`).
#' @param plot Logical; if `TRUE`, returns a list `list(data = df, plot = gg)`
#'   with a faceted `ggplot2` curve (1D) or tile surface (2D).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return A `data.frame` of response curves (or `list(data, plot)` when
#'   `plot = TRUE`).
#' @references
#' Elith, J., Ferrier, S., Huettmann, F. & Leathwick, J. (2005). The evaluation
#' strip: A new and robust method for plotting predicted responses from species
#' distribution models. *Ecological Modelling*, 186(3), 280-289.
#' <https://doi.org/10.1016/j.ecolmodel.2004.12.007>.
#'
#' Friedman, J. H. (2001). Greedy function approximation: A gradient boosting
#' machine. *The Annals of Statistics*, 29(5), 1189-1232.
#' <https://doi.org/10.1214/aos/1013203451>.
#' @keywords internal
esm_response_curves <- function(fit,
                                env_data = NULL,
                                vars = NULL,
                                type = c("1d", "2d"),
                                n_grid = NULL,
                                fixed_method = c("median", "mean", "pdp"),
                                pdp_sample_n = 200L,
                                scale = 1.0,
                                agg = c("mean", "committee", "median"),
                                return_sd = TRUE,
                                plot = FALSE,
                                n_threads = 1L) {
  if (!inherits(fit, "esm_fit")) stop("`fit` must be an `esm_fit` object.", call. = FALSE)
  type         <- match.arg(type)
  fixed_method <- match.arg(fixed_method)
  agg          <- match.arg(agg)
  n_threads    <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  if (is.null(env_data)) {
    ref_df <- as.data.frame(fit$cal_env)
    miss_c <- setdiff(fit$bundle$vars, names(ref_df))
    if (length(miss_c) > 0L) {
      for (mc in miss_c) {
        if (!is.null(fit$factor_levels[[mc]])) {
          ref_df[[mc]] <- factor(rep(fit$factor_levels[[mc]][1L], nrow(ref_df)),
                                 levels = fit$factor_levels[[mc]])
        } else {
          stop(sprintf("Supply `env_data = dataset$env_data` (missing predictor '%s' in `fit$cal_env`).", mc),
               call. = FALSE)
        }
      }
    }
    env_data <- ref_df
  }

  df <- bivrfexact::bivrf_response_curve(
    bundle       = fit$bundle,
    env_data     = env_data,
    vars         = vars,
    type         = type,
    n_grid       = n_grid,
    fixed_method = fixed_method,
    pdp_sample_n = pdp_sample_n,
    scale        = scale,
    agg          = agg,
    return_sd    = return_sd,
    n_threads    = n_threads
  )

  if (!isTRUE(plot)) return(df)
  .need_ggplot2()
  .data <- ggplot2::.data

  if (type == "1d") {
    df_num <- df[is.finite(df$x_num), , drop = FALSE]
    p <- ggplot2::ggplot(df_num, ggplot2::aes(x = .data[["x_num"]], y = .data[["pred"]]))
    if (isTRUE(return_sd) && "sd" %in% names(df_num)) {
      df_num$lo <- pmax(0, df_num$pred - df_num$sd)
      df_num$hi <- pmin(scale, df_num$pred + df_num$sd)
      p <- ggplot2::ggplot(df_num, ggplot2::aes(x = .data[["x_num"]], y = .data[["pred"]])) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data[["lo"]], ymax = .data[["hi"]]),
                             fill = "#90CDF4", alpha = 0.45)
    }
    p <- p +
      ggplot2::geom_line(colour = "#1A365D", linewidth = 0.85) +
      ggplot2::facet_wrap(~ variable, scales = "free_x") +
      ggplot2::labs(x = NULL, y = "Predicted Suitability",
                    title = sprintf("RF-ESM Response Curves (%s)", fixed_method)) +
      ggplot2::theme_minimal(base_size = 11)
  } else {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["x1"]], y = .data[["x2"]], fill = .data[["pred"]])) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_viridis_c(name = "Suitability") +
      ggplot2::labs(x = df$var1[1L], y = df$var2[1L],
                    title = sprintf("2D RF-ESM Response Surface (%s)", fixed_method)) +
      ggplot2::theme_minimal(base_size = 11)
  }

  list(data = df, plot = p)
}
