#' Compute Range Size Change (SRC) From Projection, Cube, or Binary Matrices
#'
#' Computes exact Species Range Change both by cell count (`N_Cur`,
#' `N_Fut_FullDisp`, `N_Fut_NoDisp`, `Gain`, `Loss`, `PercLoss`, `PercGain`,
#' `SRC_FullDisp`, `SRC_NoDisp`) and by physical area in \eqn{\text{km}^2}
#' (`Area_Cur_km2`, `Area_Fut_FullDisp_km2`, `Area_Fut_NoDisp_km2`, `Gain_km2`,
#' `Loss_km2`, `PercLoss_km2`, `PercGain_km2`, `SRC_FullDisp_km2`,
#' `SRC_NoDisp_km2`) from an `"esm_projection"`, an `"esm_cube"`, or paired
#' binary presence vectors/matrices. Zero-baseline species yield `NA_real_` for
#' percentage metrics (never `NaN`/`Inf`).
#'
#' @param x Either an `"esm_projection"`, an `"esm_cube"`, or a binary baseline
#'   vector/matrix (`0`/`1`/`NA`).
#' @param fut Optional binary future vector/matrix when `x` is a binary vector
#'   or matrix.
#' @param regime Regime name(s) when `x` is an `"esm_cube"` (defaults to all
#'   regimes in the cube).
#' @param baseline Baseline scenario name when `x` is an `"esm_cube"` (defaults
#'   to first scenario in `x$scenarios`).
#' @param scenarios Optional vector of future scenario names when `x` is an
#'   `"esm_cube"` (defaults to all scenarios in `x$scenarios`).
#' @param reporting_masks Optional named list of logical cell masks (length
#'   `n_valid_cells`). Defaults to `list(Domain = rep(TRUE, n_cells))`.
#' @param cell_area_km2 Optional numeric scalar or length-`n_valid_cells`
#'   vector of cell areas in \eqn{\text{km}^2}. When `NULL`, automatically uses
#'   `x$grid_meta$cell_area_vec_km2` (for `"esm_projection"`) or
#'   `x$grid$cell_area_vec_km2` / `x$grid$cell_area_km2` (for `"esm_cube"`),
#'   defaulting to uniform `1.0` per cell for non-spatial raw matrices.
#'
#' @return A `data.frame` of exact per-species `SRC` cell-count and area-weighted
#'   \eqn{\text{km}^2} metrics.
#' @references
#' Thuiller, W., Lavorel, S., Araújo, M. B., Sykes, M. T. & Prentice, I. C.
#' (2005). Climate change threats to plant diversity in Europe. *Proceedings of
#' the National Academy of Sciences*, 102(23), 8245-8250.
#' <https://doi.org/10.1073/pnas.0409902102>.
#'
#' Thuiller, W., Lafourcade, B., Engler, R. & Araújo, M. B. (2009). BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography*,
#' 32(3), 369-373. <https://doi.org/10.1111/j.1600-0587.2008.05742.x>.
#' @export
esm_calc_src <- function(x,
                         fut = NULL,
                         regime = NULL,
                         baseline = NULL,
                         scenarios = NULL,
                         reporting_masks = NULL,
                         cell_area_km2 = NULL) {
  resolve_area_vec <- function(n_cells, gm = NULL) {
    if (!is.null(cell_area_km2)) {
      if (length(cell_area_km2) == 1L) return(rep(as.numeric(cell_area_km2), n_cells))
      if (length(cell_area_km2) != n_cells) {
        stop(sprintf("`cell_area_km2` must have length 1 or %d, got %d.", n_cells, length(cell_area_km2)),
             call. = FALSE)
      }
      return(as.numeric(cell_area_km2))
    }
    if (!is.null(gm)) {
      if (!is.null(gm$cell_area_vec_km2) && length(gm$cell_area_vec_km2) == n_cells) {
        return(as.numeric(gm$cell_area_vec_km2))
      }
      if (!is.null(gm$cell_area_km2) && length(gm$cell_area_km2) == 1L && is.finite(gm$cell_area_km2)) {
        return(rep(as.numeric(gm$cell_area_km2), n_cells))
      }
    }
    rep(1.0, n_cells)
  }

  calc_pair_vec <- function(b0, b1, sp_name, reg_name, sc_name, masks, area_v) {
    out <- vector("list", length(masks))
    m_names <- names(masks)
    for (mi in seq_along(masks)) {
      m <- masks[[mi]]
      v0 <- b0[m]; v1 <- b1[m]; aw <- area_v[m]
      is_cur <- !is.na(v0) & (v0 == 1L)
      is_ff  <- !is.na(v1) & (v1 == 1L)
      is_fn  <- is_cur & is_ff
      is_gn  <- !is.na(v0) & (v0 == 0L) & is_ff
      is_ls  <- is_cur & !is.na(v1) & (v1 == 0L)

      nc  <- sum(is_cur)
      nff <- sum(is_ff)
      nfn <- sum(is_fn)
      gn  <- sum(is_gn)
      ls  <- sum(is_ls)

      ac  <- sum(aw[is_cur], na.rm = TRUE)
      aff <- sum(aw[is_ff],  na.rm = TRUE)
      afn <- sum(aw[is_fn],  na.rm = TRUE)
      ag  <- sum(aw[is_gn],  na.rm = TRUE)
      al  <- sum(aw[is_ls],  na.rm = TRUE)

      out[[mi]] <- data.frame(
        species               = sp_name,
        regime                = reg_name,
        scenario              = sc_name,
        scale                 = m_names[mi],
        N_Cur                 = as.numeric(nc),
        N_Fut_FullDisp        = as.numeric(nff),
        N_Fut_NoDisp          = as.numeric(nfn),
        Gain                  = as.numeric(gn),
        Loss                  = as.numeric(ls),
        PercLoss              = if (nc > 0) 100 * ls / nc else NA_real_,
        PercGain              = if (nc > 0) 100 * gn / nc else NA_real_,
        SRC_FullDisp          = if (nc > 0) 100 * (nff - nc) / nc else NA_real_,
        SRC_NoDisp            = if (nc > 0) 100 * (nfn - nc) / nc else NA_real_,
        Area_Cur_km2          = ac,
        Area_Fut_FullDisp_km2 = aff,
        Area_Fut_NoDisp_km2   = afn,
        Gain_km2              = ag,
        Loss_km2              = al,
        PercLoss_km2          = if (ac > 0) 100 * al / ac else NA_real_,
        PercGain_km2          = if (ac > 0) 100 * ag / ac else NA_real_,
        SRC_FullDisp_km2      = if (ac > 0) 100 * (aff - ac) / ac else NA_real_,
        SRC_NoDisp_km2        = if (ac > 0) 100 * (afn - ac) / ac else NA_real_,
        stringsAsFactors      = FALSE
      )
    }
    do.call(rbind, out)
  }

  if (inherits(x, "esm_projection")) {
    if (is.null(reporting_masks) && is.null(cell_area_km2)) return(x$src_summary)
    if (is.null(x$binary)) {
      stop("`x` has no in-memory `$binary` matrices; pass `reporting_masks` directly to `esm_project()` or pass an `esm_cube`.",
           call. = FALSE)
    }
    n_c <- nrow(x$binary[[1L]])
    av  <- resolve_area_vec(n_c, x$grid_meta)
    masks <- if (is.null(reporting_masks)) list(Domain = rep(TRUE, n_c)) else reporting_masks
    rows <- list()
    for (rg in names(x$binary)) {
      bm <- x$binary[[rg]]
      b0 <- bm[, x$baseline]
      for (sc in colnames(bm)) {
        rows[[length(rows) + 1L]] <- calc_pair_vec(
          b0, bm[, sc], x$src_summary$species[1L], rg, sc, masks, av
        )
      }
    }
    return(do.call(rbind, rows))
  }

  if (inherits(x, "esm_cube")) {
    regs  <- if (is.null(regime)) x$regimes else as.character(regime)
    base  <- if (is.null(baseline)) x$scenarios[1L] else as.character(baseline)
    scens <- if (is.null(scenarios)) x$scenarios else as.character(scenarios)
    masks <- if (is.null(reporting_masks)) list(Domain = rep(TRUE, x$n_valid_cells)) else reporting_masks
    av    <- resolve_area_vec(x$n_valid_cells, x$grid)
    sp_names <- as.character(x$species$species)
    rows <- list()
    for (rg in regs) {
      m_cur <- esm_cube_slice(x, rg, base)
      for (sc in scens) {
        m_fut <- esm_cube_slice(x, rg, sc)
        for (j in seq_along(sp_names)) {
          rows[[length(rows) + 1L]] <- calc_pair_vec(m_cur[, j], m_fut[, j], sp_names[j], rg, sc, masks, av)
        }
      }
    }
    return(do.call(rbind, rows))
  }

  # Raw binary vector / matrix mode
  if (is.null(fut)) stop("`fut` must be supplied when `x` is a binary vector/matrix.", call. = FALSE)
  b0 <- if (is.matrix(x)) x else matrix(as.integer(x), ncol = 1L, dimnames = list(NULL, "taxon_1"))
  b1 <- if (is.matrix(fut)) fut else matrix(as.integer(fut), ncol = 1L)
  if (!identical(dim(b0), dim(b1))) stop("`x` and `fut` must have identical dimensions.", call. = FALSE)
  masks <- if (is.null(reporting_masks)) list(Domain = rep(TRUE, nrow(b0))) else reporting_masks
  av    <- resolve_area_vec(nrow(b0), NULL)
  sp_names <- colnames(b0)
  if (is.null(sp_names)) sp_names <- paste0("sp_", seq_len(ncol(b0)))
  rows <- lapply(seq_len(ncol(b0)), function(j) {
    calc_pair_vec(b0[, j], b1[, j], sp_names[j], "Default", "Future", masks, av)
  })
  do.call(rbind, rows)
}

#' Dependence-Aware Multi-Scale SRC Comparison (Paired Wilcoxon + Optional LMM)
#'
#' Compares range-size change metrics across reporting scales (e.g., full
#' domain vs. protected core) at the taxon level using Holm-adjusted paired
#' Wilcoxon signed-rank tests, matched-pairs rank-biserial effect size \eqn{r},
#' and an optional crossed random-effects LMM (`lme4`).
#'
#' @param src_df A `data.frame` returned by [esm_calc_src()] or
#'   `esm_project()$src_summary` containing at least `species`, `scale`,
#'   `scenario`, `regime`, and `metric`.
#' @param metric Numeric column name to compare (default `"SRC_FullDisp"`).
#' @param group_by Optional grouping columns (default `"regime"`).
#' @param fit_lmm Logical; if `TRUE` and `lme4` is installed, also fits
#'   `metric ~ scale + (1 | species) + (1 | scenario)` (default `FALSE`).
#'
#' @return A list with `$wilcoxon` (`data.frame` of pairwise scale contrasts)
#'   and optional `$lmm` model object.
#' @references
#' Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#' *Scandinavian Journal of Statistics*, 6(2), 65-70.
#' <https://www.jstor.org/stable/4615733>.
#'
#' Bates, D., Mächler, M., Bolker, B. & Walker, S. (2015). Fitting linear
#' mixed-effects models using lme4. *Journal of Statistical Software*, 67(1),
#' 1-48. <https://doi.org/10.18637/jss.v067.i01>. (R package `lme4`.)
#' @keywords internal
esm_compare_scales <- function(src_df,
                               metric = "SRC_FullDisp",
                               group_by = "regime",
                               fit_lmm = FALSE) {
  req <- c("species", "scale", metric)
  miss <- setdiff(req, names(src_df))
  if (length(miss) > 0L) {
    stop(sprintf("`src_df` missing required column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  }

  # Aggregate per (group, species, scale) across scenarios so each taxon is one paired unit
  gcols <- intersect(group_by, names(src_df))
  if (length(gcols) == 0L) {
    src_df$.grp <- "ALL"
    gcols <- ".grp"
  }
  grp_key <- apply(src_df[, gcols, drop = FALSE], 1L, paste, collapse = " | ")
  u_grps  <- unique(grp_key)

  res_rows <- list()
  for (gk in u_grps) {
    sub <- src_df[grp_key == gk, , drop = FALSE]
    sc_u <- unique(sub$scale)
    if (length(sc_u) < 2L) next
    agg <- stats::aggregate(sub[[metric]], by = list(species = sub$species, scale = sub$scale),
                            FUN = function(z) if (all(!is.finite(z))) NA_real_ else stats::median(z, na.rm = TRUE))
    names(agg)[3L] <- "val"

    pairs_sc <- utils::combn(sc_u, 2L, simplify = FALSE)
    for (pr in pairs_sc) {
      d1 <- agg[agg$scale == pr[1L], c("species", "val"), drop = FALSE]
      d2 <- agg[agg$scale == pr[2L], c("species", "val"), drop = FALSE]
      mg <- merge(d1, d2, by = "species", suffixes = c("_1", "_2"))
      ok <- is.finite(mg$val_1) & is.finite(mg$val_2)
      mg <- mg[ok, , drop = FALSE]
      n_pairs <- nrow(mg)
      if (n_pairs < 2L) next

      diffs <- mg$val_1 - mg$val_2
      wt <- suppressWarnings(stats::wilcox.test(mg$val_1, mg$val_2, paired = TRUE, exact = FALSE))
      nz <- diffs[diffs != 0]
      r_rb <- if (length(nz) > 0L) {
        rk <- rank(abs(nz))
        (sum(rk[nz > 0]) - sum(rk[nz < 0])) / sum(rk)
      } else {
        0.0
      }

      res_rows[[length(res_rows) + 1L]] <- data.frame(
        group         = gk,
        scale_a       = pr[1L],
        scale_b       = pr[2L],
        n_species     = n_pairs,
        median_a      = stats::median(mg$val_1),
        median_b      = stats::median(mg$val_2),
        median_diff   = stats::median(diffs),
        V_stat        = unname(wt$statistic),
        p_value       = wt$p.value,
        rank_biserial = r_rb,
        stringsAsFactors = FALSE
      )
    }
  }

  w_df <- if (length(res_rows) > 0L) {
    out <- do.call(rbind, res_rows)
    out$p_holm <- stats::p.adjust(out$p_value, method = "holm")
    out
  } else {
    data.frame(group = character(0), scale_a = character(0), scale_b = character(0),
               n_species = integer(0), median_a = numeric(0), median_b = numeric(0),
               median_diff = numeric(0), V_stat = numeric(0), p_value = numeric(0),
               rank_biserial = numeric(0), p_holm = numeric(0), stringsAsFactors = FALSE)
  }

  lmm_fit <- NULL
  if (isTRUE(fit_lmm)) {
    if (!requireNamespace("lme4", quietly = TRUE)) {
      warning("Package 'lme4' is not installed; skipping LMM fit.", call. = FALSE)
    } else if ("scenario" %in% names(src_df) && length(unique(src_df$species)) >= 3L &&
               length(unique(src_df$scale)) >= 2L) {
      df_lmm <- src_df[is.finite(src_df[[metric]]), , drop = FALSE]
      df_lmm$.resp <- df_lmm[[metric]]
      lmm_fit <- tryCatch(
        lme4::lmer(.resp ~ scale + (1 | species) + (1 | scenario), data = df_lmm),
        error = function(e) NULL
      )
    }
  }

  list(wilcoxon = w_df, lmm = lmm_fit)
}

#' Exact 9-Level Sign-Fixed Factorial Driver Interaction Taxonomy
#'
#' Classifies cell-level responses to two drivers (`A`, `B`, and combined `AB`)
#' under strict sign-fixed precedence where \eqn{\Delta = Y_{\text{fut}} - Y_{\text{cur}}}
#' (loss \eqn{< 0}, gain \eqn{> 0}) and positive losses are \eqn{L_A = -\Delta_A},
#' \eqn{L_B = -\Delta_B}, \eqn{L_{AB} = -\Delta_{AB}}. Combined net gains
#' (\eqn{L_{AB} < -\text{tol}}) are always classified as `"Net Gain"` and never
#' misclassified as synergistic loss.
#'
#' @param dA Numeric vector of Driver A change (\eqn{Y_A - Y_{\text{cur}}}).
#' @param dB Numeric vector of Driver B change (\eqn{Y_B - Y_{\text{cur}}}).
#' @param dAB Numeric vector of combined Driver A+B change (\eqn{Y_{AB} - Y_{\text{cur}}}).
#' @param tol Numeric dead-zone tolerance (default `0.5` for assemblage species
#'   richness counts; e.g., `0.02` for continuous `[0, 1]` suitability).
#' @param driver_a Display label for Driver A (default `"Driver A"`).
#' @param driver_b Display label for Driver B (default `"Driver B"`).
#'
#' @return A `data.frame` with columns `class` (9-level ordered `factor`),
#'   `dA`, `dB`, `dAB`, `L_add`, `L_AB`, and interaction index
#'   `I = dAB - (dA + dB) = L_add - L_AB`.
#' @references
#' Piggott, J. J., Townsend, C. R. & Matthaei, C. D. (2015). Reconceptualizing
#' synergism and antagonism among multiple stressors. *Ecology and Evolution*,
#' 5(7), 1538-1547. <https://doi.org/10.1002/ece3.1465>.
#'
#' Crain, C. M., Kroeker, K. & Halpern, B. S. (2008). Interactive and cumulative
#' effects of multiple human stressors in marine systems. *Ecology Letters*,
#' 11(12), 1304-1315. <https://doi.org/10.1111/j.1461-0248.2008.01253.x>.
#' @keywords internal
esm_classify_interaction <- function(dA, dB, dAB,
                                     tol = 0.5,
                                     driver_a = "Driver A",
                                     driver_b = "Driver B") {
  n <- length(dA)
  if (length(dB) != n || length(dAB) != n) {
    stop("`dA`, `dB`, and `dAB` must have identical lengths.", call. = FALSE)
  }
  tol <- as.numeric(tol)
  lbl_a <- paste0("Only ", driver_a)
  lbl_b <- paste0("Only ", driver_b)
  lvls <- c(
    "No Change",
    "Net Gain",
    lbl_a,
    lbl_b,
    "Additive",
    "Synergistic (Super-additive)",
    "Antagonistic (Sub-additive)",
    "Antagonistic (Mitigative)",
    "Unclassified"
  )

  LA   <- -as.numeric(dA)
  LB   <- -as.numeric(dB)
  LAB  <- -as.numeric(dAB)
  Ladd <- LA + LB
  Lmax <- pmax(LA, LB)
  I_val <- as.numeric(dAB) - (as.numeric(dA) + as.numeric(dB))

  cls <- rep(NA_character_, n)
  fin <- is.finite(LA) & is.finite(LB) & is.finite(LAB)

  # Strict exact precedence matching design contract:
  # 1. No Change
  m1 <- fin & abs(LA) <= tol & abs(LB) <= tol & abs(LAB) <= tol
  cls[m1] <- "No Change"
  rem <- fin & is.na(cls)

  # 2. Net Gain (combined gain NEVER classified as Synergistic)
  m2 <- rem & (LAB < -tol)
  cls[m2] <- "Net Gain"
  rem <- fin & is.na(cls)

  # 3. Only Driver A
  m3 <- rem & abs(LB) <= tol & (LA > tol) & abs(LAB - LA) <= tol
  cls[m3] <- lbl_a
  rem <- fin & is.na(cls)

  # 4. Only Driver B
  m4 <- rem & abs(LA) <= tol & (LB > tol) & abs(LAB - LB) <= tol
  cls[m4] <- lbl_b
  rem <- fin & is.na(cls)

  # 5. Additive
  m5 <- rem & abs(LAB - Ladd) <= tol
  cls[m5] <- "Additive"
  rem <- fin & is.na(cls)

  # 6. Synergistic (Super-additive)
  m6 <- rem & (LAB > tol) & (LAB > Ladd + tol)
  cls[m6] <- "Synergistic (Super-additive)"
  rem <- fin & is.na(cls)

  # 7. Antagonistic (Sub-additive)
  m7 <- rem & (LAB < Ladd - tol) & (LAB > Lmax + tol)
  cls[m7] <- "Antagonistic (Sub-additive)"
  rem <- fin & is.na(cls)

  # 8. Antagonistic (Mitigative)
  m8 <- rem & (LAB < Ladd - tol) & (LAB <= Lmax + tol)
  cls[m8] <- "Antagonistic (Mitigative)"
  rem <- fin & is.na(cls)

  # 9. Unclassified
  cls[rem] <- "Unclassified"

  data.frame(
    class = factor(cls, levels = lvls),
    dA    = as.numeric(dA),
    dB    = as.numeric(dB),
    dAB   = as.numeric(dAB),
    L_add = Ladd,
    L_AB  = LAB,
    I     = I_val,
    stringsAsFactors = FALSE
  )
}

#' Common-Model Factorial Counterfactual Decomposition
#'
#' Decomposes combined environmental change into Driver A alone, Driver B alone,
#' and their non-additive interaction using a common fitted model (avoiding
#' confounded separate-model comparisons). Works in two modes:
#' 1. **Assemblage richness mode** (`cube` is an `"esm_cube"` containing the
#'    4 scenarios `baseline`, `scen_a`, `scen_b`, `scen_ab`), or
#' 2. **Single-species counterfactual mode** (`fit` is an `"esm_fit"` + baseline
#'    `cur_env` and future `fut_env` `data.frame`s + `driver_a_vars` and
#'    `driver_b_vars`), where counterfactuals `(A_fut, B_cur)` and
#'    `(A_cur, B_fut)` are projected inside ONE `esm_project()` call and each
#'    counterfactual is masked by its **own** baseline-referenced `Shape`
#'    novelty when `shape_cutoff < Inf`.
#'
#' @param cube Optional `"esm_cube"` object (assemblage richness mode).
#' @param regime Regime name inside `cube` (assemblage mode).
#' @param baseline Baseline scenario name inside `cube`.
#' @param scen_a Driver-A-only counterfactual scenario name inside `cube`.
#' @param scen_b Driver-B-only counterfactual scenario name inside `cube`.
#' @param scen_ab Combined Driver A+B future scenario name inside `cube`.
#' @param fit Optional `"esm_fit"` object (single-species counterfactual mode).
#' @param eval Optional `"esm_eval"` object (single-species mode).
#' @param cur_env Baseline predictor `data.frame` (single-species mode).
#' @param fut_env Future predictor `data.frame` (single-species mode).
#' @param driver_a_vars Character vector of predictor names belonging to Driver A.
#' @param driver_b_vars Character vector of predictor names belonging to Driver B.
#' @param shape_cutoff Novelty cutoff applied independently to each counterfactual
#'   scenario (`Inf` = untruncated, default `100`).
#' @param response For single-species mode: `"suitability"` (default, `[0, 1]`)
#'   or `"binary"` (`0`/`1` presence under `threshold`).
#' @param threshold Threshold on `[0, 1]` or threshold name in `eval$thresholds`
#'   (used when `response = "binary"`).
#' @param tol Dead-zone tolerance passed to [esm_classify_interaction()]
#'   (default `0.5` for `cube` richness, `0.02` for continuous suitability).
#' @param driver_a Display label for Driver A (default `"Driver A"`).
#' @param driver_b Display label for Driver B (default `"Driver B"`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_factorial"` containing `$cells` (cell-level
#'   deltas, interaction index `I`, and 9-level `class`), `$summary` (class
#'   counts and percentages), and `$provenance`.
#' @references
#' Piggott, J. J., Townsend, C. R. & Matthaei, C. D. (2015). Reconceptualizing
#' synergism and antagonism among multiple stressors. *Ecology and Evolution*,
#' 5(7), 1538-1547. <https://doi.org/10.1002/ece3.1465>.
#'
#' Crain, C. M., Kroeker, K. & Halpern, B. S. (2008). Interactive and cumulative
#' effects of multiple human stressors in marine systems. *Ecology Letters*,
#' 11(12), 1304-1315. <https://doi.org/10.1111/j.1461-0248.2008.01253.x>.
#' @keywords internal
esm_calc_factorial <- function(cube = NULL,
                               regime = NULL,
                               baseline = NULL,
                               scen_a = NULL,
                               scen_b = NULL,
                               scen_ab = NULL,
                               fit = NULL,
                               eval = NULL,
                               cur_env = NULL,
                               fut_env = NULL,
                               driver_a_vars = NULL,
                               driver_b_vars = NULL,
                               shape_cutoff = 100,
                               response = c("suitability", "binary"),
                               threshold = "optimal_composite",
                               tol = NULL,
                               driver_a = "Driver A",
                               driver_b = "Driver B",
                               n_threads = 1L) {
  response <- match.arg(response)

  if (!is.null(cube)) {
    if (!inherits(cube, "esm_cube")) stop("`cube` must be an `esm_cube` object.", call. = FALSE)
    if (is.null(regime)) regime <- cube$regimes[1L]
    if (is.null(tol)) tol <- 0.5
    Y_cur <- esm_cube_richness(cube, regime, baseline)
    Y_A   <- esm_cube_richness(cube, regime, scen_a)
    Y_B   <- esm_cube_richness(cube, regime, scen_b)
    Y_AB  <- esm_cube_richness(cube, regime, scen_ab)
    mode_used <- "cube_richness"
    proj_obj <- NULL
  } else if (!is.null(fit)) {
    if (!inherits(fit, "esm_fit")) stop("`fit` must be an `esm_fit` object.", call. = FALSE)
    if (is.null(cur_env) || is.null(fut_env)) {
      stop("`cur_env` and `fut_env` data.frames are required in single-species factorial mode.", call. = FALSE)
    }
    vars <- fit$vars
    a_vars <- intersect(as.character(driver_a_vars), vars)
    b_vars <- intersect(as.character(driver_b_vars), vars)

    env_A <- cur_env[, vars, drop = FALSE]
    for (v in a_vars) env_A[[v]] <- fut_env[[v]]

    env_B <- cur_env[, vars, drop = FALSE]
    for (v in b_vars) env_B[[v]] <- fut_env[[v]]

    env_AB <- cur_env[, vars, drop = FALSE]
    for (v in union(a_vars, b_vars)) env_AB[[v]] <- fut_env[[v]]

    sc_list <- list(
      Current = cur_env[, vars, drop = FALSE],
      A_only  = env_A,
      B_only  = env_B,
      AB_both = env_AB
    )
    reg_def <- list(Fact = list(
      threshold = if (response == "binary") threshold else 0.5,
      shape_cutoff = shape_cutoff
    ))
    proj_obj <- esm_project(
      fit = fit, scenarios = sc_list, eval = eval, baseline = "Current",
      regimes = reg_def, scale = 1.0, return_matrices = TRUE,
      check_ranges = FALSE, n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads)))
    )

    if (response == "binary") {
      if (is.null(tol)) tol <- 0.5
      bm <- proj_obj$binary$Fact
      Y_cur <- as.numeric(bm[, "Current"])
      Y_A   <- as.numeric(bm[, "A_only"])
      Y_B   <- as.numeric(bm[, "B_only"])
      Y_AB  <- as.numeric(bm[, "AB_both"])
    } else {
      if (is.null(tol)) tol <- 0.02
      sm <- proj_obj$suitability
      sh <- proj_obj$shape
      # Apply each counterfactual's OWN baseline-referenced Shape mask when shape_cutoff is finite
      Y_cur <- sm[, "Current"]
      Y_A   <- sm[, "A_only"]
      Y_B   <- sm[, "B_only"]
      Y_AB  <- sm[, "AB_both"]
      if (is.finite(shape_cutoff)) {
        Y_A[!is.finite(sh[, "A_only"])   | sh[, "A_only"]  > shape_cutoff] <- 0.0
        Y_B[!is.finite(sh[, "B_only"])   | sh[, "B_only"]  > shape_cutoff] <- 0.0
        Y_AB[!is.finite(sh[, "AB_both"]) | sh[, "AB_both"] > shape_cutoff] <- 0.0
      }
    }
    mode_used <- paste0("single_species_", response)
  } else {
    stop("Supply either `cube` (assemblage mode) or `fit` + `cur_env`/`fut_env` (single-species mode).",
         call. = FALSE)
  }

  cells <- esm_classify_interaction(
    dA = Y_A - Y_cur, dB = Y_B - Y_cur, dAB = Y_AB - Y_cur,
    tol = tol, driver_a = driver_a, driver_b = driver_b
  )
  cells$Y_cur <- Y_cur
  cells$Y_A   <- Y_A
  cells$Y_B   <- Y_B
  cells$Y_AB  <- Y_AB

  tab <- table(cells$class, useNA = "no")
  n_fin <- sum(tab)
  summary_df <- data.frame(
    class   = names(tab),
    n_cells = as.integer(tab),
    pct     = if (n_fin > 0L) 100 * as.numeric(tab) / n_fin else rep(NA_real_, length(tab)),
    stringsAsFactors = FALSE
  )

  prov <- list(
    stage        = "calc_factorial",
    mode         = mode_used,
    shape_cutoff = shape_cutoff,
    tol          = tol,
    driver_a     = driver_a,
    driver_b     = driver_b,
    n_cells      = nrow(cells)
  )

  structure(
    list(
      cells      = cells,
      summary    = summary_df,
      projection = proj_obj,
      provenance = prov
    ),
    class = "esm_factorial"
  )
}

#' @export
print.esm_factorial <- function(x, ...) {
  cat(sprintf("<esm_factorial> mode='%s' | tol=%g | %d cells\n",
              x$provenance$mode, x$provenance$tol, x$provenance$n_cells))
  nz <- x$summary[x$summary$n_cells > 0L, , drop = FALSE]
  if (nrow(nz) > 0L) {
    for (i in seq_len(nrow(nz))) {
      cat(sprintf("  %-30s : %6d (%.1f%%)\n", nz$class[i], nz$n_cells[i], nz$pct[i]))
    }
  }
  invisible(x)
}
