# Internal helper: 2D bivariate normal reference bandwidth (Worton 1989 / Broennimann et al. 2012) on [0, 1]^2
.fesm_ecospat_href_bw <- function(xy, xmin, xmax, ymin, ymax, fallback_bw) {
  rx <- xmax - xmin
  ry <- ymax - ymin
  if (!is.matrix(xy) || nrow(xy) < 2L || !is.finite(rx) || rx <= 0 || !is.finite(ry) || ry <= 0) {
    return(fallback_bw)
  }
  ok <- is.finite(xy[, 1L]) & is.finite(xy[, 2L])
  xy <- xy[ok, , drop = FALSE]
  n <- nrow(xy)
  if (n < 2L) {
    return(fallback_bw)
  }
  vxr <- stats::var(xy[, 1L]) / (rx * rx)
  vyr <- stats::var(xy[, 2L]) / (ry * ry)
  sdxy_r <- sqrt(0.5 * (vxr + vyr))
  href_r <- sdxy_r * (n^(-1 / 6))
  if (!is.finite(href_r) || href_r <= 0) {
    return(fallback_bw)
  }
  c(max(1e-6, href_r * rx), max(1e-6, href_r * ry))
}

# Internal helper (C3): unified PCA-env ordination, grid bounds, and bandwidth preparation
.fesm_prepare_pca_env <- function(
  occ_list,
  bg_list,
  bw = NULL,
  bw_method = c("ecospat_href", "silverman_bg"),
  extent_mode = c("buffered", "ecospat_exact"),
  min_occ = 2L,
  min_bg = 2L,
  rarefy_res = NULL
) {
  bw_method <- match.arg(bw_method)
  extent_mode <- match.arg(extent_mode)
  occ_dfs <- lapply(occ_list, as.data.frame)
  bg_dfs <- lapply(bg_list, as.data.frame)

  occ_num <- lapply(occ_dfs, function(d) names(d)[vapply(d, is.numeric, logical(1))])
  bg_num <- lapply(bg_dfs, function(d) names(d)[vapply(d, is.numeric, logical(1))])
  common_v <- Reduce(intersect, c(occ_num, bg_num))
  if (length(common_v) < 2L) {
    stop(
      "Occurrence and background tables must share at least 2 numeric environmental predictors.",
      call. = FALSE
    )
  }

  occ_mats <- lapply(occ_dfs, function(d) {
    sub <- d[, common_v, drop = FALSE]
    as.matrix(sub[stats::complete.cases(sub), , drop = FALSE])
  })
  if (any(vapply(occ_mats, nrow, integer(1)) < as.integer(min_occ))) {
    stop(
      sprintf(
        "Every occurrence table must have at least %d complete environmental row(s).",
        as.integer(min_occ)
      ),
      call. = FALSE
    )
  }

  bg_mats <- lapply(bg_dfs, function(d) {
    sub <- d[, common_v, drop = FALSE]
    as.matrix(sub[stats::complete.cases(sub), , drop = FALSE])
  })
  if (any(vapply(bg_mats, nrow, integer(1)) < as.integer(min_bg))) {
    stop(
      sprintf(
        "Every background table must have at least %d complete environmental row(s).",
        as.integer(min_bg)
      ),
      call. = FALSE
    )
  }

  bg_pool <- if (length(bg_mats) == 2L && identical(bg_mats[[1L]], bg_mats[[2L]])) {
    bg_mats[[1L]]
  } else {
    do.call(rbind, bg_mats)
  }
  sds <- apply(bg_pool, 2L, stats::sd)
  keep_c <- is.finite(sds) & sds > 0
  if (sum(keep_c) < 2L) {
    stop("Fewer than 2 non-constant numeric predictors in background.", call. = FALSE)
  }
  vars_use <- common_v[keep_c]
  bg_pool <- bg_pool[, keep_c, drop = FALSE]
  occ_mats <- lapply(occ_mats, function(m) m[, keep_c, drop = FALSE])
  bg_mats <- lapply(bg_mats, function(m) m[, keep_c, drop = FALSE])

  pca <- stats::prcomp(bg_pool, center = TRUE, scale. = TRUE)
  var_exp <- (pca$sdev^2) / sum(pca$sdev^2)
  proj2 <- function(mat) {
    sc <- scale(mat, center = pca$center, scale = pca$scale)
    sc %*% pca$rotation[, 1:2, drop = FALSE]
  }
  p_bg_pool <- proj2(bg_pool)
  p_bg_list <- lapply(bg_mats, proj2)
  p_occ_list <- lapply(occ_mats, proj2)

  # Optional environmental-space rarefaction (1 occurrence per PC1-PC2 bin)
  if (!is.null(rarefy_res) && is.finite(rarefy_res) && as.integer(rarefy_res) >= 5L) {
    rr <- as.integer(rarefy_res)
    rx0 <- range(
      p_bg_pool[, 1L],
      unlist(lapply(p_occ_list, function(z) z[, 1L]), use.names = FALSE)
    )
    ry0 <- range(
      p_bg_pool[, 2L],
      unlist(lapply(p_occ_list, function(z) z[, 2L]), use.names = FALSE)
    )
    p_occ_list <- lapply(p_occ_list, function(po) {
      bx <- pmin(
        rr,
        pmax(1L, as.integer(floor((po[, 1L] - rx0[1L]) / max(1e-12, rx0[2L] - rx0[1L]) * rr)) + 1L)
      )
      by <- pmin(
        rr,
        pmax(1L, as.integer(floor((po[, 2L] - ry0[1L]) / max(1e-12, ry0[2L] - ry0[1L]) * rr)) + 1L)
      )
      keep_u <- !duplicated(paste(bx, by, sep = "_"))
      if (sum(keep_u) >= as.integer(min_occ)) po[keep_u, , drop = FALSE] else po
    })
  }

  all_x <- c(
    unlist(lapply(p_occ_list, function(z) z[, 1L]), use.names = FALSE),
    unlist(lapply(p_bg_list, function(z) z[, 1L]), use.names = FALSE)
  )
  all_y <- c(
    unlist(lapply(p_occ_list, function(z) z[, 2L]), use.names = FALSE),
    unlist(lapply(p_bg_list, function(z) z[, 2L]), use.names = FALSE)
  )

  silverman <- function(v) {
    s <- stats::sd(v)
    iq <- stats::IQR(v) / 1.34
    sig <- min(s, if (is.finite(iq) && iq > 0) iq else s)
    max(1e-3, 1.06 * sig * length(v)^(-0.2))
  }
  silv_bw <- c(silverman(p_bg_pool[, 1L]), silverman(p_bg_pool[, 2L]))

  if (extent_mode == "ecospat_exact") {
    # Zero-margin pooled background grid extent (Broennimann et al. 2012)
    xmin <- min(p_bg_pool[, 1L])
    xmax <- max(p_bg_pool[, 1L])
    ymin <- min(p_bg_pool[, 2L])
    ymax <- max(p_bg_pool[, 2L])
    if (xmax <= xmin) {
      xmin <- xmin - 1.0
      xmax <- xmax + 1.0
    }
    if (ymax <= ymin) {
      ymin <- ymin - 1.0
      ymax <- ymax + 1.0
    }
    if (!is.null(bw)) {
      bw_x <- as.numeric(bw[1L])
      bw_y <- if (length(bw) >= 2L) as.numeric(bw[2L]) else bw_x
      use_href <- FALSE
      bw_mode <- "fixed"
      bw_entities <- NULL
    } else {
      use_href <- TRUE
      bw_mode <- "ecospat_href"
      bw_x <- silv_bw[1L]
      bw_y <- silv_bw[2L]
      bw_entities <- list(
        occ = lapply(
          p_occ_list,
          .fesm_ecospat_href_bw,
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax,
          fallback_bw = silv_bw
        ),
        bg = lapply(
          p_bg_list,
          .fesm_ecospat_href_bw,
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax,
          fallback_bw = silv_bw
        )
      )
    }
  } else if (!is.null(bw)) {
    bw_x <- as.numeric(bw[1L])
    bw_y <- if (length(bw) >= 2L) as.numeric(bw[2L]) else bw_x
    if (!is.finite(bw_x) || bw_x <= 0 || !is.finite(bw_y) || bw_y <= 0) {
      stop("`bw` must contain finite positive bandwidth value(s).", call. = FALSE)
    }
    use_href <- FALSE
    bw_mode <- "fixed"
    xmin <- min(all_x) - 2.0 * bw_x
    xmax <- max(all_x) + 2.0 * bw_x
    ymin <- min(all_y) - 2.0 * bw_y
    ymax <- max(all_y) + 2.0 * bw_y
    bw_entities <- NULL
  } else if (bw_method == "ecospat_href") {
    use_href <- TRUE
    bw_mode <- "ecospat_href"
    xmin <- min(all_x)
    xmax <- max(all_x)
    ymin <- min(all_y)
    ymax <- max(all_y)
    if (xmax <= xmin) {
      xmin <- xmin - 1.0
      xmax <- xmax + 1.0
    }
    if (ymax <= ymin) {
      ymin <- ymin - 1.0
      ymax <- ymax + 1.0
    }
    bw_x <- silv_bw[1L]
    bw_y <- silv_bw[2L]
    bw_entities <- list(
      occ = lapply(
        p_occ_list,
        .fesm_ecospat_href_bw,
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        fallback_bw = silv_bw
      ),
      bg = lapply(
        p_bg_list,
        .fesm_ecospat_href_bw,
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        fallback_bw = silv_bw
      )
    )
  } else {
    use_href <- FALSE
    bw_mode <- "silverman_bg"
    bw_x <- silv_bw[1L]
    bw_y <- silv_bw[2L]
    xmin <- min(all_x) - 2.0 * bw_x
    xmax <- max(all_x) + 2.0 * bw_x
    ymin <- min(all_y) - 2.0 * bw_y
    ymax <- max(all_y) + 2.0 * bw_y
    bw_entities <- NULL
  }

  list(
    p_occ = p_occ_list,
    p_bg = p_bg_list,
    occ_n = vapply(occ_mats, nrow, integer(1)),
    vars = vars_use,
    pca_var_explained = var_exp[1:2],
    xmin = xmin,
    xmax = xmax,
    ymin = ymin,
    ymax = ymax,
    bw_x = bw_x,
    bw_y = bw_y,
    use_ecospat_href = use_href,
    bw_mode = bw_mode,
    bw_entities = bw_entities
  )
}

#' PCA-env Niche Overlap, COUE Dynamics, and Niche Overlap and Divergence Tests
#'
#' Implements the Broennimann et al. (2012) / `ecospat` PCA-env niche-overlap
#' framework together with the `humboldt` (Brown & Carnaval 2019) Potential
#' Niche Truncation Index (`PNTI`, weighted by physical PC1/PC2 grid-edge
#' lengths `dx` and `dy`) and simultaneous Niche Overlap Test (`NOT`, total
#' E-space) vs. Niche Divergence Test (`NDT`, shared analogous E-space using a
#' unified `1e-4` relative background density cutoff; returns `NA` when shared
#' analogous space carries zero niche mass) in compiled C++17 + OpenMP.
#'
#' @param env1,env2 Numeric `data.frame`s or matrices of environmental predictor
#'   values at occurrences of entity 1 and entity 2 (must share >= 2 common
#'   numeric columns).
#' @param bg1,bg2 Optional numeric `data.frame`s or matrices of accessible
#'   background environmental conditions for entity 1 and entity 2. If `NULL`,
#'   the pooled occurrence environments are used as shared background.
#' @param grid_res Resolution `R` of the 2D PCA-env density grid (default
#'   `100L`, matching `ecospat` and `humboldt` defaults).
#' @param bw Optional length-2 numeric bandwidth vector `c(bw_pc1, bw_pc2)`.
#'   When supplied, overrides `bw_method` with fixed bandwidths on both
#'   occurrences and background.
#' @param bw_method Automatic bandwidth rule used when `bw = NULL`:
#'   `"ecospat_href"` (default; per-entity 2D bivariate normal reference
#'   bandwidth \eqn{h_{\text{ref}} = \sqrt{0.5 (\sigma_x^2 + \sigma_y^2)} n^{-1/6}}
#'   per Worton 1989 and Broennimann et al. 2012, computed on `[0, 1]^2`-rescaled
#'   PCA-env scores) or `"silverman_bg"` (shared 1D Silverman rule computed on
#'   pooled background PC scores).
#' @details `extent_mode = "ecospat_exact"` matches the extent and thresholding
#' conventions specified below. Density estimation still uses the compiled
#' gridded approximation; this option does not imply machine-precision equality
#' of Schoener's D or Warren's I with an upstream KDE implementation.
#' @param extent_mode Grid extent and density-thresholding convention:
#'   `"buffered"` (default; backward-compatible `fastesm` grid bounds and
#'   `1e-4` background cutoff) or `"ecospat_exact"` (zero-margin pooled
#'   background extent and minimum-point density masking following
#'   Broennimann et al. 2012 and Di Cola et al. 2017).
#' @param analogous_only Controls `humboldt` analogous-climate partitioning:
#'   `"both"` (default; computes standard full-space overlap + COUE plus
#'   simultaneous `NOT`, `NDT`, `PNTI`, and `prop_analogous`), `"all"` (standard
#'   full E-space only), or `"shared"` (sets primary `$D` and `$I` to the
#'   shared-analogous `NDT` while also returning `$NOT`, `$NDT`, `$PNTI`).
#' @param isopleth_prob Probability mass of the occupied niche kernel isopleth
#'   used for `PNTI` (default `0.95`).
#' @param margin_cells Grid-cell margin around the available background boundary
#'   counted as truncated in `PNTI` (default `2L`).
#' @param n_perm Number of permutations for Niche Equivalency and Background
#'   Similarity tests (default `999L`).
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_niche_overlap"` with `$D`, `$I`,
#'   `$coue` (`unfilling`, `stability`, `expansion` on shared analogous
#'   climates, 100\% backward-compatible), `$niche_dyn` (full-grid 5-component
#'   vector adding non-analog `abandonment` and `pioneering` above the same 1\%
#'   peak-density contour; Atwater et al., 2018), `$p_values`,
#'   `$null_equiv`, `$null_sim`, `$NOT`, `$NDT`, `$PNTI`, `$prop_analogous`,
#'   `$pca_var_explained`, `$z1`, `$z2`, and `$provenance`.
#' @references
#' Broennimann, O., Fitzpatrick, M. C., Pearman, P. B., Petitpierre, B.,
#' Pellissier, L., Yoccoz, N. G., Thuiller, W., Fortin, M.-J., Randin, C.,
#' Zimmermann, N. E., Graham, C. H. & Guisan, A. (2012). Measuring ecological
#' niche overlap from occurrence and spatial environmental data. *Global Ecology
#' and Biogeography*, 21(4), 481-497.
#' <https://doi.org/10.1111/j.1466-8238.2011.00698.x>. (R package `ecospat`.)
#'
#' Schoener, T. W. (1968). The Anolis lizards of Bimini: resource partitioning
#' in a complex fauna. *Ecology*, 49(4), 704-726.
#' <https://doi.org/10.2307/1935534>.
#'
#' Warren, D. L., Glor, R. E. & Turelli, M. (2008). Environmental niche
#' equivalency versus conservatism: quantitative approaches to niche evolution.
#' *Evolution*, 62(11), 2868-2883.
#' <https://doi.org/10.1111/j.1558-5646.2008.00482.x>.
#'
#' Brown, J. L. & Carnaval, A. C. (2019). A tale of two niches: methods,
#' concepts, and evolution. *Frontiers of Biogeography*, 11(4), e44158.
#' <https://doi.org/10.21425/F5FBG44158>. (R package `humboldt`.)
#' @export
esm_niche_overlap <- function(
  env1,
  env2,
  bg1 = NULL,
  bg2 = NULL,
  grid_res = 100L,
  bw = NULL,
  bw_method = c("ecospat_href", "silverman_bg"),
  extent_mode = c("buffered", "ecospat_exact"),
  analogous_only = c("both", "all", "shared"),
  isopleth_prob = 0.95,
  margin_cells = 2L,
  n_perm = 999L,
  seed = 123L,
  n_threads = 1L
) {
  bw_method <- match.arg(bw_method)
  extent_mode <- match.arg(extent_mode)
  analogous_only <- match.arg(analogous_only)

  df1 <- as.data.frame(env1)
  df2 <- as.data.frame(env2)
  common_init <- intersect(
    names(df1)[vapply(df1, is.numeric, logical(1))],
    names(df2)[vapply(df2, is.numeric, logical(1))]
  )
  if (length(common_init) < 2L) {
    stop("`env1` and `env2` must share at least 2 numeric environmental predictors.", call. = FALSE)
  }
  b1_in <- if (is.null(bg1)) {
    rbind(df1[, common_init, drop = FALSE], df2[, common_init, drop = FALSE])
  } else {
    bg1
  }
  b2_in <- if (is.null(bg2)) b1_in else bg2

  prep <- .fesm_prepare_pca_env(
    occ_list = list(env1 = df1, env2 = df2),
    bg_list = list(bg1 = b1_in, bg2 = b2_in),
    bw = bw,
    bw_method = bw_method,
    extent_mode = extent_mode,
    min_occ = 2L,
    min_bg = 2L
  )
  p_o1 <- prep$p_occ[[1L]]
  p_o2 <- prep$p_occ[[2L]]
  p_b1 <- prep$p_bg[[1L]]
  p_b2 <- prep$p_bg[[2L]]

  R_use <- max(20L, as.integer(grid_res))
  np_use <- max(0L, as.integer(n_perm))
  nt_use <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  res <- niche_overlap_perm_cpp(
    occ1_x = p_o1[, 1L],
    occ1_y = p_o1[, 2L],
    occ2_x = p_o2[, 1L],
    occ2_y = p_o2[, 2L],
    bg1_x = p_b1[, 1L],
    bg1_y = p_b1[, 2L],
    bg2_x = p_b2[, 1L],
    bg2_y = p_b2[, 2L],
    xmin = prep$xmin,
    xmax = prep$xmax,
    ymin = prep$ymin,
    ymax = prep$ymax,
    R = R_use,
    bw_x = prep$bw_x,
    bw_y = prep$bw_y,
    n_perm = np_use,
    seed = as.integer(seed),
    n_threads = nt_use,
    use_ecospat_href = prep$use_ecospat_href,
    ecospat_exact_thresh = identical(extent_mode, "ecospat_exact")
  )

  # Humboldt simultaneous NOT / NDT & PNTI partitioning
  humb <- NULL
  not_obj <- NULL
  ndt_obj <- NULL
  pnti_vec <- NULL
  prop_ana <- NA_real_
  if (analogous_only %in% c("both", "shared")) {
    humb <- niche_humboldt_cpp(
      occ1_x = p_o1[, 1L],
      occ1_y = p_o1[, 2L],
      occ2_x = p_o2[, 1L],
      occ2_y = p_o2[, 2L],
      bg1_x = p_b1[, 1L],
      bg1_y = p_b1[, 2L],
      bg2_x = p_b2[, 1L],
      bg2_y = p_b2[, 2L],
      xmin = prep$xmin,
      xmax = prep$xmax,
      ymin = prep$ymin,
      ymax = prep$ymax,
      R = R_use,
      bw_x = prep$bw_x,
      bw_y = prep$bw_y,
      isopleth_prob = min(0.999, max(0.5, as.numeric(isopleth_prob))),
      margin_cells = max(1L, as.integer(margin_cells)),
      n_perm = np_use,
      seed = as.integer(seed),
      n_threads = nt_use,
      use_ecospat_href = prep$use_ecospat_href
    )
    not_obj <- list(D = humb$NOT_D, I = humb$NOT_I, p_equiv_lower = humb$p_equiv_NOT_D)
    ndt_obj <- list(D = humb$NDT_D, I = humb$NDT_I, p_equiv_lower = humb$p_equiv_NDT_D)
    pnti_vec <- c(entity1 = humb$PNTI_1, entity2 = humb$PNTI_2)
    prop_ana <- humb$prop_analogous
  }

  safe_perm_p <- function(draws, obs, dir = c("le", "ge")) {
    dir <- match.arg(dir)
    fin <- draws[is.finite(draws)]
    if (!is.finite(obs) || length(fin) == 0L) {
      return(NA_real_)
    }
    cnt <- if (dir == "le") sum(fin <= obs + 1e-12) else sum(fin >= obs - 1e-12)
    (cnt + 1.0) / (length(fin) + 1.0)
  }
  n_p <- length(res$eq_D)
  pvals <- if (n_p > 0L) {
    list(
      equiv_D_lower = safe_perm_p(res$eq_D, res$D, "le"),
      equiv_D_higher = safe_perm_p(res$eq_D, res$D, "ge"),
      equiv_I_lower = safe_perm_p(res$eq_I, res$I, "le"),
      equiv_I_higher = safe_perm_p(res$eq_I, res$I, "ge"),
      sim_D_higher = safe_perm_p(res$sim_D, res$D, "ge"),
      sim_D_lower = safe_perm_p(res$sim_D, res$D, "le"),
      sim_I_higher = safe_perm_p(res$sim_I, res$I, "ge"),
      sim_I_lower = safe_perm_p(res$sim_I, res$I, "le"),
      not_equiv_D = if (!is.null(not_obj)) not_obj$p_equiv_lower else NA_real_,
      ndt_equiv_D = if (!is.null(ndt_obj)) ndt_obj$p_equiv_lower else NA_real_
    )
  } else {
    list(
      equiv_D_lower = NA_real_,
      equiv_D_higher = NA_real_,
      equiv_I_lower = NA_real_,
      equiv_I_higher = NA_real_,
      sim_D_higher = NA_real_,
      sim_D_lower = NA_real_,
      sim_I_higher = NA_real_,
      sim_I_lower = NA_real_,
      not_equiv_D = NA_real_,
      ndt_equiv_D = NA_real_
    )
  }

  D_out <- if (analogous_only == "shared" && !is.null(ndt_obj)) ndt_obj$D else res$D
  I_out <- if (analogous_only == "shared" && !is.null(ndt_obj)) ndt_obj$I else res$I

  structure(
    list(
      D = D_out,
      I = I_out,
      coue = c(unfilling = res$unfilling, stability = res$stability, expansion = res$expansion),
      niche_dyn = c(
        unfilling = res$unfilling,
        stability = res$stability,
        expansion = res$expansion,
        abandonment = res$abandonment,
        pioneering = res$pioneering
      ),
      p_values = pvals,
      null_equiv = data.frame(D = res$eq_D, I = res$eq_I),
      null_sim = data.frame(D = res$sim_D, I = res$sim_I),
      NOT = not_obj,
      NDT = ndt_obj,
      PNTI = pnti_vec,
      prop_analogous = prop_ana,
      pca_var_explained = prep$pca_var_explained,
      z1 = res$z1,
      z2 = res$z2,
      provenance = list(
        stage = "niche_overlap",
        analogous_only = analogous_only,
        grid_res = R_use,
        bw_method = prep$bw_mode,
        extent_mode = extent_mode,
        bw = c(prep$bw_x, prep$bw_y),
        bw_by_entity = prep$bw_entities,
        n_perm = np_use,
        n_occ1 = prep$occ_n[1L],
        n_occ2 = prep$occ_n[2L],
        n_vars = length(prep$vars),
        vars = prep$vars,
        seed = as.integer(seed)
      )
    ),
    class = "esm_niche_overlap"
  )
}

#' @export
print.esm_niche_overlap <- function(x, ...) {
  cat(sprintf(
    "<esm_niche_overlap> Schoener D=%.3f | Hellinger I=%.3f | PC1+PC2=%.1f%% var (mode='%s')\n",
    x$D,
    x$I,
    100 * sum(x$pca_var_explained),
    x$provenance$analogous_only
  ))
  cat(sprintf(
    "  COUE: unfilling=%.3f | stability=%.3f | expansion=%.3f\n",
    x$coue["unfilling"],
    x$coue["stability"],
    x$coue["expansion"]
  ))
  if (!is.null(x$niche_dyn) && all(c("abandonment", "pioneering") %in% names(x$niche_dyn))) {
    cat(sprintf(
      "  Non-analog dynamics: abandonment=%.3f | pioneering=%.3f\n",
      x$niche_dyn["abandonment"],
      x$niche_dyn["pioneering"]
    ))
  }
  if (!is.null(x$NOT) && !is.null(x$NDT)) {
    fmt_num <- function(v, d = 3L) if (is.finite(v)) sprintf(paste0("%.", d, "f"), v) else "NA"
    cat(sprintf(
      "  Humboldt: NOT D=%s (p=%s) | NDT D=%s (p=%s) | shared E-space=%.1f%% | PNTI=(%s, %s)\n",
      fmt_num(x$NOT$D, 3L),
      fmt_num(x$NOT$p_equiv_lower, 4L),
      fmt_num(x$NDT$D, 3L),
      fmt_num(x$NDT$p_equiv_lower, 4L),
      100 * x$prop_analogous,
      fmt_num(x$PNTI[1L], 2L),
      fmt_num(x$PNTI[2L], 2L)
    ))
  }
  if (x$provenance$n_perm > 0L) {
    cat(sprintf(
      "  Equivalency p(lower)=%.4f | Similarity p(higher)=%.4f (n_perm=%d)\n",
      x$p_values$equiv_D_lower,
      x$p_values$sim_D_higher,
      x$provenance$n_perm
    ))
  }
  invisible(x)
}

#' Brown & Carnaval (2019) Potential Niche Truncation Index (`PNTI`)
#'
#' Quantifies the risk that a species' observed realized niche is artificially
#' truncated by the boundary of available environmental space in `bg_env`
#' (mirroring `humboldt::humboldt.niche.truncation` in compiled C++17). Fits a
#' scaled PCA on `bg_env`, optionally rarefies occurrences in E-space to mitigate
#' sampling bias (`rarefy_res`), estimates 2D Gaussian KDE isopleths on an
#' `R x R` grid, and returns the fraction of the occupied niche perimeter
#' abutting or exceeding the available environmental margin together with Brown
#' & Carnaval's (2019) risk tier (`"Low"` `< 0.15`, `"Moderate"` `0.15--0.30`,
#' `"High"` `> 0.30`).
#'
#' @param occ_env Numeric `data.frame` or matrix of environmental values at
#'   species occurrences (>= 2 shared numeric columns with `bg_env`).
#' @param bg_env Numeric `data.frame` or matrix of available background
#'   environmental conditions inside accessible area `M`.
#' @param grid_res Resolution `R` of the 2D PCA-env KDE grid (default `100L`).
#' @param bw Optional length-2 numeric bandwidth vector `c(bw_pc1, bw_pc2)`.
#' @param bw_method Automatic bandwidth rule used when `bw = NULL`:
#'   `"ecospat_href"` (default; per-entity 2D bivariate normal reference
#'   bandwidth per Worton 1989 / Broennimann et al. 2012 on `[0, 1]^2`-rescaled
#'   PCA-env scores) or `"silverman_bg"` (Silverman rule on background PC scores).
#' @param isopleth_prob Probability mass of the occupied niche isopleth
#'   (default `0.95`).
#' @param margin_cells Grid-cell width of the background truncation margin
#'   (default `2L`).
#' @param rarefy_res Optional positive integer E-space rarefaction grid
#'   resolution (e.g., `25L`); when set, keeps at most one occurrence per
#'   PC1--PC2 bin before KDE estimation.
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_niche_truncation"` with `$PNTI`,
#'   `$risk_tier`, `$n_occ_input`, `$n_occ_used`, `$pca_var_explained`, and
#'   `$provenance`.
#' @references
#' Brown, J. L. & Carnaval, A. C. (2019). A tale of two niches: methods,
#' concepts, and evolution. *Frontiers of Biogeography*, 11(4), e44158.
#' <https://doi.org/10.21425/F5FBG44158>. (R package `humboldt`: Potential
#' Niche Truncation Index, PNTI.)
#'
#' Chevalier, M., Broennimann, O., Cornuault, J. & Guisan, A. (2021). Data
#' integration methods to account for spatial niche truncation effects in
#' regional projections of species distribution. *Ecological Applications*,
#' 31(7), e02427. <https://doi.org/10.1002/eap.2427>.
#' @export
esm_niche_truncation <- function(
  occ_env,
  bg_env,
  grid_res = 100L,
  bw = NULL,
  bw_method = c("ecospat_href", "silverman_bg"),
  isopleth_prob = 0.95,
  margin_cells = 2L,
  rarefy_res = NULL,
  seed = 123L,
  n_threads = 1L
) {
  bw_method <- match.arg(bw_method)
  prep <- .fesm_prepare_pca_env(
    occ_list = list(occ = occ_env),
    bg_list = list(bg = bg_env),
    bw = bw,
    bw_method = bw_method,
    min_occ = 3L,
    min_bg = 10L,
    rarefy_res = rarefy_res
  )
  p_occ <- prep$p_occ[[1L]]
  p_bg <- prep$p_bg[[1L]]

  res <- niche_humboldt_cpp(
    occ1_x = p_occ[, 1L],
    occ1_y = p_occ[, 2L],
    occ2_x = p_occ[, 1L],
    occ2_y = p_occ[, 2L],
    bg1_x = p_bg[, 1L],
    bg1_y = p_bg[, 2L],
    bg2_x = p_bg[, 1L],
    bg2_y = p_bg[, 2L],
    xmin = prep$xmin,
    xmax = prep$xmax,
    ymin = prep$ymin,
    ymax = prep$ymax,
    R = max(20L, as.integer(grid_res)),
    bw_x = prep$bw_x,
    bw_y = prep$bw_y,
    isopleth_prob = min(0.999, max(0.5, as.numeric(isopleth_prob))),
    margin_cells = max(1L, as.integer(margin_cells)),
    n_perm = 0L,
    seed = as.integer(seed),
    n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
    use_ecospat_href = prep$use_ecospat_href
  )
  pnti <- as.numeric(res$PNTI_1)
  tier <- if (pnti > 0.30) {
    "High"
  } else if (pnti >= 0.15) {
    "Moderate"
  } else {
    "Low"
  }

  structure(
    list(
      PNTI = pnti,
      risk_tier = tier,
      n_occ_input = prep$occ_n[1L],
      n_occ_used = nrow(p_occ),
      pca_var_explained = prep$pca_var_explained,
      provenance = list(
        stage = "niche_truncation",
        grid_res = max(20L, as.integer(grid_res)),
        bw_method = prep$bw_mode,
        bw = c(prep$bw_x, prep$bw_y),
        bw_by_entity = prep$bw_entities,
        isopleth_prob = isopleth_prob,
        margin_cells = max(1L, as.integer(margin_cells)),
        rarefy_res = if (is.null(rarefy_res)) NA_integer_ else as.integer(rarefy_res),
        vars = prep$vars,
        seed = as.integer(seed)
      )
    ),
    class = "esm_niche_truncation"
  )
}

#' @export
print.esm_niche_truncation <- function(x, ...) {
  cat(sprintf(
    "<esm_niche_truncation> PNTI=%.3f (%s truncation risk) | n_occ=%d/%d | PC1+PC2=%.1f%% var\n",
    x$PNTI,
    x$risk_tier,
    x$n_occ_used,
    x$n_occ_input,
    100 * sum(x$pca_var_explained)
  ))
  invisible(x)
}

#' Geographic (Levins' \eqn{B_1}, \eqn{B_2}) and Multivariate Environmental Niche Breadth
#'
#' Computes Levins' (1968) niche breadth \eqn{B_1 = 1 / \sum p_i^2} and
#' standardized \eqn{B_2 = (B_1 - 1) / (N - 1)} on a continuous suitability
#' surface (`SpatRaster` or numeric vector), and optionally OMI-style
#' multivariate environmental marginality and specialization when background
#' (`env_data`) and presence (`occ_env`) tables are provided.
#'
#' @param suitability Single-layer `terra::SpatRaster` or numeric vector of
#'   non-negative suitability values.
#' @param env_data Optional numeric `data.frame`/matrix of accessible background
#'   predictors.
#' @param occ_env Optional numeric `data.frame`/matrix of occurrence predictors
#'   (same columns as `env_data`).
#'
#' @details
#' Note that `$B1` returns Levins' (1968) unstandardized inverse concentration
#' \eqn{B_1 = 1 / \sum p_i^2} on `[1, N]`, which differs from
#' `ENMTools::calc.B1()` (which computes normalized Shannon entropy on `[0, 1]`;
#' Warren et al., 2010). Standardized `$B2 = (B_1 - 1) / (N - 1)` on `[0, 1]`
#' matches Hurlbert (1978) and `ENMTools::calc.B2()`.
#'
#' @return A list with `$B1`, `$B2`, `$n_cells`, and optional `$marginality`
#'   and `$specialization`.
#' @references
#' Levins, R. (1968). *Evolution in Changing Environments*. Princeton University
#' Press. <https://doi.org/10.1515/9780691209418>. (Unstandardized inverse
#' concentration \eqn{B_1 = 1 / \sum p_i^2}.)
#'
#' Hurlbert, S. H. (1978). The measurement of niche overlap and some relatives.
#' *Ecology*, 59(1), 67-77. <https://doi.org/10.2307/1936632>. (Standardized
#' Levins niche breadth \eqn{B_2}.)
#'
#' Warren, D. L., Glor, R. E. & Turelli, M. (2010). ENMTools: a toolbox for
#' comparative studies of environmental niche models. *Ecography*, 33(3),
#' 607-611. <https://doi.org/10.1111/j.1600-0587.2009.06142.x>. (ENMTools
#' `calc.B2()` parity for `$B2`; note that `ENMTools` defines `B1` via
#' normalized Shannon entropy, distinct from `$B1` here.)
#' @export
esm_niche_breadth <- function(suitability, env_data = NULL, occ_env = NULL) {
  vals <- if (inherits(suitability, "SpatRaster")) {
    as.numeric(terra::values(suitability[[1L]], mat = FALSE))
  } else {
    as.numeric(suitability)
  }
  vals <- vals[is.finite(vals) & vals >= 0]
  n_c <- length(vals)
  s_v <- sum(vals)
  if (n_c < 2L || s_v <= 0) {
    B1 <- NA_real_
    B2 <- NA_real_
  } else {
    p <- vals / s_v
    B1 <- 1.0 / sum(p * p)
    B2 <- (B1 - 1.0) / (n_c - 1.0)
  }

  marg <- NA_real_
  spec <- NA_real_
  if (!is.null(env_data) && !is.null(occ_env)) {
    b_df <- as.data.frame(env_data)
    o_df <- as.data.frame(occ_env)
    cv <- intersect(
      names(b_df)[vapply(b_df, is.numeric, logical(1))],
      names(o_df)[vapply(o_df, is.numeric, logical(1))]
    )
    if (length(cv) >= 1L) {
      bm <- as.matrix(b_df[stats::complete.cases(b_df[, cv, drop = FALSE]), cv, drop = FALSE])
      om <- as.matrix(o_df[stats::complete.cases(o_df[, cv, drop = FALSE]), cv, drop = FALSE])
      mu <- colMeans(bm)
      sd_b <- apply(bm, 2L, stats::sd)
      ok <- is.finite(sd_b) & sd_b > 0
      if (any(ok) && nrow(om) >= 2L) {
        oz <- scale(om[, ok, drop = FALSE], center = mu[ok], scale = sd_b[ok])
        marg <- mean(colMeans(oz)^2)
        v_occ <- mean(apply(oz, 2L, stats::var))
        spec <- if (is.finite(v_occ) && v_occ > 0) 1.0 / v_occ else Inf
      }
    }
  }

  list(
    B1 = B1,
    B2 = B2,
    n_cells = n_c,
    marginality = marg,
    specialization = spec
  )
}

#' C++17 OpenMP All-Pairs PCA-env Niche Overlap Matrix
#'
#' Computes symmetric all-pairs Schoener's \eqn{D} and Hellinger's \eqn{I}
#' matrices across \eqn{S} species (all \eqn{S(S-1)/2} pairs in a single
#' OpenMP pass) by fitting one shared scaled PCA on the accessible background
#' (`bg` or pooled occurrences), estimating each species' background-corrected
#' 2D Gaussian occurrence density grid once, and evaluating pairwise overlaps
#' with runtime SIMD acceleration.
#'
#' @param env_list Either a named list of \eqn{S \ge 2} species occurrence
#'   environmental `data.frame`s/matrices sharing at least 2 numeric predictors,
#'   or a single `data.frame` containing a species identifier column named by
#'   `species_col`.
#' @param bg Optional shared background environmental `data.frame`/matrix
#'   containing the same numeric predictors. Defaults to pooled species
#'   occurrences.
#' @param grid_res Integer resolution `R` of the 2D PCA-env density grid
#'   (default `100L`).
#' @param bw Optional length-2 numeric bandwidth vector `c(bw_pc1, bw_pc2)`.
#'   When supplied, overrides `bw_method` with fixed bandwidths.
#' @param bw_method Automatic bandwidth rule used when `bw = NULL`:
#'   `"ecospat_href"` (default; per-species and background 2D bivariate normal
#'   reference bandwidth per Worton 1989 / Broennimann et al. 2012) or
#'   `"silverman_bg"` (shared Silverman rule on background PC scores).
#' @param species_col Column name used when `env_list` is a single `data.frame`
#'   (default `"species"`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_niche_matrix"` containing `$D` (`S x S`
#'   numeric matrix of Schoener's \eqn{D}), `$I` (`S x S` numeric matrix of
#'   Hellinger's \eqn{I}), `$pca_var_explained`, `$vars`, `$bw`, and
#'   `$provenance`.
#' @references
#' Broennimann, O., Fitzpatrick, M. C., Pearman, P. B., Petitpierre, B.,
#' Pellissier, L., Yoccoz, N. G., Thuiller, W., Fortin, M.-J., Randin, C.,
#' Zimmermann, N. E., Graham, C. H. & Guisan, A. (2012). Measuring ecological
#' niche overlap from occurrence and spatial environmental data. *Global Ecology
#' and Biogeography*, 21(4), 481-497.
#' <https://doi.org/10.1111/j.1466-8238.2011.00698.x>.
#'
#' Warren, D. L., Glor, R. E. & Turelli, M. (2008). Environmental niche
#' equivalency versus conservatism: quantitative approaches to niche evolution.
#' *Evolution*, 62(11), 2868-2883.
#' <https://doi.org/10.1111/j.1558-5646.2008.00482.x>.
#' @export
esm_niche_matrix <- function(
  env_list,
  bg = NULL,
  grid_res = 100L,
  bw = NULL,
  bw_method = c("ecospat_href", "silverman_bg"),
  species_col = "species",
  n_threads = 1L
) {
  bw_method <- match.arg(bw_method)
  if (is.data.frame(env_list)) {
    if (!(species_col %in% names(env_list))) {
      stop(
        sprintf("`species_col` '%s' not found in `env_list` data.frame.", species_col),
        call. = FALSE
      )
    }
    sp_f <- as.character(env_list[[species_col]])
    env_list <- split(env_list[, setdiff(names(env_list), species_col), drop = FALSE], sp_f)
  }
  if (!is.list(env_list) || length(env_list) < 2L) {
    stop("`env_list` must contain at least 2 species environmental tables.", call. = FALSE)
  }
  sp_names <- names(env_list)
  if (is.null(sp_names) || any(!nzchar(sp_names))) {
    sp_names <- paste0("sp", seq_along(env_list))
  }

  dfs <- lapply(env_list, as.data.frame)
  common_init <- Reduce(
    intersect,
    lapply(dfs, function(d) names(d)[vapply(d, is.numeric, logical(1))])
  )
  if (length(common_init) < 2L) {
    stop("Species tables must share at least 2 numeric predictors.", call. = FALSE)
  }
  bg_in <- if (is.null(bg)) {
    do.call(rbind, lapply(dfs, function(d) d[, common_init, drop = FALSE]))
  } else {
    bg
  }

  prep <- .fesm_prepare_pca_env(
    occ_list = stats::setNames(dfs, sp_names),
    bg_list = list(bg = bg_in),
    bw = bw,
    bw_method = bw_method,
    min_occ = 1L,
    min_bg = 2L
  )
  p_bg <- prep$p_bg[[1L]]
  p_sp <- prep$p_occ

  sp_pc1 <- lapply(p_sp, function(z) as.numeric(z[, 1L]))
  sp_pc2 <- lapply(p_sp, function(z) as.numeric(z[, 2L]))

  res <- niche_matrix_cpp(
    sp_pc1 = sp_pc1,
    sp_pc2 = sp_pc2,
    bg_x = as.numeric(p_bg[, 1L]),
    bg_y = as.numeric(p_bg[, 2L]),
    xmin = prep$xmin,
    xmax = prep$xmax,
    ymin = prep$ymin,
    ymax = prep$ymax,
    R = max(20L, as.integer(grid_res)),
    bw_x = prep$bw_x,
    bw_y = prep$bw_y,
    n_threads = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
    use_ecospat_href = prep$use_ecospat_href
  )

  D_mat <- res$D
  dimnames(D_mat) <- list(sp_names, sp_names)
  I_mat <- res$I
  dimnames(I_mat) <- list(sp_names, sp_names)

  structure(
    list(
      D = D_mat,
      I = I_mat,
      pca_var_explained = prep$pca_var_explained,
      vars = prep$vars,
      bw = c(prep$bw_x, prep$bw_y),
      provenance = list(
        stage = "niche_matrix",
        n_species = length(sp_names),
        n_pairs = as.integer(length(sp_names) * (length(sp_names) - 1L) / 2L),
        grid_res = as.integer(grid_res),
        bw_method = prep$bw_mode,
        bw_by_entity = prep$bw_entities,
        vars = prep$vars
      )
    ),
    class = "esm_niche_matrix"
  )
}

#' @export
print.esm_niche_matrix <- function(x, ...) {
  ut <- upper.tri(x$D)
  cat(sprintf(
    "<esm_niche_matrix> %d species (%d pairs) | PC1+PC2=%.1f%% var\n",
    nrow(x$D),
    sum(ut),
    100 * sum(x$pca_var_explained)
  ))
  cat(sprintf(
    "  Schoener D median=%.3f (IQR %.3f-%.3f) | Hellinger I median=%.3f\n",
    stats::median(x$D[ut], na.rm = TRUE),
    stats::quantile(x$D[ut], 0.25, na.rm = TRUE),
    stats::quantile(x$D[ut], 0.75, na.rm = TRUE),
    stats::median(x$I[ut], na.rm = TRUE)
  ))
  invisible(x)
}
