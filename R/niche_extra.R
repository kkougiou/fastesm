#' Geographic Rangebreak Tests
#'
#' Tests whether an observed geographic boundary between two sister taxa or
#' lineages corresponds to a sharper ecological niche discontinuity than
#' expected under random spatial partitions of the pooled occurrences (Glor &
#' Warren, 2011; Warren et al., 2021). Implemented in compiled C++17 + OpenMP
#' with per-platform `1T == NT` bit-determinism.
#'
#' Supports all four partition designs:
#' \itemize{
#'   \item `"linear"` (`ENMTools::rangebreak.linear()` parity): random bearing
#'     \eqn{\theta \in [0, \pi)} plus random sort reversal before assigning
#'     \eqn{n_1} vs \eqn{n_2}.
#'   \item `"blob"` (`ENMTools::rangebreak.blob()` parity): random observed
#'     pooled seed point plus random ascending/descending distance assignment.
#'   \item `"ribbon"` (full 4-contrast `ENMTools::rangebreak.ribbon()` parity):
#'     requires `occ_ribbon` and evaluates `sp1_sp2`, `sp1_ribbon`,
#'     `sp2_ribbon`, and `outside_ribbon` across observed and random ribbons.
#'   \item `"two_flank_gap"`: explicit gap-exclusion strip mode when no
#'     `occ_ribbon` is supplied, discarding points inside a random strip of
#'     width `ribbon_width` and comparing the two retained flanks.
#' }
#'
#' @param occ1,occ2 Coordinate `data.frame`s (with `x`/`y` or `lon`/`lat`) for
#'   species/lineage 1 and 2.
#' @param env_raster A `terra::SpatRaster` of continuous environmental predictors.
#' @param type Partition design: `"linear"` (default), `"blob"`, `"ribbon"`, or
#'   `"two_flank_gap"`.
#' @param occ_ribbon Optional coordinate `data.frame` of occurrences inside the
#'   observed geographic barrier/ribbon (required for `type = "ribbon"`).
#' @param ribbon_width Width of the ribbon/gap strip (either in coordinate units
#'   when `width_mode = "units"`, or as a fraction of the projected range span
#'   when `width_mode = "fraction"`, default `0.15`).
#' @param width_mode `"fraction"` (default) or `"units"`.
#' @param space Niche comparison space: `"pca_env"` (default; fixed single
#'   common background PCA-env KDE grid) or `"esm_geo"` (fits bivariate GLM-ESMs
#'   on each split and computes geographic Schoener \eqn{D} / Warren \eqn{I}
#'   over `env_raster`).
#' @param bg_max Maximum background cells sampled from `env_raster` to define
#'   the common PCA-env background (default `10000L`).
#' @param grid_res Resolution of the 2D PCA-env KDE grid (default `100L`).
#' @param min_group_n Minimum occurrences required in each partition group for
#'   `ribbon` / `two_flank_gap` (default `3L`).
#' @param max_attempts Maximum placement attempts per replicate for `ribbon` /
#'   `two_flank_gap` (default `200L`).
#' @param n_rep Number of null partitions (default `99L`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_rangebreak"` with `$summary` (`data.frame`
#'   of observed `D`/`I`, null mean/SD, lower-tail barrier-divergence p-value
#'   `p_lower`, and `p_upper` per contrast), `$null_dist`, `$retention`,
#'   `$provenance`, and `esmverse_meta_v1`.
#' @references
#' Glor, R. E. & Warren, D. (2011). Testing ecological explanations for
#' biogeographic boundaries. *Evolution*, 65(3), 673-683.
#' <https://doi.org/10.1111/j.1558-5646.2010.01177.x>.
#'
#' Warren, D. L., Matzke, N. J., Cardillo, M., Baumgartner, J. B., Beaumont,
#' L. J., Turelli, M., Glor, R. E., Huron, N. A., Simões, M., Iglesias, T. L.,
#' Piquet, J. C. & Dinnage, R. (2021). ENMTools 1.0: an R package for
#' comparative ecological biogeography. *Ecography*, 44(4), 504-511.
#' <https://doi.org/10.1111/ecog.05485>.
#' @export
esm_rangebreak_test <- function(occ1,
                                occ2,
                                env_raster,
                                type = c("linear", "blob", "ribbon", "two_flank_gap"),
                                occ_ribbon = NULL,
                                ribbon_width = 0.15,
                                width_mode = c("fraction", "units"),
                                space = c("pca_env", "esm_geo"),
                                bg_max = 10000L,
                                grid_res = 100L,
                                min_group_n = 3L,
                                max_attempts = 200L,
                                n_rep = 99L,
                                seed = 1L,
                                n_threads = 1L) {
  if (!inherits(env_raster, "SpatRaster")) stop("`env_raster` must be a `terra::SpatRaster`.", call. = FALSE)
  if (terra::nlyr(env_raster) < 2L) stop("`env_raster` must have at least 2 continuous layers.", call. = FALSE)
  type       <- match.arg(type)
  width_mode <- match.arg(width_mode)
  space      <- match.arg(space)
  n_rep      <- max(1L, as.integer(n_rep))
  nt         <- .fesm_resolve_threads(max(1L, as.integer(n_threads)))

  if (type == "ribbon" && is.null(occ_ribbon)) {
    stop("`type = 'ribbon'` requires `occ_ribbon` for full 4-contrast ENMTools ribbon testing; use `type = 'two_flank_gap'` for gap-only flank splits without ribbon occurrences.",
         call. = FALSE)
  }

  xy1 <- .fesm_parse_xy_plain(occ1, "occ1")
  xy2 <- .fesm_parse_xy_plain(occ2, "occ2")
  xyr <- if (!is.null(occ_ribbon) && type == "ribbon") .fesm_parse_xy_plain(occ_ribbon, "occ_ribbon") else data.frame(x = numeric(0), y = numeric(0))

  ext_ok <- function(xy_df) {
    ev <- terra::extract(env_raster, as.matrix(xy_df[, c("x", "y")]))
    if ("ID" %in% names(ev)) ev$ID <- NULL
    ok <- stats::complete.cases(ev) & is.finite(xy_df$x) & is.finite(xy_df$y)
    for (j in seq_len(ncol(ev))) ok <- ok & is.finite(ev[[j]])
    list(xy = xy_df[ok, , drop = FALSE], env = as.matrix(ev[ok, , drop = FALSE]))
  }
  e1 <- ext_ok(xy1); e2 <- ext_ok(xy2)
  er <- if (nrow(xyr) > 0L) ext_ok(xyr) else list(xy = xyr, env = matrix(numeric(0), 0L, terra::nlyr(env_raster)))
  n1 <- nrow(e1$xy); n2 <- nrow(e2$xy); n_rib <- nrow(er$xy)
  if (n1 < 3L || n2 < 3L) stop("Both `occ1` and `occ2` require at least 3 valid records inside `env_raster`.", call. = FALSE)
  if (type == "ribbon" && n_rib < 3L) stop("`occ_ribbon` requires at least 3 valid records inside `env_raster`.", call. = FALSE)

  # Extract common background from env_raster (deterministic subsample if > bg_max)
  vals_all <- terra::values(env_raster, mat = TRUE)
  storage.mode(vals_all) <- "double"
  ok_bg <- stats::complete.cases(vals_all)
  for (j in seq_len(ncol(vals_all))) ok_bg <- ok_bg & is.finite(vals_all[, j])
  vc <- which(ok_bg)
  if (length(vc) < 20L) stop("`env_raster` has too few complete finite cells.", call. = FALSE)
  bg_idx <- if (length(vc) <= bg_max) vc else vc[unique(round(seq(1, length(vc), length.out = bg_max)))]
  bg_env <- vals_all[bg_idx, , drop = FALSE]
  is_ll <- isTRUE(terra::is.lonlat(env_raster))

  geo_x <- c(e1$xy$x, e2$xy$x, er$xy$x)
  geo_y <- c(e1$xy$y, e2$xy$y, er$xy$y)
  occ_env <- rbind(e1$env, e2$env, er$env)

  if (space == "pca_env") {
    # Single fixed common background PCA-env scaling across observed and all null splits!
    bg_mu <- colMeans(bg_env)
    bg_sd <- apply(bg_env, 2L, stats::sd)
    keep_c <- is.finite(bg_sd) & bg_sd > 1e-12
    if (sum(keep_c) < 2L) stop("At least 2 non-constant predictors are required in `env_raster`.", call. = FALSE)
    Z_bg <- scale(bg_env[, keep_c, drop = FALSE], center = bg_mu[keep_c], scale = bg_sd[keep_c])
    pca <- stats::prcomp(Z_bg, center = FALSE, scale. = FALSE)
    rot2 <- pca$rotation[, 1:2, drop = FALSE]
    bg_sc <- Z_bg %*% rot2
    Z_occ <- scale(occ_env[, keep_c, drop = FALSE], center = bg_mu[keep_c], scale = bg_sd[keep_c])
    occ_sc <- Z_occ %*% rot2

    # Scott's rule bandwidth scaled to occurrence sample size (not bg_max!)
    n_eff <- max(10L, n1 + n2)
    bw_x <- max(1e-6, stats::sd(bg_sc[, 1L]) * n_eff^(-1 / 6))
    bw_y <- max(1e-6, stats::sd(bg_sc[, 2L]) * n_eff^(-1 / 6))

    type_code <- switch(type, linear = 0L, blob = 1L, ribbon = 2L, two_flank_gap = 3L)
    raw <- rangebreak_pca_cpp(
      geo_x = geo_x, geo_y = geo_y,
      pc1 = occ_sc[, 1L], pc2 = occ_sc[, 2L],
      n1 = n1, n2 = n2, n_rib = n_rib,
      bg_pc1 = bg_sc[, 1L], bg_pc2 = bg_sc[, 2L],
      type_code = type_code,
      ribbon_width = as.numeric(ribbon_width),
      width_is_frac = identical(width_mode, "fraction"),
      min_group_n = as.integer(min_group_n),
      max_attempts = as.integer(max_attempts),
      grid_res = as.integer(grid_res),
      bw_x = bw_x, bw_y = bw_y,
      is_lonlat = is_ll,
      n_rep = n_rep, seed = as.integer(seed), n_threads = nt
    )

    mk_row <- function(cname, obs_v, null_d, null_i) {
      fd <- null_d[is.finite(null_d)]; fi <- null_i[is.finite(null_i)]
      data.frame(
        contrast   = cname,
        obs_D      = unname(obs_v["D"]),
        null_D_mean = if (length(fd)) mean(fd) else NA_real_,
        null_D_sd  = if (length(fd) > 1L) stats::sd(fd) else NA_real_,
        p_D_lower  = if (length(fd)) (sum(fd <= obs_v["D"] + 1e-12) + 1.0) / (length(fd) + 1.0) else NA_real_,
        p_D_upper  = if (length(fd)) (sum(fd >= obs_v["D"] - 1e-12) + 1.0) / (length(fd) + 1.0) else NA_real_,
        obs_I      = unname(obs_v["I"]),
        null_I_mean = if (length(fi)) mean(fi) else NA_real_,
        null_I_sd  = if (length(fi) > 1L) stats::sd(fi) else NA_real_,
        p_I_lower  = if (length(fi)) (sum(fi <= obs_v["I"] + 1e-12) + 1.0) / (length(fi) + 1.0) else NA_real_,
        p_I_upper  = if (length(fi)) (sum(fi >= obs_v["I"] - 1e-12) + 1.0) / (length(fi) + 1.0) else NA_real_,
        n_valid    = length(fd),
        stringsAsFactors = FALSE
      )
    }

    rows_s <- list(mk_row("sp1_sp2", raw$obs_12, raw$D_12, raw$I_12))
    null_df <- data.frame(rep = seq_len(n_rep), D_12 = raw$D_12, I_12 = raw$I_12,
                          ret_n1 = raw$ret_n1, ret_n2 = raw$ret_n2, ret_nr = raw$ret_nr,
                          accepted = as.logical(raw$accepted), stringsAsFactors = FALSE)
    if (type == "ribbon") {
      rows_s[[2L]] <- mk_row("sp1_ribbon", raw$obs_1r, raw$D_1r, raw$I_1r)
      rows_s[[3L]] <- mk_row("sp2_ribbon", raw$obs_2r, raw$D_2r, raw$I_2r)
      rows_s[[4L]] <- mk_row("outside_ribbon", raw$obs_or, raw$D_or, raw$I_or)
      null_df$D_1r <- raw$D_1r; null_df$I_1r <- raw$I_1r
      null_df$D_2r <- raw$D_2r; null_df$I_2r <- raw$I_2r
      null_df$D_or <- raw$D_or; null_df$I_or <- raw$I_or
    }
    sum_df <- do.call(rbind, rows_s)
    rownames(sum_df) <- NULL
    ret_info <- list(n_accepted = sum(null_df$accepted), n_requested = n_rep,
                     mean_n1 = mean(null_df$ret_n1[null_df$accepted]),
                     mean_n2 = mean(null_df$ret_n2[null_df$accepted]),
                     side_flip_prop = mean(raw$side_flip))
  } else {
    # space = "esm_geo": geographic suitability Schoener D & Warren I using GLM-ESM predictions on bg_env!
    if (type == "ribbon") stop("`space = 'esm_geo'` supports `'linear'`, `'blob'`, and `'two_flank_gap'`; use `space = 'pca_env'` for 4-contrast `'ribbon'`.", call. = FALSE)
    bg_df <- as.data.frame(bg_env)
    vars <- colnames(bg_df)
    fit_pred_glm <- function(env_p, stop_on_zero = FALSE) {
      # Fast bivariate logistic GLM average over predictor pairs -> geographic suitability on bg_df
      n_p <- nrow(env_p)
      n_b_use <- min(nrow(bg_df), max(50L, 10L * n_p))
      bg_s <- bg_df[unique(round(seq(1, nrow(bg_df), length.out = n_b_use))), , drop = FALSE]
      df_tr <- rbind(as.data.frame(env_p), bg_s)
      y_tr <- c(rep(1L, n_p), rep(0L, nrow(bg_s)))
      w_tr <- ifelse(y_tr == 1L, 0.5 / n_p, 0.5 / nrow(bg_s))
      pairs <- utils::combn(vars, 2L, simplify = FALSE)
      pr_sum <- numeric(nrow(bg_df))
      n_ok <- 0L
      for (pr in pairs) {
        # backtick predictor names safely via reformulate()
        v1q <- paste0("`", gsub("`", "", pr[1L], fixed = TRUE), "`")
        v2q <- paste0("`", gsub("`", "", pr[2L], fixed = TRUE), "`")
        fm <- stats::reformulate(c(v1q, paste0("I(", v1q, "^2)"), v2q, paste0("I(", v2q, "^2)")), response = "y_tr")
        g <- tryCatch(suppressWarnings(stats::glm(fm, data = df_tr, family = stats::binomial(), weights = w_tr)), error = function(e) NULL)
        if (!is.null(g)) {
          p_v <- suppressWarnings(stats::predict(g, newdata = bg_df, type = "response"))
          if (all(is.finite(p_v))) { pr_sum <- pr_sum + p_v; n_ok <- n_ok + 1L }
        }
      }
      if (n_ok == 0L) {
        if (isTRUE(stop_on_zero)) stop("All bivariate GLM fits failed in `esm_rangebreak_test(space = 'esm_geo')`.", call. = FALSE)
        return(NULL)
      }
      p <- pmax(0.0, pr_sum / n_ok)
      s <- sum(p)
      if (s > 0) p / s else NULL
    }
    p1_obs <- fit_pred_glm(e1$env, stop_on_zero = TRUE); p2_obs <- fit_pred_glm(e2$env, stop_on_zero = TRUE)
    obs_D <- max(0.0, 1.0 - 0.5 * sum(abs(p1_obs - p2_obs)))
    obs_I <- max(0.0, 1.0 - 0.5 * sum((sqrt(p1_obs) - sqrt(p2_obs))^2))
    lon_sc <- if (is_ll) max(0.05, cos(mean(geo_y) * pi / 180)) else 1.0
    n12 <- n1 + n2
    null_D <- rep(NA_real_, n_rep); null_I <- rep(NA_real_, n_rep); acc <- rep(FALSE, n_rep)
    for (rep in seq_len(n_rep)) {
      res_r <- .fesm_with_seed(as.integer(seed) + rep * 4099L, {
        if (type == "linear") {
          th <- stats::runif(1L, 0, pi)
          u <- (geo_x[1:n12] * lon_sc) * cos(th) + geo_y[1:n12] * sin(th)
          ord <- order(if (stats::runif(1L) < 0.5) -u else u)
          i1 <- ord[seq_len(n1)]; i2 <- ord[(n1 + 1L):n12]
        } else if (type == "blob") {
          sc_pt <- sample.int(n12, 1L)
          dd <- ((geo_x[1:n12] - geo_x[sc_pt]) * lon_sc)^2 + (geo_y[1:n12] - geo_y[sc_pt])^2
          ord <- order(if (stats::runif(1L) < 0.5) -dd else dd)
          i1 <- ord[seq_len(n1)]; i2 <- ord[(n1 + 1L):n12]
        } else {
          # ENMTools rank-boundary placement matching C++ pca_env
          i1 <- integer(0); i2 <- integer(0)
          for (att in seq_len(max_attempts)) {
            th <- stats::runif(1L, 0, pi)
            u <- (geo_x[1:n12] * lon_sc) * cos(th) + geo_y[1:n12] * sin(th)
            if (stats::runif(1L) < 0.5) u <- -u
            ord <- order(u)
            u_s <- u[ord]
            hw <- 0.5 * (if (width_mode == "fraction") ribbon_width * (u_s[n12] - u_s[1L]) else ribbon_width)
            u0 <- 0.5 * (u_s[n1] + u_s[min(n12, n1 + 1L)])
            cand1 <- which(u < u0 - hw); cand2 <- which(u > u0 + hw)
            if (length(cand1) >= min_group_n && length(cand2) >= min_group_n) {
              i1 <- cand1; i2 <- cand2
              break
            }
          }
        }
        if (length(i1) >= min_group_n && length(i2) >= min_group_n) {
          q1 <- fit_pred_glm(occ_env[i1, , drop = FALSE], stop_on_zero = FALSE)
          q2 <- fit_pred_glm(occ_env[i2, , drop = FALSE], stop_on_zero = FALSE)
          if (!is.null(q1) && !is.null(q2)) {
            list(D = max(0.0, 1.0 - 0.5 * sum(abs(q1 - q2))),
                 I = max(0.0, 1.0 - 0.5 * sum((sqrt(q1) - sqrt(q2))^2)),
                 ok = TRUE)
          } else {
            list(D = NA_real_, I = NA_real_, ok = FALSE)
          }
        } else {
          list(D = NA_real_, I = NA_real_, ok = FALSE)
        }
      })
      null_D[rep] <- res_r$D; null_I[rep] <- res_r$I; acc[rep] <- res_r$ok
    }
    fd <- null_D[is.finite(null_D)]; fi <- null_I[is.finite(null_I)]
    sum_df <- data.frame(
      contrast = "sp1_sp2", obs_D = obs_D,
      null_D_mean = if (length(fd)) mean(fd) else NA_real_,
      null_D_sd = if (length(fd) > 1L) stats::sd(fd) else NA_real_,
      p_D_lower = if (length(fd)) (sum(fd <= obs_D + 1e-12) + 1.0) / (length(fd) + 1.0) else NA_real_,
      p_D_upper = if (length(fd)) (sum(fd >= obs_D - 1e-12) + 1.0) / (length(fd) + 1.0) else NA_real_,
      obs_I = obs_I,
      null_I_mean = if (length(fi)) mean(fi) else NA_real_,
      null_I_sd = if (length(fi) > 1L) stats::sd(fi) else NA_real_,
      p_I_lower = if (length(fi)) (sum(fi <= obs_I + 1e-12) + 1.0) / (length(fi) + 1.0) else NA_real_,
      p_I_upper = if (length(fi)) (sum(fi >= obs_I - 1e-12) + 1.0) / (length(fi) + 1.0) else NA_real_,
      n_valid = length(fd), stringsAsFactors = FALSE
    )
    null_df <- data.frame(rep = seq_len(n_rep), D_12 = null_D, I_12 = null_I, accepted = acc, stringsAsFactors = FALSE)
    ret_info <- list(n_accepted = sum(acc), n_requested = n_rep)
  }

  out <- structure(
    list(
      summary    = sum_df,
      null_dist  = null_df,
      retention  = ret_info,
      provenance = list(
        stage = "rangebreak", null_family = "niche", type = type, space = space,
        n1 = n1, n2 = n2, n_ribbon = n_rib, n_rep = n_rep, seed = as.integer(seed)
      )
    ),
    class = "esm_rangebreak"
  )
  .fesm_attach_meta(
    out,
    function_name = "esm_rangebreak_test",
    engine_used   = paste0("rangebreak_", type, "_", space),
    n_threads     = nt,
    seed          = as.integer(seed),
    null_method   = paste0("rangebreak_", type),
    parity_ref    = "Glor & Warren (2011) / ENMTools 1.0"
  )
}

#' @export
print.esm_rangebreak <- function(x, ...) {
  p <- x$provenance
  cat(sprintf("<esm_rangebreak> type='%s' | space='%s' | n1=%d, n2=%d | %d/%d accepted\n",
              p$type, p$space, p$n1, p$n2, x$retention$n_accepted, x$retention$n_requested))
  print(x$summary[, c("contrast", "obs_D", "null_D_mean", "p_D_lower", "obs_I", "p_I_lower")], row.names = FALSE)
  invisible(x)
}

#' Robust MVE / FAST-MCD / Covariance Ellipsoid Niche Overlap & Null Test
#'
#' Fits ecological niche ellipsoids on common standardized environmental axes
#' using true robust \eqn{h}-subset Minimum Volume Ellipsoid (`"mve"`),
#' deterministic FAST-MCD C-steps (`"mcd"`), or empirical covariance (`"cov"`),
#' computes exact analytical ellipsoid volumes (`vol1`, `vol2`) and numerical
#' overlap estimates (`vol_intersect`, `jaccard`, `sorensen`, directional
#' containment) via inside-smaller-ellipsoid scrambled quasi-Monte Carlo (QMC)
#' integration with replicate standard error (`integration_se`), and optionally
#' runs a background-sampled ecological null test (Osorio-Olvera et al., 2020;
#' Cobos et al., 2020).
#'
#' @param env1,env2 Numeric matrices or `data.frame`s of continuous environmental
#'   values at occurrences of species 1 and 2 (identical column count/names).
#' @param bg1,bg2 Optional background environmental matrices for species 1 and 2
#'   enabling the ecological background null test (`n_rep > 0`). If only `bg1`
#'   is provided, both null draws sample from `bg1`.
#' @param method Ellipsoid estimator: `"mve"` (default; true robust
#'   \eqn{h}-subset Minimum Volume Ellipsoid search), `"mcd"` (deterministic
#'   FAST-MCD C-steps), or `"cov"` (empirical mean and covariance).
#' @param level Confidence contour level \eqn{\in (0, 1)} for the
#'   \eqn{\chi^2_{d,\text{level}}} ellipsoid boundary (default `0.95`). For
#'   `method = "mve"`, defaults to \eqn{h = \lceil \text{level} \cdot n \rceil}
#'   unless `h_prop` is specified explicitly.
#' @param h_prop Optional explicit robust subset proportion \eqn{\in [0.5, 1]}
#'   overriding the default \eqn{h}-subset fraction (`level` for `"mve"`,
#'   `0.75` for `"mcd"`).
#' @param n_qmc Total inside-smaller-ellipsoid scrambled QMC sample points
#'   (default `16384L`).
#' @param r_scr Number of independently scrambled QMC replicates for numerical
#'   standard error (`integration_se`; default `8L`).
#' @param n_subsets Number of elemental \eqn{(d+1)}-subset starts for MVE/MCD
#'   in \eqn{d \ge 2} (default `500L`).
#' @param n_rep Number of ecological background null replicates (default `0L`,
#'   skipped unless `bg1` is supplied and `n_rep > 0L`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"esm_ellipsoid_overlap"` with `$overlap`
#'   (`vol1`, `vol2`, `vol_intersect`, `jaccard`, `sorensen`, `contain_1_in_2`,
#'   `contain_2_in_1`, `integration_se`, `contain_se`), `$ellipsoid1`,
#'   `$ellipsoid2`, `$null_test` (with `p_divergence` / `p_conservatism` when
#'   background is provided, else `NULL`), `$provenance`, and `esmverse_meta_v1`.
#' @references
#' Osorio-Olvera, L., Lira-Noriega, A., Soberón, J., Peterson, A. T., Falconi,
#' M., Contreras-Díaz, R. G., Martínez-Meyer, E., Barve, V. & Barve, N. (2020).
#' ntbox: An R package with graphical user interface for modelling and
#' evaluating multidimensional ecological niches. *Methods in Ecology and
#' Evolution*, 11(10), 1199-1206. <https://doi.org/10.1111/2041-210X.13452>.
#'
#' Cobos, M. E., Osorio-Olvera, L., Soberón, J., Peterson, A. T., Barve, V. &
#' Barve, N. (2020). *ellipsenm: Ecological Niche's Characterizations Using
#' Ellipsoids*. R package version 0.3.4.
#' <https://github.com/marlonecobos/ellipsenm>.
#'
#' Rousseeuw, P. J. & Van Driessen, K. (1999). A fast algorithm for the minimum
#' covariance determinant estimator. *Technometrics*, 41(3), 212-223.
#' <https://doi.org/10.1080/00401706.1999.10485670>.
#' @export
esm_ellipsoid_overlap <- function(env1,
                                  env2,
                                  bg1 = NULL,
                                  bg2 = NULL,
                                  method = c("mve", "mcd", "cov"),
                                  level = 0.95,
                                  h_prop = NULL,
                                  n_qmc = 16384L,
                                  r_scr = 8L,
                                  n_subsets = 500L,
                                  n_rep = 0L,
                                  seed = 1L,
                                  n_threads = 1L) {
  method <- match.arg(method)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`level` must be strictly in (0, 1).", call. = FALSE)
  }
  n_qmc_req <- .fesm_validate_int_scalar(n_qmc, "n_qmc", 1L)
  r_scr_req <- .fesm_validate_int_scalar(r_scr, "r_scr", 1L)
  n_subsets <- .fesm_validate_int_scalar(n_subsets, "n_subsets", 1L)
  n_rep     <- .fesm_validate_int_scalar(n_rep, "n_rep", 0L)
  nt        <- .fesm_resolve_threads(.fesm_validate_int_scalar(n_threads, "n_threads", 1L))

  M1 <- as.matrix(env1); storage.mode(M1) <- "double"
  M2 <- as.matrix(env2); storage.mode(M2) <- "double"
  if (ncol(M1) != ncol(M2)) stop("`env1` and `env2` must have the same number of environmental columns.", call. = FALSE)
  d <- ncol(M1)
  if (d < 1L) stop("At least 1 environmental axis is required.", call. = FALSE)

  # validate unique predictor names and align env2, bg1, bg2 to env1 axes before scaling!
  align_axes <- function(M_tgt, ref_names, label) {
    if (ncol(M_tgt) != d) {
      stop(sprintf("`%s` must have %d environmental column(s) matching `env1`.", label, d), call. = FALSE)
    }
    cn <- colnames(M_tgt)
    if (!is.null(ref_names) || !is.null(cn)) {
      if (is.null(ref_names) || is.null(cn)) {
        stop(sprintf("Named vs unnamed environmental axis mismatch between `env1` and `%s`; supply matching column names on all inputs.", label), call. = FALSE)
      }
      if (anyNA(cn) || any(!nzchar(cn)) || anyDuplicated(cn) > 0L) {
        stop(sprintf("`%s` must have unique non-empty column names.", label), call. = FALSE)
      }
      if (!setequal(cn, ref_names)) {
        stop(sprintf("Environmental axis names in `%s` (%s) do not match `env1` (%s).",
                     label, paste(cn, collapse = ", "), paste(ref_names, collapse = ", ")), call. = FALSE)
      }
      M_tgt <- M_tgt[, ref_names, drop = FALSE]
    }
    M_tgt
  }

  cn1 <- colnames(M1)
  if (!is.null(cn1)) {
    if (anyNA(cn1) || any(!nzchar(cn1)) || anyDuplicated(cn1) > 0L) {
      stop("`env1` must have unique non-empty column names.", call. = FALSE)
    }
  }
  M2 <- align_axes(M2, cn1, "env2")

  clean_mat <- function(M) {
    ok <- stats::complete.cases(M)
    for (j in seq_len(ncol(M))) ok <- ok & is.finite(M[, j])
    M[ok, , drop = FALSE]
  }
  M1 <- clean_mat(M1); M2 <- clean_mat(M2)
  if (nrow(M1) < d + 1L || nrow(M2) < d + 1L) {
    stop(sprintf("Both species require at least d + 1 = %d complete finite observations.", d + 1L), call. = FALSE)
  }

  # Common standardization axes across pooled data (and aligned background if supplied)
  B1 <- if (!is.null(bg1)) {
    b1m <- as.matrix(bg1); storage.mode(b1m) <- "double"
    clean_mat(align_axes(b1m, cn1, "bg1"))
  } else NULL
  B2 <- if (!is.null(bg2)) {
    b2m <- as.matrix(bg2); storage.mode(b2m) <- "double"
    clean_mat(align_axes(b2m, cn1, "bg2"))
  } else B1
  ref_pool <- if (!is.null(B1)) rbind(B1, if (!is.null(bg2)) B2 else NULL) else rbind(M1, M2)
  ax_mu <- colMeans(ref_pool)
  ax_sd <- apply(ref_pool, 2L, stats::sd)
  if (any(!is.finite(ax_sd) | ax_sd <= 1e-12)) {
    stop("At least one environmental axis is constant across the reference space.", call. = FALSE)
  }
  std_fn <- function(M) scale(M, center = ax_mu, scale = ax_sd)
  Z1 <- std_fn(M1); Z2 <- std_fn(M2)
  ZB1 <- if (!is.null(B1)) std_fn(B1) else NULL
  ZB2 <- if (!is.null(B2)) std_fn(B2) else NULL

  m_code <- switch(method, mve = 0L, mcd = 1L, cov = 2L)
  q_chi2 <- stats::qchisq(level, df = d)
  # validate h_prop explicitly in [0.5, 1]
  if (!is.null(h_prop)) {
    if (!is.numeric(h_prop) || length(h_prop) != 1L || !is.finite(h_prop) || h_prop < 0.5 || h_prop > 1.0) {
      stop("`h_prop` must be a single finite number in [0.5, 1].", call. = FALSE)
    }
  }
  hp <- if (!is.null(h_prop)) as.numeric(h_prop) else if (method == "mcd") min(level, 0.75) else level

  fit_one <- function(Z, sd_i, warn_deg = FALSE) {
    n_i <- nrow(Z)
    if (method == "cov") {
      h_i <- n_i
      est_eff <- "cov"
    } else {
      h_cand <- max(d + 1L, min(n_i, as.integer(ceiling(hp * n_i))))
      # Avoid silent 95% -> 58% MVE coverage cliff at n <= 19 when
      # ceiling(level * n) rounds up to n; use smooth floor(level * n) capped to
      # [d + 1, n - 1] when h_prop = NULL and hp < 1.0. Explicit h_prop = 1.0 on
      # d >= 2 still rejects cleanly (full-coverage multivariate MVE != sample cov).
      if (method == "mve" && is.null(h_prop) && hp < 1.0 && h_cand >= n_i && n_i >= d + 2L) {
        h_i <- max(d + 1L, min(n_i - 1L, as.integer(floor(hp * n_i))))
        est_eff <- "mve"
      } else if (method == "mve" && h_cand >= n_i) {
        if (d == 1L) {
          h_i <- n_i
          est_eff <- "mve_exact_1d_interval"
        } else {
          stop(sprintf("`method = 'mve'` with `h_prop = %.2f` on n = %d gives full coverage (h = n) in d = %d; full-coverage multivariate MVE is not implemented (supply `h_prop < 1` or `method = 'cov'`).",
                       hp, n_i, d), call. = FALSE)
        }
      } else {
        h_i <- h_cand
        est_eff <- if (method == "mcd" && h_i >= n_i) "mcd_full_sample_cov" else method
        if (isTRUE(warn_deg) && method == "mcd" && h_i >= n_i) {
          warning(sprintf("`method = 'mcd'` with h_prop = %.2f on n = %d gives h = n (full-sample MCD equals classical sample covariance).",
                          hp, n_i), call. = FALSE)
        }
      }
    }
    alpha_eff <- h_i / n_i
    c_alpha <- if (method == "mcd" && alpha_eff < 1.0) {
      alpha_eff / stats::pchisq(stats::qchisq(alpha_eff, df = d), df = d + 2L)
    } else 1.0
    res_f <- ellipsoid_fit_cpp(Z, method_code = m_code, h_size = h_i, q_chi2 = q_chi2,
                               mcd_c_alpha = c_alpha, n_subsets = as.integer(n_subsets), seed = as.integer(sd_i))
    res_f$h_used <- h_i
    res_f$estimator_effective <- est_eff
    res_f
  }

  e1 <- fit_one(Z1, as.integer(seed), warn_deg = TRUE)
  e2 <- fit_one(Z2, as.integer(seed) + 17L, warn_deg = TRUE)

  ov <- ellipsoid_overlap_qmc_cpp(
    mu1 = e1$center, cov1 = e1$cov,
    mu2 = e2$center, cov2 = e2$cov,
    q_chi2 = q_chi2, n_qmc = n_qmc_req, r_scr = r_scr_req,
    seed = as.integer(seed), n_threads = nt
  )

  # Optional ecological background null test (explicitly separated from QMC integration_se!)
  null_res <- NULL
  if (n_rep > 0L) {
    if (is.null(ZB1)) {
      warning("`n_rep > 0` requested without `bg1`; ecological background null p-values are NA (supply `bg1`/`bg2`).",
              call. = FALSE)
      null_res <- list(n_rep = n_rep, n_valid = 0L, null_jaccard = numeric(0),
                       p_divergence = NA_real_, p_conservatism = NA_real_)
    } else {
      n1 <- nrow(Z1); n2 <- nrow(Z2)
      if (nrow(ZB1) < n1 || nrow(ZB2) < n2) {
        stop("Background matrix has fewer rows than observed occurrence count for null sampling.", call. = FALSE)
      }
      null_j <- rep(NA_real_, n_rep)
      null_s <- rep(NA_real_, n_rep)
      qmc_null <- max(2048L, min(n_qmc_req, 4096L))
      for (r in seq_len(n_rep)) {
        r_seed <- as.integer(seed) + r * 2029L
        idx_pair <- .fesm_with_seed(r_seed, list(
          i1 = sample.int(nrow(ZB1), size = n1, replace = FALSE),
          i2 = sample.int(nrow(ZB2), size = n2, replace = FALSE)
        ))
        f1 <- tryCatch(fit_one(ZB1[idx_pair$i1, , drop = FALSE], r_seed + 1L), error = function(e) NULL)
        f2 <- tryCatch(fit_one(ZB2[idx_pair$i2, , drop = FALSE], r_seed + 2L), error = function(e) NULL)
        if (!is.null(f1) && !is.null(f2)) {
          ovr <- tryCatch(
            ellipsoid_overlap_qmc_cpp(f1$center, f1$cov, f2$center, f2$cov, q_chi2 = q_chi2,
                                      n_qmc = qmc_null, r_scr = 4L, seed = r_seed + 3L, n_threads = nt),
            error = function(e) NULL
          )
          if (!is.null(ovr)) { null_j[r] <- ovr$jaccard; null_s[r] <- ovr$sorensen }
        }
      }
      fj <- null_j[is.finite(null_j)]
      n_val <- length(fj)
      n_fld <- as.integer(n_rep - n_val)
      k_div <- if (n_val > 0L) sum(fj <= ov$jaccard + 1e-12) else NA_integer_
      k_con <- if (n_val > 0L) sum(fj >= ov$jaccard - 1e-12) else NA_integer_
      null_res <- list(
        n_rep               = n_rep,
        n_valid             = n_val,
        n_failed            = n_fld,
        null_jaccard        = null_j,
        null_sorensen       = null_s,
        null_mean           = if (n_val) mean(fj) else NA_real_,
        null_sd             = if (n_val > 1L) stats::sd(fj) else NA_real_,
        p_divergence        = if (!is.na(k_div)) (k_div + 1.0) / (n_val + 1.0) else NA_real_,
        p_divergence_low    = if (!is.na(k_div)) (k_div + 1.0) / (n_rep + 1.0) else NA_real_,
        p_divergence_high   = if (!is.na(k_div)) (k_div + n_fld + 1.0) / (n_rep + 1.0) else NA_real_,
        p_conservatism      = if (!is.na(k_con)) (k_con + 1.0) / (n_val + 1.0) else NA_real_,
        p_conservatism_low  = if (!is.na(k_con)) (k_con + 1.0) / (n_rep + 1.0) else NA_real_,
        p_conservatism_high = if (!is.na(k_con)) (k_con + n_fld + 1.0) / (n_rep + 1.0) else NA_real_
      )
    }
  }

  # Back-transform centers to original units for interpretability alongside standardized fit
  e1$center_orig <- as.numeric(e1$center * ax_sd + ax_mu)
  e2$center_orig <- as.numeric(e2$center * ax_sd + ax_mu)

  out <- structure(
    list(
      overlap    = ov,
      ellipsoid1 = e1,
      ellipsoid2 = e2,
      null_test  = null_res,
      scaling    = list(center = ax_mu, scale = ax_sd),
      provenance = list(
        stage = "ellipsoid_overlap", null_family = "niche", method = method,
        level = level, h_prop = hp, h_used = c(sp1 = e1$h_used, sp2 = e2$h_used),
        estimator_effective = c(sp1 = e1$estimator_effective, sp2 = e2$estimator_effective),
        dim = d, n1 = nrow(Z1), n2 = nrow(Z2),
        n_qmc = ov$n_qmc_total, n_qmc_requested = n_qmc_req,
        r_scr = as.integer(ov$r_scr_effective), r_scr_requested = r_scr_req,
        n_rep = n_rep,
        seed = as.integer(seed)
      )
    ),
    class = "esm_ellipsoid_overlap"
  )
  .fesm_attach_meta(
    out,
    function_name = "esm_ellipsoid_overlap",
    engine_used   = paste0("ellipsoid_", method),
    n_threads     = nt,
    seed          = as.integer(seed),
    null_method   = if (n_rep > 0L && !is.null(ZB1)) "ellipsoid_background_null" else "ellipsoid_overlap",
    parity_ref    = "Osorio-Olvera et al. (2020) / Cobos et al. (2020, ellipsenm) / Rousseeuw (1985, MVE) / Rousseeuw & Van Driessen (1999, FAST-MCD)"
  )
}

#' @export
print.esm_ellipsoid_overlap <- function(x, ...) {
  p <- x$provenance
  o <- x$overlap
  cat(sprintf("<esm_ellipsoid_overlap> method='%s' (level=%.2f, d=%d) | Jaccard=%.4f +/- %.4f (QMC SE) | Sorensen=%.4f\n",
              p$method, p$level, p$dim, o$jaccard, o$integration_se, o$sorensen))
  cat(sprintf("  Volumes (std axes): V1=%.3g, V2=%.3g, V_int=%.3g | contain: 1in2=%.3f, 2in1=%.3f\n",
              o$vol1, o$vol2, o$vol_intersect, o$contain_1_in_2, o$contain_2_in_1))
  if (!is.null(x$null_test) && x$null_test$n_valid > 0L) {
    cat(sprintf("  Background null (n=%d): mean=%.4f | p_divergence=%.4f | p_conservatism=%.4f\n",
                x$null_test$n_valid, x$null_test$null_mean, x$null_test$p_divergence, x$null_test$p_conservatism))
  }
  invisible(x)
}
