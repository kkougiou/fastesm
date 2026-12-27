#' C++17 OpenMP Stochastic Cellular-Automaton Dispersal Simulator
#'
#' Simulates dynamic species migration across a time-series of habitat
#' suitability `terra::SpatRaster` layers in compiled C++17 + OpenMP, unifying
#' three adapted cellular-automaton dispersal engines behind one deterministic,
#' multi-replicate API (bounded \eqn{O(\mathrm{n\_threads} \cdot N)} memory,
#' exact symmetric supercover strong-barrier traversal with diagonal
#' corner-blocking across all engines):
#' - `"radial_maturity"` (conceptually adapted from Engler et al. 2012):
#'   distance-decay radial dispersal kernel (nearest-ring binning so length-1
#'   kernels cover the 8-cell Moore ring), propagule maturity ramp
#'   (`ini_mat_age` to `full_mat_age`), weak vs. strong landscape barriers, and
#'   stochastic long-distance dispersal (LDD) events capable of jumping barriers.
#' - `"moore_weighted"` (conceptually adapted from Nobis & Normand 2014):
#'   parsimonious 3x3 Moore-neighborhood stochastic colonization weighted by
#'   \eqn{s^\alpha} (orthogonal weight `1`, configurable diagonal weight
#'   `moore_p_corner` defaulting to \eqn{1/\sqrt{2}}, and optional local
#'   extinction probability `moore_p_extinct`), returning accessibility and
#'   arrival time.
#' - `"radial_suitability"` (conceptually adapted from Shipley et al. 2022):
#'   stepped radial-kernel expansion over sequential climate periods with
#'   suitability-gated colonization and arrival-time mapping (without maturity
#'   delays or LDD). Note that under the default settings (`ini_mat_age = 1L`,
#'   `full_mat_age = 1L`, `ldd_freq = 0`), `"radial_maturity"` and
#'   `"radial_suitability"` reduce to the identical per-source colonization
#'   probability \eqn{K(d)\,s} and yield identical trajectories for identical
#'   inputs and seeds; they diverge whenever `full_mat_age > 1L`,
#'   `ini_mat_age > 1L`, or `ldd_freq > 0`.
#'
#' @param init_occ Single-layer binary `terra::SpatRaster` (`1` = initially
#'   occupied, `0`/`NA` = unoccupied).
#' @param suit_stack Single- or multi-layer `terra::SpatRaster` of habitat
#'   suitability across sequential climate periods (aligned to `init_occ`).
#'   Values `< suit_threshold` (when `suit_threshold > 0`) are set to `0`.
#' @param engine Dispersal engine: `"radial_maturity"` (default),
#'   `"moore_weighted"`, or `"radial_suitability"`.
#' @param suit_scale Explicit numeric scale of `suit_stack`: `"0_1"` (default;
#'   errors if finite values exceed `1.01`, gently clamping tiny `[1, 1.01]`
#'   interpolation overshoot), `"0_100"` (divides by `100`), or `"0_1000"`
#'   (divides by `1000`). No silent automatic rescaling is performed.
#' @param barriers Optional aligned `SpatRaster` of landscape barriers:
#'   `0`/`NA` = passable, `1` = weak barrier (no landing, can step across),
#'   `2` = strong barrier (blocks landing, straight-line supercover crossing,
#'   and diagonal corner-squeezing between two orthogonal strong barriers).
#' @param barrier_type Default barrier strength when `barriers` is binary `0/1`:
#'   `"strong"` (default, code `2`) or `"weak"` (code `1`).
#' @param disp_kernel Numeric vector of short-distance dispersal probabilities
#'   in `[0, 1]` at nearest integer cell rings `1, 2, ..., R` for
#'   `"radial_maturity"`/`"radial_suitability"` (default `c(1.0, 0.4, 0.15)`).
#' @param ldd_freq Per-source-cell per-step long-distance dispersal event
#'   probability in `[0, 1]`, active only when `engine = "radial_maturity"`
#'   (default `0.0`).
#' @param ldd_range_cells Length-2 integer vector `c(min_cells, max_cells)` for
#'   LDD jump radius in grid cells (default `c(3L, 12L)`).
#' @param ini_mat_age Minimum population age (steps) before producing propagules
#'   in `"radial_maturity"` (default `1L`).
#' @param full_mat_age Age (steps) at full propagule production in
#'   `"radial_maturity"` (default `1L`).
#' @param moore_p_exp Suitability exponent \eqn{\alpha} for `"moore_weighted"`
#'   (default `1.0`).
#' @param moore_p_extinct Optional per-step local extinction probability in
#'   `[0, 1]` for occupied cells in `"moore_weighted"` (default `0.0`).
#' @param moore_p_corner Diagonal colonization weight in `[0, 1]` for
#'   `"moore_weighted"` (default `1 / sqrt(2)`).
#' @param suit_threshold Optional minimum suitability cutoff below which cells
#'   cannot sustain colonization (default `0.0`).
#' @param steps_per_period Positive integer number of dispersal steps per layer
#'   in `suit_stack` (default `5L`).
#' @param n_reps Positive integer number of stochastic replicates (default `10L`; use `1L` for
#'   fast exploratory runs).
#' @param consensus_prob Replicate consensus threshold in `(0, 1]` for the
#'   binary output layer (default `0.5`).
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads across replicates (default `1L`;
#'   results are bit-identical across `n_threads`).
#'
#' @return An object of class `"esm_dispersal_sim"` containing `$prob_final`
#'   (`SpatRaster` in `[0, 1]`), `$binary_final` (`0/1` `SpatRaster` ready for
#'   `esm_cube`), `$ever_colonized` (`SpatRaster`), `$arrival_step` (`SpatRaster`
#'   mean first-colonization step), `$trajectory` (`data.frame` of occupied cell
#'   counts per step), and `$metadata`.
#' @references
#' Engler, R., Hordijk, W. & Guisan, A. (2012). The MIGCLIM R package -
#' seamless integration of dispersal constraints into projections of species
#' distribution models. *Ecography*, 35(10), 872-878.
#' <https://doi.org/10.1111/j.1600-0587.2012.07608.x>. (R package `MigClim`.)
#'
#' Nobis, M. P. & Normand, S. (2014). KISSMig - a simple model for R to account
#' for limited migration in analyses of species distributions. *Ecography*,
#' 37(12), 1282-1287. <https://doi.org/10.1111/ecog.00930>. (R package
#' `kissmig`.)
#'
#' Shipley, B. R., Bach, R., Do, Y., Strathearn, H., McGuire, J. L. & Dilkina,
#' B. (2022). megaSDM: integrating dispersal and time-step analyses into species
#' distribution models. *Ecography*, 2022(1), e05450.
#' <https://doi.org/10.1111/ecog.05450>. (R package `megaSDM`.)
#'
#' Amanatides, J. & Woo, A. (1987). A fast voxel traversal algorithm for ray
#' tracing. *Proceedings of Eurographics '87*, 3-10.
#' <https://doi.org/10.2312/egtp.19871000>.
#' @export
esm_simulate_dispersal <- function(init_occ,
                                   suit_stack,
                                   engine = c("radial_maturity", "moore_weighted", "radial_suitability"),
                                   suit_scale = c("0_1", "0_100", "0_1000"),
                                   barriers = NULL,
                                   barrier_type = c("strong", "weak"),
                                   disp_kernel = c(1.0, 0.4, 0.15),
                                   ldd_freq = 0.0,
                                   ldd_range_cells = c(3L, 12L),
                                   ini_mat_age = 1L,
                                   full_mat_age = 1L,
                                   moore_p_exp = 1.0,
                                   moore_p_extinct = 0.0,
                                   moore_p_corner = 1 / sqrt(2),
                                   suit_threshold = 0.0,
                                   steps_per_period = 5L,
                                   n_reps = 10L,
                                   consensus_prob = 0.5,
                                   seed = 123L,
                                   n_threads = 1L) {
  engine <- match.arg(engine)
  suit_scale <- match.arg(suit_scale)
  barrier_type <- match.arg(barrier_type)
  # Validate the values once so the simulation and its metadata always agree.
  n_reps <- .fesm_validate_int_scalar(n_reps, "n_reps")
  steps_per_period <- .fesm_validate_int_scalar(steps_per_period, "steps_per_period")
  if (!is.numeric(consensus_prob) || length(consensus_prob) != 1L ||
      !is.null(dim(consensus_prob)) || !is.finite(consensus_prob) ||
      consensus_prob <= 0 || consensus_prob > 1) {
    stop("`consensus_prob` must be a single finite number in (0, 1].", call. = FALSE)
  }
  if (!inherits(init_occ, "SpatRaster") || !inherits(suit_stack, "SpatRaster")) {
    stop("`init_occ` and `suit_stack` must be aligned `terra::SpatRaster` objects.", call. = FALSE)
  }
  r0 <- init_occ[[1L]]
  if (!terra::compareGeom(r0, suit_stack[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
    stop("`init_occ` and `suit_stack` must share identical raster geometry.", call. = FALSE)
  }
  # The native trajectory includes step zero and uses integer step indices.
  if (as.double(steps_per_period) * terra::nlyr(suit_stack) >= .Machine$integer.max) {
    stop("Reduce `steps_per_period` so the trajectory fits the integer step limit.", call. = FALSE)
  }
  if (terra::is.lonlat(r0) && (terra::xmax(r0) - terra::xmin(r0) >= 360 ||
                              terra::xmin(r0) < -180 || terra::xmax(r0) > 180)) {
    stop("Dispersal does not wrap at the antimeridian. Use a projected CRS for `init_occ` and `suit_stack`.", call. = FALSE)
  }

  H <- terra::nrow(r0); W <- terra::ncol(r0)
  iv <- as.numeric(terra::values(r0, mat = FALSE))
  init_bin <- ifelse(!is.na(iv) & iv > 0, 1L, 0L)

  sm <- terra::values(suit_stack, mat = TRUE)
  storage.mode(sm) <- "double"
  if (any(is.infinite(sm))) {
    stop("`suit_stack` must not contain infinite (`Inf`/`-Inf`) suitability values.", call. = FALSE)
  }
  fin_sm <- is.finite(sm)
  if (any(fin_sm)) {
    mn_s <- min(sm[fin_sm])
    mx_s <- max(sm[fin_sm])
    if (mn_s < -0.01) {
      stop(sprintf("`suit_stack` contains negative values (min = %.4g); expected non-negative suitability.", mn_s),
           call. = FALSE)
    }
    scale_div <- switch(suit_scale, `0_1` = 1.0, `0_100` = 100.0, `0_1000` = 1000.0)
    if (suit_scale == "0_1") {
      if (mx_s > 1.01) {
        stop(sprintf(
          "`suit_stack` exceeds [0, 1] (max = %.4g) with `suit_scale = '0_1'`. Specify `suit_scale = '0_100'` or `'0_1000'`, or rescale inputs explicitly.",
          mx_s
        ), call. = FALSE)
      }
      if (mx_s > 1.0) {
        message(sprintf("Clamping minor `suit_stack` overshoot (max = %.5f) to 1.0.", mx_s))
      }
    } else {
      if (mx_s > scale_div * 1.01) {
        stop(sprintf("`suit_stack` exceeds declared `suit_scale = '%s'` (max = %.4g).", suit_scale, mx_s),
             call. = FALSE)
      }
      sm <- sm / scale_div
    }
    if (suit_threshold > 0.0) {
      thr_use <- if (scale_div > 1.0 && suit_threshold > 1.0) suit_threshold / scale_div else as.numeric(suit_threshold)
      sm[fin_sm & sm < thr_use] <- 0.0
    }
    sm[fin_sm] <- pmin(1.0, pmax(0.0, sm[fin_sm]))
  }

  ldd_use <- as.numeric(ldd_freq)
  if (engine != "radial_maturity" && is.finite(ldd_use) && ldd_use > 0.0) {
    warning(sprintf("`ldd_freq > 0` is only supported for `engine = 'radial_maturity'`; ignoring LDD in `engine = '%s'`.", engine),
            call. = FALSE)
    ldd_use <- 0.0
  }

  bar_v <- integer(0)
  if (!is.null(barriers)) {
    if (!inherits(barriers, "SpatRaster") || !terra::compareGeom(r0, barriers[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
      stop("`barriers` must be a `SpatRaster` aligned to `init_occ`.", call. = FALSE)
    }
    bv <- as.numeric(terra::values(barriers[[1L]], mat = FALSE))
    if (any(bv == 2, na.rm = TRUE)) {
      bar_v <- ifelse(is.na(bv) | bv <= 0, 0L, ifelse(bv >= 2, 2L, 1L))
    } else {
      b_code <- if (barrier_type == "strong") 2L else 1L
      bar_v <- ifelse(is.na(bv) | bv <= 0, 0L, b_code)
    }
  }

  eng_code <- switch(engine, radial_maturity = 0L, moore_weighted = 1L, radial_suitability = 2L)
  res <- simulate_dispersal_ca_cpp(
    init_occ          = as.integer(init_bin),
    suit_steps        = sm,
    barrier_grid      = as.integer(bar_v),
    H                 = as.integer(H),
    W                 = as.integer(W),
    engine_code       = eng_code,
    disp_kernel       = as.numeric(disp_kernel),
    ldd_freq          = ldd_use,
    ldd_min_cells     = max(1L, as.integer(ldd_range_cells[1L])),
    ldd_max_cells     = max(1L, as.integer(ldd_range_cells[2L])),
    ini_mat_age       = max(1L, as.integer(ini_mat_age)),
    full_mat_age      = max(max(1L, as.integer(ini_mat_age)), as.integer(full_mat_age)),
    moore_p_exp       = as.numeric(moore_p_exp),
    steps_per_period  = steps_per_period,
    n_reps            = n_reps,
    seed              = as.integer(seed),
    n_threads         = .fesm_resolve_threads(max(1L, as.integer(n_threads))),
    moore_p_extinct   = as.numeric(moore_p_extinct),
    moore_p_corner    = as.numeric(moore_p_corner)
  )

  # Preserve domain NA mask (where final suitability is NA)
  dom_na <- is.na(sm[, ncol(sm)])
  pf <- res$prob_final;          pf[dom_na] <- NA_real_
  ev <- res$ever_colonized_prob; ev[dom_na] <- NA_real_
  ar <- res$arrival_step_mean;   ar[dom_na] <- NA_real_
  bf <- ifelse(dom_na, NA_integer_, as.integer(pf >= as.numeric(consensus_prob)))

  mk_r <- function(v, nm) { r <- terra::rast(r0); terra::values(r) <- v; names(r) <- nm; r }
  traj <- data.frame(
    step = seq.int(0L, length(res$step_area_cells) - 1L),
    mean_occupied_cells = as.numeric(res$step_area_cells),
    stringsAsFactors = FALSE
  )

  structure(list(
    prob_final     = mk_r(pf, "disp_prob_final"),
    binary_final   = mk_r(bf, "disp_binary_final"),
    ever_colonized = mk_r(ev, "disp_ever_colonized"),
    arrival_step   = mk_r(ar, "disp_arrival_step"),
    trajectory     = traj,
    metadata       = list(engine = engine, suit_scale = suit_scale,
                          n_periods = ncol(sm), steps_per_period = steps_per_period,
                          n_steps = nrow(traj) - 1L, n_reps = n_reps,
                          ldd_freq = ldd_use, ini_mat_age = as.integer(ini_mat_age),
                          full_mat_age = as.integer(full_mat_age),
                          moore_p_exp = as.numeric(moore_p_exp),
                          moore_p_extinct = as.numeric(moore_p_extinct),
                          moore_p_corner = as.numeric(moore_p_corner),
                          consensus_prob = as.numeric(consensus_prob))
  ), class = "esm_dispersal_sim")
}

#' @export
print.esm_dispersal_sim <- function(x, ...) {
  cat(sprintf("<esm_dispersal_sim> engine=%s | %d steps x %d reps | start=%.0f -> end=%.0f cells\n",
              x$metadata$engine, x$metadata$n_steps, x$metadata$n_reps,
              x$trajectory$mean_occupied_cells[1L],
              x$trajectory$mean_occupied_cells[nrow(x$trajectory)]))
  invisible(x)
}
