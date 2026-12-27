#' Allocate and Fill a Per-Taxon Bit-Packed Presence Shard
#'
#' Creates a 1-bit-per-valid-cell shard buffer (`uint64_t` packed raw vector)
#' for streaming projection assembly into a shared `esm_cube` v1 archive.
#'
#' @param n_valid_cells Total number of valid grid cells in the reporting domain.
#' @return A zero-initialized `raw` vector of length `ceiling(n_valid_cells / 64) * 8`.
#' @references
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @keywords internal
esm_shard_alloc <- function(n_valid_cells) {
  if (!is.numeric(n_valid_cells) || length(n_valid_cells) != 1L ||
      !is.finite(n_valid_cells) || n_valid_cells < 0 ||
      n_valid_cells != floor(n_valid_cells)) {
    stop("`n_valid_cells` must be a single finite non-negative integer.", call. = FALSE)
  }
  structure(cube_alloc_shard_cpp(as.numeric(n_valid_cells)), n_valid = as.numeric(n_valid_cells))
}

#' @rdname esm_shard_alloc
#' @param shard_raw Raw shard buffer returned by `esm_shard_alloc()`.
#' @param bin_chunk Integer vector (`0L`/`1L`/`NA_integer_`) for the current cell chunk.
#' @param cell_offset_0 Zero-based starting cell index of `bin_chunk` within `1..n_valid_cells`.
#' @keywords internal
esm_shard_fill_chunk <- function(shard_raw, bin_chunk, cell_offset_0 = 0) {
  if (!is.raw(shard_raw) || (length(shard_raw) %% 8L) != 0L) {
    stop("`shard_raw` must be a raw vector with byte length divisible by 8.", call. = FALSE)
  }
  if (!is.numeric(cell_offset_0) || length(cell_offset_0) != 1L ||
      !is.finite(cell_offset_0) || cell_offset_0 < 0 ||
      cell_offset_0 != floor(cell_offset_0)) {
    stop("`cell_offset_0` must be a single finite non-negative integer.", call. = FALSE)
  }
  capacity <- attr(shard_raw, "n_valid") %||% (8 * length(shard_raw))
  if (is.raw(bin_chunk)) bin_chunk <- as.integer(bin_chunk)
  if (cell_offset_0 + length(bin_chunk) > capacity) stop("Shard offset exceeds valid cells.")
  if (any(!is.na(bin_chunk) & !bin_chunk %in% 0:1)) stop("Expected binary values or NA.")
  cube_fill_shard_chunk_cpp(shard_raw, as.integer(bin_chunk), as.numeric(cell_offset_0))
}

#' @rdname esm_shard_alloc
#' @param path Output binary shard path.
#' @keywords internal
esm_shard_write <- function(shard_raw, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  cube_write_raw_cpp(enc2utf8(as.character(path)[1L]), shard_raw)
  invisible(path)
}

#' Merge Per-Taxon Shards into a Shared `esm_cube` v1 Directory
#'
#' Streams per-taxon bit-packed shards into contiguous `cell_major_u64` cube files
#' (`bits_<regime>_<scenario>.bin`) plus `manifest.rds` for direct zero-GDAL
#' consumption by `fastbiodiv` and `fastesm`.
#'
#' @param cube_dir Output directory path for the `esm_cube`.
#' @param shard_table Data frame with columns `species`, `regime`, `scenario`,
#'   `shard_path`, and optional `mask_shard_path`. Keep the complete receipt
#'   returned by [esm_project()] for SHA-256 and set-bit checks before merging.
#'   Legacy tables without receipts permit structural and padding checks only.
#' @param grid_meta List describing the template grid (`nrow`, `ncol`, `ext`, `crs`,
#'   `valid_cells`, `cell_area_km2`).
#' @param species_meta Data frame of species metadata (rows aligned to unique
#'   species order in the cube; must contain a `species` column).
#' @param src_summary Optional data frame of exact streaming `SRC` and novelty-mask
#'   percentages written as `src_and_mask_summary.csv`.
#'
#' @return An `"esm_cube"` handle object (invisibly).
#' @references
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#'
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#' @export
esm_cube_merge <- function(cube_dir,
                           shard_table,
                           grid_meta,
                           species_meta,
                           src_summary = NULL) {
  req_cols <- c("species", "regime", "scenario", "shard_path")
  miss <- setdiff(req_cols, names(shard_table))
  if (length(miss) > 0L) {
    stop(sprintf("`shard_table` missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  }

  sp_order  <- as.character(species_meta$species)
  regimes   <- unique(as.character(shard_table$regime))
  scenarios <- unique(as.character(shard_table$scenario))
  n_valid   <- length(grid_meta$valid_cells)
  has_mask  <- "mask_shard_path" %in% names(shard_table) &&
               all(!is.na(shard_table$mask_shard_path) & nzchar(shard_table$mask_shard_path))

  reg_safe <- stats::setNames(.fesm_safe_artifact_ids(regimes, "regime"), regimes)
  sc_safe  <- stats::setNames(.fesm_safe_artifact_ids(scenarios, "scenario"), scenarios)
  pair_fnames <- as.vector(outer(reg_safe, sc_safe, function(r, s) sprintf("bits_%s_%s.bin", r, s)))
  if (anyDuplicated(pair_fnames) > 0L) {
    stop("Artifact filename collision across (regime, scenario) pairs after sanitization.", call. = FALSE)
  }

  .check_shard_table(shard_table, sp_order, n_valid, has_mask)
  dir.create(cube_dir, recursive = TRUE, showWarnings = FALSE)
  for (reg in regimes) {
    for (sc in scenarios) {
      sub <- shard_table[shard_table$regime == reg & shard_table$scenario == sc, , drop = FALSE]
      idx <- match(sp_order, sub$species)
      if (any(is.na(idx))) {
        stop(sprintf("Missing shard(s) for regime='%s', scenario='%s'.", reg, sc), call. = FALSE)
      }
      out_bin <- file.path(cube_dir, sprintf("bits_%s_%s.bin", reg_safe[[reg]], sc_safe[[sc]]))
      cube_merge_shards_cpp(enc2utf8(as.character(sub$shard_path[idx])), enc2utf8(out_bin), as.numeric(n_valid))

      if (has_mask) {
        out_m <- file.path(cube_dir, sprintf("masked_%s_%s.bin", reg_safe[[reg]], sc_safe[[sc]]))
        cube_merge_shards_cpp(enc2utf8(as.character(sub$mask_shard_path[idx])), enc2utf8(out_m), as.numeric(n_valid))
      }
    }
  }

  if (!is.null(src_summary)) {
    utils::write.csv(src_summary, file.path(cube_dir, "src_and_mask_summary.csv"), row.names = FALSE)
  }

  manifest <- list(
    cube_version     = 1L,
    pack_layout      = "cell_major_u64",
    n_valid_cells    = n_valid,
    n_species        = length(sp_order),
    n_sp_words       = as.integer((length(sp_order) + 63L) %/% 64L),
    grid             = grid_meta,
    species          = species_meta,
    regimes          = regimes,
    scenarios        = scenarios,
    has_novelty_mask = has_mask,
    created_at       = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  saveRDS(manifest, file.path(cube_dir, "manifest.rds"))
  esm_cube_open(cube_dir)
}

#' Open, Slice, Summarize, or Export a Shared `esm_cube` v1 Archive
#'
#' @param cube_dir Path to an `esm_cube` v1 directory containing `manifest.rds`.
#' @return An object of class `"esm_cube"`.
#' @references
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#' @export
esm_cube_open <- function(cube_dir) {
  mf <- file.path(cube_dir, "manifest.rds")
  if (!file.exists(mf)) stop(sprintf("No `manifest.rds` found in: %s", cube_dir), call. = FALSE)
  man <- readRDS(mf)
  if (!identical(man$cube_version, 1L) || !identical(man$pack_layout, "cell_major_u64")) {
    stop("Unsupported `esm_cube` version or layout.", call. = FALSE)
  }
  man$cube_dir <- normalizePath(cube_dir, winslash = "/", mustWork = TRUE)
  structure(man, class = "esm_cube")
}

.cube_bin_path <- function(cube, regime, scenario, prefix = "bits") {
  reg_s <- .fesm_safe_artifact_ids(regime, "regime")[1L]
  sc_s  <- .fesm_safe_artifact_ids(scenario, "scenario")[1L]
  p <- file.path(cube$cube_dir, sprintf("%s_%s_%s.bin", prefix, reg_s, sc_s))
  if (!file.exists(p)) stop(sprintf("Cube binary file not found: %s", p), call. = FALSE)
  enc2utf8(p)
}

.cube_resolve_species_idx <- function(cube, species) {
  sp_all <- as.character(cube$species$species)
  n_sp <- as.integer(cube$n_species)
  if (is.null(species)) return(seq_len(n_sp))
  if (length(species) == 0L) stop("`species` selection must be non-empty (or NULL for all species).", call. = FALSE)
  if (is.character(species)) {
    sp_idx <- match(species, sp_all)
    if (anyNA(sp_idx)) {
      stop("Requested species not found in `esm_cube`.", call. = FALSE)
    }
    return(as.integer(sp_idx))
  }
  if (!is.numeric(species)) {
    stop("`species` must be NULL, a character vector of species names, or 1-based integer indices.", call. = FALSE)
  }
  if (any(!is.finite(species)) || any(species != floor(species))) {
    stop("Numeric `species` indices must be finite whole 1-based integers.", call. = FALSE)
  }
  if (any(species < 1 | species > n_sp | abs(species) > .Machine$integer.max)) {
    stop(sprintf("1-based `species` index out of bounds [1, %d].", n_sp), call. = FALSE)
  }
  as.integer(species)
}

#' @rdname esm_cube_open
#' @param cube An `"esm_cube"` object returned by `esm_cube_open()`.
#' @param regime Regime identifier (character scalar).
#' @param scenario Scenario identifier (character scalar).
#' @param species Optional character vector of species names or 1-based integer
#'   indices to extract (default `NULL` = all species).
#' @export
esm_cube_slice <- function(cube, regime, scenario, species = NULL) {
  if (!inherits(cube, "esm_cube")) stop("`cube` must be an `esm_cube` object.", call. = FALSE)
  sp_all <- as.character(cube$species$species)
  sp_idx <- .cube_resolve_species_idx(cube, species)
  bin_p <- .cube_bin_path(cube, regime, scenario, prefix = "bits")
  mat <- cube_read_species_cpp(bin_p, as.numeric(cube$n_valid_cells), cube$n_species, sp_idx)
  colnames(mat) <- sp_all[sp_idx]
  mat
}

#' @rdname esm_cube_open
#' @export
esm_cube_richness <- function(cube, regime, scenario, species = NULL) {
  if (!inherits(cube, "esm_cube")) stop("`cube` must be an `esm_cube` object.", call. = FALSE)
  sp_idx <- if (is.null(species)) NULL else .cube_resolve_species_idx(cube, species)
  bin_p <- .cube_bin_path(cube, regime, scenario, prefix = "bits")
  cube_richness_cpp(bin_p, as.numeric(cube$n_valid_cells), cube$n_species, sp_idx)
}

#' @rdname esm_cube_open
#' @param mode `"richness"` (default; species richness sum) or `"species"` (one
#'   binary layer per selected species).
#' @export
esm_cube_to_raster <- function(cube, regime, scenario, species = NULL, mode = c("richness", "species")) {
  if (!inherits(cube, "esm_cube")) stop("`cube` must be an `esm_cube` object.", call. = FALSE)
  mode <- match.arg(mode)
  g <- cube$grid
  tmpl <- terra::rast(nrows = g$nrow, ncols = g$ncol, extent = terra::ext(g$ext), crs = g$crs)

  if (mode == "richness") {
    sr <- esm_cube_richness(cube, regime, scenario, species = species)
    v <- rep(NA_real_, g$nrow * g$ncol)
    v[g$valid_cells] <- as.numeric(sr)
    terra::values(tmpl) <- v
    names(tmpl) <- paste0("SR_", regime, "_", scenario)
    return(tmpl)
  }

  mat <- esm_cube_slice(cube, regime, scenario, species = species)
  r_out <- terra::rast(tmpl, nlyrs = ncol(mat))
  full_m <- matrix(NA_real_, nrow = g$nrow * g$ncol, ncol = ncol(mat))
  full_m[g$valid_cells, ] <- mat
  terra::values(r_out) <- full_m
  names(r_out) <- colnames(mat)
  r_out
}

#' @export
print.esm_cube <- function(x, ...) {
  cat(sprintf("<esm_cube v%d | %s>\n", x$cube_version, x$pack_layout))
  cat(sprintf("  Directory  : %s\n", x$cube_dir))
  cat(sprintf("  Grid       : %d x %d (%d valid cells)\n", x$grid$nrow, x$grid$ncol, x$n_valid_cells))
  cat(sprintf("  Species    : %d (%d u64 words/cell)\n", x$n_species, x$n_sp_words))
  cat(sprintf("  Regimes    : %s\n", paste(x$regimes, collapse = ", ")))
  cat(sprintf("  Scenarios  : %d (%s%s)\n", length(x$scenarios),
              paste(utils::head(x$scenarios, 4L), collapse = ", "),
              if (length(x$scenarios) > 4L) ", ..." else ""))
  invisible(x)
}
