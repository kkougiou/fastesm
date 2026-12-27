##============================================================================##
## 1. Bind the study to its inputs and software ----
##============================================================================##

# Hash serialised values rather than external pointers or storage locations.
.study_hash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)

# Read every row in bounded blocks, including rows outside the projection mask.
.study_raster_hash <- function(r) {
  rows <- max(1L, floor(1e6 / (terra::ncol(r) * terra::nlyr(r))))
  starts <- seq(1L, terra::nrow(r), by = rows)
  terra::readStart(r)
  on.exit(terra::readStop(r))
  blocks <- vapply(starts, function(start) {
    count <- min(rows, terra::nrow(r) - start + 1L)
    .study_hash(terra::readValues(r, row = start, nrows = count, mat = TRUE))
  }, character(1))
  .study_hash(list(dim(r), as.vector(terra::ext(r)), terra::crs(r), names(r),
                   terra::cats(r), terra::units(r), blocks))
}

# Settings may include spatial objects whose R representations contain pointers.
.study_settings <- function(x) {
  if (inherits(x, "SpatRaster")) return(list(raster_hash = .study_raster_hash(x)))
  if (inherits(x, "SpatVector")) return(sf::st_as_sf(x))
  if (is.list(x) && !is.object(x)) return(lapply(x, .study_settings))
  x
}

.study_versions <- function(fit_args) {
  algorithm <- fit_args$algorithm %||% "rf"
  backend <- fit_args$backend %||% "ranger"
  packages <- c("fastesm", "bivrfexact", "fastnulls", "terra", "sf", "ranger")
  if (requireNamespace("mgcv", quietly = TRUE)) packages <- c(packages, "mgcv")
  versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), "")
  c(versions, R = as.character(getRversion()), sampler = "equal-draw-v1",
    engine = as.character(.fesm_algo_pkg_version(algorithm, backend = backend)))
}

##============================================================================##
## 2. Verify before publication and again on resume ----
##============================================================================##

# An envelope without a content digest cannot establish that the receipt is intact.
.read_checkpoint <- function(path, fingerprint, species, seed, versions, n, mask, scenarios) {
  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(obj)) stop("Corrupted or unreadable checkpoint.")
  if (!identical(obj$checkpoint_schema_version, 1L) || is.null(obj$fingerprint)) {
    stop("Legacy unversioned checkpoint.")
  }
  if (!identical(obj$fingerprint, fingerprint)) stop("Checkpoint fingerprint mismatch.")
  if (!identical(obj$versions, versions)) stop("Checkpoint version mismatch.")
  seal <- obj$payload_sha256
  obj$payload_sha256 <- NULL
  if (!identical(seal, .study_hash(obj))) stop("Checkpoint checksum missing or unverifiable.")
  if (!identical(obj$species, species) || !identical(obj$sp_seed, seed) ||
      !identical(obj$status, "ok") || !is.logical(obj$passed) ||
      length(obj$passed) != 1L || is.na(obj$passed)) stop("Invalid checkpoint identity or status.")
  tab <- obj$shard_table
  if (obj$passed) {
    if (!is.data.frame(tab) || !all(c("shard_sha256", "mask_shard_path") %in% names(tab)) ||
        !identical(unique(tab$scenario), scenarios) ||
        !identical(unique(tab$regime), names(obj$provenance$regimes)) ||
        (mask && anyNA(tab$mask_shard_path))) stop("Incomplete checkpoint shard receipt.")
    .check_shard_table(tab, species, n, mask)
  } else if (!is.null(tab)) {
    stop("Filtered species cannot have projection shards.")
  }
  obj$payload_sha256 <- seal
  obj
}

# Close and verify a sibling file. A failed rename leaves no new success marker.
.publish_checkpoint <- function(obj, path, n, mask, scenarios) {
  obj$payload_sha256 <- .study_hash(obj)
  pending <- tempfile(".checkpoint-", tmpdir = dirname(path))
  on.exit(unlink(pending), add = TRUE)
  saveRDS(obj, pending, compress = FALSE)
  verified <- .read_checkpoint(pending, obj$fingerprint, obj$species, obj$sp_seed,
                               obj$versions, n, mask, scenarios)
  if (!file.rename(pending, path)) stop("Cannot publish checkpoint for ", obj$species)
  verified
}
