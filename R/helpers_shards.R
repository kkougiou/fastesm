##============================================================================##
## 1. Validate closed shards before any cube output ----
##============================================================================##

# One little-endian bit per valid cell. Last word padding must be entirely zero.
.read_shard <- function(path, n) {
  size <- ceiling(n / 64) * 8
  if (is.na(path) || !file.exists(path)) stop("Found a missing required shard: ", path)
  if (file.size(path) != size) stop("Wrong shard length: ", path)
  bytes <- readBin(path, "raw", n = size)
  if (length(bytes) != size) stop("Truncated shard: ", path)
  if (n %% 64 != 0) {
    last <- rawToBits(utils::tail(bytes, 8L))
    if (any(last[(n %% 64 + 1):64] != as.raw(0))) stop("Non-zero shard padding: ", path)
  }
  bytes
}

# Preflight the entire cross-product so a bad later scenario cannot leave a partial cube.
.check_shard_table <- function(tab, species, n, mask) {
  keys <- c("species", "regime", "scenario")
  expected <- length(species) * length(unique(tab$regime)) * length(unique(tab$scenario))
  if (!length(species) || !nrow(tab) || anyNA(tab[keys]) || anyDuplicated(species) ||
      anyDuplicated(tab[keys]) || !setequal(species, tab$species) || nrow(tab) != expected) {
    stop("Missing shard(s) or duplicated species, regime or scenario.")
  }
  if (!mask && any(!is.na(tab$mask_shard_path) & nzchar(tab$mask_shard_path))) {
    stop("Incomplete mask shard table.")
  }
  fields <- c("n_valid", "shard_bytes", "shard_count", "shard_sha256",
              "mask_count", "mask_sha256")
  verified <- any(fields %in% names(tab))
  if (verified && !all(fields %in% names(tab))) stop("Incomplete shard receipt.")
  if (verified && !mask && (any(!is.na(tab$mask_count)) || any(!is.na(tab$mask_sha256)))) {
    stop("Missing mask paths for recorded mask checksums.")
  }
  for (i in seq_len(nrow(tab))) {
    if (verified && !isTRUE(tab$n_valid[i] == n && tab$shard_bytes[i] == ceiling(n / 64) * 8)) {
      stop("Wrong shard length or valid-cell count.")
    }
    for (kind in if (mask) c("shard", "mask") else "shard") {
      path <- if (kind == "mask") tab$mask_shard_path[i] else tab$shard_path[i]
      bytes <- .read_shard(as.character(path), n)
      if (!verified) next
      hash <- tab[[paste0(kind, "_sha256")]][i]
      count <- tab[[paste0(kind, "_count")]][i]
      if (!identical(.shard_hash(bytes), unname(hash)) ||
          !isTRUE(sum(.byte_counts[as.integer(bytes) + 1L]) == count)) {
        stop("Shard checksum or popcount mismatch: ", path)
      }
    }
  }
}

.byte_counts <- colSums(matrix(as.integer(rawToBits(as.raw(0:255))), 8L))
.shard_hash <- function(bytes) digest::digest(bytes, algo = "sha256", serialize = FALSE)

##============================================================================##
## 2. Compare the native packer with independently classified cells ----
##============================================================================##

# Write to a sibling file. A bad packer or truncated write must never replace a good file.
.publish_shard <- function(bytes, expected, path) {
  n <- length(expected)
  pending <- tempfile(".shard-", tmpdir = dirname(path))
  on.exit(unlink(pending), add = TRUE)
  esm_shard_write(bytes, pending)
  saved <- .read_shard(pending, n)
  count <- sum(as.integer(expected))
  if (count > 0 && !any(saved != as.raw(0))) stop("Unexpected all-zero shard: ", path)
  if (sum(.byte_counts[as.integer(saved) + 1L]) != count) stop("Shard popcount mismatch: ", path)
  if (!identical(rawToBits(saved)[seq_len(n)], expected)) stop("Shard bit order mismatch: ", path)
  reference <- packBits(c(expected, raw(8 * length(saved) - n)), type = "raw")
  hash <- .shard_hash(reference)
  if (!identical(.shard_hash(saved), hash)) stop("Shard checksum mismatch: ", path)
  if (!file.rename(pending, path)) stop("Failed to publish shard: ", path)
  list(count = count, sha256 = hash)
}
