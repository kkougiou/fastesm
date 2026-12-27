# Standardised internal esmverse_meta provenance helpers (zero new exports)
.fesm_parity_ver <- function(pkg) {
  bks <- unique(as.character(pkg))
  bks <- bks[nzchar(bks) & !is.na(bks)]
  if (!length(bks)) return(NA_character_)
  parts <- vapply(bks, function(bk) {
    ver <- tryCatch(as.character(utils::packageVersion(bk)), error = function(e) NA_character_)
    if (is.na(ver)) bk else paste(bk, ver)
  }, character(1))
  paste(parts, collapse = "; ")
}

.fesm_make_meta <- function(function_name,
                            algorithm = NA_character_,
                            engine_used = NA_character_,
                            n_threads = 1L,
                            seed = NA_integer_,
                            weighting = NA_character_,
                            null_method = NA_character_,
                            partition_mode = NA_character_,
                            parity_ref = NA_character_,
                            extra = NULL, versions = NULL) {
  alg_val <- if (is.null(algorithm) || !length(algorithm)) {
    NA_character_
  } else {
    paste(as.character(algorithm), collapse = ";")
  }
  eng_val <- if (is.null(engine_used) || !length(engine_used)) {
    NA_character_
  } else {
    paste(unique(as.character(engine_used)), collapse = ";")
  }
  meta <- list(
    schema             = "esmverse_meta_v1",
    package            = "fastesm",
    pkg_version        = if (is.null(versions)) as.character(utils::packageVersion("fastesm")) else versions$fastesm,
    bivrfexact_version = if (is.null(versions)) as.character(utils::packageVersion("bivrfexact")) else versions$bivrfexact,
    function_name      = as.character(function_name)[1L],
    r_version          = as.character(getRversion()),
    platform           = R.version$platform,
    algorithm          = alg_val,
    engine_used        = eng_val,
    n_threads          = if (is.null(n_threads) || !length(n_threads)) 1L else as.integer(n_threads)[1L],
    seed               = if (is.null(seed) || !length(seed)) NA_integer_ else as.integer(seed)[1L],
    weighting          = if (is.null(weighting) || !length(weighting)) NA_character_ else as.character(weighting)[1L],
    null_method        = if (is.null(null_method) || !length(null_method)) NA_character_ else as.character(null_method)[1L],
    partition_mode     = if (is.null(partition_mode) || !length(partition_mode)) NA_character_ else as.character(partition_mode)[1L],
    parity_ref         = if (is.null(parity_ref) || !length(parity_ref)) NA_character_ else as.character(parity_ref)[1L],
    timestamp_utc      = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  if (is.list(extra) && length(extra) > 0L) {
    meta <- c(meta, extra)
  }
  meta
}

.fesm_attach_meta <- function(x, ...) {
  attr(x, "esmverse_meta") <- .fesm_make_meta(...)
  x
}
