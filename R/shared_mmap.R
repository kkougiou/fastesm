# Cross-platform tempdir()-backed read-only SharedMmapMatrix lifecycle helpers
# The implementation is local and does not require fastnulls headers or shm_open().
#
# Storage confinement invariant:
#   ALL SharedMmapMatrix backing files ALWAYS reside strictly inside R's session
#   normalizePath(tempdir()). Any caller-supplied `temp_dir` outside `tempdir()`
#   (e.g., an external SSD `terra` scratch path) is ignored and redirected to
#   `tempdir()`, and is never created or written to by SharedMmapMatrix helpers.

.fesm_mmap_threshold_bytes <- function() {
  val <- getOption("fastesm.mmap_threshold_bytes", 32 * 1024 * 1024)
  if (!is.numeric(val) || length(val) != 1L || is.na(val) || val < 0) {
    return(32 * 1024 * 1024)
  }
  as.numeric(val)
}

# Resolve backing directory strictly inside R's session tempdir() (never outside tempdir()).
.fesm_mmap_resolve_dir <- function(temp_dir = NULL) {
  td_root <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
  if (is.null(temp_dir) || !is.character(temp_dir) || length(temp_dir) != 1L ||
      is.na(temp_dir) || !nzchar(temp_dir)) {
    return(td_root)
  }
  cand <- normalizePath(temp_dir, winslash = "/", mustWork = FALSE)
  norm_cmp <- function(p) {
    p2 <- sub("/+$", "", p)
    if (identical(.Platform$OS.type, "windows")) tolower(p2) else p2
  }
  td_cmp   <- norm_cmp(td_root)
  cand_cmp <- norm_cmp(cand)
  has_dotdot <- grepl("(^|/)\\.\\.(/|$)", cand_cmp)
  in_tempdir <- identical(cand_cmp, td_cmp) || startsWith(cand_cmp, paste0(td_cmp, "/"))
  if (!isTRUE(in_tempdir) || isTRUE(has_dotdot)) {
    return(td_root)
  }
  if (!dir.exists(cand)) {
    dir.create(cand, recursive = TRUE, showWarnings = FALSE)
  }
  cand_real <- tryCatch(normalizePath(cand, winslash = "/", mustWork = TRUE), error = function(e) NULL)
  if (is.null(cand_real)) return(td_root)
  real_cmp <- norm_cmp(cand_real)
  if (!identical(real_cmp, td_cmp) && !startsWith(real_cmp, paste0(td_cmp, "/"))) {
    return(td_root)
  }
  cand_real
}

# Create a read-only SharedMmapMatrix descriptor for a single numeric matrix
# (always backed strictly inside R's session tempdir()).
.fesm_mmap_create_matrix <- function(mat, temp_dir = tempdir(), prefix = "fesm_mm_") {
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  if (!is.double(mat)) storage.mode(mat) <- "double"
  td_safe <- .fesm_mmap_resolve_dir(temp_dir)
  fp <- normalizePath(
    tempfile(pattern = prefix, tmpdir = td_safe, fileext = ".fesm_mmap"),
    winslash = "/", mustWork = FALSE
  )
  meta <- mmap_matrix_create_cpp(mat, fp)
  structure(
    list(
      map_id   = meta$map_id,
      path     = meta$path,
      nrow     = meta$nrow,
      ncol     = meta$ncol,
      bytes    = meta$bytes,
      colnames = colnames(mat),
      rownames = rownames(mat)
    ),
    class = "fesm_mmap_matrix"
  )
}

# Open a SharedMmapMatrix descriptor on the current process (cached in C++ process-local registry)
.fesm_mmap_open_matrix <- function(desc) {
  if (!inherits(desc, "fesm_mmap_matrix")) {
    stop("`desc` must be a `fesm_mmap_matrix` descriptor.", call. = FALSE)
  }
  mmap_matrix_open_cpp(desc$map_id, desc$path)
}

# Read a contiguous row block [row_start .. row_start + n_rows - 1] from an open XPtr or descriptor
.fesm_mmap_read_block <- function(desc_or_xptr, row_start_1b, n_rows, colnames_out = NULL) {
  xp <- if (inherits(desc_or_xptr, "fesm_mmap_matrix")) {
    if (is.null(colnames_out)) colnames_out <- desc_or_xptr$colnames
    .fesm_mmap_open_matrix(desc_or_xptr)
  } else {
    desc_or_xptr
  }
  m <- mmap_matrix_read_block_cpp(xp, as.integer(row_start_1b), as.integer(n_rows))
  if (!is.null(colnames_out) && length(colnames_out) == ncol(m)) colnames(m) <- colnames_out
  m
}

# Pack a named list of numeric matrices (e.g., study var_mats) into SharedMmapMatrix when total bytes >= threshold
.fesm_mmap_bundle_create <- function(mat_list, temp_dir = tempdir(), threshold_bytes = .fesm_mmap_threshold_bytes()) {
  if (!is.list(mat_list) || length(mat_list) == 0L) {
    return(structure(list(is_mmap = FALSE, items = mat_list, map_ids = character(0), paths = character(0)),
                     class = "fesm_mmap_bundle"))
  }
  tot_bytes <- sum(vapply(mat_list, function(m) {
    if (is.matrix(m) && is.numeric(m)) as.numeric(nrow(m)) * as.numeric(ncol(m)) * 8.0 else 0.0
  }, numeric(1)))
  if (!is.finite(threshold_bytes) || tot_bytes < threshold_bytes) {
    return(structure(list(is_mmap = FALSE, items = mat_list, map_ids = character(0), paths = character(0),
                          total_bytes = tot_bytes),
                     class = "fesm_mmap_bundle"))
  }
  nms <- names(mat_list)
  descs <- vector("list", length(mat_list))
  names(descs) <- nms
  map_ids <- character(0)
  paths   <- character(0)
  ok <- FALSE
  on.exit({
    if (!ok && length(map_ids) > 0L) {
      .fesm_mmap_bundle_release(
        structure(list(is_mmap = TRUE, map_ids = map_ids, paths = paths), class = "fesm_mmap_bundle"),
        cl = NULL, stop_cluster = FALSE
      )
    }
  }, add = TRUE)

  td_safe <- .fesm_mmap_resolve_dir(temp_dir)
  for (i in seq_along(mat_list)) {
    m <- mat_list[[i]]
    if (is.matrix(m) && is.numeric(m) && nrow(m) > 0L && ncol(m) > 0L) {
      d <- .fesm_mmap_create_matrix(m, temp_dir = td_safe, prefix = sprintf("fesm_mm_%d_", i))
      descs[[i]] <- d
      map_ids <- c(map_ids, d$map_id)
      paths   <- c(paths, d$path)
    } else {
      descs[[i]] <- m
    }
  }
  ok <- TRUE
  structure(
    list(
      is_mmap     = length(map_ids) > 0L,
      items       = descs,
      map_ids     = map_ids,
      paths       = paths,
      total_bytes = tot_bytes
    ),
    class = "fesm_mmap_bundle"
  )
}

.fesm_mmap_unlink_paths <- function(paths, attempts = 5L, sleep_sec = 0.02) {
  surviving <- character(0)
  for (p in unique(paths[nzchar(paths)])) {
    if (file.exists(p)) {
      for (att in seq_len(attempts)) {
        tryCatch(unlink(p, force = TRUE), error = function(e) NULL)
        if (!file.exists(p)) break
        if (att < attempts) Sys.sleep(sleep_sec)
      }
      if (file.exists(p)) surviving <- c(surviving, p)
    }
  }
  surviving
}

# Deterministic release barrier: unmap on ALL PSOCK workers FIRST, then master,
# close master handle, always stop owned workers (when stop_cluster = TRUE),
# retry unlink after worker shutdown, preserve errors, and return FALSE with a
# clear warning() whenever any backing file survives all unlink attempts.
.fesm_mmap_bundle_release <- function(bundle, cl = NULL, stop_cluster = FALSE) {
  stop_owned <- function(cluster_obj) {
    tryCatch(
      {
        parallel::stopCluster(cluster_obj)
        NULL
      },
      error = function(e) paste0("stopCluster: ", conditionMessage(e))
    )
  }

  if (is.null(bundle) || !inherits(bundle, "fesm_mmap_bundle") || !isTRUE(bundle$is_mmap)) {
    if (isTRUE(stop_cluster) && !is.null(cl)) {
      sc_err <- stop_owned(cl)
      if (!is.null(sc_err)) {
        warning(sprintf("SharedMmapMatrix cleanup cluster shutdown failed (%s).", sc_err), call. = FALSE)
      }
    }
    return(invisible(TRUE))
  }
  ids   <- bundle$map_ids
  paths <- bundle$paths
  if (length(ids) == 0L && length(paths) == 0L) {
    if (isTRUE(stop_cluster) && !is.null(cl)) {
      sc_err <- stop_owned(cl)
      if (!is.null(sc_err)) {
        warning(sprintf("SharedMmapMatrix cleanup cluster shutdown failed (%s).", sc_err), call. = FALSE)
      }
    }
    return(invisible(TRUE))
  }

  errs <- character(0)

  # 1. Explicit worker unmap barrier BEFORE stopCluster() so Windows FILE_FLAG_DELETE_ON_CLOSE releases cleanly
  if (!is.null(cl) && length(ids) > 0L) {
    unmap_fn <- function(mids) {
      ns <- asNamespace("fastesm")
      ns$mmap_matrix_unmap_cpp(mids)
      invisible(TRUE)
    }
    environment(unmap_fn) <- baseenv()
    tryCatch(
      parallel::clusterCall(cl, unmap_fn, ids),
      error = function(e) {
        errs <<- c(errs, paste0("worker unmap: ", conditionMessage(e)))
        NULL
      }
    )
  }

  # 2. Unmap any master-process views, then close master owner handles (triggers DELETE_ON_CLOSE on Win32)
  if (length(ids) > 0L) {
    tryCatch(
      mmap_matrix_unmap_cpp(ids),
      error = function(e) {
        errs <<- c(errs, paste0("master unmap: ", conditionMessage(e)))
        NULL
      }
    )
    tryCatch(
      mmap_matrix_close_master_cpp(ids),
      error = function(e) {
        errs <<- c(errs, paste0("master close: ", conditionMessage(e)))
        NULL
      }
    )
  }

  # 3. Initial unlink retry pass
  surviving <- .fesm_mmap_unlink_paths(paths, attempts = 5L, sleep_sec = 0.02)

  # 4. Always stop owned workers when requested, then retry unlink AFTER worker shutdown
  #    so any OS file handles held by unresponsive/errored workers release cleanly.
  if (isTRUE(stop_cluster) && !is.null(cl)) {
    sc_err <- stop_owned(cl)
    if (!is.null(sc_err)) errs <- c(errs, sc_err)
    if (length(surviving) > 0L) {
      surviving <- .fesm_mmap_unlink_paths(surviving, attempts = 10L, sleep_sec = 0.05)
    }
  }

  # 5. Surface preserved errors and surviving paths loudly; return FALSE if any file survived
  if (length(surviving) > 0L) {
    err_txt <- if (length(errs) > 0L) {
      paste0(" Errors: ", paste(errs, collapse = "; "), ".")
    } else {
      ""
    }
    warning(
      sprintf(
        "SharedMmapMatrix cleanup failed to remove %d backing file(s): %s.%s",
        length(surviving), paste(surviving, collapse = ", "), err_txt
      ),
      call. = FALSE
    )
    return(invisible(FALSE))
  }
  if (length(errs) > 0L) {
    warning(
      sprintf(
        "SharedMmapMatrix cleanup encountered error(s) (backing files removed): %s.",
        paste(errs, collapse = "; ")
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Read a contiguous row block [pos_start .. pos_end] across variables from a fesm_mmap_bundle
.fesm_mmap_bundle_slice_block <- function(bundle, vars, pos_start, pos_end, scen_names = NULL) {
  n_rows <- as.integer(pos_end - pos_start + 1L)
  pos_start <- as.integer(pos_start)
  pos_end   <- as.integer(pos_end)
  stats::setNames(lapply(vars, function(v) {
    item <- bundle$items[[v]]
    if (inherits(item, "fesm_mmap_matrix")) {
      .fesm_mmap_read_block(item, pos_start, n_rows, colnames_out = scen_names)
    } else {
      sub <- item[pos_start:pos_end, , drop = FALSE]
      if (!is.null(scen_names)) colnames(sub) <- scen_names
      sub
    }
  }), vars)
}

# Pack a named list of esm_null_pool objects, backing large numeric pool data frames (>= threshold) via SharedMmapMatrix
.fesm_mmap_pools_pack <- function(pool_list, temp_dir = tempdir(), threshold_bytes = .fesm_mmap_threshold_bytes()) {
  if (!is.list(pool_list) || length(pool_list) == 0L) {
    return(list(pools = pool_list, bundle = structure(list(is_mmap = FALSE, map_ids = character(0), paths = character(0)),
                                                      class = "fesm_mmap_bundle")))
  }
  num_mats <- list()
  pool_meta <- list()
  for (nm in names(pool_list)) {
    p <- pool_list[[nm]]
    if (inherits(p, "esm_null_pool") && is.data.frame(p$data) && nrow(p$data) > 0L) {
      is_num <- vapply(p$data, is.numeric, logical(1))
      num_cols <- names(p$data)[is_num]
      if (length(num_cols) > 0L) {
        bytes_p <- as.numeric(nrow(p$data)) * as.numeric(length(num_cols)) * 8.0
        if (is.finite(threshold_bytes) && bytes_p >= threshold_bytes) {
          m <- as.matrix(p$data[, num_cols, drop = FALSE])
          storage.mode(m) <- "double"
          num_mats[[nm]] <- m
          pool_meta[[nm]] <- list(
            col_order   = names(p$data),
            num_cols    = num_cols,
            other_cols  = p$data[, !is_num, drop = FALSE],
            grid        = p$grid
          )
        }
      }
    }
  }
  if (length(num_mats) == 0L) {
    return(list(pools = pool_list, bundle = structure(list(is_mmap = FALSE, map_ids = character(0), paths = character(0)),
                                                      class = "fesm_mmap_bundle")))
  }
  # Create mmap descriptors for all qualifying pools (force threshold = 0 since each already exceeded threshold_bytes)
  bundle <- .fesm_mmap_bundle_create(num_mats, temp_dir = temp_dir, threshold_bytes = 0)
  out_pools <- pool_list
  for (nm in names(pool_meta)) {
    out_pools[[nm]] <- structure(list(
      version    = 1L,
      mmap_desc  = bundle$items[[nm]],
      col_order  = pool_meta[[nm]]$col_order,
      num_cols   = pool_meta[[nm]]$num_cols,
      other_cols = pool_meta[[nm]]$other_cols,
      grid       = pool_meta[[nm]]$grid
    ), class = "fesm_mmap_null_pool")
  }
  list(pools = out_pools, bundle = bundle)
}

# Materialize an esm_null_pool from a fesm_mmap_null_pool descriptor on a worker process
.fesm_mmap_pool_unpack <- function(pool_obj) {
  if (!inherits(pool_obj, "fesm_mmap_null_pool")) return(pool_obj)
  desc <- pool_obj$mmap_desc
  mat <- .fesm_mmap_read_block(desc, 1L, desc$nrow, colnames_out = pool_obj$num_cols)
  df_num <- as.data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(pool_obj$other_cols) && ncol(pool_obj$other_cols) > 0L) {
    df_all <- cbind(df_num, pool_obj$other_cols)
    df_all <- df_all[, pool_obj$col_order, drop = FALSE]
  } else {
    df_all <- df_num[, pool_obj$col_order, drop = FALSE]
  }
  rownames(df_all) <- NULL
  structure(list(version = 1L, data = df_all, grid = pool_obj$grid), class = "esm_null_pool")
}
