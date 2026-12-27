test_that("C01: an exclusive mmap create preserves an existing file", {
  path <- tempfile("mmap-existing-")
  on.exit(unlink(path), add = TRUE)
  sentinel <- as.raw(c(1L, 3L, 7L))
  writeBin(sentinel, path)

  expect_error(
    fastesm:::mmap_matrix_create_cpp(matrix(1), path),
    "SharedMmapMatrix (open\\(\\)|CreateFileW) failed"
  )
  expect_true(file.exists(path))
  if (file.exists(path)) {
    expect_identical(readBin(path, "raw", n = length(sentinel)), sentinel)
  }
})

test_that("C01: closing a mmap owner consumes its cleanup", {
  # Windows closes the delete-on-close handle. POSIX unlinks the path.
  path <- tempfile("mmap-owned-")
  on.exit(unlink(path), add = TRUE)
  mapping <- fastesm:::mmap_matrix_create_cpp(matrix(1), path)
  on.exit(fastesm:::mmap_matrix_close_master_cpp(mapping$map_id), add = TRUE)

  expect_identical(fastesm:::mmap_matrix_close_master_cpp(mapping$map_id), 1L)
  expect_false(file.exists(path))
  writeLines("replacement", path)
  expect_identical(fastesm:::mmap_matrix_close_master_cpp(mapping$map_id), 0L)
  expect_identical(readLines(path), "replacement")
})
