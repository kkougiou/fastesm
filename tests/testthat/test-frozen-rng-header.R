# Frozen random-number and distance helpers
# fastesm keeps a frozen copy of null_rng_util.h (no LinkingTo: fastnulls) so a
# fastnulls header change can never silently alter fastesm results without an
# explicit fastesm release.

test_that("fastesm frozen null_rng_util.h is byte-identical to fastnulls copy", {
  skip_if_not_installed("fastnulls")

  fn_hdr <- system.file("include", "fastnulls", "null_rng_util.h", package = "fastnulls")
  expect_true(nzchar(fn_hdr) && file.exists(fn_hdr))

  fesm_inst_hdr <- system.file("include", "fastesm", "null_rng_util.h", package = "fastesm")
  expect_true(nzchar(fesm_inst_hdr) && file.exists(fesm_inst_hdr))

  fn_bytes <- readBin(fn_hdr, what = "raw", n = file.info(fn_hdr)$size)
  fesm_bytes <- readBin(fesm_inst_hdr, what = "raw", n = file.info(fesm_inst_hdr)$size)
  expect_identical(fesm_bytes, fn_bytes)

  # When running from source tree, also confirm src/null_rng_util.h == inst/include/fastesm/null_rng_util.h
  src_hdr <- testthat::test_path("..", "..", "src", "null_rng_util.h")
  if (file.exists(src_hdr)) {
    src_bytes <- readBin(src_hdr, what = "raw", n = file.info(src_hdr)$size)
    expect_identical(src_bytes, fn_bytes)

    # The compiled header omits only the two unused chunk reductions.
    reference <- readLines(src_hdr, warn = FALSE)
    first <- grep("^// Fixed-chunk", reference)
    last <- grep("^}  // namespace fesm_null", reference)
    expect_length(first, 1L)
    expect_length(last, 1L)
    core <- readLines(file.path(dirname(src_hdr), "null_rng_core.h"), warn = FALSE)
    expect_identical(core[-1L], reference[-seq.int(first, last - 1L)])
  }
})
