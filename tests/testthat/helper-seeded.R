# The Windows Rtools builds use libstdc++. Other STL implementations can
# consume the same random stream differently for integer sampling.
seeded_reference_supported <- function() {
  .Platform$OS.type == "windows" &&
    grepl("mingw", R.version$platform, fixed = TRUE) &&
    as.character(utils::packageVersion("ranger")) == "0.18.0"
}

expect_rf_distribution <- function(observed, reference) {
  expect_identical(length(observed), length(reference))
  expect_true(all(is.finite(observed) & observed >= 0 & observed <= 1))
  expect_true(stats::sd(observed) > 0)
  expect_lt(abs(mean(observed) - mean(reference)), 0.25)
}
