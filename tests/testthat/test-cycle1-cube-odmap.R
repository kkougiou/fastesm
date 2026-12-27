##============================================================================##
## Tiny fixtures ----
##============================================================================##

cycle1_minimal_odmap_fit <- function() {
  structure(
    list(provenance = list(stage = "synthetic_cycle1")),
    class = "esm_fit"
  )
}

cycle1_odmap_metadata <- function() {
  list(
    "Study title" = "Synthetic ODMAP export",
    "Author names" = "Test Author",
    "Hypotheses" = "pipe | line\nbreak"
  )
}

##============================================================================##
## esm_cube v1 archive and reopening ----
##============================================================================##

test_that("esm_cube_open reopens a genuine tiny v1 shard cube", {
  test_root <- tempfile("cycle1_cube_")
  on.exit(unlink(test_root, recursive = TRUE, force = TRUE), add = TRUE)
  dir.create(test_root, recursive = TRUE, showWarnings = FALSE)

  n_cells <- 70L
  species <- c("sp_a", "sp_b")
  truth <- cbind(
    as.integer(seq_len(n_cells) %% 3L == 1L),
    as.integer(seq_len(n_cells) %% 4L == 0L)
  )
  colnames(truth) <- species

  shard_dir <- file.path(test_root, "shards")
  shard_paths <- character(length(species))
  for (species_index in seq_along(species)) {
    shard <- fastesm:::esm_shard_alloc(n_cells)
    shard <- fastesm:::esm_shard_fill_chunk(
      shard,
      truth[seq_len(19L), species_index],
      cell_offset_0 = 0
    )
    shard <- fastesm:::esm_shard_fill_chunk(
      shard,
      truth[20:n_cells, species_index],
      cell_offset_0 = 19
    )
    shard_paths[species_index] <- file.path(
      shard_dir,
      paste0(species[species_index], ".bin")
    )
    fastesm:::esm_shard_write(shard, shard_paths[species_index])
  }

  grid_meta <- list(
    nrow = 7L,
    ncol = 10L,
    ext = c(0, 10, 0, 7),
    crs = "EPSG:4326",
    valid_cells = seq_len(n_cells),
    cell_area_km2 = rep(1, n_cells)
  )
  shard_table <- data.frame(
    species = species,
    regime = "R1",
    scenario = "current",
    shard_path = shard_paths,
    stringsAsFactors = FALSE
  )
  species_meta <- data.frame(species = species, stringsAsFactors = FALSE)
  cube_dir <- file.path(test_root, "archive")

  merged <- esm_cube_merge(cube_dir, shard_table, grid_meta, species_meta)
  expect_s3_class(merged, "esm_cube")

  reopened <- esm_cube_open(cube_dir)
  expect_s3_class(reopened, "esm_cube")
  expect_identical(reopened$cube_version, 1L)
  expect_identical(reopened$pack_layout, "cell_major_u64")
  expect_identical(
    reopened$cube_dir,
    normalizePath(cube_dir, winslash = "/", mustWork = TRUE)
  )

  # Read the persisted binary archive through the independently reopened handle.
  expect_identical(
    esm_cube_slice(reopened, "R1", "current"),
    truth
  )
  expect_identical(
    esm_cube_richness(reopened, "R1", "current"),
    as.integer(rowSums(truth))
  )

  missing_dir <- file.path(test_root, "missing_manifest")
  dir.create(missing_dir, recursive = TRUE, showWarnings = FALSE)
  expect_error(esm_cube_open(missing_dir), "manifest")

  unsupported_version_dir <- file.path(test_root, "unsupported_version")
  dir.create(unsupported_version_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(cube_version = 2L, pack_layout = "cell_major_u64"),
    file.path(unsupported_version_dir, "manifest.rds")
  )
  expect_error(esm_cube_open(unsupported_version_dir), "Unsupported")

  unsupported_layout_dir <- file.path(test_root, "unsupported_layout")
  dir.create(unsupported_layout_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(cube_version = 1L, pack_layout = "row_major_u64"),
    file.path(unsupported_layout_dir, "manifest.rds")
  )
  expect_error(esm_cube_open(unsupported_layout_dir), "Unsupported")
})

##============================================================================##
## Integrated ODMAP extraction and export ----
##============================================================================##

test_that("esm_extract_odmap returns one table and exports CSV/Markdown safely", {
  fit <- cycle1_minimal_odmap_fit()
  study_meta <- cycle1_odmap_metadata()
  odmap <- esm_extract_odmap(fit, study_meta = study_meta)

  expect_s3_class(odmap, "esm_odmap")
  expect_equal(nrow(odmap), 65L)
  expect_identical(
    odmap$Content[odmap$Element == "Hypotheses"],
    study_meta[["Hypotheses"]]
  )

  export_root <- tempfile("cycle1_odmap_")
  on.exit(unlink(export_root, recursive = TRUE, force = TRUE), add = TRUE)

  # A NULL format infers CSV from the extension and creates missing directories.
  csv_path <- file.path(export_root, "nested", "protocol.csv")
  exported_csv <- esm_extract_odmap(
    fit,
    study_meta = study_meta,
    file = csv_path,
    format = NULL
  )
  expect_identical(exported_csv, odmap)
  expect_true(file.exists(csv_path))
  csv_roundtrip <- utils::read.csv(
    csv_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  expect_identical(csv_roundtrip$Content, odmap$Content)

  # An explicit format overrides the .md extension and keeps the table values.
  csv_override_path <- file.path(export_root, "nested", "protocol_override.md")
  exported_csv_override <- esm_extract_odmap(
    fit,
    study_meta = study_meta,
    file = csv_override_path,
    format = "csv"
  )
  expect_identical(exported_csv_override, odmap)
  expect_identical(
    utils::read.csv(csv_override_path, stringsAsFactors = FALSE)$Content,
    odmap$Content
  )

  # A NULL format also infers Markdown from its extension.
  markdown_auto_path <- file.path(export_root, "nested", "protocol.md")
  exported_markdown_auto <- esm_extract_odmap(
    fit,
    study_meta = study_meta,
    file = markdown_auto_path,
    format = NULL
  )
  expect_identical(exported_markdown_auto, odmap)
  expect_true(file.exists(markdown_auto_path))

  # Explicit Markdown on a non-standard extension replaces newlines with spaces
  # and escapes literal pipe characters.
  markdown_path <- file.path(export_root, "nested", "protocol.txt")
  exported_markdown <- esm_extract_odmap(
    fit,
    study_meta = study_meta,
    file = markdown_path,
    format = "md"
  )
  expect_identical(exported_markdown, odmap)
  expect_true(file.exists(markdown_path))
  markdown_text <- paste(
    readLines(markdown_path, warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
  )
  escaped_pipe <- paste0("pipe ", "\\", "| line break")
  expect_true(grepl(escaped_pipe, markdown_text, fixed = TRUE))
  expect_true(grepl("line break", markdown_text, fixed = TRUE))

  expect_error(esm_extract_odmap(fit, format = "csv"))
  expect_error(esm_extract_odmap(fit, file = csv_path, format = "invalid"))
})

##============================================================================##
## Optional Excel export ----
##============================================================================##

test_that("esm_extract_odmap optionally writes an xlsx file", {
  skip_if_not_installed("openxlsx")

  fit <- cycle1_minimal_odmap_fit()
  study_meta <- cycle1_odmap_metadata()
  odmap <- esm_extract_odmap(fit, study_meta = study_meta)
  export_root <- tempfile("cycle1_odmap_xlsx_")
  on.exit(unlink(export_root, recursive = TRUE, force = TRUE), add = TRUE)
  xlsx_path <- file.path(export_root, "nested", "protocol.xlsx")

  exported_xlsx <- esm_extract_odmap(
    fit,
    study_meta = study_meta,
    file = xlsx_path,
    format = "xlsx"
  )
  expect_identical(exported_xlsx, odmap)
  expect_true(file.exists(xlsx_path))
  expect_gt(file.info(xlsx_path)$size, 0)
})

test_that("ODMAP reports executed stages and preserves explicit study metadata", {
  fixture <- cycle1_weight_fixture(n_pa = 65L)
  dataset <- fixture$dataset
  dataset_protocol <- esm_extract_odmap(dataset)
  content <- function(protocol, element) protocol$Content[match(element, protocol$Element)]
  downstream <- c(
    "Scenarios", "Transfer environment", "Threshold", "Spatial autocorrelation",
    "Non-independence correction", "Post-processing", "Uncertainty", "Uncertainty sources"
  )
  expect_identical(content(dataset_protocol, downstream), rep("[USER_TO_FILL]", length(downstream)))
  expect_identical(content(dataset_protocol, "Algorithms"), "[USER_TO_FILL]")
  expect_identical(content(dataset_protocol, "Target output"), "[USER_TO_FILL]")

  override <- esm_extract_odmap(dataset, study_meta = list(
    "Post-processing" = "[NOT_PERFORMED]",
    "Scenarios" = "One baseline scenario (documented in projection run sheet).",
    "Threshold" = NA_character_
  ))
  expect_identical(content(override, "Post-processing"), "[NOT_PERFORMED]")
  expect_identical(content(override, "Scenarios"),
                   "One baseline scenario (documented in projection run sheet).")
  expect_identical(content(override, "Threshold"), "[USER_TO_FILL]")

  folds <- esm_make_folds(dataset, method = "stratified_kfold", k = 3L, seed = 120404L)
  fit <- esm_fit(dataset, folds = folds, algorithm = "glm",
                 algo_args = list(poly = 1L), weighting = "equal", seed = 120404L)
  fit_protocol <- esm_extract_odmap(fit)
  expect_match(content(fit_protocol, "Algorithms"), "GLM")
  expect_match(content(fit_protocol, "Data partitioning"), "stratified_kfold")
  expect_identical(content(fit_protocol, "Spatial autocorrelation"), "[NOT_PERFORMED]")
  expect_identical(content(fit_protocol, "Threshold"), "[USER_TO_FILL]")
  expect_identical(content(fit_protocol, "Post-processing"), "[USER_TO_FILL]")

  evaluation <- esm_evaluate(fit, sfbi_method = "none")
  evaluation_protocol <- esm_extract_odmap(evaluation)
  expect_match(content(evaluation_protocol, "Threshold"), "Primary criterion")
  expect_identical(content(evaluation_protocol, "Scenarios"), "[USER_TO_FILL]")
})
