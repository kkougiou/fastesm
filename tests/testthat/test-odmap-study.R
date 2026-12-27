test_that("esm_run_study executes end-to-end with checkpoint resume, esm_cube assembly, 65-element ODMAP, and diagnostic plots", {
  skip_on_cran()
  set.seed(701)
  r_cur <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
                       crs = "EPSG:3035", nlyrs = 3)
  names(r_cur) <- c("bio1", "bio12", "elev")
  xs <- rep(seq(500, 19500, by = 1000), times = 20)
  ys <- rep(seq(19500, 500, by = -1000), each = 20)
  v1 <- (xs / 5000) + rnorm(400, 0, 0.2)
  v2 <- (ys / 5000) + rnorm(400, 0, 0.2)
  v3 <- ((xs + ys) / 10000) + rnorm(400, 0, 0.1)
  terra::values(r_cur) <- cbind(v1, v2, v3)

  r_fut <- terra::rast(r_cur)
  terra::values(r_fut) <- cbind(v1 + 1.5, v2 - 1.0, v3)

  # Two species with strong contrasting environmental niches
  p_a <- which(v1 > 2.3 & v2 > 2.2)
  p_b <- which(v1 < 1.7 & v2 < 1.8)
  xy_a <- terra::xyFromCell(r_cur, sample(p_a, 30L))
  xy_b <- terra::xyFromCell(r_cur, sample(p_b, 30L))
  occ <- rbind(
    data.frame(species = "Taxon_Alpha", x = xy_a[, 1L], y = xy_a[, 2L]),
    data.frame(species = "Taxon_Beta",  x = xy_b[, 1L], y = xy_b[, 2L])
  )

  out_dir <- tempfile("fastesm_study_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  st <- esm_run_study(
    occurrences = occ,
    env_baseline = r_cur,
    scenarios = list(Current = r_cur, Future_Warm = r_fut),
    out_dir = out_dir,
    baseline = "Current",
    accessible_args = list(method = "convex_hull_buffer", buffer_m = 15000),
    pa_args = list(method = "random", n_pa = 80L, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.85, vif_max = 15),
    folds_args = list(method = "stratified_kfold", k = 4L),
    fit_args = list(backend = "ranger", num_trees = 100L),
    filter_args = list(min_auc = 0.65, min_tss = 0.3, min_cbi = 0.0),
    project_args = list(scale = 1.0, chunk_cells = 100L),
    study_meta = list("Study title" = "Synthetic RF-ESM Validation", "Author names" = "Test Author"),
    n_workers = 1L,
    resume = TRUE,
    seed = 73L
  )

  expect_s3_class(st, "esm_study")
  expect_equal(nrow(st$eval_summary), 2L)
  expect_true(all(st$eval_summary$passed_filter))
  expect_s3_class(st$cube, "esm_cube")
  expect_equal(st$cube$n_species, 2L)
  expect_equal(st$cube$n_valid_cells, 400L)

  # Checkpoint resume test: re-running must resume both species without refitting!
  st2 <- esm_run_study(
    occurrences = occ,
    env_baseline = r_cur,
    scenarios = list(Current = r_cur, Future_Warm = r_fut),
    out_dir = out_dir,
    baseline = "Current",
    accessible_args = list(method = "convex_hull_buffer", buffer_m = 15000),
    pa_args = list(method = "random", n_pa = 80L, n_replicates = 1L),
    varselect_args = list(method = "vif_only", cor_max = 0.85, vif_max = 15),
    folds_args = list(method = "stratified_kfold", k = 4L),
    fit_args = list(backend = "ranger", num_trees = 100L),
    filter_args = list(min_auc = 0.65, min_tss = 0.3, min_cbi = 0.0),
    project_args = list(scale = 1.0, chunk_cells = 100L),
    n_workers = 1L,
    resume = TRUE,
    seed = 73L
  )
  expect_true(all(vapply(st2$species_results, function(z) isTRUE(z$resumed), logical(1))))

  # ODMAP v1.0 completeness: exact 65 canonical elements, zero empty/NA entries, overrides applied
  od <- st$odmap
  expect_s3_class(od, "esm_odmap")
  expect_equal(nrow(od), 65L)
  expect_true(all(!is.na(od$Content) & nzchar(od$Content)))
  expect_equal(od$Content[od$Element == "Study title"], "Synthetic RF-ESM Validation")
  expect_false(grepl("USER_TO_FILL", od$Content[od$Element == "Algorithms"]))
  expect_false(grepl("USER_TO_FILL", od$Content[od$Element == "Performance metrics"]))
  expect_gte(sum(!grepl("USER_TO_FILL", od$Content)), 45L)
  expect_true(file.exists(file.path(out_dir, "odmap_v1.csv")))
  expect_true(file.exists(file.path(out_dir, "odmap_v1.md")))

  # Diagnostic ggplot2 plots (if installed)
  skip_if_not_installed("ggplot2")
  expect_s3_class(esm_plot_eval(st), "ggplot")
  expect_s3_class(esm_plot_vi(st), "ggplot")
  expect_s3_class(esm_plot_src(st, exclude_baseline = "Current"), "ggplot")
  fac_mock <- structure(list(
    summary = data.frame(
      class = c("No Change", "Net Gain", "Only Driver A", "Only Driver B", "Additive",
                "Synergistic (Super-additive)", "Antagonistic (Sub-additive)",
                "Antagonistic (Mitigative)", "Unclassified"),
      n_cells = c(50, 10, 20, 15, 30, 25, 10, 5, 0),
      pct = c(30.3, 6.1, 12.1, 9.1, 18.2, 15.2, 6.1, 3.0, 0.0),
      stringsAsFactors = FALSE
    )
  ), class = "esm_factorial")
  expect_s3_class(esm_plot_factorial(fac_mock), "ggplot")
})
