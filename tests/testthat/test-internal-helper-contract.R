# Validation depends on the exact names and defaults of these nine internal helpers.
# Changes to this contract require explicit author approval.

test_that("internal helper names and formals match the frozen validation contract", {
  frozen_contract <- list(
    .fesm_null_worker        = c(rep_i = "", payload = ""),
    .fesm_null_settings      = c(obs_fit = "", algorithm = "", fit_args = "", default_args = ""),
    .fesm_null_fit           = c(dataset = "", folds = "", vars = "", settings = "", seed = "", oof_only = "FALSE"),
    .fesm_null_pack          = c(input = ""),
    .fesm_null_select_pool   = c(pool = "", vars = "", n_pres = ""),
    .fesm_null_bias          = c(bias_surface = "", pool = "", selected = "", n_pres = ""),
    .fesm_null_or10          = c(object = ""),
    .fesm_compile_biv_bundle = c(models = "", weights = "", vars = "", algorithm = "", factor_levels = "list()"),
    fast_kmeans_cpp          = c(X = "", K = "", max_iter = "50L", seed = "1L", n_threads = "1L")
  )

  ns <- asNamespace("fastesm")
  for (sym in names(frozen_contract)) {
    fn <- get0(sym, envir = ns, inherits = FALSE)
    expect_true(is.function(fn), info = sprintf("Missing frozen internal helper: %s", sym))
    fm <- formals(fn)
    got <- vapply(fm, function(v) paste(deparse(v), collapse = ""), character(1L))
    expect_identical(got, frozen_contract[[sym]], info = sprintf("Formals drifted for frozen helper: %s", sym))
  }
})
