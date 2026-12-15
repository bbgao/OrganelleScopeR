# Run from the package source root with Rscript tools/validate_release.R.
if (!requireNamespace("pkgload", quietly = TRUE) || !requireNamespace("testthat", quietly = TRUE))
  stop("Install pkgload and testthat before validation.")
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) parse(f)
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
b <- OrganelleScopeR::load_example_data()
stopifnot(inherits(OrganelleScopeR:::app_ui(), "shiny.tag.list") || inherits(OrganelleScopeR:::app_ui(), "shiny.tag"))
if (requireNamespace("rrcov", quietly = TRUE)) {
  mr <- OrganelleScopeR::run_MR_analysis(b$exprs_norm, b$pheno_df, b$feature_df)
  print(attr(mr, "diagnostics"))
}
print(sessionInfo())
