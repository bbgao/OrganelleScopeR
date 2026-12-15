# Open this source project in RStudio, then click Run App.
if (!requireNamespace("pkgload", quietly = TRUE)) stop("Install pkgload or install the package and call OrganelleScopeR::run_app().")
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
options(shiny.maxRequestSize = getOption("OrganelleScopeR.maxRequestSize", 2 * 1024^3))
shiny::shinyApp(ui = OrganelleScopeR:::app_ui(), server = OrganelleScopeR:::app_server)
