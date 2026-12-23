# =============================================================================
# File: app.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Launch OrganelleScopeR from a source checkout.
# =============================================================================

# Open this source project in RStudio, then click Run App.
if (!requireNamespace("pkgload", quietly = TRUE)) stop("Install pkgload or install the package and call OrganelleScopeR::run_app().")
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
options(shiny.maxRequestSize = getOption("OrganelleScopeR.maxRequestSize", 2 * 1024^3))
shiny::shinyApp(ui = OrganelleScopeR:::app_ui(), server = OrganelleScopeR:::app_server)
