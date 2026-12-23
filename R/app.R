# =============================================================================
# File: R/app.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Top-level Shiny application UI, server, and launcher.
# =============================================================================

app_ui <- function() {
  shiny::fluidPage(
    shiny::tags$head(shiny::tags$style(shiny::HTML(".shiny-output-error-validation{color:#855e14} .container-fluid{max-width:1600px} .shiny-notification{font-size:14px}"))),
    shiny::titlePanel("OrganelleScopeR"),
    shiny::navbarPage(title = NULL,
      shiny::tabPanel("1. Data", mod_data_upload_ui("data_upload")),
      shiny::tabPanel("2. Annotation", mod_annotation_ui("annotation")),
      shiny::tabPanel("3. Spatial Map", mod_spatial_map_ui("spatial_map")),
      shiny::tabPanel("4. Profiles", mod_profiles_ui("profiles")),
      shiny::tabPanel("5. MR Analysis", mod_mr_analysis_ui("mr_analysis")),
      shiny::tabPanel("6. Transitions", mod_transitions_ui("transitions")),
      shiny::tabPanel("7. Fraction Shift", mod_fraction_shift_ui("fraction_shift")),
      shiny::tabPanel("8. Enrichment", mod_enrichment_ui("enrichment")),
      shiny::tabPanel("9. Protein Explorer", mod_protein_explorer_ui("protein_explorer")),
      shiny::tabPanel("10. Downloads", mod_downloads_ui("downloads")),
      shiny::tabPanel("About", shiny::h3("OrganelleScopeR v1.0.0"),
        shiny::p("An R package and Shiny application for fractionation-based organelle proteomics."),
        shiny::p("Benbo Gao | gaobenbo@gmail.com | MIT License"),
        shiny::p("Profiles, marker-supported localization, redistribution screening, fraction-pair shifts and enrichment."),
        shiny::p("MR requires matched replicate pairs. Fractionation changes identify biochemical redistribution candidates; they do not establish physical translocation.")))
  )
}

app_server <- function(input, output, session) {
  rv <- shiny::reactiveValues(data = NULL, mr_result = NULL, mr_cache = NULL,
    transition_df = NULL, transition_cache = NULL, merged_df = NULL, organelle_summary = NULL,
    mito_shift = NULL, enrichment = NULL, enrichment_cache = NULL, settings = NULL)
  mod_data_upload_server("data_upload", rv)
  mod_annotation_server("annotation", rv)
  mod_spatial_map_server("spatial_map", rv)
  mod_profiles_server("profiles", rv)
  mod_mr_analysis_server("mr_analysis", rv)
  mod_transitions_server("transitions", rv)
  mod_fraction_shift_server("fraction_shift", rv)
  mod_enrichment_server("enrichment", rv)
  mod_protein_explorer_server("protein_explorer", rv)
  mod_downloads_server("downloads", rv)
}

run_app <- function(host = "127.0.0.1", port = getOption("shiny.port", NULL), launch.browser = interactive()) {
  withr::local_options(shiny.maxRequestSize = getOption("OrganelleScopeR.maxRequestSize", 2 * 1024^3))
  shiny::runApp(shiny::shinyApp(ui = app_ui(), server = app_server), host = host, port = port, launch.browser = launch.browser)
}
