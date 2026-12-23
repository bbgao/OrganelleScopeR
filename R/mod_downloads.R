# =============================================================================
# File: R/mod_downloads.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for exporting analysis results.
# =============================================================================

mod_downloads_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::fluidPage(
    shiny::h4("Download current analysis tables"),
    shiny::downloadButton(ns("bundle"), "Analysis bundle RDS"),
    shiny::br(),
    shiny::p("These buttons export the current in-memory results from the dashboard."),
    shiny::fluidRow(
      shiny::column(3, shiny::downloadButton(ns("feature_df"), "feature_df.csv")),
      shiny::column(3, shiny::downloadButton(ns("mr_result"), "MR_results.csv")),
      shiny::column(3, shiny::downloadButton(ns("transition_df"), "transition_df.csv")),
      shiny::column(3, shiny::downloadButton(ns("merged_df"), "merged_results.csv"))
    ),
    shiny::br(),
    shiny::fluidRow(
      shiny::column(3, shiny::downloadButton(ns("organelle_summary"), "organelle_summary.csv")),
      shiny::column(3, shiny::downloadButton(ns("mito_candidates"), "mito_candidates.csv")),
      shiny::column(3, shiny::downloadButton(ns("enrichment"), "enrichment.csv"))
    )
  )
}

mod_downloads_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    make_csv_download <- function(output_id, filename, data_fun) {
      output[[output_id]] <- shiny::downloadHandler(
        filename = function() filename,
        content = function(file) {
          tbl <- make_downloadable_table(data_fun())
          readr::write_csv(tbl, file)
        }
      )
    }

    output$bundle <- shiny::downloadHandler(filename = function() "OrganelleScopeR_analysis_v1.0.0.rds", content = function(file) {
      shiny::req(rv$data)
      export_analysis_bundle(rv$data, file, results = list(mr_result = rv$mr_result, transition_df = rv$transition_df,
        fraction_shift = rv$mito_shift, enrichment = rv$enrichment), settings = rv$settings %||% list())
    })

    make_csv_download("feature_df", "protein_localization_annotations.csv", function() rv$data$feature_df)
    make_csv_download("mr_result", "MR_results.csv", function() rv$mr_result)
    make_csv_download("transition_df", "transition_df.csv", function() rv$transition_df)
    make_csv_download("merged_df", "merged_localization_MR_transition_results.csv", function() rv$merged_df)
    make_csv_download("organelle_summary", "organelle_level_summary.csv", function() rv$organelle_summary)
    make_csv_download("mito_candidates", "fraction_shift_candidates.csv", function() rv$mito_shift$strong_candidates)
    make_csv_download("enrichment", "enrichment_results.csv", function() rv$enrichment$result_df)
  })
}

