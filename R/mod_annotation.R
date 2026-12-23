# =============================================================================
# File: R/mod_annotation.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for localization annotations.
# =============================================================================

mod_annotation_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::uiOutput(ns("column_controls")),
      shiny::sliderInput(ns("svm_cutoff"), "Minimum SVM probability for unassigned proteins", 0.5, 1, 0.7, step = 0.01),
      shiny::actionButton(ns("svm"), "Fill unassigned proteins with SVM"),
      shiny::helpText("Uses the selected localization column as training labels. Review markers first; probabilities are not validated localization accuracy.")
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        id = ns("annotation_tabs"),
        shiny::tabPanel(
          title = "Final localization",
          plotly::plotlyOutput(ns("location_bar"), height = "560px")
        ),
        shiny::tabPanel(
          title = "SVM confidence",
          plotly::plotlyOutput(ns("svm_conf"), height = "560px")
        ),
        shiny::tabPanel(
          title = "Feature table",
          DT::DTOutput(ns("feature_table"))
        )
      )
    )
  )
}

mod_annotation_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    output$column_controls <- shiny::renderUI({
      shiny::req(rv$data)
      feature_df <- rv$data$feature_df
      cols <- feature_categorical_columns(feature_df)

      shiny::tagList(
        shiny::selectInput(
          inputId = session$ns("organelle_col"),
          label = "Localization column",
          choices = cols,
          selected = safe_selected_col(c(get_organelle_col(feature_df), "final_location", "consensus_location", "SVM_location"), cols)
        ),
        shiny::selectInput(
          inputId = session$ns("source_col"),
          label = "Annotation source column",
          choices = cols,
          selected = safe_selected_col(c("final_source", "annotation_source", "markers", "DOMABC"), cols)
        ),
        shiny::helpText("ID fields and numeric confidence columns are intentionally hidden from these selectors.")
      )
    })

    shiny::observeEvent(input$svm, {
      shiny::req(rv$data, input$organelle_col)
      tryCatch(shiny::withProgress(message = "Training localization SVM", value = 0, {
        d <- rv$data
        fit <- run_svm_classification(d$exprs_norm, d$feature_df, organelle_col = input$organelle_col)
        fd <- fit$feature_df
        supplied <- as.character(fd[[input$organelle_col]])
        known <- is_valid_location(supplied)
        fd$final_location <- supplied
        fd$final_location[!known] <- "Unassigned"
        use <- !known & is.finite(fd$SVM_confidence) & fd$SVM_confidence >= input$svm_cutoff
        fd$final_location[use] <- fd$SVM_location[use]
        fd$final_source[use] <- "SVM_high_conf"
        d$feature_df <- fd; d$objects$feature_df <- fd
        d$provenance$svm <- c(fit$settings, list(cutoff = input$svm_cutoff, training_column = input$organelle_col))
        clear_analysis(rv); rv$data <- d
        shiny::incProgress(1)
      }), error = notify_error)
    })

    output$location_bar <- plotly::renderPlotly({
      shiny::req(rv$data, input$organelle_col, input$source_col)
      p <- plot_localization_bar(
        feature_df = rv$data$feature_df,
        organelle_col = input$organelle_col,
        source_col = input$source_col
      )
      plotly::ggplotly(p, tooltip = c("x", "y", "fill"))
    })

    output$svm_conf <- plotly::renderPlotly({
      shiny::req(rv$data)
      p <- plot_svm_confidence(rv$data$feature_df)
      plotly::ggplotly(p)
    })

    output$feature_table <- DT::renderDT({
      shiny::req(rv$data)
      DT::datatable(
        rv$data$feature_df,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
  })
}

