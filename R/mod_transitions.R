# =============================================================================
# File: R/mod_transitions.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for localization transitions.
# =============================================================================

mod_transitions_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::uiOutput(ns("controls")),
      shiny::sliderInput(ns("min_markers"), "Minimum reference markers per organelle", min = 2, max = 30, value = 5, step = 1),
      shiny::sliderInput(ns("sankey_width"), "Sankey label column width", min = 0.05, max = 0.45, value = 0.20, step = 0.01),
      shiny::actionButton(ns("run"), "Run transition analysis", class = "btn-primary")
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        id = ns("transition_tabs"),
        shiny::tabPanel(
          title = "Sankey",
          plotly::plotlyOutput(ns("sankey"), height = "580px")
        ),
        shiny::tabPanel(
          title = "Transition heatmap",
          plotly::plotlyOutput(ns("heatmap"), height = "580px")
        ),
        shiny::tabPanel(
          title = "Feature table",
          DT::DTOutput(ns("transition_table"))
        ),
        shiny::tabPanel(
          title = "Diagnostics",
          DT::DTOutput(ns("diagnostics_table"))
        )
      )
    )
  )
}

mod_transitions_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    output$controls <- shiny::renderUI({
      shiny::req(rv$data)
      pheno <- rv$data$pheno_df
      feature <- rv$data$feature_df
      loc_cols <- feature_categorical_columns(feature)

      shiny::tagList(
        shiny::selectInput(session$ns("treatment_col"), "Treatment column", choices = colnames(pheno), selected = guess_column(pheno, c("Treatments", "Treatment", "Condition"))),
        shiny::selectInput(session$ns("fraction_col"), "Fraction column", choices = colnames(pheno), selected = guess_column(pheno, c("Fraction", "fraction"))),
        shiny::uiOutput(session$ns("levels")),
        shiny::selectInput(session$ns("organelle_col"), "Organelle column", choices = loc_cols, selected = safe_selected_col(c(get_organelle_col(feature), "final_location"), loc_cols)),
        shiny::selectInput(session$ns("source_col"), "Annotation source column", choices = c("<none>", colnames(feature)), selected = if ("final_source" %in% colnames(feature)) "final_source" else "<none>")
      )
    })

    output$levels <- shiny::renderUI({
      shiny::req(rv$data, input$treatment_col)
      levels <- safe_choice(rv$data$pheno_df[[input$treatment_col]])

      shiny::tagList(
        shiny::selectInput(session$ns("control_label"), "Control", choices = levels, selected = levels[1]),
        shiny::selectInput(session$ns("treated_label"), "Treatment", choices = levels, selected = levels[min(2, length(levels))])
      )
    })

    shiny::observeEvent(input$run, {
      shiny::req(rv$data, input$treatment_col, input$fraction_col, input$organelle_col, input$control_label, input$treated_label)

      tryCatch({
        shiny::withProgress(message = "Running reference-centroid transition analysis", value = 0, {
          shiny::incProgress(0.20, detail = "Building condition average profiles")
          cfg <- attr(rv$mr_result, "settings")
          if (!is.null(rv$mr_result) && (is.null(cfg) || !identical(cfg$control, input$control_label) || !identical(cfg$treatment, input$treated_label) || !identical(cfg$treatment_col, input$treatment_col) || !identical(cfg$fraction_col, input$fraction_col)))
            stop("Run MR for this same comparison before combining it with transitions.", call. = FALSE)
          res <- make_transition_results(
            exprs_mat = rv$data$exprs_norm,
            pheno_df = rv$data$pheno_df,
            feature_df = rv$data$feature_df,
            mr_result = rv$mr_result,
            treatment_col = input$treatment_col,
            fraction_col = input$fraction_col,
            control_label = input$control_label,
            treated_label = input$treated_label,
            organelle_col = input$organelle_col,
            source_col = if (identical(input$source_col, "<none>")) NULL else input$source_col,
            transition_min_markers_per_organelle = input$min_markers
          )

          shiny::incProgress(0.50, detail = "Predicting control and treatment locations in the same reference space")
          record_settings(rv, "transitions", list(control = input$control_label, treatment = input$treated_label, organelle_col = input$organelle_col, source_col = input$source_col, min_markers = input$min_markers))
          rv$transition_df <- res$transition_df
          rv$transition_cache <- res
          rv$merged_df <- res$merged_df
          rv$organelle_summary <- res$organelle_summary

          shiny::incProgress(0.30, detail = "Done")
        })

        shiny::showNotification("Transition analysis completed.", type = "message")
      }, error = notify_error)
    })

    shiny::observeEvent(list(input$treatment_col, input$fraction_col, input$control_label, input$treated_label, input$organelle_col, input$source_col, input$min_markers), {
      if (!is.null(rv$transition_df)) {
        rv$transition_df <- NULL; rv$transition_cache <- NULL
        rv$merged_df <- merge_feature_mr_transition(rv$data$feature_df, rv$mr_result)
        rv$organelle_summary <- summarize_organelle_hits(rv$merged_df, get_organelle_col(rv$merged_df))
      }
    }, ignoreInit = TRUE)

    output$sankey <- plotly::renderPlotly({
      shiny::req(rv$transition_df)
      plotly::ggplotly(plot_transition_sankey(rv$transition_df, stratum_width = input$sankey_width))
    })

    output$heatmap <- plotly::renderPlotly({
      shiny::req(rv$transition_df)
      plotly::ggplotly(plot_transition_heatmap(rv$transition_df))
    })

    output$transition_table <- DT::renderDT({
      shiny::req(rv$merged_df)
      DT::datatable(rv$merged_df, filter = "top", options = list(scrollX = TRUE, pageLength = 15))
    })

    output$diagnostics_table <- DT::renderDT({
      shiny::req(rv$transition_cache)
      tbl <- rv$transition_cache$consistency_by_organelle
      if (is.null(tbl) || nrow(tbl) == 0) {
        tbl <- rv$transition_cache$reference_marker_counts
      }
      DT::datatable(tbl, filter = "top", options = list(scrollX = TRUE, pageLength = 15))
    })
  })
}

