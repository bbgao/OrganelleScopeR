# =============================================================================
# File: R/mod_fraction_shift.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for fraction-pair shift analysis.
# =============================================================================

mod_fraction_shift_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(shiny::sidebarPanel(
    shiny::uiOutput(ns("controls")),
    shiny::selectInput(ns("markers"), "Protein selection", c("Selected organelle" = "annotation", "Mouse mitochondrial example groups" = "mouse", "Custom components" = "custom")),
    shiny::fileInput(ns("marker_file"), "Custom CSV with gene and component columns", accept = ".csv"),
    shiny::sliderInput(ns("top_n"), "Displayed proteins", 5, 100, 25),
    shiny::actionButton(ns("run"), "Calculate shift", class = "btn-primary"),
    shiny::helpText("A positive score indicates a greater A-minus-B difference in treatment. Component summaries are descriptive; proteins are not biological replicates.")),
    shiny::mainPanel(shiny::tabsetPanel(
      shiny::tabPanel("Component shift", plotly::plotlyOutput(ns("component_shift"), height = "580px")),
      shiny::tabPanel("Top proteins", plotly::plotlyOutput(ns("top_shift"), height = "580px")),
      shiny::tabPanel("Peak transitions", plotly::plotlyOutput(ns("sankey"), height = "580px")),
      shiny::tabPanel("Protein scores", DT::DTOutput(ns("candidate_table"))))))
}

mod_fraction_shift_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    output$controls <- shiny::renderUI({
      shiny::req(rv$data)
      pd <- rv$data$pheno_df; fd <- rv$data$feature_df
      shiny::tagList(
        shiny::selectInput(session$ns("treatment_col"), "Condition column", names(pd), selected = guess_column(pd, c("Treatments", "Condition"))),
        shiny::selectInput(session$ns("fraction_col"), "Fraction column", names(pd), selected = guess_column(pd, c("Fraction", "fraction"))),
        shiny::selectInput(session$ns("organelle_col"), "Localization column", feature_categorical_columns(fd), selected = get_organelle_col(fd)),
        shiny::uiOutput(session$ns("levels")))
    })
    output$levels <- shiny::renderUI({
      shiny::req(rv$data, input$treatment_col, input$fraction_col, input$organelle_col)
      cond <- unique(as.character(rv$data$pheno_df[[input$treatment_col]]))
      fr <- levels(make_ordered_fraction_factor(rv$data$pheno_df[[input$fraction_col]]))
      loc <- unique(as.character(rv$data$feature_df[[input$organelle_col]]))
      shiny::tagList(
        shiny::selectInput(session$ns("control_label"), "Control", cond, selected = cond[1]),
        shiny::selectInput(session$ns("treated_label"), "Treatment", cond, selected = cond[min(2, length(cond))]),
        shiny::selectInput(session$ns("fraction_a"), "Fraction A", fr, selected = safe_selected_col(c("3K", "3"), fr)),
        shiny::selectInput(session$ns("fraction_b"), "Fraction B", fr, selected = safe_selected_col(c("6K", "6", fr[min(2, length(fr))]), fr)),
        shiny::selectInput(session$ns("organelle"), "Organelle", loc, selected = safe_selected_col("Mitochondrion", loc)))
    })
    shiny::observeEvent(list(input$treatment_col, input$fraction_col, input$organelle_col,
      input$control_label, input$treated_label, input$fraction_a, input$fraction_b,
      input$organelle, input$markers, input$marker_file), { rv$mito_shift <- NULL }, ignoreInit = TRUE)
    shiny::observeEvent(input$run, {
      shiny::req(rv$data, input$fraction_a, input$fraction_b)
      tryCatch(shiny::withProgress(message = "Calculating fraction shifts", value = 0, {
        marker <- NULL
        if (identical(input$markers, "mouse")) {
          marker <- as.data.frame(make_mito_marker_table()); names(marker) <- c("gene", "component")
        } else if (identical(input$markers, "custom")) {
          shiny::req(input$marker_file)
          marker <- utils::read.csv(input$marker_file$datapath, stringsAsFactors = FALSE)
        }
        shiny::incProgress(0.2)
        res <- compute_fraction_shift(rv$data$exprs_norm, rv$data$pheno_df, rv$data$feature_df,
          treatment_col = input$treatment_col, fraction_col = input$fraction_col,
          control_label = input$control_label, treated_label = input$treated_label,
          fraction_a = input$fraction_a, fraction_b = input$fraction_b,
          organelle_col = input$organelle_col, organelle = input$organelle, marker_table = marker)
        res$settings$marker_selection <- input$markers
        res$marker_table <- marker
        rv$mito_shift <- res; record_settings(rv, "fraction_shift", res$settings)
        shiny::incProgress(0.8)
      }), error = notify_error)
    })
    output$component_shift <- plotly::renderPlotly({ shiny::req(rv$mito_shift); plotly::ggplotly(plot_component_shift(rv$mito_shift$shift_score)) })
    output$top_shift <- plotly::renderPlotly({ shiny::req(rv$mito_shift); plotly::ggplotly(plot_top_fraction_shift(rv$mito_shift$shift_score, input$top_n)) })
    output$sankey <- plotly::renderPlotly({ shiny::req(rv$mito_shift); plotly::ggplotly(plot_peak_transition_sankey(rv$mito_shift$peak_wide, rv$mito_shift$settings$control, rv$mito_shift$settings$treatment)) })
    output$candidate_table <- DT::renderDT({ shiny::req(rv$mito_shift); DT::datatable(rv$mito_shift$protein_scores, options = list(scrollX = TRUE, pageLength = 15)) })
  })
}
