# =============================================================================
# File: R/mod_mr_analysis.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for movement reproducibility analysis.
# =============================================================================

mod_mr_analysis_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::uiOutput(ns("controls")),
      shiny::sliderInput(ns("movement_cutoff"), "Movement cutoff", min = 0, max = 5, value = 1.30103, step = 0.001),
      shiny::sliderInput(ns("repro_cutoff"), "Reproducibility cutoff", min = -1, max = 1, value = 0.6, step = 0.05),
      shiny::checkboxInput(ns("paired_confirm"), "Replicate IDs identify matched control-treatment pairs", FALSE),
      shiny::checkboxInput(ns("center_profiles"), "Remove additive profile-level shifts for MR", TRUE),
      shiny::helpText("Use normalized log-scale or comparable profiles. Centering removes an additive change, not a multiplicative change on linear intensities."),
      shiny::checkboxInput(ns("top_hits_only"), "Use Top hits for MR plot labels and heatmap", TRUE),
      shiny::sliderInput(ns("top_n"), "Top hits", min = 10, max = 200, value = 50, step = 10),
      shiny::actionButton(ns("run"), "Run / refresh MR analysis", class = "btn-primary")
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        id = ns("mr_tabs"),
        shiny::tabPanel(
          title = "MR plot",
          plotly::plotlyOutput(ns("mr_plot"), height = "560px")
        ),
        shiny::tabPanel(
          title = "Top hits heatmap",
          plotly::plotlyOutput(ns("top_hits_heatmap"), height = "640px")
        ),
        shiny::tabPanel(
          title = "Hit fraction",
          plotly::plotlyOutput(ns("hit_fraction"), height = "560px")
        ),
        shiny::tabPanel(
          title = "MR table",
          DT::DTOutput(ns("mr_table"))
        )
      )
    )
  )
}

mod_mr_analysis_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    output$controls <- shiny::renderUI({
      shiny::req(rv$data)
      pheno <- rv$data$pheno_df
      feature <- rv$data$feature_df

      shiny::tagList(
        shiny::selectInput(session$ns("treatment_col"), "Treatment column", choices = colnames(pheno), selected = guess_column(pheno, c("Treatments", "Treatment", "Condition"))),
        shiny::selectInput(session$ns("replicate_col"), "Replicate column", choices = colnames(pheno), selected = guess_column(pheno, c("Replicate", "replicate", "BioRep"))),
        shiny::selectInput(session$ns("fraction_col"), "Fraction column", choices = colnames(pheno), selected = guess_column(pheno, c("Fraction", "fraction"))),
        shiny::uiOutput(session$ns("treatment_levels")),
        shiny::selectInput(session$ns("label_col"), "Protein label column", choices = colnames(feature), selected = safe_selected_col(c(get_gene_col(feature), "Gene.Name", "Protein.ID", "UniqueID"), colnames(feature)))
      )
    })

    output$treatment_levels <- shiny::renderUI({
      shiny::req(rv$data, input$treatment_col)
      levels <- safe_choice(rv$data$pheno_df[[input$treatment_col]])

      shiny::tagList(
        shiny::selectInput(session$ns("control_label"), "Control", choices = levels, selected = levels[1]),
        shiny::selectInput(session$ns("treated_label"), "Treatment", choices = levels, selected = levels[min(2, length(levels))])
      )
    })

    shiny::observeEvent(input$run, {
      shiny::req(rv$data, input$treatment_col, input$replicate_col, input$fraction_col, input$control_label, input$treated_label)

      if (!isTRUE(input$paired_confirm)) {
        shiny::showNotification("Confirm genuine replicate pairing before running MR.", type = "error"); return()
      }
      tryCatch({
        shiny::withProgress(message = "Running MR analysis", value = 0, {
          shiny::incProgress(0.20, detail = "Computing replicate-level movement statistics")
          result <- run_MR_analysis(
            exprs_mat = rv$data$exprs_norm,
            pheno_df = rv$data$pheno_df,
            feature_df = rv$data$feature_df,
            label_cols = unique(c("Protein.ID", "Gene.Name", input$label_col)),
            treatment_col = input$treatment_col,
            replicate_col = input$replicate_col,
            fraction_col = input$fraction_col,
            control_label = input$control_label,
            treated_label = input$treated_label,
            movement_cutoff = input$movement_cutoff,
            reproducibility_cutoff = input$repro_cutoff,
            center_profiles = input$center_profiles
          )

          rv$transition_df <- NULL; rv$transition_cache <- NULL
          rv$enrichment <- NULL; rv$enrichment_cache <- NULL
          rv$mr_result <- result
          record_settings(rv, "mr", attr(result, "settings"))
          shiny::incProgress(0.35, detail = "Preparing condition averages")
          avg_list <- make_condition_average(
            rv$data$exprs_norm,
            rv$data$pheno_df,
            treatment_col = input$treatment_col,
            fraction_col = input$fraction_col
          )
          rv$mr_cache <- list(
            avg_list = avg_list,
            ctrl_mat = avg_list[[input$control_label]],
            treat_mat = avg_list[[input$treated_label]]
          )

          shiny::incProgress(0.25, detail = "Merging MR results with annotation")
          rv$merged_df <- merge_feature_mr_transition(rv$data$feature_df, rv$mr_result, rv$transition_df)
          organelle_col <- get_organelle_col(rv$merged_df)
          rv$organelle_summary <- summarize_organelle_hits(rv$merged_df, organelle_col = organelle_col)

          shiny::incProgress(0.20, detail = "Done")
        })

        shiny::showNotification("MR analysis completed.", type = "message")
      }, error = notify_error)
    })

    shiny::observeEvent(list(input$movement_cutoff, input$repro_cutoff), {
      if (is.null(rv$mr_result)) return()
      rv$mr_result <- classify_mr_hits(rv$mr_result, input$movement_cutoff, input$repro_cutoff)
      rv$transition_df <- NULL; rv$transition_cache <- NULL
      rv$enrichment <- NULL; rv$enrichment_cache <- NULL
      rv$merged_df <- merge_feature_mr_transition(rv$data$feature_df, rv$mr_result)
      rv$organelle_summary <- summarize_organelle_hits(rv$merged_df, get_organelle_col(rv$merged_df))
      cfg <- attr(rv$mr_result, "settings") %||% list()
      cfg$movement_cutoff <- input$movement_cutoff; cfg$reproducibility_cutoff <- input$repro_cutoff
      attr(rv$mr_result, "settings") <- cfg
      record_settings(rv, "mr", cfg)
    }, ignoreInit = TRUE)

    shiny::observeEvent(list(input$treatment_col, input$replicate_col, input$fraction_col, input$control_label, input$treated_label, input$center_profiles), {
      if (!is.null(rv$mr_result)) { clear_analysis(rv) }
    }, ignoreInit = TRUE)

    output$mr_plot <- plotly::renderPlotly({
      shiny::req(rv$mr_result)
      p <- plot_MR_result(
        mr_result = rv$mr_result,
        label_col = input$label_col %||% "Gene.Name",
        m_cutoff = input$movement_cutoff,
        r_cutoff = input$repro_cutoff,
        top_n = if (isTRUE(input$top_hits_only)) input$top_n else NULL
      )
      plotly::ggplotly(p, tooltip = "text")
    })

    output$top_hits_heatmap <- plotly::renderPlotly({
      shiny::req(rv$mr_result, rv$mr_cache)
      p <- plot_delta_heatmap_gg(
        mr_result = rv$mr_result,
        ctrl_mat = rv$mr_cache$ctrl_mat,
        treat_mat = rv$mr_cache$treat_mat,
        label_col = input$label_col %||% "Gene.Name",
        top_n = input$top_n
      )
      plotly::ggplotly(p)
    })

    output$hit_fraction <- plotly::renderPlotly({
      shiny::req(rv$organelle_summary, rv$merged_df)
      organelle_col <- get_organelle_col(rv$merged_df)
      p <- plot_hit_fraction_by_organelle(rv$organelle_summary, organelle_col = organelle_col)
      plotly::ggplotly(p)
    })

    output$mr_table <- DT::renderDT({
      shiny::req(rv$mr_result, rv$data)
      tbl <- merge_feature_mr_transition(rv$data$feature_df, rv$mr_result, rv$transition_df)
      DT::datatable(tbl, filter = "top", options = list(scrollX = TRUE, pageLength = 15))
    })
  })
}

