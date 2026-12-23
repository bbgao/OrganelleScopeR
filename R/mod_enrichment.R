# =============================================================================
# File: R/mod_enrichment.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for local gene-set enrichment.
# =============================================================================

mod_enrichment_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(shiny::sidebarPanel(
    shiny::fileInput(ns("term2gene"), "Local TERM2GENE file", accept = c(".rds", ".csv", ".tsv", ".txt")),
    shiny::selectInput(ns("method"), "Method", c("ORA", "GSEA")),
    shiny::numericInput(ns("min_gs"), "Minimum measured gene-set size", 10, min = 1),
    shiny::numericInput(ns("max_gs"), "Maximum measured gene-set size", 500, min = 1),
    shiny::sliderInput(ns("padj"), "Adjusted P cutoff", 0.001, 1, 0.05, step = 0.001),
    shiny::sliderInput(ns("show_n"), "Displayed terms", 5, 50, 20),
    shiny::actionButton(ns("run"), "Run enrichment", class = "btn-primary"),
    shiny::helpText("GSEA tests enrichment at the high-movement end of M \u00d7 max(R, 0). It does not infer pathway activation or the direction of protein movement.")),
    shiny::mainPanel(shiny::tabsetPanel(
      shiny::tabPanel("Dotplot", plotly::plotlyOutput(ns("dotplot"), height = "580px")),
      shiny::tabPanel("Table", DT::DTOutput(ns("table"))))))
}

mod_enrichment_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    shiny::observeEvent(list(input$method, input$min_gs, input$max_gs, input$term2gene), {
      rv$enrichment_cache <- NULL; rv$enrichment <- NULL
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$run, {
      shiny::req(rv$mr_result, input$term2gene)
      tryCatch(shiny::withProgress(message = "Running enrichment", value = 0, {
        term2gene <- load_term2gene_file(input$term2gene$datapath, input$term2gene$name)
        shiny::incProgress(0.25)
        res <- run_local_enrichment(rv$mr_result, term2gene, input$method,
          min_gs_size = input$min_gs, max_gs_size = input$max_gs)
        res$settings$gene_set_file <- input$term2gene$name
        res$settings$gene_set_md5 <- unname(tools::md5sum(input$term2gene$datapath))
        rv$enrichment_cache <- res
        shiny::incProgress(0.75)
      }), error = notify_error)
    })
    shiny::observeEvent(list(rv$enrichment_cache, input$padj), {
      if (is.null(rv$enrichment_cache)) { rv$enrichment <- NULL; return() }
      res <- rv$enrichment_cache
      d <- res$result_df
      if (nrow(d)) d <- d[is.finite(d$p.adjust) & d$p.adjust <= input$padj & d$Count > 0, , drop = FALSE]
      res$result_df <- d; res$result <- d
      res$settings$adjusted_p_cutoff <- input$padj
      rv$enrichment <- res
      record_settings(rv, "enrichment", res$settings)
    }, ignoreNULL = FALSE)
    output$dotplot <- plotly::renderPlotly({
      shiny::req(rv$enrichment)
      shiny::validate(shiny::need(nrow(rv$enrichment$result_df) > 0, "No terms pass the cutoff."))
      plotly::ggplotly(plot_enrichment_dotplot(rv$enrichment$result_df, input$show_n))
    })
    output$table <- DT::renderDT({ shiny::req(rv$enrichment); DT::datatable(rv$enrichment$result_df,
      options = list(scrollX = TRUE, pageLength = 15), rownames = FALSE) })
  })
}
