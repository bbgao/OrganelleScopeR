# =============================================================================
# File: R/mod_profiles.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for organelle and protein profiles.
# =============================================================================

mod_profiles_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::uiOutput(ns("controls"))
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        id = ns("profile_tabs"),
        shiny::tabPanel(
          title = "Organelle profile",
          plotly::plotlyOutput(ns("org_profile"), height = "560px")
        ),
        shiny::tabPanel(
          title = "Protein profile",
          plotly::plotlyOutput(ns("protein_profile"), height = "500px")
        )
      )
    )
  )
}

mod_profiles_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    output$controls <- shiny::renderUI({
      shiny::req(rv$data)

      feature_df <- rv$data$feature_df
      active_tab <- input$profile_tabs %||% "Organelle profile"

      if (identical(active_tab, "Organelle profile")) {
        loc_cols <- feature_categorical_columns(feature_df)
        selected_loc <- safe_selected_col(c(input$organelle_col, get_organelle_col(feature_df), "final_location"), loc_cols)
        organelles <- safe_choice(feature_df[[selected_loc]])

        shiny::tagList(
          shiny::selectInput(
            inputId = session$ns("organelle_col"),
            label = "Localization column",
            choices = loc_cols,
            selected = selected_loc
          ),
          shiny::selectInput(
            inputId = session$ns("organelle"),
            label = "Organelle",
            choices = organelles,
            selected = input$organelle %||% organelles[1]
          ),
          shiny::checkboxInput(session$ns("plot_all"), "Show all proteins in organelle", TRUE),
          shiny::checkboxInput(session$ns("plot_mean"), "Show treatment mean", TRUE),
          shiny::checkboxInput(session$ns("combine_conditions"), "Show conditions on one plot", FALSE)
        )
      } else {
        gene_col <- get_gene_col(feature_df)
        shiny::tagList(
          shiny::selectInput(
            inputId = session$ns("gene_col"),
            label = "Protein label column",
            choices = colnames(feature_df),
            selected = safe_selected_col(c(input$gene_col, gene_col, "Gene.Name", "Protein.ID", "UniqueID"), colnames(feature_df))
          ),
          shiny::selectizeInput(
            inputId = session$ns("protein"),
            label = "Protein / gene",
            choices = NULL,
            selected = NULL,
            multiple = FALSE,
            options = list(
              placeholder = "Type to search protein or gene",
              maxOptions = 100
            )
          )
        )
      }
    })

    shiny::observeEvent(
      list(rv$data, input$gene_col, input$profile_tabs),
      {
        shiny::req(rv$data)
        if (!identical(input$profile_tabs %||% "Organelle profile", "Protein profile")) {
          return(NULL)
        }

        feature_df <- rv$data$feature_df
        gene_col <- input$gene_col

        if (is.null(gene_col) || !gene_col %in% colnames(feature_df)) {
          gene_col <- get_gene_col(feature_df)
        }

        genes <- if (!is.null(gene_col) && gene_col %in% colnames(feature_df)) {
          safe_choice(feature_df[[gene_col]], default = rownames(feature_df))
        } else {
          rownames(feature_df)
        }

        shiny::updateSelectizeInput(
          session = session,
          inputId = "protein",
          choices = genes,
          selected = genes[1],
          server = TRUE
        )
      },
      ignoreInit = FALSE
    )

    output$org_profile <- plotly::renderPlotly({
      shiny::req(rv$data, input$organelle, input$organelle_col)

      p <- plot_organelle_profile_gg(
        exprs_mat = rv$data$exprs_norm,
        pheno_df = rv$data$pheno_df,
        feature_df = rv$data$feature_df,
        organelle = input$organelle,
        organelle_col = input$organelle_col,
        plot_all = input$plot_all,
        plot_mean = input$plot_mean,
        combine_conditions = input$combine_conditions
      )

      plotly::ggplotly(p, tooltip = "text")
    })

    output$protein_profile <- plotly::renderPlotly({
      shiny::req(rv$data, input$protein, input$gene_col)

      p <- plot_protein_profile_gg(
        exprs_mat = rv$data$exprs_norm,
        pheno_df = rv$data$pheno_df,
        feature_df = rv$data$feature_df,
        protein = input$protein,
        protein_col = input$gene_col
      )

      plotly::ggplotly(p, tooltip = "text")
    })
  })
}

