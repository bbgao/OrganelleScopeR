# =============================================================================
# File: R/mod_protein_lookup.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for protein exploration and lookup.
# =============================================================================

mod_protein_explorer_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::uiOutput(ns("controls"))
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        id = ns("protein_tabs"),
        shiny::tabPanel(
          title = "Profile",
          plotly::plotlyOutput(ns("profile"), height = "520px")
        ),
        shiny::tabPanel(
          title = "Marker list profile",
          shiny::plotOutput(ns("marker_profiles"), height = "620px"),
          shiny::verbatimTextOutput(ns("marker_status"))
        ),
        shiny::tabPanel(
          title = "Protein metadata",
          DT::DTOutput(ns("meta"))
        ),
        shiny::tabPanel(
          title = "MR / transition statistics",
          DT::DTOutput(ns("stats"))
        )
      )
    )
  )
}

make_protein_profile_plot_for_explorer <- function(exprs_mat,
                                                   pheno_df,
                                                   feature_df,
                                                   protein,
                                                   protein_col = "UniqueID",
                                                   treatment_col = "Treatments",
                                                   fraction_col = "Fraction") {
  plot_protein_profile_gg(
    exprs_mat = exprs_mat,
    pheno_df = pheno_df,
    feature_df = feature_df,
    protein = protein,
    protein_col = protein_col,
    treatment_col = treatment_col,
    fraction_col = fraction_col
  )
}

mod_protein_explorer_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    output$controls <- shiny::renderUI({
      shiny::req(rv$data)

      feature <- rv$data$feature_df
      pheno <- rv$data$pheno_df
      gene_col <- get_gene_col(feature)
      active_tab <- input$protein_tabs %||% "Profile"

      base_controls <- shiny::tagList(
        shiny::selectInput(
          inputId = session$ns("label_col"),
          label = "Search label column",
          choices = colnames(feature),
          selected = safe_selected_col(c(input$label_col, gene_col, "Gene.Name", "Protein.ID", "UniqueID"), colnames(feature))
        )
      )

      if (identical(active_tab, "Marker list profile")) {
        shiny::tagList(
          base_controls,
          shiny::textAreaInput(
            inputId = session$ns("marker_text"),
            label = "Paste gene symbols / protein IDs",
            value = paste(head(feature$UniqueID, 6), collapse = "\n"),
            rows = 8,
            placeholder = "Paste one gene per line, or comma/space separated"
          ),
          shiny::textInput(session$ns("organelle_name"), "Plot title organelle name", value = "Selected"),
          shiny::selectInput(session$ns("treatment_col"), "Treatment column", choices = colnames(pheno), selected = guess_column(pheno, c("Treatments", "Treatment", "Condition"))),
          shiny::selectInput(session$ns("fraction_col"), "Fraction column", choices = colnames(pheno), selected = guess_column(pheno, c("Fraction", "fraction"))),
          shiny::checkboxInput(session$ns("marker_replicates"), "Show replicate lines", FALSE),
          shiny::checkboxInput(session$ns("marker_mean"), "Show treatment mean", TRUE)
        )
      } else {
        shiny::tagList(
          base_controls,
          shiny::selectizeInput(
            inputId = session$ns("protein"),
            label = "Gene / protein",
            choices = NULL,
            selected = NULL,
            multiple = FALSE,
            options = list(
              placeholder = "Type to search gene, protein ID, or UniqueID",
              maxOptions = 100
            )
          )
        )
      }
    })

    shiny::observeEvent(
      list(rv$data, input$label_col, input$protein_tabs),
      {
        shiny::req(rv$data)
        if (identical(input$protein_tabs %||% "Profile", "Marker list profile")) {
          return(NULL)
        }

        feature <- rv$data$feature_df
        gene_col <- get_gene_col(feature)
        protein_col <- get_protein_col(feature)

        search_col <- input$label_col
        if (is.null(search_col) || !search_col %in% colnames(feature)) {
          search_col <- gene_col
        }

        choice_parts <- list(rownames(feature))

        if (!is.null(search_col) && search_col %in% colnames(feature)) {
          choice_parts <- c(choice_parts, list(as.character(feature[[search_col]])))
        }

        if (!is.null(gene_col) && gene_col %in% colnames(feature)) {
          choice_parts <- c(choice_parts, list(as.character(feature[[gene_col]])))
        }

        if (!is.null(protein_col) && protein_col %in% colnames(feature)) {
          choice_parts <- c(choice_parts, list(as.character(feature[[protein_col]])))
        }

        choices <- unique(unlist(choice_parts, use.names = FALSE))
        choices <- choices[!is.na(choices) & choices != ""]

        shiny::updateSelectizeInput(
          session = session,
          inputId = "protein",
          choices = choices,
          selected = choices[1],
          server = TRUE
        )
      },
      ignoreInit = FALSE
    )

    selected_unique_id <- shiny::reactive({
      shiny::req(rv$data, input$protein)

      feature <- rv$data$feature_df
      query <- as.character(input$protein)

      if (query %in% rownames(feature)) {
        return(query)
      }

      hit_matrix <- apply(
        feature,
        1,
        function(row) query %in% as.character(row)
      )

      hits <- rownames(feature)[hit_matrix]

      shiny::validate(
        shiny::need(length(hits) > 0, "Protein not found in feature table.")
      )

      shiny::validate(shiny::need(length(hits) == 1, "This label matches multiple proteins. Select a UniqueID."))
      hits[1]
    })

    output$meta <- DT::renderDT({
      shiny::req(selected_unique_id())
      uid <- selected_unique_id()
      tbl <- rv$data$feature_df[uid, , drop = FALSE]

      DT::datatable(
        t(tbl),
        colnames = c("Value"),
        options = list(dom = "t", scrollX = TRUE)
      )
    })

    output$stats <- DT::renderDT({
      shiny::req(selected_unique_id())
      uid <- selected_unique_id()
      parts <- list()

      if (!is.null(rv$mr_result)) {
        parts$MR <- dplyr::filter(rv$mr_result, .data$UniqueID == uid)
      }

      if (!is.null(rv$transition_df)) {
        parts$Transition <- dplyr::filter(rv$transition_df, .data$UniqueID == uid)
      }

      tbl <- if (length(parts) == 0) {
        data.frame(Message = "Run MR or transition analysis to populate this table.")
      } else {
        dplyr::bind_cols(parts)
      }

      DT::datatable(tbl, options = list(dom = "t", scrollX = TRUE))
    })

    output$profile <- plotly::renderPlotly({
      shiny::req(rv$data, selected_unique_id())
      uid <- selected_unique_id()

      p <- make_protein_profile_plot_for_explorer(
        exprs_mat = rv$data$exprs_norm,
        pheno_df = rv$data$pheno_df,
        feature_df = rv$data$feature_df,
        protein = uid,
        protein_col = "UniqueID"
      )

      plotly::ggplotly(p, tooltip = "text")
    })

    marker_result <- shiny::reactiveVal(NULL)

    output$marker_profiles <- shiny::renderPlot({
      shiny::req(rv$data)
      markers <- parse_marker_text(input$marker_text)
      shiny::validate(shiny::need(length(markers) > 0, "Paste at least one gene symbol or protein ID."))

      res <- plotOrganelle_marker_profiles(
        exprs_mat = rv$data$exprs_norm,
        feature_df = rv$data$feature_df,
        pheno_df = rv$data$pheno_df,
        markers = markers,
        organelle_name = input$organelle_name %||% "Selected",
        protein_col = input$label_col %||% "Gene.Name",
        treatment_col = input$treatment_col %||% "Treatments",
        fraction_col = input$fraction_col %||% "Fraction",
        plot_replicates = isTRUE(input$marker_replicates),
        plot_mean = isTRUE(input$marker_mean),
        ylim_quantile = 0.98,
        legend_cex = 0.75
      )
      marker_result(res)
    })

    output$marker_status <- shiny::renderPrint({
      res <- marker_result()
      if (is.null(res)) {
        cat("No marker-list plot rendered yet.\n")
      } else {
        if (length(res$found_markers) == 0) {
          cat("No pasted markers were found in the current feature table / expression matrix.\n")
        } else {
          cat("Found markers:\n")
          print(res$found_markers)
          if (!is.null(res$found_labels)) {
            cat("\nPlot labels used:\n")
            print(res$found_labels)
          }
        }
        if (length(res$missing_markers) > 0) {
          cat("\nMarkers not found:\n")
          print(res$missing_markers)
        }
      }
    })
  })
}

