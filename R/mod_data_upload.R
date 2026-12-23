# =============================================================================
# File: R/mod_data_upload.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for uploading and validating input data.
# =============================================================================

mod_data_upload_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::fileInput(
        inputId = ns("rdata"),
        label = "Upload OrganelleScopeR RData or RDS bundle",
        accept = c(".RData", ".rda", ".rds")
      ),
      shiny::selectInput(ns("species"), "Species for optional annotation", c("mouse", "human", "rat", "other")),
      shiny::selectInput(ns("profile_scaling"), "xOmics profile scaling", c("Preserve supplied values" = "none", "Row z-score" = "row_zscore")),
      shiny::actionButton(ns("load"), "Load data", class = "btn-primary"),
      shiny::actionButton(ns("demo"), "Load synthetic example"),
      shiny::hr(),
      shiny::helpText("Required objects: exprs_norm, pheno_df, feature_df OR data_results and data_wide."),
      shiny::helpText("For xOmics input, supply MetaData or name samples Condition_R1_Ffraction. MR requires genuinely matched replicate IDs. Prepared input values are preserved."),
      shiny::uiOutput(ns("load_status"))
    ),
    shiny::mainPanel(
      shiny::tabsetPanel(
        id = ns("data_tabs"),
        shiny::tabPanel("Dataset summary", DT::DTOutput(ns("summary"))),
        shiny::tabPanel("Object validation", shiny::verbatimTextOutput(ns("validation"))),
        shiny::tabPanel("Sample metadata", DT::DTOutput(ns("pheno_preview"))),
        shiny::tabPanel("Feature metadata", DT::DTOutput(ns("feature_preview")))
      )
    )
  )
}

mod_data_upload_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    rv_local <- shiny::reactiveValues(status = "No data loaded yet.")

    output$load_status <- shiny::renderUI({
      shiny::tags$div(
        class = "alert alert-info",
        shiny::icon("circle-info"),
        shiny::span(" ", rv_local$status)
      )
    })

    shiny::observeEvent(input$load, {
      shiny::req(input$rdata)

      tryCatch({
        shiny::withProgress(message = "Loading and validating data", value = 0, {
          rv_local$status <- "Loading RData file..."
          shiny::incProgress(0.20, detail = "Reading objects")
          objects <- if (grepl("\\.rds$", input$rdata$name, ignore.case = TRUE)) readRDS(input$rdata$datapath) else load_rdata_objects(input$rdata$datapath)
          objects$profile_scaling <- input$profile_scaling

          rv_local$status <- "Validating required objects..."
          shiny::incProgress(0.20, detail = "Checking object names")
          validation <- validate_organelle_objects(objects)

          if (!validation$ok) {
            stop("Missing required object set. Provide exprs_norm + pheno_df + feature_df OR data_results + data_wide.", call. = FALSE)
          }

          rv_local$status <- "Preparing app data bundle..."
          shiny::incProgress(0.35, detail = "Normalizing and aligning tables")
          bundle <- as_organelle_bundle(objects, species = input$species)
          bundle$provenance$source_file <- input$rdata$name
          bundle$provenance$source_md5 <- unname(tools::md5sum(input$rdata$datapath))
          clear_analysis(rv)
          rv$data <- bundle

          shiny::incProgress(0.10, detail = "Done")
          rv_local$status <- paste0(
            "Loaded ", nrow(rv$data$feature_df), " proteins and ",
            nrow(rv$data$pheno_df), " samples. Mode: ", rv$data$mode, "."
          )
        })

        shiny::showNotification("Data loaded successfully.", type = "message")
      }, error = function(e) {
        rv_local$status <- paste("Load failed:", conditionMessage(e))
        notify_error(e)
      })
    })

    shiny::observeEvent(input$demo, {
      clear_analysis(rv)
      rv$data <- load_example_data()
      rv_local$status <- "Synthetic example loaded: 240 proteins, 36 samples. These are simulated data."
    })

    output$summary <- DT::renderDT({
      shiny::req(rv$data)
      DT::datatable(
        bundle_summary(rv$data),
        rownames = FALSE,
        options = list(dom = "t")
      )
    })

    output$validation <- shiny::renderPrint({
      if (is.null(rv$data)) {
        cat("No data loaded yet.\n")
        cat("Accepted input A: exprs_norm, pheno_df, feature_df\n")
        cat("Accepted input B: data_results, data_wide; MetaData is used if available.\n")
      } else {
        cat("Loaded mode:", rv$data$mode, "\n")
        cat("Loaded objects:\n")
        print(names(rv$data$objects))
      }
    })

    output$pheno_preview <- DT::renderDT({
      shiny::req(rv$data)
      DT::datatable(
        utils::head(rv$data$pheno_df, 50),
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$feature_preview <- DT::renderDT({
      shiny::req(rv$data)
      DT::datatable(
        utils::head(rv$data$feature_df, 50),
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
  })
}

