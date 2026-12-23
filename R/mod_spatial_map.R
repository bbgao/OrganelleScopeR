# =============================================================================
# File: R/mod_spatial_map.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for spatial proteomics maps.
# =============================================================================

mod_spatial_map_ui <- function(id) {
  ns <- shiny::NS(id)
  
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::uiOutput(ns("controls")),
      
      shiny::selectInput(
        ns("method"),
        "Dimensionality reduction",
        choices = c("PCA", "UMAP", "T-SNE", "MDS", "LDA"),
        selected = "PCA"
      ),
      
      shiny::checkboxInput(
        ns("separate_plots"),
        "Show condition intensity on shared coordinates",
        value = FALSE
      ),
      
      shiny::checkboxInput(
        ns("show_vectors"),
        "Show organelle labels",
        value = TRUE
      ),
      
      shiny::checkboxInput(
        ns("use_alpha"),
        "Scale transparency by mean supplied value",
        value = TRUE
      ),
      
      shiny::checkboxInput(
        ns("use_size"),
        "Scale point size by condition intensity",
        value = TRUE
      ),
      shiny::numericInput(
  ns("alpha_min"),
  "Minimum alpha",
  value = 0.05,
  min = 0,
  max = 1,
  step = 0.01
),

shiny::numericInput(
  ns("alpha_max"),
  "Maximum alpha",
  value = 0.85,
  min = 0,
  max = 1,
  step = 0.01
),

shiny::numericInput(
  ns("cex_min"),
  "Minimum point size",
  value = 1.0,
  min = 0,
  max = 20,
  step = 0.1
),

shiny::numericInput(
  ns("cex_max"),
  "Maximum point size",
  value = 3.0,
  min = 0,
  max = 30,
  step = 0.1
),

shiny::numericInput(
  ns("point_size"),
  "Fixed point size",
  value = 1.6,
  min = 0,
  max = 20,
  step = 0.1
),
      shiny::actionButton(
        ns("draw"),
        "Draw map",
        class = "btn-primary"
      )
    ),
    
    shiny::mainPanel(
      plotly::plotlyOutput(
        ns("map"),
        height = "760px"
      )
    )
  )
}

mod_spatial_map_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    
    output$controls <- shiny::renderUI({
      shiny::req(rv$data)
      
      feature_df <- rv$data$feature_df
      cols <- feature_categorical_columns(feature_df)
      
      organelle_col <- safe_selected_col(
        c(get_organelle_col(feature_df), "final_location"),
        cols
      )
      
      organelles <- safe_choice(feature_df[[organelle_col]])
      
      shiny::tagList(
        shiny::selectInput(
          session$ns("organelle_col"),
          "Color by",
          choices = cols,
          selected = organelle_col
        ),
        
        shiny::selectizeInput(
          session$ns("highlight"),
          "Highlight organelles",
          choices = organelles,
          selected = organelles[seq_len(min(8, length(organelles)))],
          multiple = TRUE,
          options = list(
            plugins = list("remove_button")
          )
        ),
        
        shiny::helpText(
          "Condition panels share identical coordinates; size and transparency reflect mean supplied values. LDA uses localization labels and is not independent validation."
        )
      )
    })
    
    
    shiny::observeEvent(input$organelle_col, {
      shiny::req(rv$data, input$organelle_col)
      
      organelles <- safe_choice(rv$data$feature_df[[input$organelle_col]])
      
      shiny::updateSelectizeInput(
        session = session,
        inputId = "highlight",
        choices = organelles,
        selected = organelles[seq_len(min(8, length(organelles)))],
        server = TRUE
      )
    }, ignoreInit = TRUE)
    
    
    map_plot <- shiny::eventReactive(list(input$draw, rv$data), {
      shiny::req(rv$data, input$organelle_col)
      
      shiny::withProgress(
        message = "Running dimensionality reduction",
        value = 0,
        {
          
          shiny::incProgress(
            amount = 0.20,
            detail = paste("Preparing", input$method, "input matrix")
          )
          
          alpha_min <- min(input$alpha_min, input$alpha_max)
alpha_max <- max(input$alpha_min, input$alpha_max)

cex_min <- min(input$cex_min, input$cex_max)
cex_max <- max(input$cex_min, input$cex_max)

p <- plot_spatial_map_condition_gg(
  exprs_mat = rv$data$exprs_norm,
  pheno_df = rv$data$pheno_df,
  feature_df = rv$data$feature_df,
  organelle_col = input$organelle_col,
  method = input$method,
  highlight_organelles = input$highlight,
  show_vectors = input$show_vectors,
  separate_plots = input$separate_plots,
  use_alpha = input$use_alpha,
  use_size = input$use_size,
  alpha_min = alpha_min,
  alpha_max = alpha_max,
  cex_min = cex_min,
  cex_max = cex_max,
  point_size = input$point_size
)

          shiny::incProgress(
            amount = 0.80,
            detail = "Rendering map"
          )
          
          p
        }
      )
    }, ignoreInit = FALSE)
    
    
    output$map <- plotly::renderPlotly({
      p <- map_plot()
      
      plotly::ggplotly(
        p,
  tooltip = c("x", "y", "colour")
      ) |>
        plotly::layout(
          legend = list(
            orientation = "v"
          )
        )
    })
  })
}

