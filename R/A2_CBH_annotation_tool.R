#######################################
## Crown Base Height Annotation Tool ##
#######################################

#' Shiny App to manually annotate CBH (and secondary CBH) on normalized
#' individual tree point clouds.

## Shiny App to click CBH ------------------------------------------------------

## Setup shiny & plotly to visualize tree point clouds and capture click events to measure CBH

# -----------------------------
# UI
# -----------------------------
ui <- fluidPage(
  titlePanel("Crown Base Height Annotation"),
  sidebarLayout(
    sidebarPanel(
      strong("Current tree:"),
      textOutput("current_tree"),
      br(),

      strong("Last clicked height (Z):"),
      textOutput("last_clicked"),
      helpText(
        "Click → 1 = CBH, 2 = Stem height (SH), 3 = SCBH, 4 = Dead branch zone height (DBZH), 5 = save & next, z = undo"
      ),
      br(),

      actionButton("save_next", "Save & next tree"),
      br(),
      br(),

      strong("Confirmed heights (Z):"),
      textOutput("selected_z"),
      hr(),

      strong("Saved results:"),
      DT::dataTableOutput("results_table"),
      hr(),

      textInput("filename", "Save file name:", value = "crown_base_heights"),
      actionButton("save_file", "Save results to file")
    ),
    mainPanel(
      plotlyOutput("tree_plot", height = "1000px")
    )
  ),

  tags$script(HTML(
    "document.addEventListener('keydown', function(e) {
  if (['1','2','3','4','5','z','Z', 'x', 'X'].includes(e.key)) {
    Shiny.setInputValue('key_press', e.key, {priority: 'event'});
  }});"
  ))
)


# -----------------------------
# Server
# -----------------------------

#' Server function for CBH annotation tool
#'
#' @param input
#' @param output
#' @param session
#'
#' @returns Shiny app that allows users to click on tree point clouds to annotate
#' CBH and SCBH, with keyboard controls for saving and undoing.
#' @export
#'
#' @examples
server <- function(input, output, session) {
  img_dir <- paste0(read_path, "cbh_annotation_images")
  if (!dir.exists(img_dir)) {
    dir.create(img_dir, recursive = TRUE)
  }

  values <- reactiveValues(
    tree_index = 1,
    last_clicked_z = NULL,
    cbh = NULL,
    sh = NULL,
    scbh = NULL,
    dbzh = NULL,
    last_confirmed = NULL,
    results = tibble(
      TreeID = character(),
      tree_height = numeric(),
      cbh = numeric(),
      sh = numeric(),
      scbh = numeric(),
      dbzh = numeric()
    )
  )

  tree_ids <- tools::file_path_sans_ext(basename(tree_files))

  # -----------------------------
  # Reactive tree data
  # -----------------------------
  #current_tree_data <- reactive({
  #  tree_list_downsampled[[values$tree_index]]@data
  #})

  current_tree_data <- reactive({
    req(tree_files)

    file <- tree_files[values$tree_index]

    las <- readLAS(file, select = "xyz") # read only needed columns

    # ---- Rough downsampling (max 50k points) ----
    max_pts <- 50000
    n <- npoints(las)

    if (n > max_pts) {
      las <- las[sample(seq_len(n), max_pts)]
    }

    #df <- as.data.frame(las)
    df <- las@data

    rm(las)
    gc()

    df
  })

  #remove _norm suffix if present
  current_tree_id <- reactive({
    gsub("\\_norm$", "", tree_ids[values$tree_index])
  })

  output$current_tree <- renderText({
    current_tree_id()
  })

  current_tree_height <- reactive({
    df <- current_tree_data()
    max(df$Z, na.rm = TRUE) - min(df$Z, na.rm = TRUE)
  })

  # -----------------------------
  # Plot
  # -----------------------------

  tree_plot_obj <- reactive({
    values$last_clicked_z
    values$cbh
    values$sh
    values$scbh
    values$dbzh
    values$tree_index

    df <- current_tree_data()

    # if ("PredSemantic" %in% colnames(df)) {
    #   color_var <- as.numeric(as.factor(df$PredSemantic))
    # } else {
    #   color_var <- df$Z
    # }

    zrange <- range(df$Z, na.rm = TRUE)
    xrange <- range(df$X, na.rm = TRUE)
    yrange2 <- range(df$Y, na.rm = TRUE)

    add_hline <- function(p, Z, color, dash, xrange_local) {
      p %>%
        add_trace(
          x = c(xrange_local[1], xrange_local[2]),
          y = c(Z, Z),
          type = "scattergl",
          mode = "lines",
          line = list(color = color, dash = dash, width = 2),
          showlegend = FALSE,
          inherit = FALSE
        )
    }

    p1 <- plot_ly(
      df,
      x = ~X,
      y = ~Z,
      type = "scattergl",
      mode = "markers",
      source = "A",
      marker = list(
        size = 2.5,
        opacity = 0.5,
        color = "rgba(60,60,60,0.55)",
        colorscale = "Viridis"
      )
    )

    if (!is.null(values$last_clicked_z)) {
      p1 <- add_hline(p1, values$last_clicked_z, "grey", "dot", xrange)
    }
    if (!is.null(values$cbh)) {
      p1 <- add_hline(p1, values$cbh, "red", "dash", xrange)
    }
    if (!is.null(values$sh)) {
      p1 <- add_hline(p1, values$sh, "orange", "dash", xrange)
    }
    if (!is.null(values$scbh)) {
      p1 <- add_hline(p1, values$scbh, "blue", "dot", xrange)
    }
    if (!is.null(values$dbzh)) {
      p1 <- add_hline(p1, values$dbzh, "purple", "dash", xrange)
    }

    p2 <- plot_ly(
      df,
      x = ~Y,
      y = ~Z,
      type = "scattergl",
      mode = "markers",
      marker = list(
        size = 2.5,
        opacity = 0.5,
        color = "rgba(60,60,60,0.55)",
        colorscale = "Viridis"
      )
    )

    if (!is.null(values$last_clicked_z)) {
      p2 <- add_hline(p2, values$last_clicked_z, "grey", "dot", yrange2)
    }
    if (!is.null(values$cbh)) {
      p2 <- add_hline(p2, values$cbh, "red", "dash", yrange2)
    }
    if (!is.null(values$sh)) {
      p2 <- add_hline(p2, values$sh, "orange", "dash", yrange2)
    }
    if (!is.null(values$scbh)) {
      p2 <- add_hline(p2, values$scbh, "blue", "dot", yrange2)
    }
    if (!is.null(values$dbzh)) {
      p2 <- add_hline(p2, values$dbzh, "purple", "dash", yrange2)
    }

    subplot(p1, p2, nrows = 1, shareY = TRUE) %>%
      layout(
        xaxis = list(title = "X (m)", range = xrange, autorange = FALSE),
        xaxis2 = list(title = "Y (m)", range = yrange2, autorange = FALSE),
        yaxis = list(
          title = "Height (Z, m)",
          range = zrange,
          autorange = FALSE
        ),
        yaxis2 = list(range = zrange, autorange = FALSE),
        uirevision = values$tree_index
      )
  })

  output$tree_plot <- renderPlotly({
    tree_plot_obj()
  })

  # -----------------------------
  # Click capture
  # -----------------------------
  observeEvent(event_data("plotly_click", source = "A"), {
    click <- event_data("plotly_click", source = "A")
    if (!is.null(click$y)) {
      values$last_clicked_z <- click$y
    }
  })

  output$last_clicked <- renderText({
    ifelse(
      is.null(values$last_clicked_z),
      "NA",
      round(values$last_clicked_z, 2)
    )
  })

  # -----------------------------
  # Keyboard controls
  # -----------------------------
  observeEvent(input$key_press, {
    # --- Confirm CBH ---
    if (input$key_press == "1" && !is.null(values$last_clicked_z)) {
      values$cbh <- values$last_clicked_z
      values$last_confirmed <- "cbh"
      values$last_clicked_z <- NULL
    }

    # --- Confirm SH ---
    if (input$key_press == "2" && !is.null(values$last_clicked_z)) {
      values$sh <- values$last_clicked_z
      values$last_confirmed <- "sh"
      values$last_clicked_z <- NULL
    }

    # --- Confirm SCBH ---
    if (input$key_press == "3" && !is.null(values$last_clicked_z)) {
      values$scbh <- values$last_clicked_z
      values$last_confirmed <- "scbh"
      values$last_clicked_z <- NULL
    }

    # --- Confirm DBZH ---
    if (input$key_press == "4" && !is.null(values$last_clicked_z)) {
      values$dbzh <- values$last_clicked_z
      values$last_confirmed <- "dbzh"
      values$last_clicked_z <- NULL
    }

    # --- Save & next tree ---
    if (input$key_press == "5") {
      values$results <- bind_rows(
        values$results,
        tibble(
          TreeID = current_tree_id(),
          tree_height = current_tree_height(),
          cbh = values$cbh,
          sh = values$sh,
          scbh = values$scbh,
          dbzh = values$dbzh
        )
      )

      # save current plot image
      html_file <- file.path(img_dir, paste0(current_tree_id(), ".html"))
      p <- plotly::plotly_build(tree_plot_obj())
      htmlwidgets::saveWidget(
        plotly::as_widget(p),
        file = html_file,
        selfcontained = FALSE
      )

      # reset values
      values$cbh <- NULL
      values$sh <- NULL
      values$scbh <- NULL
      values$dbzh <- NULL
      values$last_clicked_z <- NULL
      values$last_confirmed <- NULL

      # move to next tree
      if (values$tree_index < length(tree_files)) {
        values$tree_index <- values$tree_index + 1
      }

      gc()
    }

    # --- Previous tree (re-open last saved tree) ---
    if (tolower(input$key_press) == "x") {
      if (values$tree_index > 1) {
        prev_index <- values$tree_index - 1
        prev_id <- gsub("\\_norm$", "", tree_ids[prev_index])

        # if that previous tree is already in results, load its last saved values and remove that row
        idx <- which(values$results$TreeID == prev_id)

        if (length(idx) > 0) {
          last_idx <- tail(idx, 1)
          last_row <- values$results[last_idx, ]

          values$cbh <- last_row$cbh
          values$sh <- last_row$sh
          values$scbh <- last_row$scbh
          values$dbzh <- last_row$dbzh

          values$results <- values$results[-last_idx, ]
        } else {
          values$cbh <- NULL
          values$sh <- NULL
          values$scbh <- NULL
          values$dbzh <- NULL
        }

        values$tree_index <- prev_index
        values$last_clicked_z <- NULL
        values$last_confirmed <- NULL
      }
    }

    # --- Undo ---
    if (tolower(input$key_press) == "z") {
      if (values$last_confirmed == "cbh") {
        values$cbh <- NULL
      }
      if (values$last_confirmed == "sh") {
        values$sh <- NULL
      }
      if (values$last_confirmed == "scbh") {
        values$scbh <- NULL
      }
      if (values$last_confirmed == "dbzh") {
        values$dbzh <- NULL
      }
      values$last_confirmed <- NULL
    }
  })

  # -----------------------------
  # Outputs
  # -----------------------------
  output$selected_z <- renderText({
    paste0(
      "CBH: ",
      ifelse(
        is.null(values$cbh) || is.na(values$cbh),
        "NA",
        round(values$cbh, 2)
      ),
      " | SH: ",
      ifelse(is.null(values$sh) || is.na(values$sh), "NA", round(values$sh, 2)),
      " | SCBH: ",
      ifelse(
        is.null(values$scbh) || is.na(values$scbh),
        "NA",
        round(values$scbh, 2)
      ),
      " | DBZH: ",
      ifelse(
        is.null(values$dbzh) || is.na(values$dbzh),
        "NA",
        round(values$dbzh, 2)
      )
    )
  })

  output$results_table <- DT::renderDataTable(
    {
      values$results %>%
        dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2)))
    },
    options = list(
      scrollX = TRUE,
      autoWidth = TRUE,
      pageLength = 8,
      dom = "t"
    )
  )

  observeEvent(input$save_next, {
    req(values$cbh)

    values$results <- bind_rows(
      values$results,
      tibble(
        TreeID = current_tree_id(),
        tree_height = round(current_tree_height(), 2),
        cbh = round(values$cbh, 2),
        sh = round(values$sh, 2),
        scbh = round(values$scbh, 2),
        dbzh = round(values$dbzh, 2)
      )
    )

    # save HTML snapshot
    html_file <- file.path(img_dir, paste0(current_tree_id(), ".html"))
    p <- plotly::plotly_build(tree_plot_obj())
    htmlwidgets::saveWidget(
      plotly::as_widget(p),
      file = html_file,
      selfcontained = TRUE
    )

    values$cbh <- NULL
    values$sh <- NULL
    values$scbh <- NULL
    values$dbzh <- NULL
    values$last_clicked_z <- NULL
    values$last_confirmed <- NULL

    if (values$tree_index < length(tree_list_downsampled)) {
      values$tree_index <- values$tree_index + 1
    }
  })

  observeEvent(input$save_file, {
    to_save <- values$results %>%
      dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2)))

    filename <- paste0(read_path, "/", input$filename, ".csv")
    write.csv(to_save, filename, row.names = FALSE)
    showNotification(paste("Results saved to", filename))
  })
}


## quick html shot review app

ui2 <- fluidPage(
  tags$h4("HTML Snapshot Reviewer"),
  tags$p("Use ← and → to switch snapshots"),
  textOutput("fname"),
  uiOutput("viewer_ui"),
  tags$script(HTML(
    "
    document.addEventListener('keydown', function(e) {
      if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') {
        Shiny.setInputValue('key_press', e.key, {priority: 'event'});
        e.preventDefault();
      }
    });
  "
  ))
)

server2 <- function(input, output, session) {
  rv <- reactiveValues(i = 1)

  observeEvent(input$key_press, {
    if (input$key_press == "ArrowRight" && rv$i < length(html_files)) {
      rv$i <- rv$i + 1
    }
    if (input$key_press == "ArrowLeft" && rv$i > 1) rv$i <- rv$i - 1
  })

  output$fname <- renderText({
    if (length(html_files) == 0) {
      return("No HTML files found.")
    }
    paste0("[", rv$i, "/", length(html_files), "] ", html_files[rv$i])
  })

  output$viewer_ui <- renderUI({
    if (length(html_files) == 0) {
      return(tags$div("No HTML files found."))
    }

    # add a cache-buster so iframe reliably reloads when index changes
    src <- paste0(
      "/snaps/",
      URLencode(html_files[rv$i], reserved = TRUE),
      "?v=",
      as.integer(Sys.time())
    )

    tags$iframe(
      src = src,
      style = "width:100%; height:90vh; border:1px solid #ccc;"
    )
  })
}
