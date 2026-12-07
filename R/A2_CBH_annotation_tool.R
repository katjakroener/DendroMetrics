#######################################
## Crown Base Height Annotation Tool ##
#######################################

#' Shiny App to manually annotate CBH (and secondary CBH) on normalized
#' individual tree point clouds.

# methods description draft
#Crown base height, secondary crown base height, stem height, and the height of the lowest dead branch (for conifers) were manually annotated for all sample trees and their proximity neighbours. The primary crown base height was defined as the lowest point of the primary live crown and used to extract crown points as points above this height for the computation of all further crown-related space exploration metrics. Similarly, the secondary crown base height was defined as the lowest point of the secondary live crown. For trees with a secondary crown of relevant size, the secondary crown base height was used to extract crown points. Stem height was defined for broadleaved trees as the height of the first stem bifurcation, or, alternatively, as the height at which the diameter of the primary branches reached approximately one third of the stem diameter or the stem diameter fell below approximately 7 cm. For conifers, the latter criterion was generally applicable, but stem height was not used in subsequent analyses because within-crown point cloud quality was insufficient in most cases.

## Shiny App to click CBH ------------------------------------------------------

## Setup shiny & plotly to visualize tree point clouds and capture click events to measure CBH

# -----------------------------
# UI
# -----------------------------
run_cbh_annotation <- function(read_path, tree_files, overwrite = FALSE) {
  if (!length(tree_files) || any(!file.exists(tree_files))) {
    stop("Provide existing normalized tree files.")
  }
  tree_files <- normalizePath(tree_files, winslash = "/", mustWork = TRUE)
  ids <- sub("_norm$", "", tools::file_path_sans_ext(basename(tree_files)))
  if (anyDuplicated(ids)) {
    stop("Duplicate annotation tree IDs.")
  }
  img_dir <- file.path(read_path, "cbh_annotation_images")
  targets <- c(
    file.path(read_path, "crown_base_heights.csv"),
    file.path(img_dir, paste0(ids, ".html"))
  )
  if (!overwrite && any(file.exists(targets))) {
    stop(
      "Annotation output already exists; use a fresh working copy or explicitly set overwrite = TRUE."
    )
  }
  ui <- shiny::fluidPage(
    shiny::titlePanel("Crown Base Height Annotation"),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        shiny::strong("Current tree:"),
        shiny::textOutput("current_tree"),
        shiny::br(),

        shiny::strong("Last clicked height (Z):"),
        shiny::textOutput("last_clicked"),
        shiny::helpText(
          "Click → 1 = CBH, 2 = Stem height (SH), 3 = SCBH, 4 = Dead branch zone height (DBZH), 5 = save & next, z = undo"
        ),
        shiny::br(),

        shiny::actionButton("save_next", "Save & next tree"),
        shiny::br(),
        shiny::br(),

        shiny::strong("Confirmed heights (Z):"),
        shiny::textOutput("selected_z"),
        shiny::hr(),

        shiny::strong("Saved results:"),
        DT::dataTableOutput("results_table"),
        shiny::hr(),

        shiny::textInput(
          "filename",
          "Save file name:",
          value = "crown_base_heights"
        ),
        shiny::actionButton("save_file", "Save results to file")
      ),
      shiny::mainPanel(
        plotly::plotlyOutput("tree_plot", height = "1000px")
      )
    ),

    shiny::tags$script(shiny::HTML(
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
    img_dir <- file.path(read_path, "cbh_annotation_images")
    if (!dir.exists(img_dir)) {
      dir.create(img_dir, recursive = TRUE)
    }

    values <- shiny::reactiveValues(
      tree_index = 1,
      session_snapshots = character(),
      session_csv = character(),
      last_clicked_z = NULL,
      cbh = NULL,
      sh = NULL,
      scbh = NULL,
      dbzh = NULL,
      last_confirmed = NULL,
      results = tibble::tibble(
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
    #current_tree_data <- shiny::reactive({
    #  tree_files[[values$tree_index]]@data
    #})

    current_tree_data <- shiny::reactive({
      shiny::req(tree_files)

      file <- tree_files[values$tree_index]

      las <- lidR::readLAS(file, select = "xyz") # read only needed columns

      # ---- Rough downsampling (max 50k points) ----
      max_pts <- 50000
      n <- lidR::npoints(las)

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
    current_tree_id <- shiny::reactive({
      gsub("\\_norm$", "", tree_ids[values$tree_index])
    })

    output$current_tree <- shiny::renderText({
      current_tree_id()
    })

    current_tree_height <- shiny::reactive({
      df <- current_tree_data()
      max(df$Z, na.rm = TRUE) - min(df$Z, na.rm = TRUE)
    })

    # -----------------------------
    # Plot
    # -----------------------------

    tree_plot_obj <- shiny::reactive({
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
        plotly::add_trace(
          p,
          x = c(xrange_local[1], xrange_local[2]),
          y = c(Z, Z),
          type = "scattergl",
          mode = "lines",
          line = list(color = color, dash = dash, width = 2),
          showlegend = FALSE,
          inherit = FALSE
        )
      }

      p1 <- plotly::plot_ly(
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

      p2 <- plotly::plot_ly(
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

      plotly::layout(
        plotly::subplot(p1, p2, nrows = 1, shareY = TRUE),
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

    output$tree_plot <- plotly::renderPlotly({
      tree_plot_obj()
    })

    # -----------------------------
    # Click capture
    # -----------------------------
    shiny::observeEvent(plotly::event_data("plotly_click", source = "A"), {
      click <- plotly::event_data("plotly_click", source = "A")
      if (!is.null(click$y)) {
        values$last_clicked_z <- click$y
      }
    })

    output$last_clicked <- shiny::renderText({
      ifelse(
        is.null(values$last_clicked_z),
        "NA",
        round(values$last_clicked_z, 2)
      )
    })

    # -----------------------------
    # Keyboard controls
    # -----------------------------
    shiny::observeEvent(input$key_press, {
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
        if (current_tree_id() %in% values$results$TreeID) {
          shiny::showNotification("Tree already saved", type = "warning")
          return()
        }
        if (
          !overwrite &&
            !current_tree_id() %in% values$session_snapshots &&
            file.exists(file.path(img_dir, paste0(current_tree_id(), ".html")))
        ) {
          shiny::showNotification(
            "Snapshot exists; not overwritten",
            type = "error"
          )
          return()
        }
        values$results <- dplyr::bind_rows(
          values$results,
          tibble::tibble(
            TreeID = current_tree_id(),
            tree_height = current_tree_height(),
            cbh = if (is.null(values$cbh)) NA_real_ else values$cbh,
            sh = if (is.null(values$sh)) NA_real_ else values$sh,
            scbh = if (is.null(values$scbh)) NA_real_ else values$scbh,
            dbzh = if (is.null(values$dbzh)) NA_real_ else values$dbzh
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
        values$session_snapshots <- unique(c(
          values$session_snapshots,
          current_tree_id()
        ))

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
        if (identical(values$last_confirmed, "cbh")) {
          values$cbh <- NULL
        }
        if (identical(values$last_confirmed, "sh")) {
          values$sh <- NULL
        }
        if (identical(values$last_confirmed, "scbh")) {
          values$scbh <- NULL
        }
        if (identical(values$last_confirmed, "dbzh")) {
          values$dbzh <- NULL
        }
        values$last_confirmed <- NULL
      }
    })

    # -----------------------------
    # Outputs
    # -----------------------------
    output$selected_z <- shiny::renderText({
      paste0(
        "CBH: ",
        ifelse(
          is.null(values$cbh) || is.na(values$cbh),
          "NA",
          round(values$cbh, 2)
        ),
        " | SH: ",
        ifelse(
          is.null(values$sh) || is.na(values$sh),
          "NA",
          round(values$sh, 2)
        ),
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
        values$results |>
          dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ round(.x, 2)))
      },
      options = list(
        scrollX = TRUE,
        autoWidth = TRUE,
        pageLength = 8,
        dom = "t"
      )
    )

    shiny::observeEvent(input$save_next, {
      shiny::req(values$cbh)
      if (current_tree_id() %in% values$results$TreeID) {
        shiny::showNotification("Tree already saved", type = "warning")
        return()
      }
      if (
        !overwrite &&
          !current_tree_id() %in% values$session_snapshots &&
          file.exists(file.path(img_dir, paste0(current_tree_id(), ".html")))
      ) {
        shiny::showNotification(
          "Snapshot exists; not overwritten",
          type = "error"
        )
        return()
      }

      values$results <- dplyr::bind_rows(
        values$results,
        tibble::tibble(
          TreeID = current_tree_id(),
          tree_height = round(current_tree_height(), 2),
          cbh = round(values$cbh, 2),
          sh = if (is.null(values$sh)) NA_real_ else round(values$sh, 2),
          scbh = if (is.null(values$scbh)) NA_real_ else round(values$scbh, 2),
          dbzh = if (is.null(values$dbzh)) NA_real_ else round(values$dbzh, 2)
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
      values$session_snapshots <- unique(c(
        values$session_snapshots,
        current_tree_id()
      ))

      values$cbh <- NULL
      values$sh <- NULL
      values$scbh <- NULL
      values$dbzh <- NULL
      values$last_clicked_z <- NULL
      values$last_confirmed <- NULL

      if (values$tree_index < length(tree_files)) {
        values$tree_index <- values$tree_index + 1
      }
    })

    shiny::observeEvent(input$save_file, {
      to_save <- values$results |>
        dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ round(.x, 2)))

      if (!grepl("^[A-Za-z0-9_-]+$", input$filename)) {
        shiny::showNotification("Invalid filename", type = "error")
        return()
      }
      filename <- file.path(read_path, paste0(input$filename, ".csv"))
      if (
        !overwrite && !filename %in% values$session_csv && file.exists(filename)
      ) {
        shiny::showNotification("File exists; not overwritten", type = "error")
        return()
      }
      write.csv(to_save, filename, row.names = FALSE)
      values$session_csv <- unique(c(values$session_csv, filename))
      shiny::showNotification(paste("Results saved to", filename))
    })
  }

  shiny::shinyApp(ui, server)
}

## quick html shot review app

review_cbh_snapshots <- function(read_path) {
  snap_dir <- normalizePath(
    file.path(read_path, "cbh_annotation_images"),
    mustWork = TRUE
  )
  html_files <- sort(list.files(snap_dir, pattern = "\\.html$"))
  if (!length(html_files)) {
    stop("No CBH HTML snapshots found.")
  }
  shiny::addResourcePath("cbh_snaps", snap_dir)

  ui2 <- shiny::fluidPage(
    shiny::tags$h4("HTML Snapshot Reviewer"),
    shiny::tags$p("Use ← and → to switch snapshots"),
    shiny::textOutput("fname"),
    uiOutput("viewer_ui"),
    shiny::tags$script(shiny::HTML(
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
    rv <- shiny::reactiveValues(i = 1)

    shiny::observeEvent(input$key_press, {
      if (input$key_press == "ArrowRight" && rv$i < length(html_files)) {
        rv$i <- rv$i + 1
      }
      if (input$key_press == "ArrowLeft" && rv$i > 1) rv$i <- rv$i - 1
    })

    output$fname <- shiny::renderText({
      if (length(html_files) == 0) {
        return("No HTML files found.")
      }
      paste0("[", rv$i, "/", length(html_files), "] ", html_files[rv$i])
    })

    output$viewer_ui <- shiny::renderUI({
      if (length(html_files) == 0) {
        return(shiny::tags$div("No HTML files found."))
      }

      # add a cache-buster so iframe reliably reloads when index changes
      src <- paste0(
        "/cbh_snaps/",
        URLencode(html_files[rv$i], reserved = TRUE),
        "?v=",
        as.integer(Sys.time())
      )

      shiny::tags$iframe(
        src = src,
        style = "width:100%; height:90vh; border:1px solid #ccc;"
      )
    })
  }

  shiny::shinyApp(ui2, server2)
}
