###################################
## Crown metrics master function ##
###################################

#load functions
source("R/B0_crown_ratios.R")
source("R/B1_crown_centroid.R")
source("R/B2_crown_volume.R")
source("R/B3_crown_compactness_roughness.R")
source("R/B4_shape_orientation.R")
source("R/B5_sinuosity.R")


## Save step wrapper ------------------------------------------------------------

safe_step <- function(
  step_name,
  step_fun,
  state,
  save_path_intermediate,
  step_index,
  verbose = TRUE,
  save_intermediate = TRUE
) {
  if (verbose) {
    message(sprintf("---- [%02d] %s ----", step_index, step_name))
  }

  result <- tryCatch(
    {
      step_fun(state)
    },
    error = function(e) {
      msg <- paste(Sys.time(), "-", step_name, "-", e$message)
      message("ERROR: ", msg)

      write(
        msg,
        file = file.path(save_path_intermediate, "error_log.txt"),
        append = TRUE
      )

      return(NULL)
    }
  )

  if (is.null(result)) {
    stop("Pipeline stopped due to error in step: ", step_name)
  }

  # Save only dataframe (not heavy geometry)
  if (save_intermediate && !is.null(result$data)) {
    file_name <- sprintf(
      "%02d_%s.csv",
      step_index,
      gsub(" ", "_", tolower(step_name))
    )

    write.csv(
      result$data,
      file.path(save_path_intermediate, file_name),
      row.names = FALSE
    )
  }

  return(result)
}


## Function to compute all crown metrics for all trees in a list ---------------
crown_metrics_master <- function(
  tree_list,
  tree_data,
  save_path,
  save_path_intermediate,
  verbose_general = TRUE,
  verbose_functions = TRUE,
  save_intermediate = TRUE
) {
  dir.create(save_path, showWarnings = FALSE, recursive = TRUE)
  dir.create(save_path_intermediate, showWarnings = FALSE, recursive = TRUE)

  # -----------------------------------
  # Initialize pipeline state
  # -----------------------------------

  state <- list(
    data = tree_data,
    alpha_shapes = NULL
  )

  # ---------------------------
  # Define all pipeline steps
  # ---------------------------

  steps <- list(
    "Crown ratios" = function(state) {
      result <- crown_ratios(
        tree_list = tree_list,
        tree_data = state$data,
        center_method = "centroid",
        cbh_band = 0.2,
        verbose = verbose_functions
      )
      state$data <- result
      return(state)
    },

    "Crown centroids" = function(state) {
      result <- compute_crown_centre(
        tree_list = tree_list,
        cbh_data = state$data,
        store_poly = FALSE,
        plot_crown = FALSE,
        verbose = verbose_functions
      )

      state$data <- result$crown_centre_results

      return(state)
    },

    "Volume asymmetry" = function(state) {
      result <- compute_volume_asymmetry(
        tree_list = tree_list,
        data = state$data,
        alpha_vol = 1,
        n_height_layers = 10,
        verbose = verbose_functions
      )
      state$data <- result
      return(state)
    },

    "Compactness + Alphashapes" = function(state) {
      result <- compute_alphashape_compactness(
        tree_list = tree_list,
        cbh_data = state$data,
        alpha = 1,
        save_path = save_path_intermediate,
        verbose = verbose_functions
      )

      state$alpha_shapes <- result$ashape_list
      state$data <- result$crown_metrics
      return(state)
    },

    "Global asymmetry" = function(state) {
      state$data <- global_radii_metrics(
        alpha_list = state$alpha_shapes,
        tree_data = state$data,
        verbose = verbose_functions
      )

      return(state)
    },

    "Surface roughness" = function(state) {
      state$data <- local_surface_roughness(
        alpha_list = state$alpha_shapes,
        tree_data = state$data,
        radius = c(0.5, 1, 2, 3, 5),
        verbose = verbose_functions,
        debug_plot = FALSE
      )
      return(state)
    },

    "Crown PCA" = function(state) {
      result <- compute_crown_pca(
        tree_list = tree_list,
        data = state$data,
        verbose = verbose_functions
      )
      state$data <- result
      return(state)
    },

    "Sinuosity" = function(state) {
      result <- compute_sinuosity(
        tree_list = tree_list,
        tree_data = state$data,
        cb_slice_width = 0.2,
        sinuosity_slice_width = 0.5,
        verbose = verbose_functions
      )
      state$data <- result
      return(state)
    }
  )

  # ---------------------------
  # Run pipeline
  # ---------------------------

  step_index <- 1

  for (step_name in names(steps)) {
    state <- safe_step(
      step_name = step_name,
      step_fun = steps[[step_name]],
      state = state,
      save_path_intermediate = save_path_intermediate,
      step_index = step_index,
      verbose = verbose_general,
      save_intermediate = save_intermediate
    )
    step_index <- step_index + 1
  }

  # ---------------------------
  # Final Save
  # ---------------------------

  if (verbose_general) {
    message("---- Saving final results ----")
  }

  write.csv(
    state$data,
    file.path(save_path_intermediate, "All_Crown_Metrics_final.csv"),
    row.names = FALSE
  )

  if (verbose_general) {
    message("Pipeline completed successfully.")
  }

  return(state$data)
}
