######################################
## CX: Stem metrics master function ##
######################################

#load functions
source("R/metric_paths.R")
#source("C:/Users/Kroener/Documents/CspStandSegmentation/R/forest_inventory.R")
source("R/C1_Stem_quality_fit.R")
source("R/C2_Stem_metrics.R")
source("R/C3_crown_displacement.R")
#ckpt_path <- "C:/Users/Kroener/Documents/CspStandSegmentation/R/CNN_MobileNetV3Large_v1.pt"
source(metric_csp_source("cnn_definition.R"))
source(metric_csp_source("forest_inventory.R"))

#tree_data = crown_metrics_results
#ckpt_path = .stemq_cache$ctx$model
#cbh_notes = NULL
##save_path = save_path
#save_path_intermediate = save_path_intermediate
#plot_name = plot_name
#verbose_general = TRUE
#verbose_functions = TRUE
#seed = 42
#p_min = 0.6
#plot_results = FALSE


#' Function to run the full stem metrics pipeline for a given list of tree
#' point clouds and associated tree-level data.
#'
#' @param tree_list A list of individual tree point clouds (lidR::LAS objects).
#' @param tree_data A data frame containing tree-level information (e.g., TreeID, CBH).
#' @param ckpt_path Path to the checkpoint file for the stem quality CNN model.
#' @param cbh_notes Optional notes made during manual cbh annotation regarding
#' the height of stem bifurcation in case one occurs below cbh.
#' @param save_path Directory where intermediate and final results will be saved.
#' @param plot_name Name of the plot, used for naming output files.
#' @param verbose_general Logical, whether to print general progress messages.
#' @param verbose_functions Logical, whether to print messages from individual functions.
#' @param save_intermediate Logical, whether to save intermediate results after each step.
#'
#' @return A list containing the final merged tree-level metrics and bending profiles.
#'
#' @export
#' @examples
stem_metrics_master <- function(
  tree_list,
  tree_data,
  ckpt_path,
  cbh_notes = NULL,
  #save_path,
  save_path_intermediate,
  plot_name = "plot",
  verbose_general = TRUE,
  verbose_functions = TRUE,
  save_intermediate = TRUE,
  seed = NULL,
  p_min = 0.6,
  plot_results = FALSE
) {
  # --- Reproducibility ---
  if (!is.null(seed)) {
    set.seed(seed)
    torch::torch_manual_seed(seed)
  }

  dir.create(save_path, showWarnings = FALSE, recursive = TRUE)

  # -----------------------------------
  # Initialize pipeline state
  # -----------------------------------
  state <- list(
    tree_data = tree_data,
    circle_list = NULL,
    stem_metrics = NULL,
    bending_profiles = NULL,
    displacement_results = NULL
  )

  # ---------------------------
  # Define pipeline steps
  # ---------------------------
  steps <- list(
    "Stem circle fitting" = function(state) {
      circle_list <- compute_all_stem_circles(
        tree_list = tree_list,
        tree_data = state$tree_data,
        ckpt_path = ckpt_path,
        slice_thickness_m = 0.3,
        cbh_notes = cbh_notes,
        plot_results = plot_results,
        seed = seed,
        p_min = p_min
      )

      state$circle_list <- circle_list
      return(state)
    },

    "Stem structure metrics" = function(state) {
      stem_metrics_results <- compute_stem_structure_metrics(
        tree_list = tree_list,
        circle_list = state$circle_list,
        tree_data = state$tree_data,
        resample_mode = "fixed_height",
        step = 1,
        n_avg = 3
      )

      state$stem_metrics <- stem_metrics_results$summary
      state$bending_profiles <- stem_metrics_results$bending_profiles

      return(state)
    },

    "Merge stem metrics" = function(state) {
      merged_data <- merge(
        state$tree_data,
        state$stem_metrics,
        by = "TreeID",
        all.x = TRUE
      )

      state$tree_data <- merged_data
      return(state)
    },

    "Crown displacement metrics" = function(state) {
      displacement_results <- compute_displacement(
        tree_data = state$tree_data
      )

      state$displacement_results <- displacement_results
      state$tree_data <- displacement_results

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

    # # 🔎 DEBUG: stop after circle fitting
    # if (step_name == "Stem structure metrics") {
    #   return(state)
    # }

    step_index <- step_index + 1
  }

  # ---------------------------
  # Final Save
  # ---------------------------
  if (verbose_general) {
    message("---- Saving final stem results ----")
  }

  # Save bending profiles separately
  write.csv(
    state$bending_profiles,
    file.path(
      save_path_intermediate,
      paste0(plot_name, "_stem_bending_profiles.csv")
    ),
    row.names = FALSE
  )

  # Save merged tree-level metrics
  write.csv(
    state$tree_data,
    file.path(
      save_path_intermediate,
      paste0(plot_name, "_stem_and_crown_metrics.csv")
    ),
    row.names = FALSE
  )

  if (verbose_general) {
    message("Stem pipeline completed successfully.")
  }

  return(list(
    summary = state$tree_data,
    bending_profiles = state$bending_profiles
  ))
}
