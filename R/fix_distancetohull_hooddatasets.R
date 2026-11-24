############

# fix distance to hull foor hood datasets (LB)

config <- list(
  base_path = "Z:/Waldagil_Data/SpaceExploration_KK/Data/Data_Analysis/SpaceExplorationData/",
  dataset_names = rep("LB", 2),
  plot_names = c("BA_32", "KE_4"),
  tree_pattern = "\\.las$",
  read_pattern = "_plot.laz",
  main_species = c("PS", "FS"),
  make_plots = TRUE
)


# Helper: read the inventory file for a tree, trying both 01 and 1 filename formats
read_inventory_for_tree <- function(save_path_intermediate, tree_id) {
  tree_id_num <- as.integer(as.character(tree_id))

  if (is.na(tree_id_num)) {
    return(NULL)
  }

  candidate_ids <- unique(c(
    sprintf("%02d", tree_id_num),
    as.character(tree_id_num)
  ))

  candidate_paths <- file.path(
    save_path_intermediate,
    paste0("A_inventory_", candidate_ids, ".csv_corrected.csv")
  )

  existing_path <- candidate_paths[file.exists(candidate_paths)][1]

  if (is.na(existing_path)) {
    return(NULL)
  }

  inventory_data <- read.csv(existing_path, stringsAsFactors = FALSE)

  # If file was read as a single column, try semicolon-separated format
  if (ncol(inventory_data) == 1) {
    inventory_data <- read.csv(
      existing_path,
      sep = ";",
      stringsAsFactors = FALSE
    )
  }

  inventory_data
}

# Loop through plot names
for (i in seq_along(config$plot_names)) {
  dataset_name <- config$dataset_names[i]
  plot_name <- config$plot_names[i]

  # Set save path for intermediate results
  save_path_intermediate <- file.path(
    config$base_path,
    dataset_name,
    plot_name,
    "intermediate_results"
  )

  # Read plot all_individual_tree_metrics.csv
  metrics_path <- file.path(
    config$base_path,
    dataset_name,
    plot_name,
    paste0(plot_name, "_all_individual_tree_metrics.csv")
  )

  all_tree_metrics <- read.csv(metrics_path, stringsAsFactors = FALSE, sep=";")

  # Make sure TreeID_short is numeric for matching
  all_tree_metrics$TreeID_short <- as.integer(as.character(
    all_tree_metrics$TreeID_short
  ))

  # Recreate distance_to_hull cleanly
  all_tree_metrics$distance_to_hull <- NA_real_

  # Loop through unique TreeIDs
  for (tree_id_num in unique(all_tree_metrics$TreeID_short)) {
    inventory_data_tree <- read_inventory_for_tree(
      save_path_intermediate,
      tree_id_num
    )

    if (is.null(inventory_data_tree)) {
      warning(sprintf(
        "Inventory file for tree %s not found in plot %s, skipping.",
        tree_id_num,
        plot_name
      ))
      next
    }

    # Check required columns
    if (!"TreeID" %in% names(inventory_data_tree)) {
      warning(sprintf(
        "Column 'TreeID' not found in inventory file for tree %s in plot %s, skipping.",
        tree_id_num,
        plot_name
      ))
      next
    }

    if (!"distance_to_hull" %in% names(inventory_data_tree)) {
      warning(sprintf(
        "Column 'distance_to_hull' not found in inventory file for tree %s in plot %s, skipping.",
        tree_id_num,
        plot_name
      ))
      next
    }

    # Make TreeID numeric for matching
    inventory_data_tree$TreeID <- as.integer(as.character(
      inventory_data_tree$TreeID
    ))

    # Keep only matching tree row
    tree_data_tree <- inventory_data_tree[
      inventory_data_tree$TreeID == tree_id_num,
      ,
      drop = FALSE
    ]

    if (nrow(tree_data_tree) == 0) {
      warning(sprintf(
        "TreeID %s not found inside inventory file for plot %s, skipping.",
        tree_id_num,
        plot_name
      ))
      next
    }

    if (nrow(tree_data_tree) > 1) {
      warning(sprintf(
        "Multiple rows found for TreeID %s in plot %s; using the first one.",
        tree_id_num,
        plot_name
      ))
    }

    # Assign distance_to_hull
    all_tree_metrics$distance_to_hull[
      all_tree_metrics$TreeID_short == tree_id_num
    ] <- as.numeric(tree_data_tree$distance_to_hull[1])
  }

  # Save once per plot, after all trees are processed
  write.csv(
    all_tree_metrics,
    metrics_path,
    row.names = FALSE
  )
}
