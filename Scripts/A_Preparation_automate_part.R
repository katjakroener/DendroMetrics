###########################
## A Preparation script ##
###########################

## TO DO ##
#' 01: add structure for special case (Rieder) with individual plot per sample tree
#' 02: add option to adjust/add species information based on single tree info for mixed stands

## Set up ----------------------------------------------------------------------

#load libraries
#if loaded, detach CspStandSegmentation
source("R/metric_paths.R")
metric_root <- metric_data_root()
metric_load_csp("TREE_SPACE_CSP_MAIN_LIBRARY")
library(lidR)
library(dplyr)
library(shiny)
library(plotly)
library(tibble)
library(htmlwidgets)
library(webshot2)

#load functions
source("R/A0a_save_individual_trees.R")
source("R/A0b_save_plot_las.R")
source("R/A1_normalize_tree_coords.R")
source("R/A2_CBH_annotation_tool.R")
source("R/A3_downsample_crowns.R")
source("R/X_find_neighbors.R")
source("R/E1_inventory_corrections.R")
source("R/Ex_neighborhood_functions.R")
source("R/Ey_adjusted_inventory_function.R")
source("R/Ez_Neighborhood_helper.R")


# Set patterns and paths for reading and saving data
# general
dataset_names <- c("LB")

#list all folders in read_path/dataset_names[1]
#folders = list.files(path = paste0("Z:/Waldagil_Data/SpaceExploration_KK/Data/Data_Analysis/SpaceExplorationData/", dataset_names[1]), full.names = FALSE)

#plot_names <- folders
plot_names <- c("WA_88")
plot_pattern <- "_plot.laz"
tree_pattern <- "\\.las$"
hood_pattern <- "_hood.laz$"


#for (dataset_name in dataset_names) {
for (i in 1:length(plot_names)) {
  #for (i in c(7:length(plot_names))) {
  dataset_name <- dataset_names[i]
  plot_name <- plot_names[i]

  ## Configurations ------------------------------------------------------------------
  config <- list(
    # base_path = "C:/Users/Kroener/Documents/Plasticity_Data/SpaceExplorationData/",
    # dataset_name = "MO",
    # plot_name = "NO_12",
    # main_species = "FS",
    # read_pattern = "_plot.laz",
    # tree_pattern = "\\.las$",
    # min_radius = 3,
    # DBH_threshold = 0.07,
    # needs_segmentation = FALSE,
    inventory_option = 2 # 1 = using individual tree files (not correct?!), 2 = CSP inventory
    # make_plots = TRUE
  )

  print(paste("Processing dataset:", dataset_name, "plot:", plot_name))

  # set paths
  read_path <- metric_root
  read_path_dataset <- paste0(read_path, dataset_name, "/", plot_name, "/")
  save_path <- paste0(read_path_dataset, "individual_trees/")
  save_pattern_norm <- "_norm.las"
  save_path_norm <- paste0(save_path, "normalized/")
  save_pattern_downs <- "_norm_downsC.las"
  save_path_downs <- paste0(save_path, "downsampled/")
  save_path_intermediate <- paste0(read_path_dataset, "intermediate_results/")

  # info
  #data_format = "whole_plot" #options: "whole_plot", "individual_trees", "trees_neighborhood"
  #dataset_type = "explicit_neighborhood" #options: "sample_only", "explicit_neighborhood", "implicit_neighborhood"
  #data_todo = "save_individual_trees" #options: "save_individual_trees", "save_plot_las"

  #if individual_trees folder does not exist, create it
  if (!dir.exists(save_path)) {
    dir.create(save_path)
  }
  #if normalized and downsampled folders do not exist, create them
  if (!dir.exists(save_path_norm)) {
    dir.create(save_path_norm)
  }
  if (!dir.exists(save_path_downs)) {
    dir.create(save_path_downs)
  }
  if (!dir.exists(save_path_intermediate)) {
    dir.create(save_path_intermediate)
  }

  #read metadata
  meta_data <- read.csv(paste0(read_path, "Metadata_master.csv"), sep = "\t")
  #if ncol still 1, try sep = ";"
  if (ncol(meta_data) == 1) {
    meta_data <- read.csv(paste0(read_path, "Metadata_master.csv"), sep = ";")
  }
  head(meta_data)
  meta_data_plot <- meta_data %>% dplyr::filter(plot_name == .env$plot_name)
  head(meta_data_plot)

  #if meta_data_plot$segmentation_type != "individual sample trees"
  if (meta_data_plot$segmentation_type != "individual sample trees") {
    # read sample ids
    sample_ids <- read.csv(
      paste0(read_path_dataset, "SampleIDs.csv"),
      sep = ";"
    )
    head(sample_ids)
    #read exclude ids
    exclude_ids <- read.csv(
      paste0(read_path_dataset, "TreeID_exclude.csv"),
      sep = ";"
    )
    #if ncol still 1, try sep = "/t"
    if (ncol(exclude_ids) == 1) {
      exclude_ids <- read.csv(
        paste0(read_path_dataset, "TreeID_exclude.csv"),
        sep = "\t"
      )
    }
    head(exclude_ids)
  }

  ## 00 Prepare files (a) split plot-level point cloud into individual trees -----
  #                   (b) merge individual trees into one plot point cloud
  #                   (c) nothing

  ground_ids <- NULL
  if (meta_data_plot$preparation_todo == "save_individual_trees") {
    ## (a) split plot-level point cloud into individual trees
    plot_file <- paste0(read_path_dataset, plot_name, plot_pattern)
    ID_name <- "TreeID"
    species <- "FS"

    # ID 0 in the exclusion file denotes ground, not an individual tree.
    # Other exclusion IDs retain their existing downstream handling.
    if (!"TreeID" %in% names(exclude_ids)) {
      stop("TreeID_exclude.csv must contain a TreeID column.")
    }
    ground_ids <- exclude_ids$TreeID[
      !is.na(exclude_ids$TreeID) &
        as.character(exclude_ids$TreeID) == "0"
    ]

    print(paste("Saving individual trees for plot:", plot_name))
    save_indiv_trees(
      plot_file = plot_file,
      plot_name = plot_name,
      ID_name = ID_name,
      species = species,
      save_path = save_path,
      exclude_ids = ground_ids
    )
  } else if (meta_data_plot$preparation_todo == "save_plot_las") {
    ## (b) merge individual trees into one plot point cloud
    #list all filenames with pattern .las in individual trees folder

    print(paste("Saving plot-level LAS for plot:", plot_name))
    plot_las <- save_plot_las(
      plot_path = read_path_dataset,
      tree_path = save_path,
      tree_pattern = tree_pattern,
      id_name = "TreeID",
      plot_name = plot_name
    )
  } else if (meta_data_plot$preparation_todo == "site_level_trees") {
    ## (c) create a site-level individual tree folder and change paths
    ## TODO
  } else if (meta_data_plot$preparation_todo == "nothing") {
    print("No file preparation needed for this dataset.")
  } else {
    stop(
      "Invalid preparation_todo value in metadata. Please check and try again."
    )
  }

  ## 01 Normalize tree coordinates -----------------------------------------------

  #in read path list all filenames with pattern
  files <- list.files(path = save_path, pattern = tree_pattern)
  #files = files[-c(14,15)] #remove first file (soil las)
  #if files empty, try pattern .laz
  if (length(files) == 0) {
    files <- list.files(path = save_path, pattern = "\\.laz$")
  }
  # Do not normalize a ground file left by an earlier split; leave it on disk.
  if (length(ground_ids) > 0) {
    ground_names <- paste0(plot_name, "_", species, "_", ground_ids)
    files <- files[!(sub("\\.la[sz]$", "", files) %in% ground_names)]
  }

  # Run the function
  # normalized point clouds are saved and global offsets returned
  results <- normalize_coords(
    tree_list = files,
    max_dbh = 1,
    read_path = save_path,
    save_las = TRUE, #optionally save normalized point clouds as .las files
    save_pattern = save_pattern_norm,
    save_path = save_path_norm,
    verbose = TRUE
  )

  stem_and_offsets <- results$result_data
  #head(stem_and_offsets)
  tree_list_normalized <- results$tree_las_list

  #save offsets
  write.csv(
    stem_and_offsets,
    paste0(read_path_dataset, "/stem_bases_and_offsets.csv"),
    row.names = FALSE
  )

  ## 02 Inventory with corrections -----------------------------------------------

  ## 1. Run stand segmentation (if required) -------------------------------------
  # plot_las <- run_stand_segmentation(
  #   plot_las = plot_las,
  #   read_path = read_path,
  #   save_path_intermediate = save_path_intermediate,
  #   config = config
  # )

  ## 2. Inventory ----------------------------------------------------------------

  if (meta_data_plot$dataset_type == "sample_only") {
    #print message and skip
    print(paste(
      "Dataset",
      dataset_name,
      "plot",
      plot_name,
      "is sample-only. Skipping inventory computation."
    ))
    next
  } else if (meta_data_plot$data_format == "with_hoods") {
    #go to hoods folder, loop thorugh all hoods and compute inventory
    files_hoods <- list.files(
      path = paste0(read_path_dataset, "/hoods", sep = ""),
      pattern = hood_pattern
    )
    #TODO: outcomment again:
    #get only hood files with pattern
    files_hoods <- files_hoods[grepl("QR", files_hoods)]

    #for(j in 1:18){
    for (j in 1:length(files_hoods)) {
      ##if i = 1, skip j = 1:6 | 19:length(files_hoods)
      #if(i == 1 & j %in% c(1:11, 19:length(files_hoods))){
      #  next
      ##if i in 2:5 and j in 19:length(files_hoods), skip
      #} else if (i %in% 2:5 & j %in% 19:length(files_hoods)){
      #  next
      #} else if (i %in% 13 & j %in% 1:7){
      #  next
      #}

      hood_file <- files_hoods[j]
      #print message with count/n_hoods
      print(paste(
        "Computing inventory for hood:",
        hood_file,
        "(",
        j,
        "/",
        length(files_hoods),
        ")"
      ))
      inventory <- compute_inventory(
        plot_las = readLAS(paste0(read_path_dataset, "/hoods/", hood_file)),
        read_path = read_path,
        config = config
      )

      #extract 4th part of underscore-separated parts from j
      hood_id <- strsplit(hood_file, "_")[[1]][4]
      #save inventory as csv
      write.csv(
        inventory,
        file.path(
          save_path_intermediate,
          paste0("A_inventory_", hood_id, ".csv")
        ),
        row.names = FALSE
      )
    }
  } else {
    # #read plot las again after segmentation
    # plot_las = readLAS(paste0(save_path_intermediate, config$plot_name, "_segm_unnormalized.laz"))
    plot_las <- readLAS(paste0(read_path_dataset, plot_name, plot_pattern))

    #ids = unique(plot_las$TreeID)

    ## Compute stand inventory
    inventory <- compute_inventory(
      plot_las = plot_las,
      read_path = read_path,
      config = config
    )

    write.csv(
      inventory,
      file.path(save_path_intermediate, "A_inventory.csv"),
      row.names = FALSE
    )
  }
}


#group metadata by species and sum up estimated_n_trees
meta_data_grouped <- meta_data %>%
  group_by(dominant_species) %>%
  summarise(
    total_estimated_n_trees = sum(
      estimated_n_trees.of.targeted.species,
      na.rm = TRUE
    )
  )
#write csv
write.csv(
  meta_data_grouped,
  file.path(read_path, "Species_counts_20260709.csv"),
  row.names = FALSE
)
