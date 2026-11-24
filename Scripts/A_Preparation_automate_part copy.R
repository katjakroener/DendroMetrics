#################################
## A Preparation automate part ##
#################################

#load functions
source("R/A0a_save_individual_trees.R")
source("R/A0b_save_plot_las.R")
source("R/A1_normalize_tree_coords.R")
source("R/Ey_adjusted_inventory_function.R")
source("R/Ez_Neighborhood_helper.R")

#for (dataset_name in dataset_names) {
preparation_automate_part <- function(
  data_root,
  dataset_name,
  plot_name,
  plot_filename
) {
  #print message
  print(paste("Processing dataset:", dataset_name, "plot:", plot_name))

  # set paths
  read_path <- data_root
  read_path_dataset <- paste0(read_path, dataset_name, "/", plot_name, "/")
  save_path <- paste0(read_path_dataset, "individual_trees/")
  save_pattern_norm <- "_norm.las"
  save_path_norm <- paste0(save_path, "normalized/")
  save_pattern_downs <- "_norm_downsC.las"
  save_path_downs <- paste0(save_path, "downsampled/")
  save_path_intermediate <- paste0(read_path_dataset, "intermediate_results/")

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

  ## 1 Prepare files (a) split plot-level point cloud into individual trees -----
  #                   (b) merge individual trees into one plot point cloud
  #                   (c) nothing

  ground_ids <- NULL
  if (meta_data_plot$preparation_todo == "save_individual_trees") {
    # (a) split plot-level point cloud into individual trees
    plot_file <- paste0(read_path_dataset, plot_filename)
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
    # (b) merge individual trees into one plot point cloud

    print(paste("Saving plot-level LAS for plot:", plot_name))
    plot_las <- save_plot_las(
      plot_path = read_path_dataset,
      tree_path = save_path,
      tree_pattern = ".las",
      id_name = "TreeID",
      plot_name = plot_name
    )
  } else if (meta_data_plot$preparation_todo == "nothing") {
    # (c) no file preparation
    print("No file preparation needed for this dataset.")
  } else {
    stop(
      "Invalid preparation_todo value in metadata. Please check and try again."
    )
  }

  ## 2 Normalize tree coordinates -----------------------------------------------

  #in read path list all filenames with pattern
  files <- list.files(path = save_path, pattern = ".las")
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
  #tree_list_normalized <- results$tree_las_list

  #save offsets
  write.csv(
    stem_and_offsets,
    paste0(read_path_dataset, "/stem_bases_and_offsets.csv"),
    row.names = FALSE
  )

  ## 3 Inventory -----------------------------------------------

  if (meta_data_plot$dataset_type == "sample_only") {
    #print message and skip
    print(paste(
      "Dataset",
      dataset_name,
      "plot",
      plot_name,
      "is sample-only. Skipping inventory computation."
    ))
    #next
  } else {
    # #read plot las
    plot_las <- lidR::readLAS(paste0(
      read_path_dataset,
      plot_filename
    ))

    ## Compute stand inventory
    inventory <- compute_inventory(
      plot_las = plot_las,
      read_path = read_path
    )

    write.csv(
      inventory,
      file.path(save_path_intermediate, "A_inventory.csv"),
      row.names = FALSE
    )
  }
}
#}
