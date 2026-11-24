#################################
## A Preparation automate part ##
#################################

# Load preparation functions. Sourcing this script only defines the workflow;
# it does not process a plot or start the annotation app.
source("R/A0a_save_individual_trees.R")
source("R/A0b_save_plot_las.R")
source("R/A1_normalize_tree_coords.R")
source("R/Ey_adjusted_inventory_function.R")
source("R/Ez_Neighborhood_helper.R")
source("R/A2_CBH_annotation_tool.R")
source("R/A3_downsample_crowns.R")
source("R/E1_inventory_corrections.R")
source("R/A_mark_edge_trees.R")
source("R/X_find_neighbors.R")
source("R/A_manual_stages.R")

preparation_automate_part <- function(
  data_root,
  dataset_name,
  plot_name,
  plot_filename = NULL,
  overwrite = FALSE
) {
  #print message
  print(paste("Processing dataset:", dataset_name, "plot:", plot_name))

  # Locate the selected plot within the working data directory. Preparation
  # writes below this path, so data_root should point to a disposable copy.
  read_path <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  read_path_dataset <- file.path(read_path, dataset_name, plot_name)
  if (!dir.exists(read_path_dataset)) stop("Plot directory not found: ", read_path_dataset)
  save_path <- file.path(read_path_dataset, "individual_trees")
  save_pattern_norm <- "_norm.las"
  save_path_norm <- file.path(save_path, "normalized")
  save_path_intermediate <- file.path(read_path_dataset, "intermediate_results")

  # Read and validate metadata. The table can contain many plots, but exactly
  # one row must match this dataset and plot before its settings can be used.
  meta_data <- read.csv(file.path(read_path, "Metadata_master.csv"), sep = "\t")
  #if ncol still 1, try sep = ";"
  if (ncol(meta_data) == 1) {
    meta_data <- read.csv(file.path(read_path, "Metadata_master.csv"), sep = ";")
  }
  if (!all(c("dataset_abbr", "plot_name", "dataset_type", "preparation_todo") %in% names(meta_data))) {
    stop("Metadata_master.csv lacks required dataset or plot columns.")
  }
  meta_data_plot <- meta_data[!is.na(meta_data$dataset_abbr) & !is.na(meta_data$plot_name) &
    meta_data$dataset_abbr == dataset_name & meta_data$plot_name == plot_name, , drop = FALSE]
  if (nrow(meta_data_plot) != 1L) {
    stop("Expected exactly one metadata row for ", dataset_name, "/", plot_name,
      "; found ", nrow(meta_data_plot), ".")
  }

  # Read optional exclusions. Only rows marked ground are excluded during
  # splitting and normalization; other exclusion IDs remain in preparation.
  # Older files without a ground column use TreeID 0 as the ground convention.
  ground_ids <- character()
  exclude_file <- file.path(read_path_dataset, "TreeID_exclude.csv")
  if (file.exists(exclude_file)) {
    exclude_ids <- read.csv(exclude_file, sep = ";", colClasses = "character")
    if (!"TreeID" %in% names(exclude_ids)) exclude_ids <- read.csv(exclude_file, sep = "\t", colClasses = "character")
    if (!"TreeID" %in% names(exclude_ids)) stop("TreeID_exclude.csv must contain a TreeID column.")
    ids <- trimws(exclude_ids$TreeID)
    if ("ground" %in% names(exclude_ids)) {
      ground_flag <- toupper(trimws(exclude_ids$ground))
      if (any(!is.na(ground_flag) & !ground_flag %in% c("", "TRUE", "FALSE", "T", "F", "1", "0"))) {
        stop("TreeID_exclude.csv ground column must contain TRUE/FALSE or 1/0.")
      }
      is_ground <- !is.na(ground_flag) & ground_flag %in% c("TRUE", "T", "1")
      if (any(is_ground & (is.na(ids) | !nzchar(ids)))) {
        stop("Each ground row in TreeID_exclude.csv must have a TreeID.")
      }
      ground_ids <- unique(ids[is_ground])
    } else {
      ground_ids <- unique(ids[!is.na(ids) & ids == "0"])
    }
  }

  # Check that a plot filename is supplied for operations that need one.
  if (meta_data_plot$preparation_todo %in% c("save_individual_trees", "save_plot_las") ||
      meta_data_plot$dataset_type != "sample_only") {
    if (is.null(plot_filename) || length(plot_filename) != 1L || is.na(plot_filename) || !nzchar(plot_filename)) {
      stop("Provide plot_filename for a plot that needs splitting, merging, or inventory.")
    }
  }
  # Protect existing results: with overwrite = FALSE, skip this plot instead
  # of saving under a new name or replacing outputs. Other errors still stop.
  # With TRUE, matching files may be replaced; old files are not cleaned up.
  skip_existing_output <- function(reason) {
    message(
      "Skipping ", dataset_name, "/", plot_name, ": ", reason,
      " Existing outputs may be partial; check them before using them. ",
      "Use a fresh working copy or set overwrite = TRUE."
    )
    invisible(NULL)
  }
  if (!overwrite && (file.exists(file.path(read_path_dataset, "stem_bases_and_offsets.csv")) ||
      file.exists(file.path(save_path_intermediate, "A_inventory.csv")) ||
      length(list.files(save_path_norm, pattern = "\\.la[sz]$", ignore.case = TRUE)) > 0L)) {
    return(skip_existing_output("Preparation outputs already exist."))
  }
  if (!overwrite && meta_data_plot$preparation_todo == "save_plot_las" &&
      file.exists(file.path(read_path_dataset, plot_filename))) {
    return(skip_existing_output("The merged plot file already exists."))
  }
  if (!overwrite && meta_data_plot$preparation_todo == "save_individual_trees" &&
      length(list.files(save_path, pattern = "\\.la[sz]$", ignore.case = TRUE)) > 0L) {
    return(skip_existing_output("Individual tree files already exist."))
  }
  # Create the folders needed for preparation after the initial checks pass.
  dir.create(save_path, showWarnings = FALSE, recursive = TRUE)
  dir.create(save_path_norm, showWarnings = FALSE, recursive = TRUE)
  dir.create(save_path_intermediate, showWarnings = FALSE, recursive = TRUE)

  ## 1 Prepare files (a) split plot-level point cloud into individual trees -----
  #                   (b) merge individual trees into one plot point cloud
  #                   (c) nothing

  if (meta_data_plot$preparation_todo == "save_individual_trees") {
    # (a) split plot-level point cloud into individual trees
    plot_file <- file.path(read_path_dataset, plot_filename)
    ID_name <- "TreeID"
    # Assign sample-specific species by TreeID; use the metadata's dominant
    # species as a fallback for trees not listed in SampleIDs.csv.
    species <- as.character(meta_data_plot$dominant_species)
    if (length(species) != 1L || is.na(species) || !nzchar(trimws(species))) {
      stop("Metadata must provide dominant_species as a fallback for non-sample trees.")
    }
    sample_ids <- read.csv(file.path(read_path_dataset, "SampleIDs.csv"), sep = ";", colClasses = "character")
    if (!all(c("TreeID", "species") %in% names(sample_ids))) {
      stop("SampleIDs.csv must have TreeID and species columns when splitting a plot.")
    }
    sample_ids$TreeID <- trimws(sample_ids$TreeID)
    sample_ids$species <- trimws(sample_ids$species)
    if (anyNA(sample_ids$TreeID) || any(!nzchar(sample_ids$TreeID)) || anyDuplicated(sample_ids$TreeID) ||
        anyNA(sample_ids$species) || any(!nzchar(sample_ids$species))) {
      stop("SampleIDs.csv must have unique, non-empty TreeID values and species codes.")
    }
    if ("plot_name" %in% names(sample_ids) &&
        any(is.na(sample_ids$plot_name) | trimws(sample_ids$plot_name) != plot_name)) {
      stop("SampleIDs.csv contains a plot_name that does not match ", plot_name, ".")
    }
    species_by_id <- stats::setNames(sample_ids$species, sample_ids$TreeID)

    print(paste("Saving individual trees for plot:", plot_name))
    save_indiv_trees(
      plot_file = plot_file,
      plot_name = plot_name,
      ID_name = ID_name,
      species = species,
      save_path = save_path,
      exclude_ids = ground_ids,
      species_by_id = species_by_id,
      overwrite = overwrite
    )
  } else if (meta_data_plot$preparation_todo == "save_plot_las") {
    # (b) merge individual trees into one plot point cloud

    print(paste("Saving plot-level LAS for plot:", plot_name))
    plot_las <- save_plot_las(
      plot_path = read_path_dataset,
      tree_path = save_path,
      tree_pattern = "\\.la[sz]$",
      id_name = "TreeID",
      plot_name = plot_name,
      plot_filename = plot_filename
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

  # Find both LAS and LAZ tree files. Duplicate stems would produce the same
  # normalized filename, so stop rather than silently overwrite either one.
  files <- list.files(path = save_path, pattern = "\\.la[sz]$", ignore.case = TRUE)
  # Skip any ground file already present, but leave the original file on disk.
  # The last underscore-separated part of each filename is its TreeID.
  if (length(ground_ids) > 0) {
    stems <- sub("\\.la[sz]$", "", files, ignore.case = TRUE)
    tree_id <- sub("^.*_", "", stems)
    files <- files[!(tree_id %in% as.character(ground_ids))]
  }
  if (!length(files)) stop("No individual tree LAS or LAZ files found in ", save_path)
  if (anyDuplicated(tolower(sub("\\.la[sz]$", "", files, ignore.case = TRUE)))) {
    stop("Duplicate tree filenames across LAS/LAZ inputs would overwrite normalized results.")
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
    file.path(read_path_dataset, "stem_bases_and_offsets.csv"),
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
  } else {
    # #read plot las
    plot_las <- lidR::readLAS(file.path(read_path_dataset, plot_filename))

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
