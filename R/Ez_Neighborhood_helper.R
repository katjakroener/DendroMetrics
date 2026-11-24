######################################
## Neighbor master helper functions ##
######################################

library(TreeCompR)


# Function to load and clean LAS file for neighborhood analysis
load_plot_las_clean <- function(read_path, config, i) {
  las_path <- file.path(
    read_path,
    paste0(config$plot_name[i], config$read_pattern)
  )

  if (!file.exists(las_path)) {
    stop("LAS file not found: ", las_path)
  }

  message("Reading LAS: ", basename(las_path))

  plot_las <- lidR::readLAS(las_path)

  # Remove normalization attributes if present
  cols_to_remove <- c("Zref", "Z_norm", "Znorm")
  existing_cols <- intersect(cols_to_remove, names(plot_las@data))

  if (length(existing_cols) > 0) {
    plot_las@data[, existing_cols] <- NULL
    message("Removed columns: ", paste(existing_cols, collapse = ", "))
  }

  return(plot_las)
}


# Function to extract short ID from long ID
extract_short_id <- function(x, position = 4) {
  sapply(x, function(z) strsplit(z, "_")[[1]][position])
}

# Safe CSV reading function with error handling and column checks
read_csv_safe <- function(
  file_path,
  sep = ",",
  required_cols = NULL,
  select_cols = NULL,
  quiet = FALSE
) {
  if (!file.exists(file_path)) {
    warning("File does not exist: ", file_path)
    return(NULL)
  }

  if (!quiet) {
    message("Reading: ", basename(file_path))
  }

  df <- tryCatch(
    read.csv(file_path, sep = sep, stringsAsFactors = FALSE),
    error = function(e) {
      warning("Failed to read: ", file_path)
      return(NULL)
    }
  )

  if (is.null(df)) {
    return(NULL)
  }

  # Check required columns
  if (!is.null(required_cols)) {
    missing_cols <- setdiff(required_cols, colnames(df))
    if (length(missing_cols) > 0) {
      warning(
        "Missing required columns in ",
        basename(file_path),
        ": ",
        paste(missing_cols, collapse = ", ")
      )
    }
  }

  # Optional column selection
  if (!is.null(select_cols)) {
    existing_cols <- intersect(select_cols, colnames(df))
    df <- df[, existing_cols, drop = FALSE]
  }

  return(df)
}

#Function to prepare input data for neighborhood analysis
prepare_input_data <- function(read_path, config, i) {
  # ------------------------------
  # 1️⃣ Tree metrics
  # ------------------------------

  tree_metrics_path <- file.path(
    read_path,
    paste0(config$plot_name[i], "_all_individual_tree_metrics.csv")
  )
  #tree_data = read.csv(tree_metrics_path, stringsAsFactors = FALSE, sep=";")

  tree_data <- read_csv_safe(
    tree_metrics_path,
    required_cols = c("TreeID", "TreeID_short", "DBH"),
    select_cols = c(
      "TreeID",
      "TreeID_short",
      "tree_height",
      "cbh",
      "sh",
      "offset_x",
      "offset_y",
      "offset_z",
      "stem_base_x",
      "stem_base_y",
      "stem_base_z",
      "DBH",
      "crown_max_radius",
      "crown_proj_area",
      "crown_volume",
      "crown_surface_area"
    )
  )

  if (!is.null(tree_data)) {
    tree_data$TreeID_long <- tree_data$TreeID
    tree_data$TreeID <- tree_data$TreeID_short
  }

  # ------------------------------
  # 2️⃣ Exclude IDs
  # ------------------------------

  #trycatch to read TreeID_exclude.csv with sep = ";"

  id_0_path <- file.path(read_path, "TreeID_exclude.csv")

  id_0_df <- tryCatch(
    read_csv_safe(id_0_path, sep = ";"),
    error = function(e) {
      warning("Failed to read TreeID_exclude.csv")
      return(NULL)
    }
  )

  #if id_0_df is not NULL and has only 1 column, try sep = "\t"
  if (!is.null(id_0_df) && ncol(id_0_df) == 1) {
    id_0_df <- read_csv_safe(id_0_path, sep = "\t")
  }

  id_0 <- if (!is.null(id_0_df) && "TreeID" %in% names(id_0_df)) {
    id_0_df$TreeID
  } else {
    NULL
  }

  # ------------------------------
  # 3️⃣ CBH notes
  # ------------------------------

  cbh_notes_path <- file.path(read_path, "cbh_notes.csv")

  cbh_notes <- read_csv_safe(cbh_notes_path, sep = "\t")
  #if cbh_notes has only 1 column, try sep = ";"
  if (is.null(cbh_notes) || ncol(cbh_notes) == 1) {
    cbh_notes <- read_csv_safe(cbh_notes_path, sep = ";")
  }
  if (is.null(cbh_notes) || ncol(cbh_notes) == 1) {
    cbh_notes <- read_csv_safe(cbh_notes_path, sep = ",")
  }

  exclude_ids <- NULL
  species_changes_df <- NULL

  if (!is.null(cbh_notes)) {
    exclude_ids <- cbh_notes$TreeID[
      !is.na(cbh_notes$exclude_reason) &
        cbh_notes$exclude_reason != ""
    ]

    species_changes_df <- cbh_notes %>%
      dplyr::filter(!is.na(species) & species != "") %>%
      dplyr::select(TreeID, species)
  }

  # ------------------------------
  # 4️⃣ Structural neighbor input
  # ------------------------------

  #cbh_data <- read_csv_safe(
  #  file.path(read_path, "crown_base_heights.csv"),
  #  sep = ";"
  #)
  ##if cbh_data has only 1 column, try sep = "\t"
  #if (is.null(cbh_data) || ncol(cbh_data) == 1) {
  #  cbh_data <- read_csv_safe(
  #    file.path(read_path, "crown_base_heights.csv"),
  #    sep = "\t"
  #  )
  #}
  #
  #stem_data <- read_csv_safe(
  #  file.path(read_path, "stem_bases_and_offsets.csv")
  #)
  ##if stem_data has only 1 column, try sep = ","
  #if (is.null(stem_data) || ncol(stem_data) == 1) {
  #  stem_data <- read_csv_safe(
  #    file.path(read_path, "stem_bases_and_offsets.csv"),
  #    sep = ","
  #  )
  #}
  ##if it still has only one column, try sep = ";"
  #if (is.null(stem_data) || ncol(stem_data) == 1) {
  #  stem_data <- read_csv_safe(
  #    file.path(read_path, "stem_bases_and_offsets.csv"),
  #    sep = ";"
  #  )
  #}
  #
  #all_tree_data <- NULL
  #
  #if (!is.null(cbh_data) && !is.null(stem_data)) {
  #  #rename TreeID to TreeID_long
  #  cbh_data$TreeID_long <- cbh_data$TreeID
  #  #create TreeID short for both datasets
  #  cbh_data$TreeID <- extract_short_id(cbh_data$TreeID_long)
  #  #head(cbh_data)
  #  stem_data$TreeID <- extract_short_id(stem_data$TreeID)
  #  #head(stem_data)
  #
  #  all_tree_data <- merge(
  #    cbh_data,
  #    stem_data,
  #    by = "TreeID",
  #    all.x = TRUE
  #  )
  #  #head(all_tree_data)
  #
  #  #all_tree_data$TreeID_long <- all_tree_data$TreeID
  #  #all_tree_data$TreeID <- extract_short_id(all_tree_data$TreeID)
  #
  #  all_tree_data$Species <- config$main_species[i]
  #
  #  if (!is.null(species_changes_df)) {
  #    for (i in seq_len(nrow(species_changes_df))) {
  #      id <- species_changes_df$TreeID[i]
  #      sp <- species_changes_df$species[i]
  #      all_tree_data$Species[all_tree_data$TreeID == id] <- sp
  #    }
  #  }
  #}

  all_tree_data <- read_csv_safe(file.path(
    read_path,
    paste0(config$plot_name[i], "_tree_data2.csv")
  ))
  if (
    exists("all_tree_data") &&
      !is.null(all_tree_data) &&
      ncol(all_tree_data) == 1
  ) {
    all_tree_data <- read_csv_safe(
      file.path(
        read_path,
        paste0(config$plot_name[i], "_tree_data2.csv")
      ),
      sep = ";"
    )
  }
  #head(all_tree_data)
  all_tree_data$TreeID_long <- all_tree_data$TreeID
  all_tree_data$TreeID <- all_tree_data$TreeID_short

  return(list(
    tree_data = tree_data,
    id_0 = id_0,
    cbh_notes = cbh_notes,
    exclude_ids = exclude_ids,
    species_changes_df = species_changes_df,
    all_tree_data = all_tree_data
  ))
}


# Function to run stand segmentation if needed and save individual tree LAS files
run_stand_segmentation <- function(
  plot_las,
  read_path,
  save_path_intermediate,
  config
) {
  if (!config$needs_segmentation) {
    message("Stand segmentation skipped (needs_segmentation = FALSE)")
    return(plot_las)
  }

  message("Running automatic stand segmentation...")

  # Perform stand segmentation
  plot_las_segmented <- perform_stand_segmentation(
    las = plot_las,
    plot_results = config$make_plots,
    save_path_intermediate = save_path_intermediate,
    plot_name = config$plot_name
  )

  # Update LAS
  plot_las <- plot_las_segmented

  # Ensure individual tree folder exists
  indiv_tree_path <- file.path(read_path, "individual_trees")

  if (!dir.exists(indiv_tree_path)) {
    dir.create(indiv_tree_path)
  }

  # Save individual tree LAS files
  plot_file <- file.path(
    read_path,
    paste0(config$plot_name, config$read_pattern)
  )

  save_indiv_trees(
    plot_file = plot_file,
    plot_name = config$plot_name,
    ID_name = "TreeID",
    species = config$main_species,
    save_path = indiv_tree_path
  )

  message("Stand segmentation completed.")

  return(plot_las)
}


## Function to compute inventory based on selected option
compute_inventory <- function(plot_las, read_path, config) {
  if (config$inventory_option == 1) {
    files <- list.files(
      path = file.path(read_path, "individual_trees"),
      pattern = config$tree_pattern
    )

    results <- normalize_coords_clean(
      tree_list = files,
      max_dbh = 1,
      read_path = file.path(read_path, "individual_trees"),
      save_las = FALSE,
      verbose = TRUE
    )

    inventory <- as.data.frame(results) %>%
      dplyr::select(
        TreeID,
        stem_base_global_x,
        stem_base_global_y,
        DBH,
        tree_height
      ) %>%
      dplyr::rename(
        X = stem_base_global_x,
        Y = stem_base_global_y,
        Height = tree_height
      ) %>%
      dplyr::mutate(
        X = round(X, 2),
        Y = round(Y, 2),
        DBH = round(DBH, 2),
        Height = round(Height, 2)
      )
  } else {
    inventory <- forest_inventory_KK(
      plot_las,
      max_dbh = 1
    )[, c("TreeID", "X", "Y", "DBH", "Height")]

    inventory$X <- round(inventory$X, 2)
    inventory$Y <- round(inventory$Y, 2)
    inventory$DBH <- round(inventory$DBH, 2)
    inventory$Height <- round(inventory$Height, 2)
  }

  return(inventory)
}


## Function to apply GAM correction to inventory data
apply_inventory_gam_correction <- function(
  inventory,
  id_0,
  min_dbh = 0.1,
  quantile_l = 0.065,
  quantile_u = 0.99,
  make_plots = TRUE,
  correct_na = TRUE,
  correct_na_height = NA
) {
  inventory_data <- inventory %>%
    dplyr::mutate(h_d_ratio = Height / DBH)

  quantile_threshold_upper <- quantile(
    inventory_data$h_d_ratio,
    quantile_u,
    na.rm = TRUE
  )

  quantile_threshold_lower <- quantile(
    inventory_data$h_d_ratio,
    quantile_l,
    na.rm = TRUE
  )

  inventory_data <- inventory_data %>%
    dplyr::mutate(
      outlier = h_d_ratio > quantile_threshold_upper |
        h_d_ratio < quantile_threshold_lower
    )

  if (make_plots) {
    print(
      ggplot(inventory_data, aes(x = DBH, y = Height, color = outlier)) +
        geom_point() +
        geom_text(aes(label = TreeID), size = 3, nudge_x = 0.008) +
        theme_minimal()
    )
  }

  results_corrections <- correct_dbh_gam(
    inventory_data,
    lower_q = quantile_l,
    upper_q = quantile_u,
    min_dbh = min_dbh,
    k = 6,
    exclude_id = id_0,
    make_plot = make_plots,
    correct_na = correct_na,
    correct_na_height = correct_na_height
  )

  inventory_corrected <- results_corrections$data %>%
    dplyr::select(-c(h_d_ratio, outlier, DBH)) %>%
    dplyr::rename(DBH = DBH_corrected)

  if (make_plots) {
    print(results_corrections$plot)
  }

  return(inventory_corrected)
}


# Function to apply CBH and species corrections to inventory data
apply_cbh_species_corrections <- function(
  inventory_data,
  exclude_ids,
  species_changes_df,
  main_species
) {
  inventory_data <- inventory_data[
    !inventory_data$TreeID %in% exclude_ids,
  ]

  inventory_data$Species <- main_species

  if (!is.null(species_changes_df)) {
    for (i in seq_len(nrow(species_changes_df))) {
      tree_id <- species_changes_df$TreeID[i]
      new_species <- species_changes_df$species[i]
      inventory_data$Species[inventory_data$TreeID == tree_id] <- new_species
    }
  }

  return(inventory_data)
}


## Functiom to run radial CI compuation
compute_radial_indices <- function(tree_data, all_data, save_path) {
  CI_H_rad_results <- compute_hegyi_rad_multi(
    crown_data = tree_data,
    all_data = all_data
  )

  write.csv(
    CI_H_rad_results,
    file.path(save_path, "C_radial_indices.csv"),
    row.names = FALSE
  )

  tree_data_CI <- merge(
    tree_data,
    CI_H_rad_results,
    by.x = "TreeID",
    by.y = "focal_id"
  )

  return(tree_data_CI)
}

#Function to extract sample tree LAS files from plot_las based on sample tree IDs
extract_sample_tree_las <- function(plot_las, sample_ids) {
  sample_trees_las <- list()

  for (id in sample_ids) {
    tree_las <- lidR::filter_poi(plot_las, TreeID == id)

    if (!is.empty(tree_las)) {
      sample_trees_las[[as.character(id)]] <- tree_las
    }
  }

  return(sample_trees_las)
}

# Function to run computation of 3D competition indices
compute_3D_competition <- function(plot_las, sample_trees_las) {
  forest_df <- as.data.frame(plot_las@data[, c("X", "Y", "Z")])

  results_list <- list()

  i <- 1
  for (tree_id in names(sample_trees_las)) {
    cat(
      "Processing tree",
      tree_id,
      "(",
      i,
      "of",
      length(sample_trees_las),
      ")\n"
    )

    tree_df <- as.data.frame(
      sample_trees_las[[tree_id]]@data[, c("X", "Y", "Z")]
    )

    CIs <- compete_pc(
      forest_df,
      tree_df,
      comp_method = "both"
    )

    results_list[[tree_id]] <- CIs

    i <- i + 1
  }

  CIs_3D_df <- do.call(
    rbind,
    lapply(names(results_list), function(id) {
      vals <- results_list[[id]]

      data.frame(
        TreeID = id,
        Height = as.numeric(vals[2]),
        Type = as.character(vals[3]),
        CI_cone = as.numeric(vals[4]),
        height_cone = as.numeric(vals[5]),
        CI_cyl = as.numeric(vals[6]),
        rad_cyl = as.numeric(vals[7]),
        stringsAsFactors = FALSE
      )
    })
  )

  CIs_3D_df <- as.data.frame(CIs_3D_df)

  return(CIs_3D_df)
}

# Function to merge 3D competition indices with tree data and save results
merge_3D_results <- function(tree_data_CI, CIs_3D_df, save_path) {
  tree_data_CI_3D <- merge(
    tree_data_CI,
    CIs_3D_df,
    by = "TreeID",
    all.x = TRUE
  )

  tree_data_CI_3D <- tree_data_CI_3D[, !is.na(colnames(tree_data_CI_3D))]
  tree_data_CI_3D <- tree_data_CI_3D %>%
    dplyr::mutate(dplyr::across(where(is.list), unlist))

  write.csv(
    tree_data_CI_3D,
    file.path(save_path, "D_radial_and_3D_indices.csv"),
    row.names = FALSE
  )

  return(tree_data_CI_3D)
}


# Function to prepare sample tree data for structural neighbor identification
prepare_sample_tree_data <- function(all_data, min_hull_distance = 5) {
  sample_tree_data <- all_data[all_data$sample_tree == TRUE, ]

  sample_tree_data <- sample_tree_data[, c(
    "TreeID",
    "X",
    "Y",
    "Height",
    "DBH",
    "cbh",
    "Species",
    "edge_tree",
    "distance_to_hull",
    "buffer_size"
  )]

  n_before <- nrow(sample_tree_data)

  sample_tree_data <- sample_tree_data[
    sample_tree_data$distance_to_hull >= min_hull_distance,
  ]

  if (nrow(sample_tree_data) < n_before) {
    warning(
      "Some sample trees were removed because distance_to_hull < ",
      min_hull_distance,
      " m."
    )
  }

  return(sample_tree_data)
}


## Function to compute proximity neighbors and save results
compute_proximity_neighbors <- function(
  plot_las,
  sample_tree_data,
  id_0,
  radius_proximity = 15,
  save_path,
  voxel_size = 0.2
) {
  message("Voxelizing plot...")
  plot_voxel <- voxelize_plot(las = plot_las, voxel_size = voxel_size)

  message("Computing proximity neighbors...")

  proximity_neighbors <- identify_proximity_neighbors(
    las = plot_las,
    voxel_points = plot_voxel,
    sample_data = sample_tree_data,
    method = "radius",
    radius = radius_proximity,
    voxel_based = TRUE,
    voxel_size = voxel_size,
    id_0 = id_0,
    crs_epsg = "32632"
  )

  save(
    proximity_neighbors,
    file = file.path(save_path, "Ea_proximity_neighbors.RData")
  )

  return(proximity_neighbors)
}

## Function to compute structural neighbors and save results (automatically saved in function)
run_structural_neighbor_identification <- function(
  read_path,
  #tree_path,
  config,
  all_tree_data,
  proximity_neighbors,
  exclude_ids,
  save_path,
  i,
  processing_type = "sequential",
  workers = 6
) {
  output_folder <- file.path(save_path, "Structural_neighbors_results")

  if (!dir.exists(output_folder)) {
    dir.create(output_folder)
  }

  message("Running structural neighbor identification...")

  t1 <- Sys.time()

  results <- identify_structural_neighbors_parallel(
    read_path = read_path,
    #tree_path = tree_path,
    las_file = paste0(config$plot_name[i], config$read_pattern),
    rename_OCI = FALSE,
    tree_data = all_tree_data,
    neighbor_lists = proximity_neighbors,
    exclude_ids = exclude_ids,
    species_changes_df = NULL,
    slice_thickness = 0.5,
    distance_threshold = 3,
    min_unobstructed_slices = 10,
    processing_type = processing_type,
    workers = workers,
    output_path = output_folder
  )

  t2 <- Sys.time()

  message(
    "Total runtime: ",
    round(as.numeric(difftime(t2, t1, units = "mins")), 2),
    " minutes"
  )

  return(results)
}

## Function to load structural neighbor pairs from saved CSV file
load_structural_neighbor_pairs <- function(save_path) {
  file_path <- file.path(
    save_path,
    "Structural_neighbors_results",
    "structural_neighbors_true.csv"
  )

  if (!file.exists(file_path)) {
    stop("Structural neighbor file not found: ", file_path)
  }

  neighbors_data <- read.csv(file_path, stringsAsFactors = FALSE)

  return(neighbors_data)
}


## Function to compute crown complementarity for structural neighbor pairs and save results
compute_crown_complementarity <- function(
  neighbors_data,
  read_path_las,
  tree_pattern,
  tree_data,
  output_csv_path,
  dist_filter = 3,
  voxres = 0.05,
  alpha = 1,
  redo_normalize = TRUE,
  processing_type = "sequential",
  workers = 5
) {
  files <- list.files(
    path = read_path_las,
    pattern = tree_pattern,
    full.names = TRUE
  )

  message("Computing crown complementarity...")

  t1 <- Sys.time()

  complementarity_results <- crown_complementarity_parallel(
    tree_pairs = neighbors_data,
    read_path_las = read_path_las,
    files = files,
    tree_data = tree_data,
    dist_filter = dist_filter,
    voxres = voxres,
    alpha = alpha,
    redo_normalize = redo_normalize,
    processing_type = processing_type,
    workers = workers
  )

  t2 <- Sys.time()

  message(
    "Total runtime: ",
    round(as.numeric(difftime(t2, t1, units = "mins")), 2),
    " minutes"
  )

  results_merged <- merge(
    neighbors_data,
    complementarity_results,
    by = c("focal_id", "neighbor_id"),
    all.x = TRUE
  )

  write.csv(
    results_merged,
    output_csv_path,
    row.names = FALSE
  )

  return(results_merged)
}


## Function to compute structural competition indices
compute_structural_competition_indices <- function(
  read_path,
  save_path_intermediate,
  complementarity_csv = "F_complementarity.csv",
  inventory_3d_csv = "D_radial_and_3D_indices.csv",
  tree_data,
  inventory_data
) {
  # --------------------------------------------------
  # Read complementarity results
  # --------------------------------------------------
  complement_results <- read.csv(
    file.path(save_path_intermediate, complementarity_csv),
    stringsAsFactors = FALSE
  )

  # --------------------------------------------------
  # Read earlier computed inventory-based and 3D competition indices results
  # --------------------------------------------------
  inventory_3d_CI_results <- read.csv(
    file.path(save_path_intermediate, inventory_3d_csv),
    stringsAsFactors = FALSE
  )

  # --------------------------------------------------
  # Join complement_results with inventory_data to get DBH and stem base coords
  # --------------------------------------------------
  complement_results <- complement_results %>%
    dplyr::left_join(
      inventory_data %>% dplyr::select(TreeID, DBH, X, Y),
      by = c("focal_id" = "TreeID")
    ) %>%
    dplyr::rename(
      focal_DBH = DBH,
      focal_stem_base_x = X,
      focal_stem_base_y = Y
    )

  complement_results <- complement_results %>%
    dplyr::left_join(
      inventory_data %>% dplyr::select(TreeID, DBH, X, Y),
      by = c("neighbor_id" = "TreeID")
    ) %>%
    dplyr::rename(
      neighbor_DBH = DBH,
      neighbor_stem_base_x = X,
      neighbor_stem_base_y = Y
    )

  # --------------------------------------------------
  # Compute competitive pressure indices
  # --------------------------------------------------
  CI_CZ_results <- compute_contact_zone_index(complement_results)

  CI_CZ_results <- CI_CZ_results %>%
    dplyr::mutate(
      CI_CZ_struct_norm = round(
        CI_CZ_struct /
          tree_data$crown_surface_area[match(
            CI_CZ_results$focal_id,
            tree_data$TreeID
          )],
        2
      )
    )

  CI_H_struct_results <- compute_hegyi_struct_index(complement_results)

  # --------------------------------------------------
  # Merge all competition indices results
  # --------------------------------------------------
  competition_indices_all <- inventory_3d_CI_results %>%
    dplyr::left_join(CI_CZ_results, by = c("TreeID" = "focal_id")) %>%
    dplyr::left_join(CI_H_struct_results, by = c("TreeID" = "focal_id"))

  # --------------------------------------------------
  # Save results
  # --------------------------------------------------
  write.csv(
    competition_indices_all,
    file.path(save_path_intermediate, "G_all_competition_indices.csv"),
    row.names = FALSE
  )

  return(competition_indices_all)
}


## Function to compute slope and aspect from DTM
compute_slope_aspect_dtm <- function(
  plot_las,
  save_path_intermediate,
  competition_indices_all,
  inventory_csv = "B_inventory_corrected.csv",
  dtm_resolution = 10,
  make_plots = FALSE,
  read_dtm = TRUE,
  read_path_dataset = NULL,
  dtm_filename = NULL,
  output_csv = NULL
) {
  # --------------------------------------------------
  # Load inventory
  # --------------------------------------------------
  inventory_data <- read.csv(
    file.path(save_path_intermediate, inventory_csv),
    stringsAsFactors = FALSE
  )
  if (ncol(inventory_data) == 1) {
    inventory_data <- read.csv(
      file.path(save_path_intermediate, inventory_csv),
      stringsAsFactors = FALSE,
      sep = ";"
    )
  }

  # --------------------------------------------------
  # Extract only sample trees
  # --------------------------------------------------
  sample_tree_inventory <- inventory_data %>%
    dplyr::filter(sample_tree == TRUE) %>%
    dplyr::select(TreeID, X, Y)

  #if read_dtm = TRUE
  if (read_dtm == TRUE) {
    #read dtm file
    dtm <- raster(file.path(read_path_dataset, dtm_filename))

    # --------------------------------------------------
    # Compute slope and aspect rasters
    # --------------------------------------------------
    slope <- raster::terrain(dtm, "slope", unit = "degrees")
    aspect <- raster::terrain(dtm, "aspect", unit = "degrees")

    #extract slope and aspect
    xy <- as.matrix(sample_tree_inventory[, c("X", "Y")])
    sample_tree_inventory$slope <- round(terra::extract(slope, xy), 2)
    sample_tree_inventory$aspect <- round(terra::extract(aspect, xy), 2)
  } else {
    # --------------------------------------------------
    # Classify ground points
    # --------------------------------------------------
    plot_las_classified <- lidR::classify_ground(
      plot_las,
      lidR::csf(class_threshold = 0.5, cloth_resolution = 0.2),
      last_returns = FALSE
    )

    # --------------------------------------------------
    # Create DTM
    # --------------------------------------------------

    # # Set valid LAS coordinate encoding
    # plot_las_classified@header[["X scale factor"]] <- 0.01
    # plot_las_classified@header[["Y scale factor"]] <- 0.01
    # plot_las_classified@header[["Z scale factor"]] <- 0.01

    # plot_las_classified@header[["X offset"]] <- floor(min(
    #   plot_las_classified$X
    # ))
    # plot_las_classified@header[["Y offset"]] <- floor(min(
    #   plot_las_classified$Y
    # ))
    # plot_las_classified@header[["Z offset"]] <- floor(min(
    #   plot_las_classified$Z
    # ))

    dtm <- lidR::rasterize_terrain(
      plot_las_classified,
      dtm_resolution,
      lidR::tin()
    )

    # --------------------------------------------------
    # Compute slope and aspect rasters
    # --------------------------------------------------
    slope <- terra::terrain(dtm, v = "slope", unit = "degrees")
    aspect <- terra::terrain(dtm, v = "aspect", unit = "degrees")

    # --------------------------------------------------
    # Extract slope and aspect values for sample trees
    # --------------------------------------------------
    xy <- sample_tree_inventory[, c("X", "Y")]
    sample_tree_inventory$slope <- round(terra::extract(slope, xy)[, 2], 2)
    sample_tree_inventory$aspect <- round(terra::extract(aspect, xy)[, 2], 2)
  }

  # --------------------------------------------------
  # Merge with existing data
  # --------------------------------------------------
  final_driver_data <- merge(
    competition_indices_all,
    sample_tree_inventory[, c("TreeID", "slope", "aspect")],
    by = "TreeID",
    all.x = TRUE
  )

  # --------------------------------------------------
  # Optional plots
  # --------------------------------------------------
  if (make_plots) {
    plot(dtm, main = "DTM")
    plot(slope, main = "Slope")
    plot(aspect, main = "Aspect")
  }

  # --------------------------------------------------
  # Save results
  # --------------------------------------------------
  if (!is.null(output_csv)) {
    write.csv(
      final_driver_data,
      output_csv,
      row.names = FALSE
    )
  }

  return(final_driver_data)
}


# Function to remove close points for multiple given TreeIDs using nearest neighbor search
remove_close_points <- function(
  las,
  target_tree_ids,
  distance_threshold = 0.01,
  point_threshold1 = 1000,
  point_threshold2 = 5000
) {
  # Outer loop: iterate over each target TreeID
  for (target_tree_id in target_tree_ids) {
    cat(paste("\n--- Processing target TreeID", target_tree_id, "---\n"))

    # Filter points for the target TreeID
    target_tree_points <- filter_poi(las, TreeID == target_tree_id)

    # If the target tree was already removed or doesn't exist, skip
    if (nrow(target_tree_points@data) == 0) {
      cat(paste(
        "Target TreeID",
        target_tree_id,
        "not found or already removed. Skipping.\n"
      ))
      next
    }

    # Extract coordinates of the target TreeID
    target_coords <- as.matrix(target_tree_points@data[, c("X", "Y", "Z")])

    # Get all unique TreeIDs except the target TreeID
    unique_tree_ids <- unique(las@data$TreeID)
    unique_tree_ids <- unique_tree_ids[unique_tree_ids != target_tree_id]

    # Initialize a list to store close points counts
    close_points_counts <- list()

    # Iterate over each TreeID
    for (tree_id in unique_tree_ids) {
      # Filter points for the current TreeID
      tree_points <- filter_poi(las, TreeID == tree_id)

      # Extract coordinates of the current TreeID
      coords <- as.matrix(tree_points@data[, c("X", "Y", "Z")])

      # Perform nearest neighbor search
      nn_result <- get.knnx(target_coords, coords, k = 1, algorithm = "kd_tree")

      # Extract distances to the nearest neighbors
      distances <- nn_result$nn.dist

      # Count the number of points that are closer than the distance threshold
      close_points_count <- sum(distances < distance_threshold)

      # Store the close points count
      close_points_counts[[as.character(tree_id)]] <- close_points_count

      # Print message about the TreeID and number of close points if there are any close points
      if (close_points_count > 0) {
        cat(paste(
          "TreeID",
          tree_id,
          "has",
          close_points_count,
          "points with close points to TreeID",
          target_tree_id,
          ".\n"
        ))
      }
    }

    # Find the TreeID with the most close points
    max_close_points_tree_id <- as.numeric(names(which.max(unlist(
      close_points_counts
    ))))

    # Check if the TreeID with the most close points exceeds the second threshold
    if (
      !is.na(max_close_points_tree_id) &&
        close_points_counts[[as.character(max_close_points_tree_id)]] >
          point_threshold2
    ) {
      cat(paste(
        "TreeID",
        max_close_points_tree_id,
        "has",
        close_points_counts[[as.character(max_close_points_tree_id)]],
        "points with more than",
        point_threshold2,
        "close points to TreeID",
        target_tree_id,
        ". Removing all points of this TreeID.\n"
      ))
      # Remove all points of the TreeID
      las <- filter_poi(las, TreeID != max_close_points_tree_id)
    }

    # Remove only the close points for each TreeID if they exceed the first threshold
    for (tree_id in unique_tree_ids) {
      # Use [[ ]] to extract the actual number, not a list
      count <- close_points_counts[[as.character(tree_id)]]

      # Skip if no count, or count is 0, or count does not exceed threshold1
      if (is.null(count) || count <= point_threshold1) {
        next
      }

      # Filter points for the current TreeID from the (potentially updated) las
      tree_points <- filter_poi(las, TreeID == tree_id)

      # Skip if the tree was already completely removed in the previous step
      if (nrow(tree_points@data) == 0) {
        next
      }

      # Extract coordinates of the current TreeID
      coords <- as.matrix(tree_points@data[, c("X", "Y", "Z")])

      # Perform nearest neighbor search
      nn_result <- get.knnx(target_coords, coords, k = 1, algorithm = "kd_tree")

      # Extract distances to the nearest neighbors
      distances <- nn_result$nn.dist

      # Identify indices of points that are closer than the distance threshold
      close_points_indices <- which(distances < distance_threshold)

      # Print message about the points being removed
      cat(paste(
        "Removing",
        length(close_points_indices),
        "close points from TreeID",
        tree_id,
        ".\n"
      ))

      # Remove the close points
      # 1. Find the row indices in the FULL las object that belong to this tree_id
      las_row_indices <- which(las@data$TreeID == tree_id)

      # 2. Map the close point indices from the subset back to the full las
      las_close_indices <- las_row_indices[close_points_indices]

      # 3. Remove these specific rows from the full las object
      las <- las[-las_close_indices, ]
    }
  }

  return(las)
}
