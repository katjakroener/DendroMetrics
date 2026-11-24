#############################
## Individual trees master ##
## compute all metrics     ##
#############################

## currently using locally adapted version of .process_trunk_slices!

## Set up ----------------------------------------------------------------------

#load libraries
source("R/metric_paths.R")
# metric_root <- metric_data_root()

# 2. Detach the package if it is currently loaded
if ("package:CspStandSegmentation" %in% search()) {
  detach("package:CspStandSegmentation", unload = TRUE, character.only = TRUE)
}

# 3. Define the new library folder and create it if it doesn't exist
lib_stem <- file.path(tempdir(), "stem_lib") # Replace with a permanent path if needed
if (!dir.exists(lib_stem)) {
  dir.create(lib_stem, recursive = TRUE)
}

# Set the environment variable so metric_load_csp() can find it
Sys.setenv(TREE_SPACE_CSP_STEM_LIBRARY = lib_stem)

# 4. Install the specific branch into the new library
# Note: Use "JulFrey/CspStandSegmentation" instead of the full URL
devtools::install_github(
  "JulFrey/CspStandSegmentation",
  ref = "StemInventory",
  lib = lib_stem,
  force = TRUE
)

# 5. Load the package from the custom library
metric_load_csp("TREE_SPACE_CSP_STEM_LIBRARY")

# 6. Verify the loaded version and branch details from that specific library
packageDescription("CspStandSegmentation", lib.loc = lib_stem)

# detach(CspStandSegmentation)
# lib_stem =
# devtools::install_github(
#   'https://github.com/JulFrey/CspStandSegmentation',
#   ref = "StemInventory",
#   lib = lib_stem,
#   force = TRUE
# )
# metric_load_csp("TREE_SPACE_CSP_STEM_LIBRARY")
# packageDescription("CspStandSegmentation")
# library(lidR)
# library(deldir)
# library(dplyr)
# library(sf)
# library(rgl)
# library(viridis)
# library(alphashape3d)
# library(geometry)
# library(FNN)
# library(RANN)
# library(ggplot2)
# library(torch)
# torch::torch_randn(2, 3)
# library(torchvision)
# library(data.table)
# library(raster)
# library(FNN)

#load functions
source("R/BX_crown_metrics_master.R")
source("R/B2b_crown_volume.R")
source("R/CX_stem_metrics_master.R")
source("R/X_find_neighbors.R")
source("R/D1_complementarity.R")
source("R/E2_competition_indices.R")
source("R/Ex_neighborhood_functions.R")
source("R/Ez_Neighborhood_helper.R")


## Set up CPU device for torch and load the stem quality CNN model checkpoint
# Load the working checkpoint explicitly on CPU
ckpt <- metric_checkpoint()
stopifnot(file.exists(ckpt))

cpu <- torch::torch_device("cpu")

obj <- CspStandSegmentation::circlecnn_load_checkpoint(
  ckpt,
  device = cpu,
  use_pretrained = FALSE
)
obj$model$eval()

# Replace the cache used internally by .predict_circle()
if (!exists(".stemq_cache", envir = .GlobalEnv, inherits = FALSE)) {
  assign(
    ".stemq_cache",
    new.env(parent = emptyenv()),
    envir = .GlobalEnv
  )
}

.stemq_cache$ctx <- list(
  model = obj$model,
  device = cpu
)


# ## Configurations ------------------------------------------------------------------
# config <- list(
#   base_path = metric_root,
#   #dataset_names = rep("LB", 25),
#   dataset_names = c("LB", "LB", "LB"),
#   plot_names = c("WA_88", "KE_4", "BA_32"),
#   tree_pattern = "\\.las$",
#   read_pattern = "_plot.laz",
#   main_species = c("QR"),
#   make_plots = TRUE
# )

## Function to compute all metrics and environmental drivers -------------------------
metrics_computation <- function(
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
  if (!dir.exists(read_path_dataset)) {
    stop("Plot directory not found: ", read_path_dataset)
  }
  read_path_las <- paste0(read_path_dataset, "/individual_trees/downsampled/")
  read_path_las2 <- paste0(read_path_dataset, "/individual_trees/normalized/")
  save_path <- read_path_dataset
  save_path_intermediate <- paste0(read_path_dataset, "/intermediate_results/")

  #prepare input data
  #input_data <- prepare_input_data(read_path_dataset, config, i = i)

  ## Read metadata ------------------------------------------------------------------
  meta_data <- read.csv(paste0(read_path, "/Metadata_master.csv"), sep = "\t")
  #if ncol still 1, try sep = ";"
  if (ncol(meta_data) == 1) {
    meta_data <- read.csv(paste0(read_path, "/Metadata_master.csv"), sep = ";")
  }
  #head(meta_data)
  meta_data_plot <- meta_data %>% dplyr::filter(plot_name == .env$plot_name)
  head(meta_data_plot)

  ## Read in csv data ------------------------------------------------------------

  tree_data <- read.csv(paste0(
    read_path_dataset,
    "/",
    plot_name,
    "_tree_data2.csv"
  ))
  #head(tree_data)
  if (ncol(tree_data) == 1) {
    tree_data <- read.csv(
      paste0(
        read_path_dataset,
        "/",
        plot_name,
        "_tree_data2.csv"
      ),
      sep = ";"
    )
  }

  ## Keep only sample trees (tree_data$SampleTree == TRUE)
  tree_data <- tree_data %>% filter(SampleTree == TRUE)
  # Keep only trees that are in sample_ids$TreeID
  #read sample_ids
  sample_ids <- read.csv(
    paste0(
      read_path_dataset,
      "/SampleIDs.csv"
    ),
    sep = ";"
  )
  if (ncol(sample_ids) == 1) {
    sample_ids <- read.csv(
      paste0(
        read_path_dataset,
        "/SampleIDs.csv"
      ),
      sep = ","
    )
  }
  #keep only those lines with TreeID_short in sample_ids$TreeID
  tree_data <- tree_data %>% filter(TreeID_short %in% sample_ids$TreeID)

  head(tree_data)

  #if tree_height.y exists and not tree_height, rename
  if (
    "tree_height.y" %in%
      names(tree_data) &&
      !("tree_height" %in% names(tree_data))
  ) {
    names(tree_data)[names(tree_data) == "tree_height.y"] <- "tree_height"
  }
  head(tree_data)

  ## Read in .las files ----------------------------------------------------------
  files <- list.files(
    path = read_path_las,
    pattern = ".las",
    full.names = TRUE
  )

  #extract tree IDs from file names (same logic as below), then pre-filter files
  file_ids <- gsub(".las", "", basename(files))
  file_ids <- gsub("_norm_downsC$", "", file_ids)
  files <- files[file_ids %in% tree_data$TreeID]
  files

  tree_list <- list()
  for (j in seq_along(files)) {
    tree_list[[j]] <- lidR::readLAS(files[j])
    #name the list element with the tree ID (remove pattern and .las)
    tree_id <- gsub(".las", "", basename(files[j]))
    names(tree_list)[j] <- tree_id
  }
  #if names in tree_list are long (include pattern _norm_downsC), shorten them to TreeID only (remove pattern)
  names(tree_list) <- gsub("_norm_downsC$", "", names(tree_list))

  #Plot first tree to check
  lidR::plot(tree_list[[1]], color = "Z", size = 3, bg = "grey20")

  ## Run crown metrics master function --------------------------------------------

  #remove duplicated TreeIDs in tree_data
  #tree_data <- tree_data[!duplicated(tree_data$TreeID), ]

  start_time <- Sys.time()
  crown_metrics_results <- crown_metrics_master(
    tree_list = tree_list,
    tree_data = tree_data,
    save_path = save_path,
    save_path_intermediate = save_path_intermediate,
    verbose_general = TRUE,
    verbose_functions = TRUE,
    save_intermediate = TRUE
  )
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  print(paste(
    "Time taken for crown metrics master function:",
    round(time_taken, 2)
  ))

  ## Read in normalized but not downsampled .las files ----------------------------------------------------------

  # Sample tree IDs only
  sample_ids <- tree_data %>%
    filter(SampleTree == TRUE) %>%
    pull(TreeID)

  files <- list.files(
    path = read_path_las2,
    pattern = ".las",
    full.names = TRUE
  )

  # Extract TreeID from filename: ".../NO_12_FS_0_norm.las" -> "NO_12_FS_0"
  file_ids <- basename(files) %>%
    sub("\\.las$", "", .) %>% # remove extension
    sub("_norm$", "", .) # remove suffix

  # Keep only files that are sample trees
  files_keep <- files[file_ids %in% sample_ids]
  ids_keep <- file_ids[file_ids %in% sample_ids]

  # Read only sample-tree LAS files
  tree_list2 <- lapply(files_keep, lidR::readLAS)
  names(tree_list2) <- ids_keep

  #Plot first tree to check
  lidR::plot(tree_list2[[1]], color = "Z", size = 3, bg = "grey20")

  ## Run stem metrics master function --------------------------------------------

  #load CNN checkpoint path
  .stemq_cache <- new.env(parent = emptyenv())
  .stemq_cache$ctx <- make_circle_ctx()
  assign(".stemq_cache", .stemq_cache, envir = .GlobalEnv)

  #adapt crown_metrics_results sh
  #rename sh to sh_notanalysis
  crown_metrics_results <- crown_metrics_results %>%
    dplyr::rename(sh_notanalysis = sh)
  #for conifers (PA, PS, PM) use cbh as sh for stem metrics,
  # for broadleaves keep sh_notanalysis (which is cbh)
  crown_metrics_results <- crown_metrics_results %>%
    mutate(
      sh = ifelse(
        Species %in% c("PA", "PS", "PM"),
        cbh,
        sh_notanalysis
      )
    )

  #if species is conifer and ORIGINAL sh is lower than cbh, set sh to sh_notanalysis (which is original sh)
  crown_metrics_results <- crown_metrics_results %>%
    mutate(
      sh = ifelse(
        Species %in% c("PA", "PS", "PM") & sh_notanalysis < cbh,
        sh_notanalysis,
        sh
      )
    )

  # #set sh and sh_notanalysis to 19.57 for TreeID_short == 89
  # crown_metrics_results <- crown_metrics_results %>%
  #   mutate(
  #     sh = ifelse(TreeID_short == 89, 19.57, sh),
  #     sh_notanalysis = ifelse(TreeID_short == 89, 19.57, sh_notanalysis)
  #   )

  #verify cpu
  ctx_used <- getFromNamespace(
    ".get_circle_ctx",
    "CspStandSegmentation"
  )()

  print(ctx_used$device)
  print(identical(ctx_used$model, obj$model))
  print(environment(process_trunk_slices_KK))
  print(find.package("CspStandSegmentation"))

  start_time2 <- Sys.time()
  stem_metrics_results <- stem_metrics_master(
    tree_list = tree_list2,
    tree_data = crown_metrics_results,
    ckpt_path = ckpt,
    cbh_notes = NULL,
    #save_path = save_path,
    save_path_intermediate = save_path_intermediate,
    plot_name = plot_name,
    verbose_general = TRUE,
    verbose_functions = TRUE,
    seed = 42,
    p_min = 0.6,
    plot_results = FALSE
  )
  end_time2 <- Sys.time()
  time_taken2 <- end_time2 - start_time2
  print(paste(
    "Time taken for stem metrics master function:",
    round(time_taken2, 2)
  ))

  ## Crown volume asymmetry 2nd part ---------------------------------------------------
  #read all individual tree metrics data
  tree_metrics_data <- read.csv(file.path(
    save_path_intermediate,
    paste0(plot_name, "_stem_and_crown_metrics.csv")
  ))

  #compute crown volume asymmetry for all trees
  all_tree_metrics <- crown_volume_asymmetry2(
    tree_list = tree_list,
    data = tree_metrics_data,
    save_path = save_path,
    plot_name = plot_name,
    alpha_vol = 1
  )

  #save all_tree_metrics to csv
  write.csv(
    all_tree_metrics,
    paste0(
      read_path_dataset,
      "/",
      plot_name,
      "_all_individual_tree_metrics.csv"
    ),
    row.names = FALSE
  )

  # #read all tree metrics again & inventory
  # tree_metrics <- read.csv(file.path(
  #   read_path_dataset,
  #   paste0(plot_name, "_all_individual_tree_metrics.csv")
  # ))

  #if meta_data_plot$dataset_type == "neighbors_explicit" or "neighbors_implicit", add distance to hull to all tree metrics
  if (
    meta_data_plot$dataset_type == "neighbors_explicit" |
      meta_data_plot$dataset_type == "neighbors_implicit"
  ) {
    #read B_inventory_corrected
    inventory_data <- read.csv(file.path(
      save_path_intermediate,
      "B_inventory_corrected.csv"
    ))
    if (ncol(inventory_data) == 1) {
      inventory_data <- read.csv(
        file.path(
          save_path_intermediate,
          "B_inventory_corrected.csv"
        ),
        sep = ";"
      )
    }
    #replace Species == "Quersp" with "QR"
    inventory_data$Species <- gsub("Quersp", "QR", inventory_data$Species)
    head(inventory_data)

    #keep only the lines in tree_data$TreeID
    inventory_data_sub <- inventory_data %>% filter(sample_tree == TRUE)

    ##read all individual tree metrics again
    #all_tree_metrics <- read.csv(paste0(
    #  read_path_dataset,
    #  "/",
    #  plot_name,
    #  "_all_individual_tree_metrics.csv"
    #), sep=";")
    #head(all_tree_metrics)

    #merge distance to hull to all tree metrics
    all_tree_metrics2 <- merge(
      all_tree_metrics,
      inventory_data_sub[, c("TreeID", "distance_to_hull")],
      by.x = "TreeID_short",
      by.y = "TreeID"
    )
    head(all_tree_metrics2)

    #write it again
    write.csv(
      all_tree_metrics2,
      paste0(
        read_path_dataset,
        "/",
        plot_name,
        "_all_individual_tree_metrics.csv"
      ),
      row.names = FALSE
    )
    #read it in again
    all_tree_metrics <- read.csv(paste0(
      read_path_dataset,
      "/",
      plot_name,
      "_all_individual_tree_metrics.csv"
    ))

    #prepare input data
    input_data <- prepare_input_data(read_path_dataset, config, i = i)

    #if input_data$all_tree_data is not in right format, skip to next
    if (ncol(input_data$all_tree_data) == 1) {
      warning(
        "input_data$all_tree_data has only one column, skipping to next dataset!"
      )
      next
    }
    if (is.na(input_data$all_tree_data$offset_x[1])) {
      warning(
        "input_data$all_tree_data$offset_x has NAs, skipping to next dataset!"
      )
      next
    }
    if (typeof(input_data$all_tree_data$TreeID) != "integer") {
      warning(
        "input_data$all_tree_data$TreeID is not of type integer, skipping to next dataset!"
      )
      next
    }

    ## Neighborhood part ###########################################################

    # Read files --------------------------------------------------------------------

    # #read inventory again
    # inventory_data <- read.csv(file.path(
    #   save_path_intermediate,
    #   "B_inventory_corrected.csv"
    # ))

    #compute inventory summary
    inventory_summary <- summarize_inventory(
      inventory_data = inventory_data,
      plot_name = plot_name,
      save_path = save_path,
      make_plot = TRUE
    )

    ## Read and prepare csv data ----------------------------------------------------------

    ## Merge
    all_data <- merge(
      inventory_data,
      tree_data,
      by = "TreeID",
      all.x = TRUE
    ) %>%
      dplyr::rename(DBH = DBH.x) %>%
      dplyr::select(-DBH.y)

    ## 3. Inventory competition indices ---------------------------------------------

    cat(paste("Computing radial competition indices for", plot_name))

    tree_data_CI <- compute_radial_indices(
      tree_data = input_data$tree_data,
      #tree_data = df,
      all_data = all_data,
      save_path = save_path_intermediate
    )

    ## 4. Compute 3D competition ----------------------------------------------------

    cat(paste("Computing 3D competition indices for", plot_name))

    #if (config$dataset_names[i] != "HW") {

    ## Read plot las ------
    plot_las <- load_plot_las_clean(read_path_dataset, config, i = i)
    #}

    # Extract sample tree LAS
    sample_ids <- tree_data_CI$TreeID

    sample_trees_las <- extract_sample_tree_las(
      plot_las = plot_las,
      sample_ids = sample_ids
    )

    # Compute 3D competition indices
    CIs_3D_df <- compute_3D_competition(
      plot_las = plot_las,
      sample_trees_las = sample_trees_las
    )
    head(CIs_3D_df)

    ## Merge & Save
    tree_data_CI_3D <- merge_3D_results(
      tree_data_CI = tree_data_CI,
      CIs_3D_df = CIs_3D_df,
      save_path = save_path_intermediate
    )

    ## Read in again
    tree_data_CI_3D <- read.csv(file.path(
      save_path_intermediate,
      "D_radial_and_3D_indices.csv"
    ))

    ## 5. Find structural neighbors -------------------------------------------------

    #if meta_data_plot$dataset_type == "neighbors_explicit", start structural neighbors part
    if (meta_data_plot$dataset_type == "neighbors_explicit") {
      cat(paste("Finding structural neighbors for", plot_name))

      # all_data2 <- merge(
      #   inventory_data,
      #   input_data$tree_data,
      #   by = "TreeID",
      #   all.x = TRUE
      # ) %>%
      #   dplyr::rename(DBH = DBH.x) %>%
      #   dplyr::select(-DBH.y)

      # # Prepare sample trees
      # sample_tree_data <- prepare_sample_tree_data(
      #   all_data = all_data2,
      #   min_hull_distance = 5
      # )

      # Read proximity neighbors from file (.Rdata)
      load(file.path(
        save_path_intermediate,
        "Ea_proximity_neighbors.Rdata"
      ))

      # Structural neighbor identification
      results <- run_structural_neighbor_identification(
        read_path = read_path_dataset,
        #tree_path = read_path_las2,
        config = config,
        all_tree_data = input_data$all_tree_data,
        proximity_neighbors = proximity_neighbors,
        exclude_ids = input_data$exclude_ids,
        save_path = save_path_intermediate,
        i = i,
        processing_type = "parallel",
        workers = 2
      )

      #results_neigh <- results$neighbors_info
      #results_neigh_true <- results$neighbors_info_true

      ## 6. Crown complementarity ---------------------------------------------------

      cat(paste("Computing crown complementarity for", plot_name))

      neighbors_data <- load_structural_neighbor_pairs(
        save_path = save_path_intermediate
      )

      results_merged <- compute_crown_complementarity(
        neighbors_data = neighbors_data,
        read_path_las = read_path_las,
        tree_pattern = config$tree_pattern,
        tree_data = input_data$all_tree_data,
        output_csv_path = file.path(
          save_path_intermediate,
          "F_complementarity.csv"
        ),
        dist_filter = 3,
        voxres = 0.05,
        alpha = 1,
        redo_normalize = TRUE,
        processing_type = "sequential",
        workers = 5
      )

      ## 7. Compute structural neighbors competition indices ------------------------

      cat(paste(
        "Computing structural neighbor competition indices for",
        plot_name
      ))

      competition_indices_all <- compute_structural_competition_indices(
        read_path = read_path,
        save_path_intermediate = save_path_intermediate,
        complementarity_csv = "F_complementarity.csv",
        inventory_3d_csv = "D_radial_and_3D_indices.csv",
        tree_data = input_data$tree_data,
        inventory_data = inventory_data
      )

      head(competition_indices_all)
    } else {
      #print message
      cat(paste(
        "Skipping structural neighbors and complementarity for",
        plot_name,
        "because dataset_type is not 'neighbors_explicit'."
      ))
    }

    ## 8. Compute slope and aspect per tree ----------------------------------------

    #if meta_data_plot$dataset_type == "neighbors_implicit", set tree_data_CI_3D to competition_indices_all
    if (meta_data_plot$dataset_type == "neighbors_implicit") {
      competition_indices_all <- tree_data_CI_3D
    }

    cat(paste("Computing slope and aspect for", plot_name))

    final_driver_data <- compute_slope_aspect_dtm(
      plot_las = plot_las,
      save_path_intermediate = save_path_intermediate,
      competition_indices_all = competition_indices_all,
      inventory_csv = "B_inventory_corrected.csv",
      dtm_resolution = 10,
      make_plots = config$make_plots,
      read_dtm = FALSE,
      read_path_dataset = read_path_dataset,
      dtm_filename = "dtm_0p1m.tif",
      output_csv = file.path(read_path_dataset, "All_external_drivers.csv")
    )

    head(final_driver_data)

    # Print a message indicating the end of the analysis
    cat(paste("Finished neighborhood analysis for", plot_name))
  } else {
    #print message
    cat(paste(
      "Skipping neighborhood analysis for",
      plot_name,
      "because dataset_type is not 'neighbors_explicit' or 'neighbors_implicit'."
    ))
  } #end of neighborhood analysis (plot_level) I
}
