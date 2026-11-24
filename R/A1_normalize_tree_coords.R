###########################
## 01 Normalizing coords ##
###########################

#' After Whole point cloud inventory has been conducted, coordinates of
#' individual trees are now normalized to a local coordinate system centered
#' at (minx, miny, minz).

#Function to normalize coordinates of individual tree crowns -------------------

#' Normalize coordinates of individual tree crowns to a local coordinate system
#'
#' @param tree_list List of LAS files for individual trees to be normalized.
#' @param max_dbh Maximum DBH value to consider for valid DBH estimation. If
#' computed DBH exceeds this value, it will be set to NA (default: NULL).
#' @param read_path Directory path to read individual tree LAS files (default: NULL, reads from current working directory).
#' @param save_las Logical flag indicating whether to save normalized LAS files (default: TRUE).
#' @param save_pattern Pattern to append to original filename for normalized LAS files (default: "_norm.las").
#' @param save_path Directory path to save normalized LAS files (default: NULL, saves in current working directory).
#' @param verbose Logical flag indicating whether to print progress messages (default: TRUE).
#'
#' @returns
#' @export
#'
#' @examples
normalize_coords <- function(
  tree_list,
  max_dbh = NULL,
  read_path = NULL,
  save_las = TRUE,
  save_pattern = "_norm.las",
  save_path = NULL,
  verbose = TRUE
) {
  #create empty df to store global offsets
  offsets_df <- data.frame(
    TreeID = character(),
    offset_x = numeric(),
    offset_y = numeric(),
    offset_z = numeric(),
    stem_base_x = numeric(),
    stem_base_y = numeric(),
    stem_base_z = numeric(),
    DBH = numeric(),
    tree_height = numeric()
  )

  #Get all tree ids
  tree_ids <- sub("\\.la[sz]$", "", tree_list, ignore.case = TRUE)

  #Initialize list to store normalized crowns
  tree_las_list <- vector("list", length(tree_list))
  names(tree_las_list) <- tree_ids

  #Loop through trees in list
  for (i in seq_along(tree_list)) {
    this_id <- tree_ids[i]

    if (verbose) {
      cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")
    }

    # Read tree las
    tree_points <- lidR::readLAS(paste0(read_path, "/", tree_list[i]))

    if (lidR::is.empty(tree_points)) {
      next
    }

    # ----------------------------
    # 0️⃣ Conduct outlier removal
    # ----------------------------

    # try noise classification; if it fails, keep original points unchanged
    tree_points <- tryCatch(
      {
        lidR::classify_noise(tree_points, lidR::sor(k = 20, m = 20))
        # k = neighbors, m = sd multiplier (smaller m = stricter)
      },
      error = function(e) {
        message(
          "Skipping noise filtering for ",
          this_id,
          " (",
          tree_list[i],
          "): ",
          e$message
        )
        tree_points # return unmodified LAS
      }
    )

    #show noise points if first tree
    if (i == 1) {
      lidR::plot(tree_points, color = "Classification", bg = "grey20", size = 3)
    }
    #print message how many points were removed as noise
    num_noise <- sum(tree_points@data$Classification == lidR::LASNOISE)
    cat("Removed", num_noise, "noise points from", this_id, "\n")

    # keep non-noise points
    tree_points <- lidR::filter_poi(tree_points, Classification != lidR::LASNOISE)

    # ----------------------------
    # 1️⃣ Normalize coordinates to local system (minx, miny, minz)
    # ----------------------------

    # Get minimum coordinates
    min_x <- min(tree_points@data$X)
    min_y <- min(tree_points@data$Y)
    min_z <- min(tree_points@data$Z)

    # Normalize coordinates by subtracting minimum values
    tree_points@data <- dplyr::mutate(
      tree_points@data, X = X - min_x, Y = Y - min_y, Z = Z - min_z
    )

    #summary(tree_points@data[, c("X","Y","Z")])

    # Reset header offset to match new coordinates
    tree_points@header@PHB$`X offset` <- 0
    tree_points@header@PHB$`Y offset` <- 0
    tree_points@header@PHB$`Z offset` <- 0

    # Store normalized LAS object in list
    tree_las_list[[this_id]] <- tree_points

    # ----------------------------
    # 2️⃣ Compute stem base coordinates, DBH, and tree height in GLOBAL coordinates
    # ----------------------------

    #get the first 30 cm of Z and fit circle to get stem base coordinates
    stem_base_points <- tree_points[tree_points@data$Z <= 0.3, ]
    #plot(stem_base_points@data$X, stem_base_points@data$Y)

    #compute stem base coords via RANSAC circle fit if there are enpugh points
    if (nrow(stem_base_points) > 10) {
      stem_base_xyz <- CspStandSegmentation::ransac_circle_fit(
        data = as.data.frame(stem_base_points@data[, c("X", "Y")]),
        n_iterations = 1000,
        distance_threshold = 0.02
      )

      #store stem base coordinates and offsets in offsets df
      offsets_df <- rbind(
        offsets_df,
        data.frame(
          TreeID = this_id,
          offset_x = min_x,
          offset_y = min_y,
          offset_z = min_z,
          stem_base_x = stem_base_xyz$circle[1],
          stem_base_y = stem_base_xyz$circle[2],
          stem_base_z = 0,
          DBH = NA,
          tree_height = NA
        )
      )
    } else {
      offsets_df <- rbind(
        offsets_df,
        data.frame(
          TreeID = this_id,
          offset_x = min_x,
          offset_y = min_y,
          offset_z = min_z,
          stem_base_x = NA,
          stem_base_y = NA,
          stem_base_z = NA,
          DBH = NA,
          tree_height = NA
        )
      )
    }

    # ----------------------------
    # 3️⃣ Get DBH slice and compute DBH
    # ----------------------------

    dbh_slice <- tree_points[
      tree_points@data$Z >= 1.2 &
        tree_points@data$Z <= 1.4,
    ]
    if (nrow(dbh_slice) > 10) {
      dbh_circle <- CspStandSegmentation::ransac_circle_fit(
        data = as.data.frame(dbh_slice@data[, c("X", "Y")]),
        n_iterations = 1000
      )
      dbh_result <- round(dbh_circle$circle[3] * 2, 2) #diameter = radius * 2

      #if DBH is larger than max_dbh, set to NA and print message
      if (dbh_result > max_dbh) {
        dbh_result <- NA
        print(paste(
          "DBH for Tree ID:",
          this_id,
          "is larger than max_dbh. Setting to NA."
        ))
      }

      #save result
      offsets_df$DBH[offsets_df$TreeID == this_id] <- dbh_result
    }

    ## Compute tree height (Zmax - Zmin)
    offsets_df$tree_height[offsets_df$TreeID == this_id] <- round(
      max(tree_points@data$Z) - min(tree_points@data$Z),
      2
    )

    # Optionally save normalized LAS file
    if (save_las) {
      output_filename <- paste0(this_id, save_pattern)
      output_pathname <- paste0(save_path, "/", output_filename)
      lidR::writeLAS(tree_points, output_pathname)
    }
  }

  #return offsets
  return(list(result_data = offsets_df, tree_las_list = tree_las_list))
}


normalize_coords_clean <- function(
  tree_list,
  read_path,
  max_dbh = NULL,
  save_las = FALSE,
  save_pattern = "_local.las",
  save_path = NULL,
  verbose = TRUE
) {
  offsets_df <- data.frame(
    TreeID = character(),
    stem_base_global_x = numeric(),
    stem_base_global_y = numeric(),
    stem_base_global_z = numeric(),
    DBH = numeric(),
    tree_height = numeric(),
    stringsAsFactors = FALSE
  )

  for (file in tree_list) {
    this_id <- sub("\\.la[sz]$", "", file, ignore.case = TRUE)

    if (verbose) {
      cat("Processing:", this_id, "\n")
    }

    tree <- lidR::readLAS(file.path(read_path, file))

    if (lidR::is.empty(tree)) {
      next
    }

    # ----------------------------
    # 0️⃣ Conduct outlier removal
    # ----------------------------

    tree <- lidR::classify_noise(tree, lidR::sor(k = 20, m = 20))
    # k = neighbors, m = sd multiplier (smaller m = stricter)

    #show noise points if first tree
    if (file == tree_list[1]) {
      lidR::plot(tree, color = "Classification", bg = "grey20", size = 3)
    }
    # keep non-noise points
    tree <- lidR::filter_poi(tree, Classification != lidR::LASNOISE)

    #print message how many points were removed as noise
    num_noise <- sum(tree@data$Classification == lidR::LASNOISE)
    cat("Removed", num_noise, "noise points from", this_id, "\n")

    # ----------------------------
    # 1️⃣ Compute stem base in GLOBAL coordinates
    # ----------------------------

    min_z_global <- min(tree$Z)

    stem_slice_global <- tree[tree$Z <= (min_z_global + 0.3), ]

    if (nrow(stem_slice_global) > 10) {
      circle_global <- CspStandSegmentation::ransac_circle_fit(
        data = stem_slice_global@data[, c("X", "Y")],
        n_iterations = 1000,
        distance_threshold = 0.02
      )

      stem_base_global_x <- circle_global$circle[1]
      stem_base_global_y <- circle_global$circle[2]
      stem_base_global_z <- min_z_global
    } else {
      stem_base_global_x <- NA
      stem_base_global_y <- NA
      stem_base_global_z <- NA
    }

    # ----------------------------
    # 2️⃣ Compute DBH in GLOBAL coordinates
    # ----------------------------

    dbh_slice <- tree[
      tree$Z >= (min_z_global + 1.2) &
        tree$Z <= (min_z_global + 1.4),
    ]

    if (nrow(dbh_slice) > 10) {
      dbh_circle <- CspStandSegmentation::ransac_circle_fit(
        data = dbh_slice@data[, c("X", "Y")],
        n_iterations = 1000
      )

      dbh_value <- dbh_circle$circle[3] * 2

      if (!is.null(max_dbh) && dbh_value > max_dbh) {
        dbh_value <- NA
      }
    } else {
      dbh_value <- NA
    }

    # ----------------------------
    # 3️⃣ Compute height (global)
    # ----------------------------

    tree_height <- max(tree$Z) - min(tree$Z)

    # ----------------------------
    # 4️⃣ Create LOCAL version (optional)
    # ----------------------------

    tree_local <- tree

    min_x <- min(tree$X)
    min_y <- min(tree$Y)

    tree_local@data$X <- tree$X - min_x
    tree_local@data$Y <- tree$Y - min_y
    tree_local@data$Z <- tree$Z - min_z_global

    if (save_las) {
      out_file <- file.path(save_path, paste0(this_id, save_pattern))
      lidR::writeLAS(tree_local, out_file)
    }

    # ----------------------------
    # 5️⃣ Store results
    # ----------------------------

    offsets_df <- rbind(
      offsets_df,
      data.frame(
        TreeID = this_id,
        stem_base_global_x = stem_base_global_x,
        stem_base_global_y = stem_base_global_y,
        stem_base_global_z = stem_base_global_z,
        DBH = dbh_value,
        tree_height = tree_height
      )
    )
  }

  return(offsets_df)
}
