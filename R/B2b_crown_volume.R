# Reproduce the five CVs calculated downstream in the original analysis.
# Missing partitions are treated as zero; this can also hide unavailable data.
add_analysis_volume_cvs <- function(data) {
  sectors <- c("N", "NE", "E", "SE", "S", "SW", "W", "NW")
  partitions <- list(
    crown_vol_cardinal_sb_cv = paste0("crown_vol_", sectors),
    crown_vol_cardinal_shcc_cv = paste0("crown_vol_shcc_", sectors),
    crown_vol_cardinal_cc_cv = paste0("crown_vol_centroid_", sectors),
    crown_vol_th_cv = paste0("crown_vol_th_layer_", 1:10),
    crown_vol_ch_cv = paste0("crown_vol_ch_layer_", 1:10)
  )

  for (output in names(partitions)) {
    columns <- partitions[[output]]
    absent <- setdiff(columns, names(data))
    if (length(absent)) {
      warning(sprintf(
        "%s: missing partition columns treated as zero: %s",
        output, paste(absent, collapse = ", ")
      ))
    }
    values <- matrix(NA_real_, nrow = nrow(data), ncol = length(columns))
    present <- which(columns %in% names(data))
    if (length(present)) {
      values[, present] <- as.matrix(data[, columns[present], drop = FALSE])
    }
    values[is.na(values)] <- 0
    means <- rowMeans(values)
    deviations <- apply(values, 1, stats::sd)
    data[[output]] <- ifelse(means == 0, NA_real_, deviations / means)
  }
  data
}

#' Crown volume asymmetry was quantified by partitioning crown points into eight
#' cardinal sectors around the crown centroid and the stem position at crown
#' centroid height. Partition volumes were derived from sector alpha shapes
#' (workflow alpha = 1) and summarized by their coefficient of variation (CV).
#' This function also adds analysis-style CVs for stem-base sectors and height
#' layers. Missing partitions are treated as zero for these analysis-style CVs;
#' the existing rounded CVs use different missing-value handling.
crown_volume_asymmetry2 <- function(
  tree_list = tree_list,
  data = NULL,
  alpha_vol = 1,
  #plot_crown = FALSE,
  verbose = TRUE,
  plot_name = NULL,
  save_path = NULL
) {
  #if data is provided, check if it has the required coluns
  if (!is.null(data)) {
    if (
      !all(
        c(
          "TreeID",
          "cbh",
          "crown_centre_3D_X",
          "crown_centre_3D_Y",
          "stem_x_at_hcc",
          "stem_y_at_hcc"
        ) %in%
          colnames(data)
      )
    ) {
      stop(
        "data must have columns 'TreeID', 'cbh', 
           'crown_centre_3D_X', 'crown_centre_3D_Y', 
           'stem_x_at_hcc' and 'stem_y_at_hcc'"
      )
    }
  } else {
    stop(
      "Error: data is required for computing crown volume asymmetry. 
          Please provide a data frame with TreeID, cbh, crown centroid coords and stem coords at hcc."
    )
  }

  # helper function for computing cardinal sector volumes from a given XY origin
  compute_cardinal_volumes <- function(
    crown_points,
    origin_x,
    origin_y,
    prefix,
    this_id,
    i,
    data,
    alpha_vol
  ) {
    # Compute azimuth from origin to each crown point and assign to sectors
    dx <- crown_points@data$X - origin_x
    dy <- crown_points@data$Y - origin_y
    crown_points@data$azimuth <- (atan2(dx, dy) * 180 / pi) %% 360
    crown_points@data$sector <- cut(
      crown_points@data$azimuth,
      breaks = c(
        "0",
        "22.5",
        "67.5",
        "112.5",
        "157.5",
        "202.5",
        "247.5",
        "292.5",
        "337.5",
        "360"
      ),
      labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW", "N"),
      include.lowest = TRUE
    )

    sectors <- unique(crown_points@data$sector)

    #loop through sectors and compute volume for each
    for (j in 1:length(sectors)) {
      #get sector points
      sector <- sectors[j]
      sector_points <- crown_points[crown_points@data$sector == sector, ]

      col_name <- paste0("crown_vol_", prefix, "_", sector)

      #if <=10 points, skip -> not enough for volume computation
      if (nrow(sector_points) <= 10) {
        #check if column exists, if not create it with NA for this tree
        if (!col_name %in% colnames(data)) {
          data[[col_name]] <- NA
        }
        #fill with 0 for this tree
        data[[col_name]][data$TreeID == this_id] <- 0
        next
      }

      # compute alpha shape and volume
      sector_xyz <- as.matrix(sector_points@data[, c("X", "Y", "Z")])
      storage.mode(sector_xyz) <- "double"
      sector_xyz <- sweep(sector_xyz, 2, apply(sector_xyz, 2, min), "-")
      alpha_shape <- alphashape3d::ashape3d(
        sector_xyz,
        alpha = alpha_vol,
        pert = TRUE
      )
      volume_sector <- round(alphashape3d::volume_ashape3d(alpha_shape), 2)

      #if i = 1 & j = 1, plot sector and alpha shape
      if (i == 1 & j == 1) {
        #if this_id contains "Ü" replace "Ü" with UE
        if (grepl("Ü", this_id)) {
          this_id_save <- gsub("Ü", "UE", this_id)
        } else {
          this_id_save <- this_id
        }

        rgl::open3d()
        #plot sector and alpha shape
        plot3d(
          crown_points@data[, c("X", "Y", "Z")],
          col = "grey",
          size = 1,
          main = paste(
            "Tree ID:",
            this_id_save,
            "Reference:",
            prefix,
            "Sector:",
            sector,
            "Volume:",
            volume_sector
          )
        )
        plot3d(
          sector_points@data[, c("X", "Y", "Z")],
          col = "red",
          size = 3,
          add = TRUE
        )
        plot3d(alpha_shape, col = "lightblue", add = TRUE)
      }

      # Store volume in data frame
      if (!col_name %in% colnames(data)) {
        data[[col_name]] <- NA
      }
      data[[col_name]][data$TreeID == this_id] <- volume_sector
    }

    return(data)
  }

  for (i in seq_along(tree_list)) {
    this_id <- names(tree_list)[i]
    if (verbose) {
      cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")
    }

    # Get tree points from list
    tree_points <- tree_list[[i]]

    # Keep only crown points (points above cbh / scbh)
    crown_points <- tree_points %>%
      lidR::filter_poi(Z >= data$cbh[data$TreeID == this_id])

    #if crown_points is empty, skip to next iteration and print message
    if (nrow(crown_points) <= 10) {
      print(paste("No crown points found for Tree ID:", this_id))
      next
    }

    # --- Cardinal sectors using crown centroid XY ---
    centroid_xy <- c(
      data$crown_centre_3D_X[data$TreeID == this_id],
      data$crown_centre_3D_Y[data$TreeID == this_id]
    )

    #if centroid coords are available compute volume in cardinal sectors
    if (!any(is.na(centroid_xy))) {
      data <- compute_cardinal_volumes(
        crown_points = crown_points,
        origin_x = centroid_xy[1],
        origin_y = centroid_xy[2],
        prefix = "centroid",
        this_id = this_id,
        i = i,
        data = data,
        alpha_vol = alpha_vol
      )
    } else {
      print(paste(
        "No crown centroid coordinates for Tree ID:",
        this_id,
        "Skipping centroid-based cardinal sector volume computation."
      ))
    }

    # --- Cardinal sectors using stem position at hcc XY ---
    shcc_xy <- c(
      data$stem_x_at_hcc[data$TreeID == this_id],
      data$stem_y_at_hcc[data$TreeID == this_id]
    )

    #if stem at hcc coords are available compute volume in cardinal sectors
    if (!any(is.na(shcc_xy))) {
      data <- compute_cardinal_volumes(
        crown_points = crown_points,
        origin_x = shcc_xy[1],
        origin_y = shcc_xy[2],
        prefix = "shcc",
        this_id = this_id,
        i = i,
        data = data,
        alpha_vol = alpha_vol
      )
    } else {
      print(paste(
        "No stem-at-hcc coordinates for Tree ID:",
        this_id,
        "Skipping shcc-based cardinal sector volume computation."
      ))
    }
  } # End of tree loop

  # Compute coefficient of variation across sectors and store in data frame (centroid)
  centroid_cols <- grep("^crown_vol_centroid_", colnames(data), value = TRUE)
  if (length(centroid_cols) > 0) {
    data$crown_vol_centroid_cv <- apply(
      data[, centroid_cols, drop = FALSE],
      1,
      function(x) {
        if (all(is.na(x))) {
          return(NA)
        }
        round(sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE), 2)
      }
    )
  }

  # Compute coefficient of variation across sectors and store in data frame (shcc)
  shcc_cols <- grep("^crown_vol_shcc_", colnames(data), value = TRUE)
  if (length(shcc_cols) > 0) {
    data$crown_vol_shcc_cv <- apply(
      data[, shcc_cols, drop = FALSE],
      1,
      function(x) {
        if (all(is.na(x))) {
          return(NA)
        }
        round(sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE), 2)
      }
    )
  }

  data <- add_analysis_volume_cvs(data)

  #if columns stem_range_z_min and contribution_branch exist, reorder columns to have all between those two in the end
  if (all(c("stem_range_z_min", "contribution_branch") %in% colnames(data))) {
    i1 <- which(colnames(data) == "stem_range_z_min")
    i2 <- which(colnames(data) == "contribution_branch")

    # get full column index range between both columns (inclusive), regardless of order
    block_idx <- seq(min(i1, i2), max(i1, i2))
    other_idx <- setdiff(seq_along(colnames(data)), block_idx)

    data <- data[, c(other_idx, block_idx), drop = FALSE]
  }

  # -- Save updated data frame with new columns ---
  write.csv(
    data,
    file = file.path(save_path, paste0(plot_name, "_all_individual_tree_metrics.csv")),
    row.names = FALSE
  )

  # -- Return updated data frame ---
  return(data)
}
