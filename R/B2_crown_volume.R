#######################################
## B2 Compute crown volume asymmetry ##
#######################################

#' Compute total crown volume and volume asymmetry along tree height, crown
#' height and cardinal direction. Crown volume is computed using alpha shapes.

#' TODO
#' for crown volume along tree_height use cbh or scbh or flexible depending on
#' species?

#' Function to compute total crown volume and volume asymmetry (volume in
#' sections) along tree height, crown height and cardinal direction for
#' individual tree point clouds.
#'
#' @param tree_list List of LAS files for individual trees to be processed.
#' @param data Data frame containing tree information, including TreeID, stem
#' base coordinates, and cbh. The data frame should have columns "TreeID",
#' "stem_base_x", "stem_base_y", "stem_base_z", and "cbh". This data frame will
#' be updated and returned with the computed volume metrics.
#' @param alpha_vol Numeric value specifying the alpha parameter for alpha shape
#' volume computation.
#' @param n_height_layers Numeric value specifying the number of vertical layers
#' to divide the tree into for volume asymmetry analysis along tree height and
#' crown height.
#' @param verbose Logical flag indicating whether to print progress messages
#' during processing (default: TRUE).
#'
#' @returns An updated data frame with new columns for total crown volume,
#' volume in cardinal sectors, and volume in vertical layers.
#' @export
#'
#' @examples

# Draft description (review against code):
# Crown volume asymmetry was quantified by partitioning the crown points into eight cardinal sectors, with the stem base and the stem position at crown centroid height as the origin, and into ten equal-thickness layers along tree height and crown length.
# For each partitioning scheme, partition volumes were derived from sector or layer alphashapes (alpha = 1) and summarized by their coefficient of variation (CV).
compute_volume_asymmetry <- function(
  tree_list = tree_list,
  data = NULL,
  alpha_vol = 1,
  n_height_layers = 10,
  #plot_crown = FALSE,
  verbose = TRUE
) {
  #if data is provided, check if it has the required coluns
  if (!is.null(data)) {
    if (
      !all(
        c("TreeID", "stem_base_x", "stem_base_y", "stem_base_z", "cbh") %in%
          colnames(data)
      )
    ) {
      stop(
        "data must have columns 'TreeID', 'stem_base_x', 
           'stem_base_y', 'stem_base_z' and 'cbh'"
      )
    }
  } else {
    stop(
      "Error: data is required for computing crown volume asymmetry. 
          Please provide a data frame with TreeID, stem base coordinates and cbh."
    )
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

    ## --- Total crown volume ---
    #
    #crown_xyz <- as.matrix(crown_points@data[, c("X","Y","Z")])
    #storage.mode(crown_xyz) <- "double"
    #crown_xyz <- sweep(crown_xyz, 2, apply(crown_xyz, 2, min), "-")
    #alpha_shape <- alphashape3d::ashape3d(crown_xyz, alpha = alpha_vol)
    #volume_total <- round(alphashape3d::volume_ashape3d(alpha_shape),2)
    #
    ## Store total volume in data frame
    #if(!"crown_vol_total" %in% colnames(data)){
    #  data$crown_vol_total <- NA
    #}
    #data$crown_vol_total[data$TreeID == this_id] <- volume_total

    ##plot tree and alpha shape for first tree
    #if(i == 1){
    #  rgl::open3d()
    #  plot3d(crown_points@data[, c("X","Y","Z")], col = "grey", size = 1,
    #         main = paste("Tree ID:", this_id, "Total Crown Volume:", volume_total))
    #  plot3d(alpha_shape, col = "lightblue", add = TRUE)
    #}

    # --- Cardinal sectors ---

    stem_base_xyz <- c(
      data$stem_base_x[data$TreeID == this_id],
      data$stem_base_y[data$TreeID == this_id],
      data$stem_base_z[data$TreeID == this_id]
    )

    #if stem base coords are available compute volume in cardinal sectors
    if (!any(is.na(stem_base_xyz))) {
      # Compute azimuth from stem base to each crown point and assign to sectors
      dx <- crown_points@data$X - stem_base_xyz[1]
      dy <- crown_points@data$Y - stem_base_xyz[2]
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

        #if <=10 points, skip -> not enough for volume computation
        if (nrow(sector_points) <= 10) {
          #check if column exists, if not create it with NA for this tree
          if (!paste0("crown_vol_", sector) %in% colnames(data)) {
            data[paste0("crown_vol_", sector)] <- NA
          }
          #fill with 0 for this tree
          data[[paste0("crown_vol_", sector)]][data$TreeID == this_id] <- 0
          next
        }

        # compute alpha shape and volume
        sector_xyz <- as.matrix(sector_points@data[, c("X", "Y", "Z")])
        storage.mode(sector_xyz) <- "double"
        sector_xyz <- sweep(sector_xyz, 2, apply(sector_xyz, 2, min), "-")
        alpha_shape <- alphashape3d::ashape3d(sector_xyz, alpha = alpha_vol)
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
        if (!paste0("crown_vol_", sector) %in% colnames(data)) {
          data[paste0("crown_vol_", sector)] <- NA
        }
        data[[paste0("crown_vol_", sector)]][
          data$TreeID == this_id
        ] <- volume_sector
      }

      # Compute coefficient of variation across sectors and store in data frame
      crown_vol_cv <- apply(
        data[, grep("crown_vol_", colnames(data))],
        1,
        function(x) {
          if (all(is.na(x))) {
            return(NA)
          }
          round(sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE), 2)
        }
      )
    } else {
      print(paste(
        "No stem base coordinates for Tree ID:",
        this_id,
        "Skipping cardinal sector volume computation."
      ))
    }

    # --- Vertical tree height layers ---

    # Compute relative height of crown points and assign to layers
    z_min <- min(tree_points@data$Z) # tree base
    z_max <- max(tree_points@data$Z) # tree top
    crown_z <- crown_points@data$Z
    z_rel <- (crown_z - z_min) / (z_max - z_min) # relative height 0-1

    breaks <- seq(0, 1, length.out = n_height_layers + 1)
    labels <- paste0("th_layer_", 1:n_height_layers)
    crown_points@data$height_layer <- cut(
      z_rel,
      breaks = breaks,
      labels = labels,
      include.lowest = TRUE
    )

    ##plot tree colored by height layers
    #cols <- rainbow(nlevels(crown_points@data$height_layer))
    #open3d()
    #plot3d(
    #  crown_points@data[, c("X","Y","Z")],
    #  col = cols[as.numeric(crown_points@data$height_layer)],
    #  size = 3
    #)

    #loop through layers and compute volume for each
    for (layer in labels) {
      #get layer points
      layer_points <- crown_points[crown_points@data$height_layer == layer, ]
      #if <=10 points, skip -> not enough for volume computation
      if (nrow(layer_points) <= 10) {
        #check if column exists, if not create it with NA
        if (!paste0("crown_vol_", layer) %in% colnames(data)) {
          data[[paste0("crown_vol_", layer)]] <- NA
        }
        #fill with 0 for this tree
        data[[paste0("crown_vol_", layer)]][data$TreeID == this_id] <- 0
        next
      }

      #compute alpha shape and volume
      layer_xyz <- as.matrix(layer_points@data[, c("X", "Y", "Z")])
      storage.mode(layer_xyz) <- "double"
      layer_xyz <- sweep(layer_xyz, 2, apply(layer_xyz, 2, min), "-")
      alpha_shape <- alphashape3d::ashape3d(layer_xyz, alpha = alpha_vol)
      volume_thl <- round(alphashape3d::volume_ashape3d(alpha_shape), 2)

      #if i = 1 & layer == layers[8], plot layer and alpha shape
      if (i == 1 & layer == "th_layer_8") {
        #if this_id contains "Ü" replace "Ü" with UE
        if (grepl("Ü", this_id)) {
          this_id_save <- gsub("Ü", "UE", this_id)
        } else {
          this_id_save <- this_id
        }

        rgl::open3d()
        plot3d(
          crown_points@data[, c("X", "Y", "Z")],
          col = "grey",
          size = 1,
          main = paste(
            "Tree ID:",
            this_id_save,
            "Height Layer:",
            layer,
            "Volume:",
            volume_thl
          )
        )
        plot3d(
          layer_points@data[, c("X", "Y", "Z")],
          col = "blue",
          size = 3,
          add = TRUE
        )
        plot3d(alpha_shape, col = "lightblue", add = TRUE)
      }

      # Store volume in data frame
      #check if column exists, if not create it
      if (!paste0("crown_vol_", layer) %in% colnames(data)) {
        data[[paste0("crown_vol_", layer)]] <- NA
      }
      data[[paste0("crown_vol_", layer)]][data$TreeID == this_id] <- volume_thl
    }

    # --- Vertical crown height layers ---

    #Compute relative height of crown points above cbh and assign to layers
    z_min_c <- min(crown_z)
    z_max_c <- max(crown_z)
    z_rel_c <- (crown_z - z_min_c) / (z_max_c - z_min_c) # relative height above cbh 0-1

    breaks_c <- seq(0, 1, length.out = n_height_layers + 1)
    labels_c <- paste0("ch_layer_", 1:n_height_layers)
    crown_points@data$crown_height_layer <- cut(
      z_rel_c,
      breaks = breaks_c,
      labels = labels_c,
      include.lowest = TRUE
    )

    #loop through crown height layers and compute volume for each
    for (layer_c in labels_c) {
      #get layer points
      layer_c_points <- crown_points[
        crown_points@data$crown_height_layer == layer_c,
      ]
      #if <=10 points, skip -> not enough for volume computation
      if (nrow(layer_c_points) <= 10) {
        #check if column exists, if not create it with NA
        if (!paste0("crown_vol_", layer_c) %in% colnames(data)) {
          data[[paste0("crown_vol_", layer_c)]] <- NA
        }
        #fill with 0 for this tree
        data[[paste0("crown_vol_", layer_c)]][data$TreeID == this_id] <- 0
        next
      }

      #compute alpha shape and volume
      layer_c_xyz <- as.matrix(layer_c_points@data[, c("X", "Y", "Z")])
      storage.mode(layer_c_xyz) <- "double"
      layer_c_xyz <- sweep(layer_c_xyz, 2, apply(layer_c_xyz, 2, min), "-")
      set.seed(42) # for reproducibility of perturbed alpha shape
      alpha_shape <- alphashape3d::ashape3d(
        layer_c_xyz,
        alpha = alpha_vol,
        pert = TRUE
      )
      #plot the alphashape
      #plot3d(alpha_shape, col = "lightblue", add = TRUE)
      volume_chl <- round(alphashape3d::volume_ashape3d(alpha_shape), 2)

      #if i = 1 & layer == layers[8], plot layer and alpha shape
      if (i == 1 & layer_c == "ch_layer_8") {
        #if this_id contains "Ü" replace "Ü" with UE
        if (grepl("Ü", this_id)) {
          this_id_save <- gsub("Ü", "UE", this_id)
        } else {
          this_id_save <- this_id
        }

        rgl::open3d()
        plot3d(
          crown_points@data[, c("X", "Y", "Z")],
          col = "grey",
          size = 1,
          main = paste(
            "Tree ID:",
            this_id_save,
            "Crown Height Layer:",
            layer_c,
            "Volume:",
            volume_chl
          )
        )
        plot3d(
          layer_c_points@data[, c("X", "Y", "Z")],
          col = "purple",
          size = 3,
          add = TRUE
        )
        plot3d(alpha_shape, col = "lightblue", add = TRUE)
      }

      # Store volume in data frame
      #check if column exists, if not create it
      if (!paste0("crown_vol_", layer_c) %in% colnames(data)) {
        data[[paste0("crown_vol_", layer_c)]] <- NA
      }
      data[[paste0("crown_vol_", layer_c)]][
        data$TreeID == this_id
      ] <- volume_chl
    }
  } # End of tree loop

  # -- Return updated data frame ---
  return(data)
}
