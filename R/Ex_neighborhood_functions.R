############################
## Neighborhood functions ##
############################

library(ggplot2)
library(dplyr)


summarize_inventory <- function(
  inventory_data,
  plot_name,
  save_path,
  crs = 32632,
  min_dbh_m = 0,
  make_plot = TRUE
) {
  # Convert to sf and compute convex hull
  inventory_sf <- sf::st_as_sf(
    inventory_data,
    coords = c("X", "Y"),
    crs = crs,
    remove = FALSE
  )
  hull <- sf::st_convex_hull(sf::st_union(inventory_sf))
  hull_area_m2 <- as.numeric(sf::st_area(hull))

  # Optional plot
  if (make_plot) {
    plot(
      sf::st_geometry(inventory_sf),
      pch = 16,
      col = "blue",
      main = paste("Inventory Points with Convex Hull:", plot_name),
      xlab = "X",
      ylab = "Y"
    )
    plot(hull, add = TRUE, border = "red", lwd = 2)
  }

  # Basal area (DBH in m)
  dbh_m <- inventory_data$DBH
  keep <- !is.na(dbh_m) & dbh_m >= min_dbh_m

  ba_plot_m2 <- sum(pi * (dbh_m[keep] / 2)^2, na.rm = TRUE)
  ba_ha_m2_ha <- ba_plot_m2 * 10000 / hull_area_m2

  # Summary stats
  inventory_summary <- data.frame(
    Plot = plot_name,
    Convex_Hull_Area_m2 = round(hull_area_m2, 2),
    Basal_Area_m2 = round(ba_plot_m2, 2),
    Basal_Area_ha = round(ba_ha_m2_ha, 2),
    Mean_DBH_m = round(mean(inventory_data$DBH, na.rm = TRUE), 2),
    SD_DBH_m = round(sd(inventory_data$DBH, na.rm = TRUE), 2),
    Mean_Height_m = round(mean(inventory_data$Height, na.rm = TRUE), 2),
    SD_Height_m = round(sd(inventory_data$Height, na.rm = TRUE), 2)
  )

  # Save CSV
  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
  }
  write.csv(
    inventory_summary,
    file.path(save_path, paste0(plot_name, "_inventory_summary.csv")),
    row.names = FALSE
  )

  return(inventory_summary)
}


find_base_coordinates_raster_KK <- function(
  las,
  res = 0.1,
  zmin = 0.5,
  zmax = 2,
  q = 0.975,
  eps = 0.2
) {
  if (!lidR::is(las, "LAS")) {
    stop("las has to be a LAS object.")
  }
  if (!all(is.numeric(c(zmin, zmax, res, q, eps)))) {
    stop("zmin, zmax, res, q and eps have to be numeric.")
  }
  normalized <- T
  if (!("Zref" %in% names(las@data))) {
    normalized <- F
    las <- lidR::classify_ground(
      las,
      lidR::csf(class_threshold = 0.05, cloth_resolution = 0.05),
      last_returns = F
    )
    dtm <- lidR::rasterize_terrain(las, 0.5, lidR::tin())
    las <- lidR::normalize_height(las, lidR::tin(), dtm = dtm)
  }

  slice <- lidR::filter_poi(las, Z > zmin & Z < zmax)
  #save slice laz
  lidR::writeLAS(slice, paste0(plot_name, "_dbh_slice.laz"))

  density <- lidR::pixel_metrics(slice, length(Z), res = res)
  height <- lidR::pixel_metrics(slice, mean(Z), res = res)
  q_dens <- quantile(terra::values(density), probs = q, na.rm = T)
  seed_rast <- terra::as.points(density > q_dens)
  seed_rast <- as.data.frame(
    terra::subset(seed_rast, seed_rast$V1 == 1),
    geom = "XY"
  )
  seed_rast <- cbind(
    seed_rast,
    data.frame(
      cluster = dbscan::dbscan(
        seed_rast[,
          c("x", "y")
        ],
        eps = eps,
        minPts = 1
      )$cluster
    )
  )
  seed_rast <- aggregate(seed_rast, by = list(seed_rast$cluster), mean)[, 3:5]
  if (normalized) {
    z_vals <- terra::extract(height, seed_rast[, 1:2])
    if (any(is.na(z_vals))) {
      z_vals[is.na(z_vals)] <- mean(c(zmin, zmax))
    }
  } else {
    z_vals <- terra::extract(dtm, seed_rast[, 1:2])[, 2]
    if (any(is.na(z_vals))) {
      z_vals[is.na(z_vals)] <- mean(terra::values(dtm))
    }
  }
  seed_rast <- cbind(seed_rast, z_vals[, 2])[, c(1, 2, 4, 3)]
  colnames(seed_rast) <- c("X", "Y", "Z", "TreeID")

  #return(seed_rast)
  #return both seed rast and height
  return(list(seed_rast = seed_rast, height = height))
}


perform_stand_segmentation <- function(
  las,
  plot_results = FALSE,
  save_path_intermediate,
  plot_name
) {
  #if TreeID or Zref or Z_norm exist in LAS@data, remove
  if ("TreeID" %in% names(las@data)) {
    las <- las %>% remove_lasattribute("TreeID")
  }
  if ("Zref" %in% names(las@data)) {
    las <- las %>% remove_lasattribute("Zref")
  }
  if ("Z_norm" %in% names(las@data)) {
    las <- las %>% remove_lasattribute("Z_norm")
  }

  #############################################################
  # Section 3: Ground Classification & Height Normalization
  #############################################################
  # The following steps are optional. Normalizing the point cloud can improve the speed
  # of the find_base_coordinates_raster function when using the Csp package.

  # 3.1: Classify Ground Points
  # Set sloop_smooth = TRUE if the site has a steep slope.

  #print message
  cat("Classifying ground points...\n")

  las <- las %>%
    classify_ground(
      csf(
        sloop_smooth = TRUE,
        class_threshold = 0.2,
        cloth_resolution = 0.2,
        rigidness = 2
      ),
      last_returns = FALSE
    )

  # Verify ground classification by plotting the filtered ground points.
  # If the pattern is discontinuous or contains holes, adjust parameters accordingly.
  if (plot_results) {
    plot(filter_ground(las))
  }
  # 3.2: Normalize Height
  # Normalize the point cloud using the knnidw() algorithm.

  cat("Normalizing height values...\n")

  las <- las %>%
    normalize_height(
      knnidw(),
      na.rm = TRUE,
      add_lasattribute = TRUE,
      Wdegenerated = FALSE
    )

  # Create a new attribute "Z_norm" representing the normalized height.
  las <- las %>% add_lasattribute(las$Z, "Z_norm", "Z_norm")

  #############################################################
  # Section 4: Determine Tree Base Coordinates
  #############################################################
  # Identify tree positions as starting points for segmentation.

  cat("Determining tree base coordinates...\n")

  base_results = find_base_coordinates_raster_KK(las, eps = 0.5)
  map <- base_results$seed_rast
  height_rast <- base_results$height

  # Plot tree positions (for on-screen visualization)
  plot(
    map$X,
    map$Y,
    xlab = "X Coordinate",
    ylab = "Y Coordinate",
    main = "Tree Positions",
    pch = 19
  )

  # Save the tree positions plot as a PDF with TreeID labels.
  #pdf("C:/Users/FAWF/Desktop/Sattelmuehle_dgl1/C_TEMP_FILES/tree_positions.pdf")
  pdf(paste0(save_path_intermediate, plot_name, "_tree_positions.pdf"))

  plot(
    map$X,
    map$Y,
    xlab = "X Coordinate",
    ylab = "Y Coordinate",
    main = "Tree Positions",
    pch = 19
  )
  text(map$X, map$Y, labels = map$TreeID, pos = 4, offset = 0.5)
  dev.off()
  Sys.sleep(1) # Let system finalize the write

  # Save the tree positions as a CSV file for further use in segmentation and analysis.
  write.csv(
    map,
    file = paste0(save_path_intermediate, plot_name, "_tree_positions.csv"),
    row.names = FALSE
  )
  #save normalized las file for later use in segmentation
  writeLAS(
    las,
    file.path(paste0(save_path_intermediate, plot_name, "_normalized.laz"))
  )

  #vectorize map for dtm extraction
  mp <- vect(map, geom = c("X", "Y"), crs = crs(height_rast))

  z_from_height <- terra::extract(height_rast, mp)[, 2]
  #z_from_dtm    <- terra::extract(dtm, mp)[,2]

  # new Z = height raster, but use DTM for NAs
  #z_final <- ifelse(is.na(z_from_height), z_from_dtm, z_from_height)

  map$Z[is.na(map$Z)] <- z_from_height[is.na(map$Z)]
  head(map)

  #where Z is still empty (outside plot range?) assing Z mean of map$Z
  mean_z <- mean(map$Z, na.rm = TRUE)
  map$Z[is.na(map$Z)] <- mean_z

  head(map)
  #############

  #############################################################
  # Section 5: Tree Segmentation
  #############################################################

  cat("Segmenting trees...\n")

  # Filter out points below 0.3 m and segment the trees using 12 CPU cores. Adjust the number of cores accordingly to your pc.
  las <- las %>%
    filter_poi(Z >= 0.3) %>%
    add_geometry(n_cores = 14) %>%
    csp_cost_segmentation(
      map,
      Voxel_size = 0.5,
      N_cores = 12,
      S_w = 0.5,
      N_trees = 3
    )

  # Quick look at the data attributes
  head(las@data)

  #############################################################
  # Section 6: Clean Up LAS Attributes
  #############################################################

  cat("Cleaning up LAS attributes and saving results...\n")

  # Remove unnecessary attributes to free up memory for additional attributes like "TreeID".
  las <- las %>%
    remove_lasattribute('x_vox') %>%
    remove_lasattribute('y_vox') %>%
    remove_lasattribute('z_vox') %>%
    remove_lasattribute('Return Number') %>%
    remove_lasattribute('Amplitude') %>%
    # remove_lasattribute('Reflectance') %>%  # Keep if needed
    remove_lasattribute('Deviation') %>%
    remove_lasattribute('Curvature') %>%
    # remove_lasattribute('Linearity') %>%    # Keep if needed
    # remove_lasattribute('Planarity') %>%     # Keep if needed
    remove_lasattribute('Sphericity') %>%
    remove_lasattribute('Anisotropy')
  # remove_lasattribute('Verticality')       # Keep if needed

  # Update the LAS object after attribute removal
  las <- las %>% las_quantize() %>% las_update()

  #############################################################
  # Section 7: Write Processed LAS File to Disk
  #############################################################
  # Export the processed LAS file with ground segmentation.
  #writeLAS(las, file.path("P:/Sylvanus/Sattelmuehle/Segmentation/CspStandSegmentation",
  #                        "Sattelmuehle_dgl1_1cm_redo_segmented.las"))

  #replace Infinite values in dist, dist2, dist3 with NA
  las@data$dist[is.infinite(las@data$dist)] <- NA
  las@data$dist2[is.infinite(las@data$dist2)] <- NA
  las@data$dist3[is.infinite(las@data$dist3)] <- NA

  #create new attribute dist_sub (dist-dist2)
  las@data$dist_sub <- las@data$dist2 - las@data$dist
  las <- add_lasattribute_manual(
    las,
    las@data$dist_sub,
    "dist_sub",
    desc = "Difference between dist2 and dist",
    type = "double"
  )

  #plot las by dist_sub
  #lidR::plot(las, color = "dist_sub")
  summary(las@data)

  writeLAS(
    las,
    file.path(paste0(save_path_intermediate, plot_name, "_segm.laz"))
  )

  #############################################################
  # Section 8: (Optional) Unnormalize the Point Cloud
  #############################################################
  # Uncomment the following lines if you wish to restore the original height values.
  # This may be useful if branches or other features appear discontinuous due to normalization.

  las@data$Z <- las@data$Zref
  las <- las %>% las_quantize() %>% las_update()
  writeLAS(
    las,
    file.path(paste0(
      save_path_intermediate,
      plot_name,
      "_segm_unnormalized.laz"
    ))
  )
}


# Function to exclude/mark edge trees ------------------------------------------

mark_edge_trees <- function(
  inv_data,
  buffer_size = 10,
  sample_tree_data,
  plot_inventory = TRUE
) {
  #if plot_inventory == TRUE, create plot
  if (plot_inventory == TRUE) {
    #plot X and Y
    ggplot(inv_data, aes(x = X, y = Y, size = DBH, color = DBH)) +
      geom_point() +
      geom_text(aes(label = TreeID), vjust = -1, size = 3) +
      theme_minimal() +
      labs(title = "Tree Inventory with Edge Trees Marked")

    #plot DBH ~ Height
    ggplot(inv_data, aes(y = Height, x = DBH)) +
      geom_point() +
      theme_minimal() +
      labs(title = "DBH vs Height with Edge Trees Marked")
  }

  #create convex hull around tree positions
  tree_coords = inv_data[, c("X", "Y")]
  tree_coords_sf = st_as_sf(tree_coords, coords = c("X", "Y"))
  hull = st_convex_hull(st_union(tree_coords_sf))

  #if plot_inventory == TRUE, add to plot
  if (plot_inventory == TRUE) {
    #add to plot
    ggplot(inv_data, aes(x = X, y = Y, size = DBH, color = DBH)) +
      geom_point() +
      geom_text(aes(label = TreeID), vjust = -1, size = 3) +
      geom_sf(
        data = hull,
        fill = NA,
        color = "red",
        size = 1,
        inherit.aes = FALSE
      ) +
      theme_minimal() +
      labs(title = "Tree Inventory with Edge Trees Marked")
  }

  #if sample_tree_data does have crown_max_radius use 2*crown_max_radius as buffer size, otherwise use 10 m
  #else use fixed buffer for all trees
  #for each sample tree, check whether 2*crown_max_radius or 10 m is larger and use that as buffer size
  if ("crown_max_radius" %in% colnames(sample_tree_data)) {
    sample_tree_data = sample_tree_data %>%
      mutate(buffer_size = pmax(2 * crown_max_radius, 10))
  } else {
    sample_tree_data$buffer_size = buffer_size
  }

  #mark all sample trees in inv_data
  inv_data$sample_tree = inv_data$TreeID %in% sample_tree_data$TreeID
  #if plot_inventory == TRUE, add plot with colored sample trees
  if (plot_inventory == TRUE) {
    ggplot(inv_data, aes(x = X, y = Y, size = DBH, color = sample_tree)) +
      geom_point() +
      geom_text(aes(label = TreeID), vjust = -1, size = 3) +
      theme_minimal() +
      labs(title = "Tree Inventory with Sample Trees Marked")
  }

  for (i in 1:nrow(sample_tree_data)) {
    tree_id = sample_tree_data$TreeID[i]
    buffer_size = sample_tree_data$buffer_size[i]

    #create inside buffer of buffer_size meters
    hull_buffer = st_buffer(hull, dist = -buffer_size)

    #check if tree is inside buffer
    #if tree_id is not in inventory, skip and print warning
    if (tree_id %in% inv_data$TreeID == FALSE) {
      warning(paste(
        "TreeID",
        tree_id,
        "not found in inventory data. Skipping edge tree marking for this tree."
      ))
      #set edge_tree to NA for this tree
      inv_data$edge_tree[inv_data$TreeID == tree_id] <- NA
      inv_data$buffer_size[inv_data$TreeID == tree_id] <- NA
      inv_data$distance_to_hull[inv_data$TreeID == tree_id] <- NA
      next
    }

    tree_point = st_point(c(
      inv_data$X[inv_data$TreeID == tree_id],
      inv_data$Y[inv_data$TreeID == tree_id]
    ))
    inside_buffer = st_within(tree_point, hull_buffer, sparse = FALSE)[1, 1]

    #mark edge tree
    inv_data$edge_tree[inv_data$TreeID == tree_id] <- !inside_buffer

    #for all trees, save buffer size
    inv_data$buffer_size[inv_data$TreeID == tree_id] <- buffer_size

    #for all trees, save distance to outer hull
    inv_data$distance_to_hull[inv_data$TreeID == tree_id] <- round(
      st_distance(tree_point, st_boundary(hull)),
      2
    )
  }

  #if plot_inventory == TRUE, add colored edge trees to plot
  if (plot_inventory == TRUE) {
    ggplot(inv_data, aes(x = X, y = Y, size = DBH, color = edge_tree)) +
      geom_point() +
      geom_text(aes(label = TreeID), vjust = -1, size = 3) +
      theme_minimal() +
      labs(title = "Tree Inventory with Edge Trees Marked")
  }

  return(inv_data)
}
