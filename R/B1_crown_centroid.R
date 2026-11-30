###############################
## B1 Compute crown centroid ##
###############################

#' Compute crown centroid (3D) for individual tree point clouds (normalized &
#' downsampled).
#' The 3D crown centre is the centroid of all crown points in 3D space, which
#' were downsampled via farthest point sampling (FPS) to ensure an even
#' distribution of points across the crown.

## Function to compute crown centre for individual tree point clouds -----------

#' Compute crown centre (3D) for individual tree point clouds (normalized & downsampled)
#'
#' @param tree_list List of LAS files for individual trees to be processed.
#' @param cbh_data Data frame containing crown base height (CBH)
#' information for each tree. The data frame should have columns "TreeID" and
#' "cbh". If NULL (default), all points above cbh will be considered as crown points.
#' @param store_poly Logical flag indicating whether to store the computed crown
#' projection area polygons in a list (default: FALSE).
#' @param plot_crown Logical flag indicating whether to plot the crown projection
#' area and 3D crown with centroid for each tree (default: FALSE).
#' @param verbose Logical flag indicating whether to print progress messages during
#' processing (default: TRUE).
#'
#'
#' @returns A data frame containing the compute 3D crown centre coordinates
#' (X, Y, Z), along with the crown projection area.
#' @export
#'
#' @examples
# Draft description (review against code):
# The crown centroid was calculated as the mean of the 3D coordinates of the downsampled crown points.
compute_crown_centre <- function(
  tree_list = tree_list,
  cbh_data = NULL,
  store_poly = FALSE,
  plot_crown = FALSE,
  verbose = TRUE
) {
  #check if cbh_data is provided and has the required columns
  if (!is.null(cbh_data)) {
    if (!all(c("TreeID", "cbh") %in% colnames(cbh_data))) {
      stop("cbh_data must have columns 'TreeID' and 'cbh'")
    }
  } else {
    stop(
      "Error: cbh_data is required for computing crown centre. Please provide a 
          data frame with TreeID and cbh columns."
    )
  }

  #prepare df to store results
  crown_centre_results <- data.frame(
    TreeID = numeric(),
    crown_proj_area = numeric(),
    crown_centre_3D_X = numeric(),
    crown_centre_3D_Y = numeric(),
    crown_centre_3D_Z = numeric()
  )

  #prepare list to store concave hull polygons
  poly_list <- list()

  for (i in seq_along(tree_list)) {
    this_id <- names(tree_list)[i]

    if (verbose) {
      cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")
    }

    # Get tree points from list
    tree_points <- tree_list[[i]]

    # Keep only crown points (points above cbh / scbh)
    crown_points <- tree_points %>%
      lidR::filter_poi(Z >= cbh_data$cbh[cbh_data$TreeID == this_id])

    #if crown_points is empty, skip to next iteration and print message
    if (nrow(crown_points) <= 10) {
      print(paste("No crown points found for Tree ID:", this_id))
      next
    }

    #Project to 2D (XY only)
    xy <- as.data.frame(crown_points@data[, c("X", "Y")])

    #Compute concave hull for realistic crown shape
    chull <- concaveman::concaveman(as.matrix(xy))

    #Create polygon and calculate centroid & area
    poly <- sf::st_polygon(list(as.matrix(chull)))
    sfc <- sf::st_sfc(poly, crs = sf::st_crs(32632))
    area <- sf::st_area(sfc)

    #Store polygon in list if store_poly = TRUE
    if (store_poly == TRUE) {
      poly_list[[this_id]] <- sfc
    }

    #Plot (if plot_crown = TRUE)
    if (plot_crown == TRUE | i == 1) {
      plot(sfc, col = 'lightgreen', main = "Crown Projection Area")
      points(xy, pch = '.', col = 'black')
    } else if (i == 1) {
      plot(sfc, col = 'lightgreen', main = "Crown Projection Area")
      points(xy, pch = '.', col = 'black')
    }

    ## Compute 3D centroid of all crown points
    crown_centroid_3D <- crown_points@data[, .(mean(X), mean(Y), mean(Z))]

    #if plot_crown = TRUE, plot 3D crown points and 3D centroid
    if (plot_crown == TRUE | i == 1) {
      #rgl::open3d()
      rgl::plot3d(
        crown_points@data[, c("X", "Y", "Z")],
        col = 'forestgreen',
        size = 3
      )
      rgl::points3d(
        crown_centroid_3D[1, 1],
        crown_centroid_3D[1, 2],
        crown_centroid_3D[1, 3],
        col = 'red',
        size = 10
      )
      #rgl::rgl.bringtotop()
    }

    # Store results in the data frame
    crown_centre_results <- rbind(
      crown_centre_results,
      data.frame(
        TreeID = this_id,
        crown_proj_area = round(as.numeric(area), 2),
        crown_centre_3D_X = round(as.numeric(crown_centroid_3D[1, 1]), 2),
        crown_centre_3D_Y = round(as.numeric(crown_centroid_3D[1, 2]), 2),
        crown_centre_3D_Z = round(as.numeric(crown_centroid_3D[1, 3]), 2)
      )
    )
  }

  #Bind new columns to cbh_data
  crown_centre_results_df <- merge(
    cbh_data,
    crown_centre_results,
    by = "TreeID",
    all.x = TRUE
  )

  #Return results as a list with data frame and polygon list
  return(list(
    crown_centre_results = crown_centre_results_df,
    crown_polygons = poly_list
  ))
}
