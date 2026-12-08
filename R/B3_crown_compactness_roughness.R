## Function to compute and save  alpha shapes for individual tree crowns and
#  derive crown volume, surface area and compactness ---------------------------

# Match the original downstream analysis, including its handling of missing and
# invalid measurements. The quotient is not rounded further.
compute_crown_complexity_index <- function(volume, surface_area) {
  stopifnot(
    is.numeric(volume),
    is.numeric(surface_area),
    length(volume) == length(surface_area)
  )
  invalid <- function(x) {
    is.nan(x) | (!is.na(x) & (!is.finite(x) | x <= 0))
  }
  if (any(invalid(volume) | invalid(surface_area))) {
    stop("CCI requires positive finite volume and surface area; no rows removed.")
  }
  surface_area / (pi^(1 / 3) * (6 * volume)^(2 / 3))
}

#' Compute alpha shape, compactness and complexity metrics for individual tree crowns.
#' Saves alpha shapes as RDS file and returns a data frame with crown volume,
#' surface area, and compactness for each tree. Compactness is defined as the
#' ratio of crown volume to surface area. Crown complexity is surface area
#' divided by the surface area of an equal-volume sphere, using the reported
#' volume and surface area rounded to two decimal places.
#' 3D crown alpha shapes (workflow alpha = 1) were fit using the alphashape3d
#' R package (Lafarge and Pateiro-Lopez, 2023; package DOI:
#' https://doi.org/10.32614/CRAN.package.alphashape3d) to extract crown volume
#' and surface area for crown metrics. Crown volume was strongly correlated with
#' DBH in the study (Spearman's rho = 0.75), reflecting allometric scaling. To
#' isolate species-specific variation from tree size, a relative crown volume
#' was derived using back-transformed residuals from a species-pooled log-log
#' model with DBH. This downstream calculation is not computed here.
#'
#' @param tree_list Named list of LAS objects for individual trees, with TreeID
#' as names.
#' @param cbh_data Data frame containing TreeID and corresponding crown base
#' height (cbh) for each tree. Used to filter points to crown points only.
#' @param alpha Numeric value for alpha parameter in ashape3d. Controls shape
#' detail (default = 1).
#' @param verbose Logical. If TRUE, prints progress messages and plots the alpha
#' shape for the first tree.
#'
#' @returns A list containing:
#' - `ashape_list`: A named list of ashape3d objects for each tree.
#' - `crown_metrics`: A data frame with columns TreeID, crown_volume,
#' crown_surface_area, crown_compactness, and crown_complexity_index.
#' @export
#'
#' @examples
compute_alphashape_compactness <- function(
  tree_list,
  cbh_data = NULL,
  alpha = 1,
  save_path = NULL,
  verbose = TRUE
) {
  #create list to store alphashapes
  ashape_list <- list()
  #create df to store crown metrics
  crown_metrics <- data.frame(
    TreeID = names(tree_list),
    crown_volume = NA,
    crown_surface_area = NA,
    crown_compactness = NA,
    crown_complexity_index = NA
  )

  #loop through trees in list
  for (i in seq_along(tree_list)) {
    this_id <- names(tree_list)[i]

    cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")

    # Extract current tree las from list
    tree_points <- tree_list[[i]]

    #keep only crown points (points above cbh)
    crown_points <- tree_points %>%
      lidR::filter_poi(Z >= cbh_data$cbh[cbh_data$TreeID == this_id])

    # Compute alpha shape of crown points
    alpha_shape <- alphashape3d::ashape3d(
      as.matrix(crown_points@data[, c("X", "Y", "Z")]),
      alpha = alpha
    )

    # Plot the alpha shape if it is the first tree & verbose is TRUE
    if (i == 1 && verbose) {
      xyz <- as.matrix(tree_points@data[, c("X", "Y", "Z")])
      plot(
        alpha_shape,
        col = "lightblue",
        main = paste("Alpha Shape for TreeID:", this_id)
      )
      rgl::points3d(xyz, col = "red", size = 3)
    }

    #compute crown alphashape volume, surface area, and compactness
    crown_volume <- round(alphashape3d::volume_ashape3d(alpha_shape), 2)
    sn <- alphashape3d::surfaceNormals(alpha_shape)
    crown_surface_area <- round(sum(sqrt(rowSums(sn$normals^2))), 2)
    crown_compactness <- round(crown_volume / crown_surface_area, 2)
    crown_complexity_index <- compute_crown_complexity_index(
      crown_volume, crown_surface_area
    )

    #add to alphashape list
    ashape_list[[this_id]] <- alpha_shape

    #add metrics to df
    crown_metrics$crown_volume[i] <- crown_volume
    crown_metrics$crown_surface_area[i] <- crown_surface_area
    crown_metrics$crown_compactness[i] <- crown_compactness
    crown_metrics$crown_complexity_index[i] <- crown_complexity_index
  } #End of tree loop

  #save all alphashapes in RDS file
  saveRDS(ashape_list, file.path(save_path, "Crown_alphashapes.rds"))

  #Bind crown metrics to tree data
  crown_metrics_df <- merge(
    cbh_data,
    crown_metrics,
    by = "TreeID",
    all.x = TRUE
  )

  #return alphashape list and metrics df
  results <- list(ashape_list = ashape_list, crown_metrics = crown_metrics_df)
  return(results)
}


## Function to compute global radii asymmetry ----------------------------------

#' Compute global radii metrics from triangles stored in the alpha-shape object,
#' including non-boundary triangles. Radii are the distances from the crown
#' centroid to triangle centers, and weighted metrics use triangle areas. Metrics
#' include mean, standard deviation, variance, coefficient of variation (CV),
#' area-weighted CV, and the 90th-10th percentile spread of the radii distribution.
#' The variation in 3D crown radii was computed as the area-weighted CV of
#' distances from the crown centroid to the centroids of triangles stored in
#' the crown alpha-shape object, including non-boundary triangles. In the study,
#' the CV of 3D radius was strongly correlated with crown slenderness
#' (Spearman's rho = 0.78), as very slender or stout crowns inherently exhibit
#' greater radius variance. A relative 3D radius variation metric was derived
#' using back-transformed residuals from a log-log model with crown slenderness.
#' This downstream calculation is not computed here.
#'
#' @param alpha_list Named list of ashape3d objects for each tree, with TreeID
#' as names.
#' @param tree_data Data frame containing TreeID and corresponding centroid
#' coordinates for each tree. Must include columns specified in `centroid_cols`.
#' @param centroid_cols Character vector of column names in `tree_data` that
#' contain the centroid coordinates (default: c("crown_centre_3D_X",
#' "crown_centre_3D_Y", "crown_centre_3D_Z")).
#' @param verbose Logical. If TRUE, prints progress messages and summary
#' statistics for each tree as it processes them.
#'
#' @returns A data frame with columns: TreeID, mean_radius, sd_radius,
#' var_radius, cv_radius, cv_radius_weighted, p90_p10_radius.
#' @export
#'
#' @examples
global_radii_metrics <- function(
  alpha_list,
  tree_data,
  centroid_cols = c(
    "crown_centre_3D_X",
    "crown_centre_3D_Y",
    "crown_centre_3D_Z"
  ),
  verbose = TRUE
) {
  if (is.null(names(alpha_list))) {
    stop("alpha_list must be a named list with TreeID as names.")
  }

  if (!all(centroid_cols %in% colnames(tree_data))) {
    stop("Centroid columns not found in tree_data.")
  }

  results <- vector("list", length(alpha_list))
  names(results) <- names(alpha_list)

  for (i in seq_along(alpha_list)) {
    tree_id <- names(alpha_list)[i]

    if (verbose) {
      cat("Processing TreeID:", tree_id, "(", i, "/", length(alpha_list), ")\n")
    }

    ash <- alpha_list[[i]]

    centroid_row <- tree_data[tree_data$TreeID == tree_id, ]
    if (nrow(centroid_row) == 0) {
      if (verbose) {
        cat("  -> No centroid found. Skipping.\n")
      }
      next
    }
    #if centroid_row is a duplicate of the same row, keep only the first row
    if (nrow(centroid_row) > 1) {
      if (
        centroid_row[1, "crown_centre_3D_X"] !=
          centroid_row[2, "crown_centre_3D_X"] ||
          centroid_row[1, "crown_centre_3D_Y"] !=
            centroid_row[2, "crown_centre_3D_Y"] ||
          centroid_row[1, "crown_centre_3D_Z"] !=
            centroid_row[2, "crown_centre_3D_Z"]
      ) {
        warning(paste(
          "Multiple centroid rows found for TreeID:",
          tree_id,
          "with different coordinates. Using the first row."
        ))
      }
      centroid_row <- centroid_row[1, ]
    }

    centroid <- as.numeric(centroid_row[, centroid_cols])

    # ---- Surface triangles ----
    tri <- ash$triang[, 1:3]
    pts <- ash$x

    # Triangle centres
    tri_centres <- (pts[tri[, 1], ] +
      pts[tri[, 2], ] +
      pts[tri[, 3], ]) /
      3

    # Radii
    diffs <- sweep(tri_centres, 2, centroid, "-")
    radii <- sqrt(rowSums(diffs^2))

    # ---- Triangle areas (for weighting) ----
    # get triangle vertices
    p1 <- pts[tri[, 1], ]
    p2 <- pts[tri[, 2], ]
    p3 <- pts[tri[, 3], ]

    # compute cross product of two edges for each triangle to get area
    cross_prod <- cbind(
      (p2[, 2] - p1[, 2]) *
        (p3[, 3] - p1[, 3]) -
        (p2[, 3] - p1[, 3]) * (p3[, 2] - p1[, 2]),
      (p2[, 3] - p1[, 3]) *
        (p3[, 1] - p1[, 1]) -
        (p2[, 1] - p1[, 1]) * (p3[, 3] - p1[, 3]),
      (p2[, 1] - p1[, 1]) *
        (p3[, 2] - p1[, 2]) -
        (p2[, 2] - p1[, 2]) * (p3[, 1] - p1[, 1])
    )

    # area of triangle is half the magnitude of the cross product
    areas <- 0.5 * sqrt(rowSums(cross_prod^2))

    # ---- Unweighted stats ----
    mean_r <- mean(radii)
    sd_r <- sd(radii)
    var_r <- var(radii)
    cv_r <- sd_r / mean_r

    # ---- Area-weighted stats ----
    w_mean <- sum(areas * radii) / sum(areas)
    w_var <- sum(areas * (radii - w_mean)^2) / sum(areas)
    w_sd <- sqrt(w_var)
    cv_w <- w_sd / w_mean

    # ---- Percentile spread ----
    p90_p10 <- as.numeric(
      quantile(radii, 0.9) -
        quantile(radii, 0.1)
    )

    results[[i]] <- data.frame(
      TreeID = tree_id,
      mean_radius = round(mean_r, 2),
      sd_radius = round(sd_r, 2),
      var_radius = round(var_r, 2),
      cv_radius = round(cv_r, 2),
      cv_radius_weighted = round(cv_w, 2),
      p90_p10_radius = round(p90_p10, 2)
    )

    if (verbose) {
      cat(
        "  -> CV:",
        round(cv_r, 2),
        "| Weighted CV:",
        round(cv_w, 2),
        "| P90-P10:",
        round(p90_p10, 2),
        "\n"
      )
    }
  }

  result_df <- do.call(rbind, results)
  rownames(result_df) <- NULL

  if (verbose) {
    cat("\nFinished computing radii metrics for", nrow(result_df), "trees.\n")
  }

  #bind results to tree data
  results <- merge(
    tree_data,
    result_df,
    by = "TreeID",
    all.x = TRUE
  )

  return(results)
}


## Function to compute local surface roughness (local normal variance) ---------

#' Compute local surface roughness from alpha-shape surface triangles. For each
#' eligible triangle, compute the angle in degrees between its unit normal and
#' the normalized, unweighted mean of its neighbors' unit normals. Neighbors
#' have triangle centers within the specified radius, excluding the triangle
#' itself. The reported roughness is the root mean square of these angles across
#' triangles with at least two neighbors; at least three valid angles are needed.
#' The workflow calculates roughness using neighbourhood radii of 0.5, 1, 2, 3
#' and 5 m. A radius of 3 m was selected for the primary analysis to characterize
#' branch-scale crown structure while retaining a local measure.
#'
#' @param alpha_list Named list of ashape3d objects for each tree, with TreeID
#' as names.
#' @param tree_data Data frame to be updated with roughness metrics. Must contain
#' TreeID column for merging.
#' @param radius Numeric vector of spatial radii (in meters) to define
#' neighborhood for local roughness calculation. Can specify multiple radii to
#' compute metrics at different scales.
#' @param verbose Logical. If TRUE, prints progress messages and summary
#' statistics for each tree as it processes them.
#' @param debug_plot Logical. If TRUE, generates a 3D plot for the first tree
#' and first radius showing: the alpha shape, triangle centers, target triangle,
#' and radius neighbors.
#'
#' @returns A data frame with columns: TreeID, and for each radius r:
#' rms_local_r, mean_neighbors_r (e.g. rms_local_1, mean_neighbors_1 for
#' radius = 1).
#' @export
#'
#' @examples
local_surface_roughness <- function(
  alpha_list,
  tree_data,
  radius = 0.5,
  verbose = TRUE,
  debug_plot = FALSE
) {
  # ensure radius is vector
  radius_vec <- radius

  results <- vector("list", length(alpha_list))
  names(results) <- names(alpha_list)

  debug_done <- FALSE

  for (i in seq_along(alpha_list)) {
    tree_id <- names(alpha_list)[i]

    if (verbose) {
      cat("Processing TreeID:", tree_id, "(", i, "/", length(alpha_list), ")\n")
    }

    ash <- alpha_list[[i]]

    # ---- Boundary normals + centres ----
    sn <- alphashape3d::surfaceNormals(ash)

    normals <- sn$normals
    centres <- sn$centers

    n_tri <- nrow(normals)
    if (is.null(n_tri) || n_tri < 3) {
      next
    }

    # normalize normals into unit vectors
    normals <- normals / sqrt(rowSums(normals^2))

    # container for this tree
    tree_metrics <- data.frame(TreeID = tree_id)

    # ---- Loop over radii ----
    for (r in radius_vec) {
      nn <- RANN::nn2(
        centres,
        centres,
        k = n_tri,
        searchtype = "radius",
        radius = r
      )

      local_angles <- rep(NA_real_, n_tri)
      neighbor_counts <- rep(0, n_tri)

      for (j in 1:n_tri) {
        neighbors <- nn$nn.idx[j, ]
        neighbors <- neighbors[neighbors > 0]
        neighbors <- unique(neighbors)
        neighbors <- neighbors[neighbors != j]

        if (length(neighbors) < 2) {
          next
        }

        neighbor_counts[j] <- length(neighbors)

        # ---- DEBUG PLOT (only once, first radius only) ----
        if (debug_plot && !debug_done && r == radius_vec[1]) {
          open3d()

          plot3d(ash, col = rgb(0.3, 0.6, 1, 0.25), specular = "black")

          points3d(centres, col = "grey70", size = 3)

          points3d(centres[j, , drop = FALSE], col = "red", size = 12)

          points3d(centres[neighbors, , drop = FALSE], col = "orange", size = 7)

          legend3d(
            "topright",
            legend = c(
              "Alpha shape",
              "All centres",
              "Target triangle",
              "Radius neighbors"
            ),
            pch = 16,
            col = c(rgb(0.3, 0.6, 1, 0.5), "grey70", "red", "orange"),
            cex = 1
          )

          title3d(main = paste("Debug:", tree_id, "| radius =", r))

          debug_done <- TRUE
        }

        # compute local average normal direction of neighbors
        local_mean <- colMeans(normals[neighbors, , drop = FALSE])
        # normalize to unit vector
        local_mean <- local_mean / sqrt(sum(local_mean^2))

        # compute angle between target normal and local mean normal via dot product
        dot_val <- sum(normals[j, ] * local_mean)
        dot_val <- max(min(dot_val, 1), -1)

        # convert to angle in degrees
        local_angles[j] <- acos(dot_val) * 180 / pi
      }

      valid <- !is.na(local_angles)
      if (sum(valid) < 3) {
        next
      }

      rms_local <- sqrt(mean(local_angles[valid]^2))
      mean_neigh <- mean(neighbor_counts[neighbor_counts > 0])

      # dynamic column names
      col_rms <- paste0("rms_local_", r)
      col_nei <- paste0("mean_neighbors_", r)

      tree_metrics[[col_rms]] <- round(rms_local, 2)
      tree_metrics[[col_nei]] <- round(mean_neigh, 2)

      if (verbose) {
        cat(
          "  -> radius:",
          r,
          "| RMS:",
          round(rms_local, 2),
          "| Mean neighbors:",
          round(mean_neigh, 2),
          "\n"
        )
      }
    }

    results[[i]] <- tree_metrics
  }

  result_df <- do.call(rbind, results)
  rownames(result_df) <- NULL

  #bind results to tree data
  results <- merge(
    tree_data,
    result_df,
    by = "TreeID",
    all.x = TRUE
  )

  return(results)
}


## Function to compute local surface roughness for one tree and plot results
#  across radii for meaningful radius determination ----------------------------

#' Compute local surface roughness metrics for one tree across a range of radii
#' and plot the results. This function is designed to help determine a meaningful
#' radius for local roughness calculation by showing how the RMS local angle and
#' mean neighbor count change with increasing radius.
#'
#' @param ash An ashape3d object for a single tree crown.
#' @param radii Numeric vector of spatial radii (in meters) to define
#' neighborhood for local roughness calculation. Default is seq(0.3, 5, by = 0.3).
#' @param plot_result Logical. If TRUE, generates two plots: (1) Radius vs RMS
#' Local Angle, and (2) Radius vs Mean Neighbor Count. These plots help visualize
#' how roughness metrics change with radius to inform the choice of a meaningful
#' radius for local roughness calculation.
#'
#' @returns A data frame with columns: radius, rms_local, mean_neighbors,
#' showing the RMS local angle and mean neighbor count for each radius tested.
#' @export
#'
#' @examples
roughness_vs_radius_one_tree <- function(
  ash,
  radii = seq(0.3, 5, by = 0.3),
  plot_result = TRUE
) {
  # Boundary normals + centres
  sn <- alphashape3d::surfaceNormals(ash)
  normals <- sn$normals
  centres <- sn$centers

  normals <- normals / sqrt(rowSums(normals^2))
  n_tri <- nrow(normals)

  results <- data.frame(
    radius = radii,
    rms_local = NA,
    mean_neighbors = NA
  )

  for (i in seq_along(radii)) {
    r <- radii[i]

    nn <- RANN::nn2(
      centres,
      centres,
      k = n_tri,
      searchtype = "radius",
      radius = r
    )

    local_angles <- rep(NA_real_, n_tri)
    neighbor_counts <- rep(0, n_tri)

    for (j in 1:n_tri) {
      neighbors <- nn$nn.idx[j, ]
      neighbors <- neighbors[neighbors > 0]
      neighbors <- unique(neighbors)
      neighbors <- neighbors[neighbors != j]

      if (length(neighbors) < 2) {
        next
      }

      neighbor_counts[j] <- length(neighbors)

      local_mean <- colMeans(normals[neighbors, , drop = FALSE])
      local_mean <- local_mean / sqrt(sum(local_mean^2))

      dot_val <- sum(normals[j, ] * local_mean)
      dot_val <- max(min(dot_val, 1), -1)

      local_angles[j] <- acos(dot_val) * 180 / pi
    }

    valid <- !is.na(local_angles)

    results$rms_local[i] <- sqrt(mean(local_angles[valid]^2))
    results$mean_neighbors[i] <- mean(neighbor_counts[neighbor_counts > 0])
  }

  # ---- Plot ----
  if (plot_result) {
    par(mfrow = c(1, 2))

    plot(
      results$radius,
      results$rms_local,
      type = "b",
      pch = 16,
      xlab = "Radius (m)",
      ylab = "RMS Local Angle (deg)",
      main = "Roughness vs Radius"
    )

    plot(
      results$radius,
      results$mean_neighbors,
      type = "b",
      pch = 16,
      xlab = "Radius (m)",
      ylab = "Mean Neighbor Count",
      main = "Neighborhood Size vs Radius"
    )
  }

  return(results)
}
