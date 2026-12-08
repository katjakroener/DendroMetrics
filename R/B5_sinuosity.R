########################
## B5 Crown sinuosity ##
########################

#' Function to compute crown sinuosity for each tree in the list. Sinuosity is
#' defined as the sum of horizontal distances from each slice's convex-hull
#' vertex mean to its orthogonal projection on the axis, divided by the vertical
#' extent of crown points. The axis runs from the mean XY of input points in the
#' inclusive CBH +/- cb_slice_width band, at Z = CBH, to the previously computed
#' crown centroid. This point mean is not necessarily the stem center. Axis
#' azimuth is clockwise from +Y toward +X, matching stem lean (north-based when
#' +Y is north and +X is east).
#' Crown sinuosity follows Martin-Ducup et al. (2016;
#' https://doi.org/10.1016/j.foreco.2016.04.047). The zenith angle of the
#' symmetry axis describes crown lean magnitude. In the workflow, the crown is
#' divided into 0.5-m slices along the axis; each horizontal distance is rounded
#' to 0.01 m before summing. In the study, crown sinuosity scaled linearly with
#' crown lateral extent (Spearman's rho = 0.81), so it was scaled by maximum
#' crown radius to remove this size effect. This downstream step is not
#' calculated here.
#'
#' @param tree_list List of LAS files for individual trees to be processed.
#' Each LAS file should contain point cloud data with columns `X`, `Y`, `Z`.
#' @param tree_data Data frame containing tree-level information, including
#' `TreeID`, `cbh`, and crown centre coordinates (`crown_centre_3D_X`,
#' `crown_centre_3D_Y`, `crown_centre_3D_Z`). The function will add new columns
#' for the computed main axis zenith, azimuth, and sinuosity. The `TreeID`
#' column must match the names of `tree_list`.
#' @param cb_slice_width Numeric (meters). Half-width of the CBH band used for
#' the axis-base XY mean (default: 0.2).
#' @param sinuosity_slice_width Numeric (meters). Width of slices along the
#' symmetry axis for computing the convex hull and distances (default: 0.5).
#' @param verbose Logical flag indicating whether to print progress messages
#' during processing (default: TRUE).
#'
#' @returns An updated `tree_data` data frame with new columns for
#' `main_axis_zenith`, `main_axis_azimuth`, and `sinuosity` for each tree.
#' @export
#'
#' @examples
compute_sinuosity <- function(
  tree_list = NULL,
  tree_data = NULL,
  cb_slice_width = 0.2,
  sinuosity_slice_width = 0.5,
  verbose = TRUE
) {
  #check if cbh_data is provided and has the required columns
  if (!is.null(tree_data)) {
    if (
      !all(
        c(
          "TreeID",
          "cbh",
          "crown_centre_3D_X",
          "crown_centre_3D_Y",
          "crown_centre_3D_Z"
        ) %in%
          colnames(tree_data)
      )
    ) {
      stop("tree_data must have columns 'TreeID' and 'cbh'")
    }
  } else {
    stop(
      "Error: tree_data is required for computing crown centre. Please provide a 
         data frame with TreeID, cbh, crown_centre_3D_X, crown_centre_3D_Y, and 
         crown_centre_3D_Z columns."
    )
  }

  ## loop through trees in list ---
  for (i in seq_along(tree_list)) {
    this_id <- names(tree_list)[i]

    if (verbose) {
      cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")
    }

    ## Get tree points from list ---
    tree_points <- tree_list[[i]]

    ## get inclusive band around cbh ---
    cb_slice <- tree_points[
      tree_points$Z >=
        (tree_data$cbh[tree_data$TreeID == this_id] - cb_slice_width) &
        tree_points$Z <=
          (tree_data$cbh[tree_data$TreeID == this_id] + cb_slice_width),
    ]

    #if there are not enough points in the slice, skip to next tree
    if (nrow(cb_slice) < 10) {
      if (verbose) {
        cat(
          "Not enough points in cbh slice for TreeID:",
          this_id,
          "- skipping.\n"
        )
      }
      next
    }

    # Alternative stem-circle estimate (not used):
    #cb_circle <- CspStandSegmentation::ransac_circle_fit(data =
    #                        as.data.frame(cb_slice@data[, c("X", "Y")]),
    #                        n_iterations = 1000)
    #cb_result = data.frame(TreeID = this_id,
    #                       cb_centre_X = cb_circle$circle[1],
    #                       cb_centre_Y = cb_circle$circle[2],
    #                       cb_radius = cb_circle$circle[3])

    ## compute cb centre as mean of points in cb slice ---
    cb_result <- data.frame(
      TreeID = this_id,
      cb_centre_X = mean(cb_slice@data$X),
      cb_centre_Y = mean(cb_slice@data$Y),
      cb_centre_Z = tree_data$cbh[tree_data$TreeID == this_id]
    )

    ## get symmetry axis (line from cb centre to crown centre) ---
    crown_centre <- tree_data[
      tree_data$TreeID == this_id,
      c("crown_centre_3D_X", "crown_centre_3D_Y", "crown_centre_3D_Z")
    ]
    cb_centre <- c(
      cb_result[1, c("cb_centre_X", "cb_centre_Y")],
      tree_data$cbh[tree_data$TreeID == this_id]
    )

    #compute symmetry axis vector
    v <- as.numeric(crown_centre) - as.numeric(cb_centre)

    #normalize the vector
    v_norm <- v / sqrt(sum(v^2))

    ## compute zenith and azimuth ---
    zenith <- acos(v_norm[3]) * 180 / pi
    azimuth <- (atan2(v_norm[1], v_norm[2]) * 180 / pi) %% 360

    ## get crown points (points above cbh) ---
    crown_pts <- tree_points[
      tree_points$Z >= (tree_data$cbh[tree_data$TreeID == this_id]),
    ]

    ## project crown points onto symmetry axis and slice them ---
    pts <- as.matrix(crown_pts@data[, c("X", "Y", "Z")])

    # Vector from cb centre to each point
    w <- sweep(pts, 2, as.numeric(cb_centre))

    # Projection (scalar t per point)
    t_vals <- w %*% v_norm
    t_vals <- t_vals - min(t_vals) #set min to 0 to avoid negative slice ids

    #slice crown points into layers of specified width along the symmetry axis
    slice_id <- floor(t_vals / sinuosity_slice_width)
    crown_pts@data$slice_id <- slice_id

    ## plot 3d and color points by slice_id if id = 1 ---
    if (i == 1) {
      slice_fac <- factor(slice_id)
      n <- length(levels(slice_fac))

      cols <- viridis::viridis(n, option = "turbo")

      perm <- c(seq(1, n, by = 2), seq(2, n, by = 2))
      cols <- cols[perm]

      rgl::plot3d(
        crown_pts@data$X,
        crown_pts@data$Y,
        crown_pts@data$Z,
        col = cols[slice_fac]
      )
      #add points for cb centre and crown centre
      rgl::points3d(
        cb_centre[1],
        cb_centre[2],
        cb_centre[3],
        col = "red",
        size = 10
      )
      rgl::points3d(
        crown_centre$crown_centre_3D_X,
        crown_centre$crown_centre_3D_Y,
        crown_centre$crown_centre_3D_Z,
        col = "blue",
        size = 10
      )
      #add symmetry axis line
      rgl::lines3d(
        x = c(cb_centre[1], crown_centre$crown_centre_3D_X),
        y = c(cb_centre[2], crown_centre$crown_centre_3D_Y),
        z = c(cb_centre[3], crown_centre$crown_centre_3D_Z),
        col = "green",
        lwd = 2
      )
    }

    # get unique slice ids and sort them
    slice_ids_sorted <- sort(unique(slice_id))

    ## create empty df to store distances from hull centre to axis point ---
    dist_df <- data.frame(
      slice_id = numeric(),
      slice_height = numeric(),
      n_slice_pts = numeric(),
      dist_hull_axis = numeric()
    )

    ##loop through slices and compute distances between hull centre and axis ---
    for (j in slice_ids_sorted) {
      #print slice id
      #if (verbose) cat("Processing slice", j, "for TreeID:", this_id, "\n")

      slice_pts <- crown_pts[crown_pts@data$slice_id == j, ]

      #save n slice points in slice_pts_n
      slice_pts_n <- nrow(slice_pts)

      if (nrow(slice_pts) < 5) {
        if (verbose) {
          cat(
            "Not enough points in slice",
            j,
            "for TreeID:",
            this_id,
            "- skipping.\n"
          )
        }

        #fill empty row in dist_df with NA values for this slice
        dist_df <- rbind(
          dist_df,
          data.frame(
            slice_id = j,
            slice_height = NA,
            n_slice_pts = slice_pts_n,
            dist_hull_axis = NA
          )
        )

        next
      }

      #fit convex hull and compute centre
      hull_indices <- geometry::convhulln(
        slice_pts@data[, c("X", "Y", "Z")],
        options = "FA"
      )$hull
      hull_points <- slice_pts@data[unique(as.vector(hull_indices)), .(X, Y, Z)]
      hull_center <- colMeans(hull_points)

      ## Compute the projection of the hull center point onto the line defined by
      # the crown base and v_norm vector (symmetry axis)
      t <- sum((hull_center - as.numeric(cb_centre)) * v_norm)

      # The projected point need not be at the hull center's height.
      axis_point <- as.numeric(cb_centre) + t * v_norm

      #if i = 1 and j = 5, plot crown points, hull, hull center, axis point, and line
      #from hull center to axis point
      if (i == 1 & j == 5) {
        rgl::plot3d(
          crown_pts@data$X,
          crown_pts@data$Y,
          crown_pts@data$Z,
          col = "lightblue"
        )
        rgl::points3d(
          hull_points$X,
          hull_points$Y,
          hull_points$Z,
          col = "blue",
          size = 8
        )
        rgl::points3d(
          hull_center[1],
          hull_center[2],
          hull_center[3],
          col = "red",
          size = 10
        )
        rgl::points3d(
          axis_point[1],
          axis_point[2],
          axis_point[3],
          col = "green",
          size = 10
        )
        rgl::lines3d(
          x = c(hull_center[1], axis_point[1]),
          y = c(hull_center[2], axis_point[2]),
          z = c(hull_center[3], axis_point[3]),
          col = "purple",
          lwd = 2
        )
      }

      #dist from hull center to axis point
      dist <- round(sqrt(sum((hull_center[1:2] - axis_point[1:2])^2)), 2)

      #extend distance df
      dist_df <- rbind(
        dist_df,
        data.frame(
          slice_id = j,
          slice_height = round(hull_center[3], 2),
          n_slice_pts = slice_pts_n,
          dist_hull_axis = dist
        )
      )
    }

    ## compute sinuosity ---
    crown_length <- max(crown_pts@data$Z) - min(crown_pts@data$Z)
    sinuosity <- sum(dist_df$dist_hull_axis, na.rm = TRUE) / crown_length

    ## save results in tree_data ---
    tree_data$main_axis_zenith[tree_data$TreeID == this_id] <- round(zenith, 2)
    tree_data$main_axis_azimuth[tree_data$TreeID == this_id] <- round(
      azimuth,
      2
    )
    tree_data$sinuosity[tree_data$TreeID == this_id] <- round(sinuosity, 2)
  } #End of tree loop

  #return updated tree_data with new columns for main axis zenith, azimuth, and
  #sinuosity
  return(tree_data)
}
