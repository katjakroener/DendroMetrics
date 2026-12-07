## Function to voxelize plot point cloud ---------------------------------------

#' Voxelize the plot point cloud to create a grid of occupied voxels, which can
#' be used for efficient neighbor searches.
#'
#' @param las The LAS object containing the point cloud data for the plot.
#' @param voxel_size The size of each voxel in the grid (default: 0.2 meters).
#' This determines the resolution of the voxelization.
#'
#' @returns A data frame with columns "vx", "vy", "vz", and "TreeID" representing
#' the voxel coordinates and associated tree IDs for occupied voxels in the plot.
#' @export
#'
#' @examples
voxelize_plot <- function(las, voxel_size = 0.2) {
  df <- las@data[, c("X", "Y", "Z", "TreeID")]

  df$vx <- floor(df$X / voxel_size)
  df$vy <- floor(df$Y / voxel_size)
  df$vz <- floor(df$Z / voxel_size)

  # unique occupied voxels
  voxels <- unique(df[, c("vx", "vy", "vz", "TreeID")])

  return(voxels)
}


## Function to save individual trees of specified ID ---------------------------

#' Save individual tree point clouds as separate LAS files based on specified
#' tree IDs.
#'
#' @param las The LAS object containing the point cloud data of a forest plot or
#' patch, including multiple trees.
#' @param tree_ids A vector of tree IDs for which individual point clouds should
#' be extracted and saved as separate LAS files. These IDs should correspond to
#' the "TreeID" field in the LAS data.
#' @param save_path The directory path where the individual tree LAS files
#' should be saved.
#' @param plot_name A string representing the name of the plot, which will be
#' included in the filenames of the saved LAS files.
#' @param species An optional string representing the species of the trees,
#' which can be included in the filenames of the saved LAS files (default: NULL).
#'
#' @returns Saves individual LAS files for each specified tree ID in the
#' provided save_path directory, with filenames formatted as
#' "{plot_name}_{species}_{tree_id}.las".
#' @export
#'
#' @examples
save_individual_trees <- function(
  las,
  tree_ids,
  save_path,
  plot_name,
  species = NULL
) {
  #path = save_path + extention "/neighbors/"
  #path = paste0(save_path, "neighbors/")
  path <- save_path

  #if folder neighbors does not exist, create it
  if (!dir.exists(path)) {
    dir.create(path)
  }

  # get CRS as proper sf crs object
  crs_obj <- sf::st_crs(las) # use the ORIGINAL full LAS

  for (tree_id in tree_ids) {
    #print id processed
    print(paste("Saving tree ID:", tree_id))

    tree_points <- filter_poi(las, TreeID == tree_id)

    # rebuild clean LAS
    tree_points_new <- LAS(
      data = tree_points@data,
      crs = crs_obj
    )

    if (nrow(tree_points) > 0) {
      writeLAS(
        tree_points_new,
        paste0(path, "/", plot_name, "_", species, "_", tree_id, ".las")
      )
    }
  }
}


## Function to sample points along convex hull edge ----------------------------

#' Sample points along the edge of a convex hull polygon during structural
#' neighbor search.
#'
#' @param hull_sf An sf object containing a single polygon geometry representing
#' the convex hull of a tree slice.
#' @param n_points The number of points to sample along the edge of the convex
#' hull (default: 150).
#'
#' @returns An sf object containing the sampled points along the edge of the hull.
#' @export
#'
#' @examples
sample_hull_edge_sf <- function(hull_sf, n_points = 150) {
  # Ensure geometry is valid
  if (is.null(hull_sf) || length(hull_sf) == 0) {
    return(NULL)
  }

  # Convert polygon to boundary line
  boundary <- sf::st_boundary(hull_sf)

  # If boundary empty
  if (length(boundary) == 0) {
    return(NULL)
  }

  # Compute total length
  total_length <- as.numeric(sf::st_length(boundary))

  if (total_length == 0) {
    return(NULL)
  }

  # Create equally spaced distances along boundary
  sample_distances <- seq(
    0,
    total_length,
    length.out = n_points
  )

  # Sample points along line
  sampled_points <- sf::st_line_sample(
    boundary,
    sample = sample_distances / total_length
  )

  # Convert to POINT sf object
  sampled_points_sf <- sf::st_cast(sampled_points, "POINT")

  return(sampled_points_sf)
}


## Function to identify proximity neighbors ------------------------------------

#' Identify proximity-based neighbors for a sample of trees in a plot using
#' either a radius-based method (with optional voxelization for speed) or a
#' crown-based method that uses convex hulls and buffers to find nearby trees.
#'
#' @param las The LAS object containing the point cloud data for the plot,
#' including TreeIDs and coordinates.
#' @param voxel_points A data frame of voxelized points (with columns "vx",
#' "vy", "TreeID") of the plot, pre-computed using the `voxelize_plot` function.
#' Required if `voxel_based = TRUE` and `method = "radius"`.
#' @param sample_data A data frame containing metadata for the sample trees,
#' including "TreeID", "X", "Y" (stem base coordinates) columns.
#' @param method The method to identify neighbors: "radius" for a simple and fast
#' radius-based search, or "crown" for a more complex method that identifies
#' neighbors based on convex hulls of tree crowns with a specified buffer (default: "radius").
#' @param radius The radius distance (in meters) to search for neighbors when
#' using the "radius" method (default: 10).
#' @param crown_buffer The buffer distance (in meters) to apply around the
#' convex hull of the focal tree's crown when using the "crown" method (default: 2).
#' @param voxel_based Logical flag indicating whether to use voxel-based search
#' for the "radius" method (default: TRUE).
#' @param voxel_size The size of the voxels (in meters) used for voxel-based
#' search when `voxel_based = TRUE` and `method = "radius"` (default: 0.2).
#' @param id_0 An optional vector of TreeIDs to exclude from neighbor
#' consideration (e.g., trees of class 0) (default: NULL).
#' @param crs_epsg The EPSG code for the coordinate reference system of the LAS
#' data, used for spatial operations when `method = "crown"` (default: 32632).
#'
#' @returns A list where each element corresponds to a focal tree ID from
#' `sample_data$TreeID` and contains a vector of neighboring TreeIDs identified
#' based on the specified method and parameters.
#' @export
#'
#' @examples
#'
#' manuscript methods draft
#' Structural neighbours were identified for all sample trees in datasets with manually segmented neighbouring trees. First, proximity neighbours were obtained by a radial search on a 20-cm voxelized representation of the plot point cloud and trees with at least one point within 5-15 m of the focal tree stem base, depending on stand density, were retained as candidate neighbours.
identify_proximity_neighbors <- function(
  las,
  voxel_points = NULL,
  sample_data,
  method = "radius", # "radius" or "crown"
  radius = 10,
  crown_buffer = 2,
  voxel_based = TRUE,
  voxel_size = 0.2,
  id_0 = NULL,
  crs_epsg = 32632
) {
  #check whether method and necessary parameters are provided
  if (method == "radius") {
    if (is.null(radius)) {
      stop("Method 'radius' requires a specified radius.")
    }
    if (voxel_based && is.null(voxel_size)) {
      stop("Voxel-based radius method requires a specified voxel_size.")
    }
    if (voxel_based && is.null(voxel_points)) {
      stop("Voxel-based radius method requires pre-computed voxel_points.")
    }
  } else if (method == "crown" && is.null(crown_buffer)) {
    stop("Method 'crown' requires a specified crown_buffer.")
  } else if (!method %in% c("radius", "crown")) {
    stop("Method must be either 'radius' or 'crown'.")
  }

  results <- list()

  ## optional voxelization (for fast radius search)
  #if(voxel_based) {
  #
  #  las_df <- las@data[, c("X","Y","TreeID")]
  #  las_df$vx <- floor(las_df$X / voxel_size)
  #  las_df$vy <- floor(las_df$Y / voxel_size)
  #
  #  voxel_points <- unique(las_df[, c("vx","vy","TreeID")])
  #}

  #get sample tree ids
  sample_trees <- sample_data$TreeID

  #loop through sample trees
  for (i in seq_along(sample_trees)) {
    # #get focal tree coordinates
    # focal_id <- sample_trees[i]
    # x0 <- sample_data$offset_x[sample_data$TreeID == focal_id] +
    #   sample_data$stem_base_x[sample_data$TreeID == focal_id]
    # y0 <- sample_data$offset_y[sample_data$TreeID == focal_id] +
    #   sample_data$stem_base_y[sample_data$TreeID == focal_id]
    #get focal tree coordinates
    focal_id <- sample_trees[i]
    x0 <- sample_data$X[sample_data$TreeID == focal_id]
    y0 <- sample_data$Y[sample_data$TreeID == focal_id]

    #check for candidate neighbors within radius (either voxel-based or direct point distance)
    if (method == "radius") {
      if (voxel_based) {
        vx0 <- floor(x0 / voxel_size)
        vy0 <- floor(y0 / voxel_size)
        vr <- ceiling(radius / voxel_size)

        candidates <- voxel_points[
          voxel_points$vx >= (vx0 - vr) &
            voxel_points$vx <= (vx0 + vr) &
            voxel_points$vy >= (vy0 - vr) &
            voxel_points$vy <= (vy0 + vr),
        ]

        neighbor_ids <- unique(candidates$TreeID)
      } else {
        dists <- sqrt((las@data$X - x0)^2 + (las@data$Y - y0)^2)
        neighbor_ids <- unique(las@data$TreeID[dists <= radius])
      }
    }

    #check for candidate neighbors within crown buffer for method "crown"
    if (method == "crown") {
      #print message
      message(paste(
        "Processing focal tree ID:",
        focal_id,
        "(",
        i,
        "/",
        length(sample_trees),
        ")"
      ))
      #get focal tree
      focal_tree <- filter_poi(las, TreeID == focal_id)
      if (nrow(focal_tree) < 3) {
        next
      }

      # create convex hull around focal tree points and buffer it by crown_buffer
      sf_pts <- st_as_sf(
        data.frame(focal_tree@data[, c("X", "Y")]),
        coords = c("X", "Y"),
        crs = crs_epsg
      )

      hull <- st_convex_hull(st_union(sf_pts))
      hull_buffer <- st_buffer(hull, crown_buffer)

      # fast bounding box filter
      bb <- st_bbox(hull_buffer)

      points_bb <- filter_poi(
        las,
        X >= bb$xmin & X <= bb$xmax & Y >= bb$ymin & Y <= bb$ymax
      )

      neighbor_ids <- unique(points_bb$TreeID)
    }

    #exclude focal tree from neighbors
    neighbor_ids <- setdiff(neighbor_ids, focal_id)
    #if id_0 is provided, exclude it from neighbors
    if (!is.null(id_0)) {
      neighbor_ids <- setdiff(neighbor_ids, id_0)
    }

    if (length(neighbor_ids) > 0) {
      results[[as.character(focal_id)]] <- neighbor_ids
    } else {
      results[[as.character(focal_id)]] <- integer(0)
    }
  } # End of sample tree loop

  # return results
  return(results)
}


## -----------------------------------------------------------------------------
## Function to process one focal tree with its neighbors for structural neighbors

#' Process a single focal tree and its identified proximity neighbors to determine
#' which neighbors are structural neighbors (unobstructed crown contact).
#'
#' @param focal_id The TreeID of the focal tree for which structural neighbors
#' are being identified.
#' @param las The LAS object containing the point cloud data for the plot,
#' including TreeIDs and coordinates.
#' @param tree_data A data frame containing metadata for all trees in the plot,
#' including "TreeID", "cbh", "offset_z"..
#' @param neighbor_lists A list where each element corresponds to a focal tree
#' ID and contains a vector of neighboring TreeIDs identified from the
#' `identify_proximity_neighbors` function.
#' @param exclude_ids An optional vector of TreeIDs to exclude from structural
#' neighbor consideration (e.g., trees of class 0) (default: NULL).
#' @param slice_thickness The thickness (in meters) of the vertical slices to
#' analyze for crown overlap and obstruction (default: 0.5).
#' @param corridor_width The width (in meters) of the corridor around the axis
#' between tree centroids used to check for potential obstructions (default: 2).
#' @param distance_threshold The maximum distance (in meters) between crown edges
#' along the axis for a slice to be considered as having potential contact
#' (default: 3).
#' @param min_unobstructed_slices The minimum number of vertical slices with
#' potential contact and no obstruction required for a neighbor to be classified
#' as a structural neighbor (default: 3).
#' @param crs_epsg The EPSG code for the coordinate reference system of the
#' LAS data, used for spatial operations when analyzing crown slices (default:
#' 32632).
#' @param debug Logical flag indicating whether to generate debug plots for
#' slices (default: FALSE).
#'
#' @returns A list containing two elements: "neighbors_info", a data frame
#' summarizing the results for each neighbor of the focal tree (including
#' vertical overlap, unobstructed overlap, n unobstructed slices, median
#' distance, and structural neighbor classification), and "slice_profiles", a
#' data frame with detailed information for each vertical slice analyzed for each
#' neighbor (including z_mid, min distance, and whether the slice was blocked).
#' @export
#'
#' @examples
#'
#' manuscript methods draft
#' Structural neighbours were identified for all sample trees in datasets with manually segmented neighbouring trees. First, proximity neighbours were obtained by a radial search on a 20-cm voxelized representation of the plot point cloud and trees with at least one point within 5-15 m of the focal tree stem base, depending on stand density, were retained as candidate neighbours. Candidate pairs were then checked for vertical crown overlap using the manually annotated crown base heights and the tree tops. Pairs were retained only if the vertical overlap exceeded 5 m. The overlapping crown region was subdivided into 0.5-m vertical slices, and slices containing fewer than five points per tree were ignored. For each slice, the horizontal centroids of the two slice point clouds defined a local axis. The outer crown contour of each tree was approximated by a 2D convex hull of the slice points, boundary points were sampled along the hull and their positions were projected onto the local axis. A slice pair was considered to have unobstructed contact when the minimum separation between the projected crown boundaries was smaller than 3 m and no points from other trees occurred within a 2-m corridor around the axis. Trees were classified as structural neighbours if at least ten slice pairs met these criteria.
#'
process_focal_tree <- function(
  focal_id,
  las,
  #sample_tree_data,
  #neighbor_tree_data,
  #tree_path,
  tree_data,
  neighbor_lists,
  exclude_ids = NULL,
  slice_thickness = 0.5,
  corridor_width = 2,
  distance_threshold = 3,
  min_unobstructed_slices = 3,
  crs_epsg = 32632,
  debug = FALSE
) {
  results <- list()
  slice_profiles <- list()

  # --------------------------------------------------
  # Check neighbors exist
  # --------------------------------------------------

  #convert tree_data$TreeID to numeric if it's not already
  if (!is.numeric(tree_data$TreeID)) {
    tree_data$TreeID <- as.numeric(as.character(tree_data$TreeID))
  }

  if (!focal_id %in% names(neighbor_lists)) {
    return(list(
      neighbors_info = NULL,
      slice_profiles = NULL
    ))
  }

  neighbor_ids <- neighbor_lists[[as.character(focal_id)]]
  if (length(neighbor_ids) == 0) {
    return(list(
      neighbors_info = NULL,
      slice_profiles = NULL
    ))
  }

  # ---- Extract focal metadata
  focal_row <- tree_data[
    tree_data$TreeID == focal_id,
  ]

  if (nrow(focal_row) == 0) {
    return(list(
      neighbors_info = NULL,
      slice_profiles = NULL
    ))
  }

  # ---- Extract focal points
  focal_tree <- filter_poi(las, TreeID == focal_id)
  # file_name <- list.files(
  #   path = tree_path,
  #   pattern = paste0("_", focal_id, "\\_norm.las$"),
  #   full.names = TRUE
  # )
  # focal_tree <- readLAS(file_name)
  #summary(focal_tree@data$Z)
  if (nrow(focal_tree) < 10) {
    return(list(
      neighbors_info = NULL,
      slice_profiles = NULL
    ))
  }

  # --------------------------------------------------
  # Loop through neighbors
  # --------------------------------------------------

  for (neigh_id in neighbor_ids) {
    message(paste0("Processing focal: ", focal_id, ", neighbor: ", neigh_id))

    #if neighbors is within exclude_ids, skip
    if (!is.null(exclude_ids) && neigh_id %in% exclude_ids) {
      message("Neighbor ID ", neigh_id, " is in exclude_ids, skipping.")
      results[[length(results) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          vertical_overlap = NA,
          unobstructed_vertical_overlap = NA,
          n_unobstructed_slices = 0,
          median_distance = NA,
          is_structural_neighbor = FALSE
        )
      next
    }

    #get neighbor metadata
    neigh_row <- tree_data[
      tree_data$TreeID == neigh_id,
    ]

    #if empty, skip
    if (nrow(neigh_row) == 0) {
      message("No metadata for neighbor ID: ", neigh_id)
      results[[length(results) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          vertical_overlap = NA,
          unobstructed_vertical_overlap = NA,
          n_unobstructed_slices = 0,
          median_distance = NA,
          is_structural_neighbor = FALSE
        )
      next
    }

    #get neighbor points
    neighbor_tree <- filter_poi(las, TreeID == neigh_id)
    # file_name <- list.files(
    #   path = tree_path,
    #   pattern = paste0("_", neigh_id, "\\_norm.las$"),
    #   full.names = TRUE
    # )
    # neighbor_tree <- readLAS(file_name)
    if (nrow(neighbor_tree) < 10) {
      message("Not enough points for neighbor ID: ", neigh_id)
      results[[length(results) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          vertical_overlap = NA,
          unobstructed_vertical_overlap = NA,
          n_unobstructed_slices = 0,
          median_distance = NA,
          is_structural_neighbor = FALSE
        )
      next
    }

    # --------------------------------------------------
    # Crown-restricted vertical overlap
    # --------------------------------------------------

    cbh_focal <- focal_row$cbh + focal_row$offset_z
    cbh_neigh <- neigh_row$cbh + neigh_row$offset_z

    if (is.na(cbh_focal) || is.na(cbh_neigh)) {
      message("Missing CBH for pair: ", focal_id, " - ", neigh_id)

      results[[length(results) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          vertical_overlap = NA,
          unobstructed_vertical_overlap = NA,
          n_unobstructed_slices = 0,
          median_distance = NA,
          is_structural_neighbor = FALSE
        )

      next
    }

    # top_focal <- max(focal_tree$Z)
    # top_neigh <- max(neighbor_tree$Z)

    #set top_focal and top_neigh to $tree_height
    top_focal <- focal_row$tree_height + focal_row$offset_z
    top_neigh <- neigh_row$tree_height + neigh_row$offset_z

    z_min <- max(cbh_focal, cbh_neigh)
    z_max <- min(top_focal, top_neigh)

    if ((z_max - z_min) <= (slice_thickness * min_unobstructed_slices)) {
      message("No vertical overlap for pair: ", focal_id, " - ", neigh_id)

      results[[length(results) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          vertical_overlap = round(z_max - z_min, 2),
          unobstructed_vertical_overlap = 0,
          n_unobstructed_slices = 0,
          median_distance = NA,
          is_structural_neighbor = FALSE
        )

      next
    }

    z_slices <- seq(z_min, z_max, by = slice_thickness)

    unobstructed_slices <- 0
    slice_distances <- c()
    unobstructed_z <- c()

    # --------------------------------------------------
    # Slice loop
    # --------------------------------------------------

    for (z_idx in seq_along(z_slices)) {
      z_lower <- z_slices[z_idx]
      z_upper <- z_lower + slice_thickness
      z_mid <- (z_lower + z_upper) / 2

      slice_f <- focal_tree[
        focal_tree$Z >= z_lower & focal_tree$Z < z_upper,
      ]

      slice_n <- neighbor_tree[
        neighbor_tree$Z >= z_lower & neighbor_tree$Z < z_upper,
      ]

      if (nrow(slice_f) < 5 || nrow(slice_n) < 5) {
        next
      }

      # --------------------------------------------------
      # Optional slice debug plot (points only)
      # --------------------------------------------------

      if (debug && z_idx == 10) {
        plot(
          slice_f$X,
          slice_f$Y,
          col = "lightgreen",
          pch = 16,
          main = paste("Slice", round(z_mid, 2))
        )
        points(slice_n$X, slice_n$Y, col = "lightblue", pch = 16)
      }

      # --------------------------------------------------
      # Slice crown centroids (axis per slice)
      # --------------------------------------------------

      centroid_f <- c(mean(slice_f$X), mean(slice_f$Y))
      centroid_n <- c(mean(slice_n$X), mean(slice_n$Y))

      axis_vec <- centroid_n - centroid_f
      axis_length <- sqrt(sum(axis_vec^2))

      if (axis_length == 0) {
        next
      }

      axis_unit <- axis_vec / axis_length

      # --------------------------------------------------
      # Convex hulls (outer crown surface)
      # --------------------------------------------------

      sf_f <- st_as_sf(
        data.frame(slice_f@data[, c("X", "Y")]),
        coords = c("X", "Y"),
        crs = crs_epsg
      )

      sf_n <- st_as_sf(
        data.frame(slice_n@data[, c("X", "Y")]),
        coords = c("X", "Y"),
        crs = crs_epsg
      )

      hull_f <- st_convex_hull(st_union(sf_f))
      hull_n <- st_convex_hull(st_union(sf_n))

      pts_f <- sample_hull_edge_sf(hull_f, n_points = 150)
      pts_n <- sample_hull_edge_sf(hull_n, n_points = 150)

      coords_f <- st_coordinates(pts_f)
      coords_n <- st_coordinates(pts_n)

      # --------------------------------------------------
      # Projection-based directional corridor
      # --------------------------------------------------

      filter_points <- function(coords, origin) {
        vecs <- sweep(coords, 2, origin)
        proj <- vecs %*% axis_unit

        perp_vec <- vecs - proj %*% t(axis_unit)
        perp_dist <- sqrt(rowSums(perp_vec^2))

        keep <- (proj >= 0 &
          proj <= axis_length &
          perp_dist <= corridor_width / 2)

        coords[keep, , drop = FALSE]
      }

      coords_f_corr <- filter_points(coords_f, centroid_f)
      coords_n_corr <- filter_points(coords_n, centroid_f)

      if (nrow(coords_f_corr) == 0 || nrow(coords_n_corr) == 0) {
        next
      }

      # --------------------------------------------------
      # Distance along axis
      # --------------------------------------------------

      #proj_f <- (coords_f_corr - centroid_f) %*% axis_unit
      #proj_n <- (coords_n_corr - centroid_f) %*% axis_unit

      vec_f <- sweep(coords_f_corr, 2, centroid_f, "-")
      proj_f <- vec_f[, 1] * axis_unit[1] + vec_f[, 2] * axis_unit[2]
      vec_n <- sweep(coords_n_corr, 2, centroid_f, "-")
      proj_n <- vec_n[, 1] * axis_unit[1] + vec_n[, 2] * axis_unit[2]

      d_matrix <- outer(proj_n, proj_f, "-")
      slice_min_d <- min(d_matrix)

      # --------------------------------------------------
      # Obstruction check
      # --------------------------------------------------

      bb_xmin <- min(centroid_f[1], centroid_n[1]) - corridor_width
      bb_xmax <- max(centroid_f[1], centroid_n[1]) + corridor_width
      bb_ymin <- min(centroid_f[2], centroid_n[2]) - corridor_width
      bb_ymax <- max(centroid_f[2], centroid_n[2]) + corridor_width

      slice_points <- filter_poi(
        las,
        X >= bb_xmin &
          X <= bb_xmax &
          Y >= bb_ymin &
          Y <= bb_ymax &
          Z >= z_lower &
          Z < z_upper
      )

      slice_points <- slice_points[
        !slice_points$TreeID %in% c(focal_id, neigh_id),
      ]

      slice_blocked <- FALSE

      if (nrow(slice_points) > 5) {
        coords_other <- cbind(slice_points$X, slice_points$Y)
        coords_other_corr <- filter_points(coords_other, centroid_f)
        if (nrow(coords_other_corr) > 5) {
          slice_blocked <- TRUE
        }
      }

      # --------------------------------------------------
      # Debug hull + centroid plot
      # --------------------------------------------------

      if (debug && z_idx == 10) {
        plot(
          coords_f,
          col = "green",
          pch = 16,
          main = paste("Slice", round(z_mid, 2)),
          xlim = c(
            min(c(coords_f[, 1], coords_n[, 1])) - 1,
            max(c(coords_f[, 1], coords_n[, 1])) + 1
          ),
          ylim = c(
            min(c(coords_f[, 2], coords_n[, 2])) - 1,
            max(c(coords_f[, 2], coords_n[, 2])) + 1
          )
        )
        points(coords_n, col = "blue", pch = 16)
        points(coords_f_corr, col = "darkgreen", pch = 19)
        points(coords_n_corr, col = "darkblue", pch = 19)
        points(centroid_f[1], centroid_f[2], col = "black", pch = 17)
        points(centroid_n[1], centroid_n[2], col = "red", pch = 17)
      }

      # --------------------------------------------------
      # Store slice info
      # --------------------------------------------------

      slice_profiles[[length(slice_profiles) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          z_mid = z_mid,
          min_distance = round(slice_min_d, 2),
          blocked = slice_blocked
        )

      #check if slice is unobstructed and within distance threshold, if so count
      #it and store distance and z
      if (!slice_blocked && slice_min_d <= distance_threshold) {
        unobstructed_slices <- unobstructed_slices + 1
        slice_distances <- c(slice_distances, slice_min_d)
        unobstructed_z <- c(unobstructed_z, z_lower)
      }
    } # end slice loop

    # --------------------------------------------------
    # Pair summary
    # --------------------------------------------------

    #if no valid slices with distance measurements, store nas, skip
    if (length(slice_distances) == 0) {
      print(paste("No valid slices for pair:", focal_id, "-", neigh_id))

      results[[length(results) + 1]] <-
        data.frame(
          focal_id = focal_id,
          neighbor_id = neigh_id,
          vertical_overlap = round(z_max - z_min, 2),
          unobstructed_vertical_overlap = NA,
          n_unobstructed_slices = 0,
          median_distance = NA,
          is_structural_neighbor = FALSE
        )

      next
    }

    #add to results
    results[[length(results) + 1]] <-
      data.frame(
        focal_id = focal_id,
        neighbor_id = neigh_id,
        vertical_overlap = round(z_max - z_min, 2),
        unobstructed_vertical_overlap = max(unobstructed_z) -
          min(unobstructed_z),
        n_unobstructed_slices = unobstructed_slices,
        median_distance = round(median(slice_distances), 2),
        is_structural_neighbor = unobstructed_slices >= min_unobstructed_slices
      )
  } # end neighbor loop

  # Combine neighbor info into a data frame
  neighbors_info <- if (length(results) > 0) {
    do.call(rbind, results)
  } else {
    NULL
  }

  neighbors_info_true <- if (!is.null(neighbors_info)) {
    neighbors_info[neighbors_info$is_structural_neighbor, ]
  } else {
    NULL
  }

  #Return results
  return(list(
    neighbors_info = neighbors_info,
    neighbors_info_true = neighbors_info_true,
    slice_profiles = if (length(slice_profiles) > 0) {
      do.call(rbind, slice_profiles)
    } else {
      NULL
    }
  ))
}


## -----------------------------------------------------------------------------
## Function to parallelize structural neighbor processing across focal trees ---

#' Parallel structural neighbor identification for multiple focal trees.
#'
#' @param read_path The directory path where the LAS file is located and where
#' results will be saved.
#' @param las_file The filename of the LAS file containing the point cloud data
#' for the plot, which should include TreeIDs.
#' @param rename_OCI Logical flag indicating whether to rename the "Original
#' cloud index" field to "TreeID" in the LAS data for compatibility.
#' @param tree_data A data frame containing metadata for all trees in the plot,
#' including "TreeID", "cbh", "offset_z".
#' @param neighbor_lists A list where each element corresponds to a focal tree
#' ID and contains a vector of neighboring TreeIDs identified from the
#' `identify_proximity_neighbors` function.
#' @param exclude_ids An optional vector of TreeIDs to exclude from structural
#' neighbor consideration (e.g., trees of class 0) (default: NULL).
#' @param species_changes_df An optional data frame containing information on
#' species changes for trees, which can be used to update the tree_data metadata
#' (default: NULL).
#' @param slice_thickness The thickness (in meters) of the vertical slices to
#' analyze for crown overlap and obstruction (default: 0.5).
#' @param corridor_width The width (in meters) of the corridor around the axis
#' between tree centroids used to check for potential obstructions (default: 2).
#' @param distance_threshold The maximum distance (in meters) between crown
#' edges along the axis for a slice to be considered as having potential contact
#' (default: 3).
#' @param min_unobstructed_slices The minimum number of vertical slices with
#' potential contact and no obstruction required for a neighbor to be classified
#' as a structural neighbor (default: 3).
#' @param processing_type The type of processing to perform: "parallel" to use
#' multiple cores for processing focal trees in parallel, or "sequential" to
#' process focal trees one at a time without parallelization (default: "parallel").
#' @param workers The number of worker processes to use for parallel processing when
#' `processing_type = "parallel"` (default: number of available cores minus one).
#' @param output_path The directory path where the results for each focal tree
#' will be saved as individual CSV files (default: NULL, which will save in the
#' same directory as the LAS file).
#'
#' @returns Saves individual CSV files for each focal tree containing the
#' structural neighbor information, with filenames formatted as
#' "focal_{focal_id}.csv". Each CSV file will contain a data frame summarizing
#' the results for each neighbor of the focal tree (including vertical overlap,
#' unobstructed overlap, n unobstructed slices, median distance, and structural
#' neighbor classification). The function does also return a combined data frame
#' of all results for all focal trees.
#' @export
#'
#' @examples
# Draft description (review against code):
# Structural neighbours were identified for all sample trees in datasets with manually segmented neighbouring trees. First, proximity neighbours were obtained by a radial search on a 20-cm voxelized representation of the plot point cloud and trees with at least one point within 5-15 m of the focal tree stem base, depending on stand density, were retained as candidate neighbours. Candidate pairs were then checked for vertical crown overlap using the manually annotated crown base heights and the tree tops. Pairs were retained only if the vertical overlap exceeded 5 m. The overlapping crown region was subdivided into 0.5-m vertical slices, and slices containing fewer than five points per tree were ignored. For each slice, the horizontal centroids of the two slice point clouds defined a local axis. The outer crown contour of each tree was approximated by a 2D convex hull of the slice points, boundary points were sampled along the hull and their positions were projected onto the local axis. A slice pair was considered to have unobstructed contact when the minimum separation between the projected crown boundaries was smaller than 3 m and no points from other trees occurred within a 2-m corridor around the axis. Trees were classified as structural neighbours if at least ten slice pairs met these criteria.
identify_structural_neighbors_parallel <- function(
  read_path,
  las_file,
  #tree_path,
  rename_OCI = FALSE,
  tree_data,
  neighbor_lists,
  exclude_ids = NULL,
  species_changes_df = NULL,
  slice_thickness = 0.5,
  corridor_width = 2,
  distance_threshold = 3,
  min_unobstructed_slices = 3,
  processing_type = c("parallel", "sequential"),
  workers = parallel::detectCores() - 1,
  output_path = NULL
) {
  # --------------------------------------------------
  # Prepare focal IDs
  # --------------------------------------------------

  focal_ids <- names(neighbor_lists)
  focal_ids <- focal_ids[lengths(neighbor_lists) > 0]

  #if focal_ids is empty, stop
  if (length(focal_ids) == 0) {
    stop("No focal trees with neighbors provided.")
  }

  #skip already processed focal trees
  existing_files <- list.files(output_path, pattern = "focal_.*\\.csv")
  done_ids <- as.integer(gsub("focal_|\\.csv", "", existing_files))
  focal_ids <- setdiff(focal_ids, done_ids)

  if (length(focal_ids) == 0) {
    warning(
      "All focal trees with neighbors have already been processed, skipping."
    )
  }

  # --------------------------------------------------
  # Set parallel plan (Windows-safe)
  # --------------------------------------------------

  if (processing_type == "parallel") {
    plan(multisession, workers = workers)
  } else {
    plan(sequential)
  }

  # Increase allowed object size if needed
  options(future.globals.maxSize = +Inf)

  # --------------------------------------------------
  # Parallel processing per focal tree
  # --------------------------------------------------

  results_list <- future_lapply(
    focal_ids,
    function(fid) {
      tryCatch(
        {
          message("Starting focal: ", fid)

          fid <- as.integer(fid)

          # ---- Subset LAS to focal + its neighbors ONLY
          ids_needed <- c(
            fid,
            neighbor_lists[[as.character(fid)]]
          )

          message("Neighbor IDs: ")
          print(neighbor_lists[[as.character(fid)]])

          las_local <- readLAS(file.path(read_path, las_file))
          message("LAS read complete")

          if (rename_OCI) {
            message("Renaming OCI to TreeID ...")
            names(las_local@data)[
              names(las_local@data) == "TreeID"
            ] <- "TreeID_old"
            names(las_local@data)[
              names(las_local@data) == "Original cloud index"
            ] <- "TreeID"
          }

          message("Subsetting LAS...")
          las_subset <- filter_poi(
            las_local,
            TreeID %in% ids_needed
          )
          message("Subset complete")

          message("Calling process_focal_tree()")
          # ---- Process this focal tree
          result <- process_focal_tree(
            focal_id = fid,
            las = las_subset,
            #tree_path,
            tree_data = tree_data,
            neighbor_lists = neighbor_lists,
            exclude_ids = exclude_ids,
            slice_thickness = slice_thickness,
            corridor_width = corridor_width,
            distance_threshold = distance_threshold,
            min_unobstructed_slices = min_unobstructed_slices,
            debug = FALSE
          )

          message("Finished focal: ", fid)

          outfile <- file.path(output_path, paste0("focal_", fid, ".csv"))

          if (!is.null(result$neighbors_info)) {
            write.csv(result$neighbors_info, outfile, row.names = FALSE)
          } else {
            stop("No neighbor result returned for focal tree ", fid)
          }

          message("Saved results for focal: ", fid)

          return(list(focal_id = fid, error = NULL))

          #return(result)
        },
        error = function(e) {
          message("Worker failed on focal: ", fid)
          message("Error message: ", e$message)
          message("Call:")
          print(e$call)
          list(focal_id = fid, error = conditionMessage(e))

          #return(list(
          #  neighbors_info = NULL,
          #  neighbors_info_true = NULL,
          #  slice_profiles = NULL
          #))
        }
      )
    },
    # Multisession workers have a fresh search path. The worker and
    # process_focal_tree use unqualified lidR and sf functions.
    future.packages = c("lidR", "sf"),
    future.seed = TRUE
  )

  # Reset plan to sequential
  plan(sequential)

  failures <- Filter(function(x) !is.null(x$error), results_list)
  if (length(failures)) {
    stop(
      "Structural-neighbor processing failed for focal tree(s): ",
      paste(
        vapply(
          failures,
          function(x) paste0(x$focal_id, " (", x$error, ")"),
          character(1)
        ),
        collapse = "; "
      ),
      ". Partial results were retained; use a fresh working copy."
    )
  }

  # --------------------------------------------------
  # Combine results safely
  # --------------------------------------------------

  message("Combining results...")

  #files <- list.files(outdir, full.names = TRUE)
  #final_results <- do.call(rbind, lapply(files, read.csv))
  #
  #write.csv(final_results,
  #          paste0(read_path, "final_neighbors.csv"),
  #          row.names = FALSE)
  #
  #
  #final_results_true <- final_results[final_results$is_structural_neighbor == TRUE, ]
  #write.csv(final_results_true,
  #          paste0(read_path, "final_neighbors_true.csv"),
  #          row.names = FALSE)
  #
  #neighbors_info <- do.call(
  #  rbind,
  #  Filter(Negate(is.null),
  #         lapply(results_list, function(x) x$neighbors_info))
  #)
  #
  #neighbors_info_true <- do.call(
  #  rbind,
  #  Filter(Negate(is.null),
  #         lapply(results_list, function(x) x$neighbors_info_true))
  #)
  #
  #slice_profiles <- do.call(
  #  rbind,
  #  Filter(Negate(is.null),
  #         lapply(results_list, function(x) x$slice_profiles))
  #)

  files <- list.files(
    output_path,
    pattern = "focal_.*\\.csv$",
    full.names = TRUE
  )

  if (length(files) == 0) {
    warning("No result files found.")
    final_results <- NULL
    final_results_true <- NULL
  } else {
    final_results <- do.call(
      rbind,
      lapply(files, read.csv)
    )

    # --------------------------------------------------
    # Add original species from tree_data
    # --------------------------------------------------

    final_results$focal_species <-
      tree_data$Species[match(final_results$focal_id, tree_data$TreeID)]

    final_results$neighbor_species <-
      tree_data$Species[match(final_results$neighbor_id, tree_data$TreeID)]

    # --------------------------------------------------
    # Apply species corrections if provided
    # --------------------------------------------------

    if (!is.null(species_changes_df)) {
      # keep only rows with real species changes
      changes_valid <-
        species_changes_df[
          !is.na(species_changes_df$species) & species_changes_df$species != "",
        ]

      if (nrow(changes_valid) > 0) {
        # ensure uppercase species codes
        changes_valid$species <- toupper(changes_valid$species)

        #exclude invalid species codes (length > 2)
        changes_valid <- changes_valid[nchar(changes_valid$species) <= 2, ]

        #loop through changes and update species in final_results
        for (tree_id in changes_valid$TreeID) {
          new_species <-
            changes_valid$species[
              changes_valid$TreeID == tree_id
            ]

          # update focal occurrences
          final_results$focal_species[
            final_results$focal_id == tree_id
          ] <- new_species

          # update neighbor occurrences
          final_results$neighbor_species[
            final_results$neighbor_id == tree_id
          ] <- new_species
        }
      }
    }

    # --------------------------------------------------
    # Save full results
    # --------------------------------------------------

    write.csv(
      final_results,
      file.path(output_path, "structural_neighbors.csv"),
      row.names = FALSE
    )

    # TRUE subset
    final_results_true <-
      final_results[
        !is.na(final_results$is_structural_neighbor) &
          final_results$is_structural_neighbor,
      ]

    write.csv(
      final_results_true,
      file.path(output_path, "structural_neighbors_true.csv"),
      row.names = FALSE
    )
  }

  # return combined results (full and true subset)
  return(list(
    neighbors_info = final_results,
    neighbors_info_true = final_results_true
    #slice_profiles = slice_profiles
  ))
}
