# Edge-tree marking used by the manual preparation stages.
mark_edge_trees <- function(
  inv_data,
  buffer_size = 10,
  sample_tree_data,
  plot_inventory = TRUE
) {
  #if plot_inventory == TRUE, create plot
  if (plot_inventory == TRUE) {
    #plot X and Y
    ggplot2::ggplot(inv_data, ggplot2::aes(x = X, y = Y, size = DBH, color = DBH)) +
      ggplot2::geom_point() +
      ggplot2::geom_text(ggplot2::aes(label = TreeID), vjust = -1, size = 3) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "Tree Inventory with Edge Trees Marked")

    #plot DBH ~ Height
    ggplot2::ggplot(inv_data, ggplot2::aes(y = Height, x = DBH)) +
      ggplot2::geom_point() +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "DBH vs Height with Edge Trees Marked")
  }

  #create convex hull around tree positions
  tree_coords = inv_data[, c("X", "Y")]
  tree_coords_sf = sf::st_as_sf(tree_coords, coords = c("X", "Y"))
  hull = sf::st_convex_hull(sf::st_union(tree_coords_sf))

  #if plot_inventory == TRUE, add to plot
  if (plot_inventory == TRUE) {
    #add to plot
    ggplot2::ggplot(inv_data, ggplot2::aes(x = X, y = Y, size = DBH, color = DBH)) +
      ggplot2::geom_point() +
      ggplot2::geom_text(ggplot2::aes(label = TreeID), vjust = -1, size = 3) +
      ggplot2::geom_sf(
        data = hull,
        fill = NA,
        color = "red",
        size = 1,
        inherit.aes = FALSE
      ) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "Tree Inventory with Edge Trees Marked")
  }

  #if sample_tree_data does have crown_max_radius use 2*crown_max_radius as buffer size, otherwise use 10 m
  #else use fixed buffer for all trees
  #for each sample tree, check whether 2*crown_max_radius or 10 m is larger and use that as buffer size
  if ("crown_max_radius" %in% colnames(sample_tree_data)) {
    sample_tree_data = sample_tree_data |>
      dplyr::mutate(buffer_size = pmax(2 * crown_max_radius, 10))
  } else {
    sample_tree_data$buffer_size = buffer_size
  }

  #mark all sample trees in inv_data
  inv_data$sample_tree = inv_data$TreeID %in% sample_tree_data$TreeID
  #if plot_inventory == TRUE, add plot with colored sample trees
  if (plot_inventory == TRUE) {
    ggplot2::ggplot(inv_data, ggplot2::aes(x = X, y = Y, size = DBH, color = sample_tree)) +
      ggplot2::geom_point() +
      ggplot2::geom_text(ggplot2::aes(label = TreeID), vjust = -1, size = 3) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "Tree Inventory with Sample Trees Marked")
  }

  inv_data$edge_tree <- NA
  inv_data$buffer_size <- NA_real_
  inv_data$distance_to_hull <- NA_real_
  for (i in seq_len(nrow(sample_tree_data))) {
    tree_id = sample_tree_data$TreeID[i]
    buffer_size = sample_tree_data$buffer_size[i]

    #create inside buffer of buffer_size meters
    hull_buffer = sf::st_buffer(hull, dist = -buffer_size)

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

    tree_point = sf::st_point(c(
      inv_data$X[inv_data$TreeID == tree_id],
      inv_data$Y[inv_data$TreeID == tree_id]
    ))
    inside_buffer = sf::st_within(tree_point, hull_buffer, sparse = FALSE)[1, 1]

    #mark edge tree
    inv_data$edge_tree[inv_data$TreeID == tree_id] <- !inside_buffer

    #for all trees, save buffer size
    inv_data$buffer_size[inv_data$TreeID == tree_id] <- buffer_size

    #for all trees, save distance to outer hull
    inv_data$distance_to_hull[inv_data$TreeID == tree_id] <- round(
      sf::st_distance(tree_point, sf::st_boundary(hull)),
      2
    )
  }

  #if plot_inventory == TRUE, add colored edge trees to plot
  if (plot_inventory == TRUE) {
    ggplot2::ggplot(inv_data, ggplot2::aes(x = X, y = Y, size = DBH, color = edge_tree)) +
      ggplot2::geom_point() +
      ggplot2::geom_text(ggplot2::aes(label = TreeID), vjust = -1, size = 3) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "Tree Inventory with Edge Trees Marked")
  }

  return(inv_data)
}
