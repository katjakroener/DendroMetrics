#############################
## B0 Compute crown ratios ##
#############################

## Adapted from Luke Bohnhorst (Bohnhorst et al., 2025)

#'
#' @description
#' #' Compute crown ratios from tree point clouds and tree data. Ratios computed:
#' hd_ratio, crown_length, crown_depth_ratio, crown_slenderness_ratio,
#' top_heaviness, crown_max_radius, sun_crown_ratio.
#' The function processes each tree in `tree_list` and updates the corresponding
#' row in `tree_data` with the computed ratios. The input data frame must
#' contain columns `TreeID`, `DBH`, `tree_height`, and `cbh` (crown-base height).
#'
#' The hd-ratio is the ratio of tree height to diameter at breast height (DBH).
#' The crown length is the vertical distance from the crown base to the tree top.
#' The crown depth ratio is the ratio of crown length to tree height.
#' The crown slenderness ratio is the ratio of the maximum horizontal crown
#' radius to the crown length.
#' The "top-heaviness" ratio is defined as:
#' \deqn{ \mathrm{top\_heaviness} = z_{\mathrm{max\_extent}} / z_{\mathrm{top}} }
#' where \eqn{z_{\mathrm{max\_extent}}} is the height of the crown point with the
#' maximum horizontal (XY) distance to the crown center (considering points above
#' the crown-base level), and \eqn{z_{\mathrm{top}}} is the maximum Z of the tree.
#' The sun crown ratio is the ratio of the "sun crown length" (the vertical
#' distance from the maximum crown radius point to the tree top) to the total
#' crown length.
#'
#' @param tree_list List of LAS objects for individual trees, each containing
#' point cloud data with columns `X`, `Y`, `Z`. The list should be named with
#' unique tree identifiers.
#' @param tree_data Data frame containing tree-level information, including
#' `TreeID`, `DBH`, `tree_height`, and `cbh`. The function will add new columns
#' for the computed ratios. The `TreeID` column must match the names of `tree_list`.
#' @param center_method One of `c("delaunay", "centroid")`. For `"delaunay"`, a
#' Delaunay-weighted mean is used (requires \pkg{deldir}); otherwise falls back
#' to `"centroid"`.
#' @param cbh_band Numeric (meters). Half-bandwidth around `cbh` for center
#'   estimation (default 0.2 corresponds to a 20 cm band).
#' @param verbose Logical. If TRUE, prints progress messages during processing
#' (default: TRUE).
#'
#' @returns
#' A data frame with the same rows as `tree_data`, but with additional columns:
#' `hd_ratio`, `crown_length`, `crown_depth_ratio`, `crown_slenderness_ratio`,
#' `top_heaviness`, `crown_max_radius`, and `sun_crown_ratio`, containing the
#' computed ratios for each tree.
#'
#' @details
#' - Rows with missing values are removed; duplicate rows are dropped.
#' - Distances are computed in the XY plane (ignoring Z).
#' - Complexity: Delaunay-based center estimation is \eqn{O(n \log n)}; centroid is \eqn{O(n)}.
#'
#' @examples
#' @export
# Draft description (review against code):
# Crown ratio metrics were calculated from crown base height, tree height, maximum crown radius and the height of the latter.
# Crown ratios were calculated based on the manually annotated crown base heights, together with previously computed tree heights and maximum crown radii.
# The maximum horizontal crown radius was defined as the horizontal distance from the crown centre at the crown base (CBH ±0.2 m).
# The crown depth ratio was computed as the ratio of crown length to tree height, and the crown slenderness ratio as the ratio of the maximum horizontal crown radius to the crown length.
# The top heaviness was defined as the ratio of the height of this maximum crown radius to tree height, following Pretzsch et al. (XX).
# The sun crown ratio is the proportion of crown length above the height of the maximum horizontal crown radius to the total crown length.
# Manuscript also states: The maximum crown radius was defined as the horizontal distance between the crown centroid and the farthest point in the crown.
crown_ratios <- function(
  tree_list = tree_list,
  tree_data = NULL,
  #center_tree_crown = NULL,
  center_method = c("delaunay", "centroid"),
  cbh_band = 0.2,
  verbose = TRUE
) {
  #check if cbh_data is provided and has the required columns
  if (!is.null(tree_data)) {
    if (
      !all(c("TreeID", "DBH", "tree_height", "cbh") %in% colnames(tree_data))
    ) {
      stop(
        "tree_data must have columns 'TreeID', 'DBH', 'tree_height', and 'cbh'"
      )
    }
  } else {
    stop(
      "Error: tree_data is required. Please provide a 
          data frame with TreeID, DBH, tree_height, and cbh columns."
    )
  }

  # Loop through all trees in the list
  for (i in seq_along(tree_list)) {
    this_id <- names(tree_list)[i]

    if (verbose) {
      cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")
    }

    # Get tree points from list
    tree_points <- tree_list[[i]]

    # --- Clean data
    df <- tree_points@data[, c("X", "Y", "Z")]
    colnames(df) <- c("x", "y", "z")
    df <- df[stats::complete.cases(df), , drop = FALSE]
    df <- unique(df)
    if (nrow(df) < 10L) {
      stop("Too few valid points after cleaning. Need at least 10 rows.")
    }

    ## --- Min/Top z
    z_min <- min(df$z)
    z_top <- max(df$z)

    #get cbh for this tree from tree_data
    cbh <- tree_data$cbh[tree_data$TreeID == this_id]

    # --- Determine crown center and base level
    # Estimate center from a band around cbh
    z_low <- z_min + (cbh - cbh_band)
    z_high <- z_min + (cbh + cbh_band)
    band <- df[df$z > z_low & df$z < z_high, , drop = FALSE]
    if (nrow(band) < 3L) {
      stop(
        "Not enough points in the cbh band to estimate a center. Try increasing 'cbh_band' or check 'cbh'."
      )
    }

    if (
      center_method == "delaunay" && requireNamespace("deldir", quietly = TRUE)
    ) {
      dd <- deldir::deldir(band$x, band$y)
      if (!"del.wts" %in% names(dd$summary)) {
        cx <- mean(band$x)
        cy <- mean(band$y)
      } else {
        w <- dd$summary$del.wts
        if (!is.numeric(w) || all(!is.finite(w)) || sum(w, na.rm = TRUE) == 0) {
          cx <- mean(band$x)
          cy <- mean(band$y)
        } else {
          cx <- stats::weighted.mean(dd$summary$x, w, na.rm = TRUE)
          cy <- stats::weighted.mean(dd$summary$y, w, na.rm = TRUE)
        }
      }
      cz <- z_min + cbh
    } else {
      cx <- mean(band$x)
      cy <- mean(band$y)
      cz <- z_min + cbh
    }
    center_df <- data.frame(x = cx, y = cy, z = cz)
    crown_base_z <- cz

    # --- Crown points strictly above the crown-base level
    crown <- df[df$z > crown_base_z, , drop = FALSE]
    if (nrow(crown) < 2L) {
      stop("Too few crown points above the crown-base level. Check inputs.")
    }

    # --- Horizontal distance to crown center (XY)
    dx <- crown$x - center_df$x
    dy <- crown$y - center_df$y
    crown$distance <- sqrt(dx * dx + dy * dy)

    # --- Point at maximum radial extent
    max_row <- crown[which.max(crown$distance), , drop = FALSE]

    # --- Top-heaviness ratio
    #get heigth of max crown radius
    h_cr_max = as.numeric(max_row$z)
    top_heaviness <- h_cr_max / z_top
    if (!is.finite(top_heaviness) || top_heaviness <= 0) {
      warning(
        "Computed 'top_heaviness' is non-finite or non-positive; check inputs."
      )
    }

    #Get max radius
    max_radius <- max_row$distance

    #get crown length
    crown_length <- z_top - crown_base_z

    #compute other ratios
    #get sun crown length (h_cr_max - z_top)
    sun_crown_length <- z_top - h_cr_max
    #get sun crown ratio (sun_crown_length / crown_length)
    sun_crown_ratio <- sun_crown_length / crown_length
    #get crown_slenderness_ratio (max_radius / crown_length)
    crown_slenderness_ratio <- max_radius / crown_length
    #get hd ratio (tree height / DBH)
    hd_ratio <- tree_data$tree_height[tree_data$TreeID == this_id] /
      tree_data$DBH[tree_data$TreeID == this_id]
    #get crown depth ratio (crown_length / tree height)
    crown_depth_ratio <- crown_length /
      tree_data$tree_height[tree_data$TreeID == this_id]

    #extend tree_data with results
    tree_data$hd_ratio[tree_data$TreeID == this_id] <- round(hd_ratio, 2)
    tree_data$crown_length[tree_data$TreeID == this_id] <- round(
      crown_length,
      2
    )
    tree_data$crown_depth_ratio[tree_data$TreeID == this_id] <- round(
      crown_depth_ratio,
      2
    )
    tree_data$crown_slenderness_ratio[tree_data$TreeID == this_id] <- round(
      crown_slenderness_ratio,
      2
    )
    tree_data$top_heaviness[tree_data$TreeID == this_id] <- round(
      top_heaviness,
      2
    )
    tree_data$crown_max_radius[tree_data$TreeID == this_id] <- round(
      max_radius,
      2
    )
    tree_data$sun_crown_ratio[tree_data$TreeID == this_id] <- round(
      sun_crown_ratio,
      2
    )
  }

  #return updated tree_data
  return(tree_data)
}
