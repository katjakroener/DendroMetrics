###############################
## 03 Downsampling of crowns ##
###############################

#' Downsampling of normalized individual tree crowns using Farthest Point
#' Sampling (FPS) for faster processing in later steps.

#Function to downsample individual tree crowns ---------------------------------

#' Farthest Point Sampling (FPS) downsampling of normalized individual tree crowns
#'
#' @param tree_list List of LAS files for individual trees to be downsampled.
#' @param cbh_data Data frame containing TreeID, cbh and optionally scbh columns for each tree. Used to identify crown points (points above cbh / scbh) for downsampling.
#' @param fps_n Number of points to sample using Farthest Point Sampling (default: 2000).
#' @param spacing Minimum spacing between sampled points for spacing-based sampling (default: NULL, ignored if `fps_n` is provided).
#' @param read_pattern Pattern to identify tree IDs from filenames (default: "\\_norm.las$").
#' @param save_las Logical flag indicating whether to save downsampled LAS files (default: TRUE).
#' @param save_pattern Pattern to append to original filename for downsampled LAS files (default: "_norm_downsC.las").
#' @param save_path Directory path to save downsampled LAS files (default: NULL, saves in current working directory).
#' @param verbose Logical flag indicating whether to print progress messages (default: TRUE).
#'
#' @returns Saves downsampled LAS files for each tree if `save_las` is TRUE.
#' @export
#'
#' @examples
fds_crowns <- function(
  tree_list,
  cbh_data = NULL,
  fps_n,
  spacing,
  save_las = TRUE,
  save_pattern = "_norm_downsC.las",
  save_path = NULL,
  verbose = TRUE
) {
  #check whether cbh_data is provided, print message and return if not
  if (is.null(cbh_data)) {
    stop(
      "Error: cbh_data is required for downsampling crowns. Please provide a 
          data frame with TreeID, cbh and optionally scbh columns."
    )
  }

  ##Initialize list to store downsampled crowns
  #tree_las_list <- vector("list", length(tree_list))
  #names(tree_las_list) <- tree_ids

  #Loop through trees in list
  for (i in seq_along(tree_list)) {
    this_id <- names(tree_list)[i]

    if (verbose) {
      cat("Processing TreeID:", this_id, " (", i, "/", length(tree_list), ")\n")
    }

    # Extract current tree las from list
    tree_points <- tree_list[[i]]

    #summary(tree_points@data[, c("X","Y","Z")])

    # Keep only crown points (points above cbh / scbh)
    idx <- match(this_id, cbh_data$TreeID)
    if (is.na(idx) || is.na(cbh_data$cbh[idx])) {
      warning("Missing CBH for ", this_id, "; skipping downsampling.")
      next
    }
    cbh <- cbh_data$cbh[idx]
    crown_points <- lidR::filter_poi(tree_points, Z >= cbh)

    #get all lower points
    stem_points <- lidR::filter_poi(tree_points, Z < cbh)

    if (nrow(crown_points@data) == 0) {
      #save tree points (without downsampling)
      if (save_las) lidR::writeLAS(tree_points, file.path(save_path, paste0(this_id, save_pattern)))
      if (verbose) {
        cat(
          "  No crown points for TreeID",
          this_id,
          "-> skipping downsampling \n"
        )
      }
      next
    }

    # Farthest Point Sampling
    mat <- crown_points@data[, c("X", "Y", "Z")]
    #crown_points_sel <- CspStandSegmentation::fds(crown_points, n = fps_n)
    crown_points_sel <- CspStandSegmentation::fds(
      crown_points,
      spacing = spacing
    )

    # Keep only sampled points
    crown_points_sub <- crown_points[crown_points_sel, ]

    #print n of points in crown_points_sub
    if (verbose) {
      cat(
        "  Crown points after downsampling:",
        nrow(crown_points_sub@data),
        "\n"
      )
    }

    #Merge downsampled crown points with stem points (if any)
    tree_points_sub <- crown_points_sub
    if (nrow(stem_points@data) > 0) {
      #Quantize both LAS objects to same resolution to avoid issues when merging
      crown_points_sub <- lidR::las_quantize(crown_points_sub)
      stem_points <- lidR::las_quantize(stem_points)

      #Merge
      tree_points_sub <- rbind(crown_points_sub, stem_points)
    }

    ## Store in list
    #tree_las_list[[as.character(this_id)]] <- tree_points_sub

    #if first tree and verbose, plot downsampled crown points for visual check
    if (i == 1 && verbose) {
      lidR::plot(tree_points_sub)
    }

    #Save as .las
    if (save_las) {
      #if NULL or empty, print warning and skip
      if (is.null(tree_points_sub) || nrow(tree_points_sub@data) == 0) {
        if (verbose) {
          cat(
            "  No points to save for TreeID",
            this_id,
            "-> skipping LAS save\n"
          )
        }
        next
      } else {
        output_filename <- paste0(this_id, save_pattern)
        output_pathname <- paste0(save_path, "/", output_filename)
        lidR::writeLAS(tree_points_sub, output_pathname)
      }
    }
  }
}
