######################################################
## Function for crown displacement                 ##
## and contributions by stem lean and branch growth ##
######################################################

#' Compute crown displacement and contributions of stem lean and
#' lateralbranch growth
#'
#' @param tree_data Data frame containing tree-level metrics, including
#' crown centroid coordinates, stem base coordinates, stem coordinates at
#' the height of the crown centroid, and lean direction.
#'
#' @returns Updated data frame with added columns for total horizontal
#' displacement, crown displacement direction, branch displacement,
#' contributions of stem lean, contributions of branch growth, angle
#' difference between stem lean and crown displacement, and magnitudes of
#' stem and branch contributions.
#'
#' @export
#' @examples
# Draft description (review against code):
# Crown centroid displacement was defined as the horizontal distance between the stem base and the 3D crown centroid. The direction of this displacement was also recorded as the azimuth vector of the dispalacement. The total displacement was further decomposed into a stem lean component, from the stem base to the stem position at crown centroid height, and a lateral branch growth and crown lean component, from the stem position at crown centroid height to the crown centroid. The components projected shares of the total displacement were expressed as percentages.
# Crown-centroid displacement was defined as the horizontal distance between the stem base and the crown centroid and the azimuth vector of this displacement was also recorded as the displacement direction, expressed in degrees clockwise from north. The total horizontal displacement was then decomposed into a stem lean component, from the stem base to the stem position at crown-centroid height, and a lateral branch growth and crown lean component, from the stem position at crown-centroid height to the crown centroid.
compute_displacement <- function(tree_data) {
  # ---- Required columns (updated names) ----
  required_columns <- c(
    "crown_centre_3D_X",
    "crown_centre_3D_Y",
    "crown_centre_3D_Z",
    "stem_base_x",
    "stem_base_y",
    "stem_base_z",
    "lean_zenith",
    "lean_azimuth",
    "stem_x_at_hcc",
    "stem_y_at_hcc"
  )

  if (!all(required_columns %in% colnames(tree_data))) {
    missing_columns <- setdiff(required_columns, colnames(tree_data))
    stop(
      paste(
        "Missing required columns:",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  ## ------------------------------------------------------------
  ## TOTAL horizontal displacement (stem base → crown centroid)
  ## ------------------------------------------------------------

  displacement_total <- sqrt(
    (tree_data$crown_centre_3D_X -
      tree_data$stem_base_x)^2 +
      (tree_data$crown_centre_3D_Y -
        tree_data$stem_base_y)^2
  )

  ## Crown displacement direction (azimuth)
  crown_displ_direction <- atan2(
    tree_data$crown_centre_3D_Y -
      tree_data$stem_base_y,
    tree_data$crown_centre_3D_X -
      tree_data$stem_base_x
  )

  crown_displ_direction <- crown_displ_direction * (180 / pi)
  crown_displ_direction <- (90 - crown_displ_direction) %% 360

  ## ------------------------------------------------------------
  ## Stem position at crown centroid height
  ## ------------------------------------------------------------

  stem_at_centroid_x <- tree_data$stem_x_at_hcc
  stem_at_centroid_y <- tree_data$stem_y_at_hcc

  ## ------------------------------------------------------------
  ## Displacement vectors
  ## ------------------------------------------------------------

  v_total_x <- tree_data$crown_centre_3D_X -
    tree_data$stem_base_x
  v_total_y <- tree_data$crown_centre_3D_Y -
    tree_data$stem_base_y

  v_stem_x <- stem_at_centroid_x -
    tree_data$stem_base_x
  v_stem_y <- stem_at_centroid_y -
    tree_data$stem_base_y

  v_branch_x <- tree_data$crown_centre_3D_X -
    stem_at_centroid_x
  v_branch_y <- tree_data$crown_centre_3D_Y -
    stem_at_centroid_y

  ## ------------------------------------------------------------
  ## Unit vector of total displacement direction
  ## ------------------------------------------------------------

  v_total_length <- sqrt(v_total_x^2 + v_total_y^2)

  u_total_x <- v_total_x / v_total_length
  u_total_y <- v_total_y / v_total_length

  ## ------------------------------------------------------------
  ## Projection of stem & branch onto total direction
  ## ------------------------------------------------------------

  stem_proj <- v_stem_x * u_total_x + v_stem_y * u_total_y

  branch_proj <- v_branch_x * u_total_x + v_branch_y * u_total_y

  ## Contributions (%)
  contribution_stem <- 100 * stem_proj / (stem_proj + branch_proj)

  contribution_branch <- 100 * branch_proj / (stem_proj + branch_proj)

  ## ------------------------------------------------------------
  ## Angle difference and stem/branch magnitudes
  ## ------------------------------------------------------------

  ## Magnitudes
  stem_magnitude <- sqrt(v_stem_x^2 + v_stem_y^2)
  branch_magnitude <- sqrt(v_branch_x^2 + v_branch_y^2)

  ## Alignment between stem lean and crown displacement
  angle_diff <- abs(
    (tree_data$lean_azimuth - crown_displ_direction + 180) %% 360 - 180
  )

  ## ------------------------------------------------------------
  ## Store results
  ## ------------------------------------------------------------

  tree_data$displacement_total <- round(displacement_total, 2)
  tree_data$crown_displ_direction <- round(crown_displ_direction, 2)
  tree_data$angle_diff_stem_crown <- round(angle_diff, 2)
  tree_data$stem_magnitude <- round(stem_magnitude, 2)
  tree_data$branch_magnitude <- round(branch_magnitude, 2)
  tree_data$contribution_stem <- round(contribution_stem, 2)
  tree_data$contribution_branch <- round(contribution_branch, 2)
  return(tree_data)
}
