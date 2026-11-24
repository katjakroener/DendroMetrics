## Function to compute contact zone competition index (CI_CZ) ------------------

#' Compute contact zone competition index (CI_CZ) for each focal tree based on
#' pairwise interaction data with neighbors. The function calculates the
#' competition index as the sum of contact area divided by median distance for
#' each neighbor, and also derives a competition vector to capture directional
#' pressure from all neighbors and the most dominant competitor.
#'
#' @param df Data frame containing pairwise data between focal trees and their
#' neighbors. The data frame must include the following columns: "focal_id",
#' "neighbor_id", "contact_area", "median_distance_ashape", "focal_stem_base_x",
#' "focal_stem_base_y", "neighbor_stem_base_x", "neighbor_stem_base_y".
#'
#' @returns A data frame with results per focal tree. Variables include:
#' - focal_id: Unique identifier for the focal tree.
#' - CI_CZ_struct: Scalar contact zone competition index (sum of pairwise CI_ij).
#' - Cx_total_CZ_struct: Total x-component of the competition vector.
#' - Cy_total_CZ_struct: Total y-component of the competition vector.
#' - CI_CZ_struct_vec_mag: Magnitude of the competition vector.
#' - CI_CZ_struct_azimuth: Geographic azimuth of the competition vector.
#' - CI_CZ_struct_dom: Strength of the most dominant competitor (max CI_ij).
#' - CI_CZ_struct_dom_azimuth: Azimuth of the most dominant competitor.
#' @export
#'
#' @examples
compute_contact_zone_index <- function(df) {
  # Required columns check
  required_cols <- c(
    "focal_id",
    "neighbor_id",
    "contact_area",
    "median_distance_ashape",
    "focal_stem_base_x",
    "focal_stem_base_y",
    "neighbor_stem_base_x",
    "neighbor_stem_base_y"
  )

  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
  }

  # ---- Compute pairwise strength (CI_ij)
  df <- df %>%
    dplyr::mutate(
      CI_ij = contact_area / median_distance_ashape
    )

  # Replace infinite / NaN
  df$CI_ij[!is.finite(df$CI_ij)] <- 0

  # ---- Direction unit vectors (stem-stem)
  df <- df %>%
    dplyr::mutate(
      dx = focal_stem_base_x - neighbor_stem_base_x,
      dy = focal_stem_base_y - neighbor_stem_base_y,
      dist_xy = sqrt(dx^2 + dy^2),
      ux = ifelse(dist_xy > 0, dx / dist_xy, 0),
      uy = ifelse(dist_xy > 0, dy / dist_xy, 0)
    )

  # ---- Weighted vector components
  df <- df %>%
    dplyr::mutate(
      Cx_ij = CI_ij * ux,
      Cy_ij = CI_ij * uy
    )

  # ---- Aggregate per focal tree
  results <- df %>%
    dplyr::group_by(focal_id) %>%
    dplyr::summarise(
      # Scalar index
      CI_CZ_struct = round(sum(CI_ij, na.rm = TRUE), 2),

      # Total vector
      Cx_total_CZ_struct = round(sum(Cx_ij, na.rm = TRUE), 2),
      Cy_total_CZ_struct = round(sum(Cy_ij, na.rm = TRUE), 2),

      # Magnitude
      CI_CZ_struct_vec_mag = round(
        sqrt(Cx_total_CZ_struct^2 + Cy_total_CZ_struct^2),
        2
      ),

      # Geographic azimuth (0° = North, clockwise)
      CI_CZ_struct_azimuth = {
        theta_math <- atan2(Cy_total_CZ_struct, Cx_total_CZ_struct) * 180 / pi
        theta_geo <- (90 - theta_math) %% 360
        round(theta_geo, 2)
      },

      # Most dominant competitor
      CI_CZ_struct_dom = round(max(CI_ij, na.rm = TRUE), 2),

      CI_CZ_struct_dom_azimuth = {
        idx <- which.max(CI_ij)
        dx_dom <- dx[idx]
        dy_dom <- dy[idx]

        theta_math_dom <- atan2(dy_dom, dx_dom) * 180 / pi
        theta_geo_dom <- (90 - theta_math_dom) %% 360
        round(theta_geo_dom, 2)
      }
    ) %>%
    dplyr::ungroup()

  return(results)
}


## Function to compute Hegyi index using structural neighbors (CI_H_struct) ----

#' Compute Hegyi competition index using structural neighbors (CI_H_struct) and
#' Basal Area (CI_BA_struct) for
#' each focal tree based on pairwise interaction data with neighbors. The
#' function calculates the competition index as the sum of (neighbor DBH /
#' focal DBH) divided by stem distance for each neighbor, and also derives a
#' competition vector to capture directional pressure from all neighbors and the
#' most dominant competitor.
#'
#' @param df Data frame containing pairwise data between focal trees and their
#' neighbors. The data frame must include the following columns: "focal_id",
#' "neighbor_id", "focal_DBH", "neighbor_DBH", "focal_stem_base_x",
#' "focal_stem_base_y", "neighbor_stem_base_x", "neighbor_stem_base_y".
#'
#' @returns A data frame with results per focal tree. Variables include:
#' - focal_id: Unique identifier for the focal tree.
#' - CI_H_struct: Scalar Hegyi competition index (sum of pairwise CI_ij).
#' - Cx_total: Total x-component of the competition vector.
#' - Cy_total: Total y-component of the competition vector.
#' - CI_H_struct_vec_mag: Magnitude of the competition vector.
#' - CI_H_struct_azimuth: Geographic azimuth of the competition vector.
#' - CI_H_struct_dom: Strength of the most dominant competitor (max CI_ij).
#' - CI_H_struct_dom_azimuth: Azimuth of the most dominant competitor.
#' - CI_BA_struct: Scalar basal area structural index (sum of pairwise CI_BA_ij).
#' - CI_BA_struct_vec_mag: Magnitude of the basal area competition vector.
#' - CI_BA_struct_azimuth: Geographic azimuth of the basal area competition vector.
#' - CI_BA_struct_dom: Strength of the most dominant basal area competitor (max CI_BA_ij).
#' - CI_BA_struct_dom_azimuth: Azimuth of the most dominant basal area competitor.
#' @export
#'
#' @examples
compute_hegyi_struct_index <- function(df) {
  required_cols <- c(
    "focal_id",
    "neighbor_id",
    "focal_DBH",
    "neighbor_DBH",
    "focal_stem_base_x",
    "focal_stem_base_y",
    "neighbor_stem_base_x",
    "neighbor_stem_base_y"
  )
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
  }

  # ---- Stem distance
  df <- df %>%
    dplyr::mutate(
      dx = focal_stem_base_x - neighbor_stem_base_x,
      dy = focal_stem_base_y - neighbor_stem_base_y,
      distance_stem = sqrt(dx^2 + dy^2)
    )

  # ---- Hegyi pairwise strength
  df <- df %>%
    dplyr::mutate(
      CI_ij = (neighbor_DBH / focal_DBH) / distance_stem
    )
  df$CI_ij[!is.finite(df$CI_ij)] <- 0

  # ---- Basal area (DBH in meters assumed)
  df <- df %>%
    dplyr::mutate(
      BA = pi * (neighbor_DBH / 2)^2,
      CI_BA_ij = BA / distance_stem
    )
  df$CI_BA_ij[!is.finite(df$CI_BA_ij)] <- 0

  # ---- Unit vectors (neighbor -> focal)
  df <- df %>%
    dplyr::mutate(
      ux = ifelse(distance_stem > 0, dx / distance_stem, 0),
      uy = ifelse(distance_stem > 0, dy / distance_stem, 0),
      Cx_ij = CI_ij * ux,
      Cy_ij = CI_ij * uy,
      BAx_ij = CI_BA_ij * ux,
      BAy_ij = CI_BA_ij * uy
    )

  # ---- Aggregate per focal tree
  results <- df %>%
    dplyr::group_by(focal_id) %>%
    dplyr::summarise(
      # =========================
      # Hegyi
      # =========================
      CI_H_struct = round(sum(CI_ij, na.rm = TRUE), 2),
      Cx_total_H_struct = round(sum(Cx_ij, na.rm = TRUE), 2),
      Cy_total_H_struct = round(sum(Cy_ij, na.rm = TRUE), 2),
      CI_H_struct_vec_mag = round(
        sqrt(Cx_total_H_struct^2 + Cy_total_H_struct^2),
        2
      ),
      CI_H_struct_azimuth = {
        theta_math <- atan2(Cy_total_H_struct, Cx_total_H_struct) * 180 / pi
        round((90 - theta_math) %% 360, 2)
      },
      CI_H_struct_dom = round(max(CI_ij, na.rm = TRUE), 2),
      CI_H_struct_dom_azimuth = {
        idx <- which.max(CI_ij)
        dx_dom <- dx[idx]
        dy_dom <- dy[idx]
        theta_math_dom <- atan2(dy_dom, dx_dom) * 180 / pi
        round((90 - theta_math_dom) %% 360, 2)
      },

      # =========================
      # Plain BA (same logic as earlier BA_rad)
      # =========================
      CI_BA_struct = round(sum(BA, na.rm = TRUE), 2),

      # =========================
      # Distance-weighted BA vector
      # (same logic as earlier BA_rad_vec)
      # =========================
      CI_BA_struct_vec_mag = round(
        sqrt(
          sum(BAx_ij, na.rm = TRUE)^2 +
            sum(BAy_ij, na.rm = TRUE)^2
        ),
        2
      ),
      CI_BA_struct_azimuth = {
        BAx_total_struct <- sum(BAx_ij, na.rm = TRUE)
        BAy_total_struct <- sum(BAy_ij, na.rm = TRUE)
        theta_math_BA <- atan2(BAy_total_struct, BAx_total_struct) * 180 / pi
        round((90 - theta_math_BA) %% 360, 2)
      },
      CI_BA_struct_dom = round(max(CI_BA_ij, na.rm = TRUE), 2),
      CI_BA_struct_dom_azimuth = {
        idx_BA <- which.max(CI_BA_ij)
        dx_dom_BA <- dx[idx_BA]
        dy_dom_BA <- dy[idx_BA]
        theta_math_dom_BA <- atan2(dy_dom_BA, dx_dom_BA) * 180 / pi
        round((90 - theta_math_dom_BA) %% 360, 2)
      }
    ) %>%
    dplyr::ungroup()

  return(results)
}

## Function to compute Hegyi index using radial neighbors (CI_H_rad) -----------

#' Compute Hegyi competition index using radial neighbors (CI_H_rad) for each
#' focal tree based on spatial proximity defined by crown radius. The function
#' calculates the competition index as the sum of (neighbor DBH / focal DBH)
#' divided by stem distance for each neighbor within a specified radius, and
#' also derives a competition vector to capture directional pressure from all
#' neighbors and the most dominant competitor. The neighbor radius is defined as
#' twice the crown maximum radius of the focal tree, with a minimum threshold to
#' ensure a reasonable search area.
#'
#' @param crown_data Data frame containing crown information for each tree,
#' including "TreeID" and "crown_max_radius".
#' @param all_data Data frame containing tree-level information for all trees,
#' including "TreeID", "DBH", "stem_base_x", "stem_base_y".
#' @param min_radius Minimum radius (in meters) to use for neighbor search if
#' the crown-based radius is too small (default: 2.5). This ensures that even
#' trees with small crowns will have a reasonable search area for neighbors.
#'
#' @returns A data frame with results per focal tree. Variables include:
#' - focal_id: Unique identifier for the focal tree.
#' - CI_H_rad: Scalar Hegyi competition index (sum of pairwise CI_ij).
#' - CI_H_rad_vec_mag: Magnitude of the competition vector.
#' - CI_H_rad_azimuth: Geographic azimuth of the competition vector.
#' - CI_H_rad_dom: Strength of the most dominant competitor (max CI_ij).
#' - CI_H_rad_dom_azimuth: Azimuth of the most dominant competitor.
#' @export
#'
#' @examples
compute_hegyi_rad_index <- function(
  crown_data,
  all_data,
  min_radius = 2.5,
  radius_mode = "2CR"
) {
  results_list <- lapply(seq_len(nrow(crown_data)), function(i) {
    this_id <- crown_data$TreeID[i]

    # ---- Focal tree info
    focal_tree <- all_data %>% dplyr::filter(TreeID == this_id)
    if (nrow(focal_tree) == 0) {
      return(NULL)
    }

    focal_DBH <- focal_tree$DBH
    focal_x <- focal_tree$X
    focal_y <- focal_tree$Y

    # ---- Crown-based radius
    if (radius_mode == "1CR") {
      neighbor_radius <- crown_data$crown_max_radius[i] * 1
    } else if (radius_mode == "1.5CR") {
      neighbor_radius <- crown_data$crown_max_radius[i] * 1.5
    } else if (radius_mode == "2CR") {
      neighbor_radius <- crown_data$crown_max_radius[i] * 2
    } else if (radius_mode == "10m") {
      neighbor_radius <- 10
    } else {
      stop("Unknown radius_mode")
    }
    #if neighbor_radius is NA, return NA for all competition indices
    if (is.na(neighbor_radius)) {
      message(paste("Tree", this_id, "radius type", radius_mode, "is excluded: crown_max_radius is NA"))
      return(data.frame(
        focal_id = this_id,
        CI_H_rad = NA,
        CI_H_rad_vec_mag = NA,
        CI_H_rad_azimuth = NA,
        CI_H_rad_dom = NA,
        CI_H_rad_dom_azimuth = NA,
        CI_BA_rad = NA,
        CI_BA_rad_ha = NA,
        CI_BA_rad_vec_mag = NA,
        CI_BA_rad_azimuth = NA,
        CI_BA_rad_dom = NA,
        CI_BA_rad_dom_azimuth = NA)
      )
    }  

    if (neighbor_radius < min_radius) {
      neighbor_radius <- min_radius
    }

    # ---- Edge check (too close to hull)
    if (
      !is.na(focal_tree$distance_to_hull) &&
        focal_tree$distance_to_hull < neighbor_radius
    ) {
      message(paste(
        "Tree",
        this_id,
        "radius type",
        radius_mode,
        "is",
        "excluded: distance_to_hull (",
        round(focal_tree$distance_to_hull, 2),
        "m) < radius (",
        round(neighbor_radius, 2),
        "m)"
      ))

      return(data.frame(
        focal_id = this_id,
        CI_H_rad = NA,
        CI_H_rad_vec_mag = NA,
        CI_H_rad_azimuth = NA,
        CI_H_rad_dom = NA,
        CI_H_rad_dom_azimuth = NA,
        CI_BA_rad = NA,
        CI_BA_rad_ha = NA,
        CI_BA_rad_vec_mag = NA,
        CI_BA_rad_azimuth = NA,
        CI_BA_rad_dom = NA,
        CI_BA_rad_dom_azimuth = NA
      ))
    }

    # ---- Compute distances to all trees
    neighbors <- all_data %>%
      dplyr::filter(TreeID != this_id) %>%
      dplyr::mutate(
        neighbor_x = X,
        neighbor_y = Y,
        dx = focal_x - neighbor_x, # neighbor -> focal
        dy = focal_y - neighbor_y,
        distance_stem = sqrt(dx^2 + dy^2)
      ) %>%
      dplyr::filter(distance_stem <= neighbor_radius)

    if (nrow(neighbors) == 0) {
      #print message if no neighbors within radius
      message(paste(
        "Tree",
        this_id,
        "radius type",
        radius_mode,
        "is",
        "excluded: no neighbors within radius (",
        round(neighbor_radius, 2),
        "m)"
      ))

      return(data.frame(
        focal_id = this_id,
        CI_H_rad = NA,
        CI_H_rad_vec_mag = NA,
        CI_H_rad_azimuth = NA,
        CI_H_rad_dom = NA,
        CI_H_rad_dom_azimuth = NA,
        CI_BA_rad = NA,
        CI_BA_rad_ha = NA,
        CI_BA_rad_vec_mag = NA,
        CI_BA_rad_azimuth = NA,
        CI_BA_rad_dom = NA,
        CI_BA_rad_dom_azimuth = NA
      ))
    }

    # ---- Pairwise Hegyi strength
    neighbors <- neighbors %>%
      dplyr::mutate(
        CI_ij = (DBH / focal_DBH) / distance_stem,
        BA = pi * (DBH / 2)^2,
        BA_ij = BA / distance_stem
      )

    neighbors$CI_ij[!is.finite(neighbors$CI_ij)] <- 0

    # ---- Unit vectors
    neighbors <- neighbors %>%
      dplyr::mutate(
        ux = ifelse(distance_stem > 0, dx / distance_stem, 0),
        uy = ifelse(distance_stem > 0, dy / distance_stem, 0),
        Cx_ij = CI_ij * ux,
        Cy_ij = CI_ij * uy,
        BAx_ij = BA_ij * ux,
        BAy_ij = BA_ij * uy
      )

    # ---- Aggregate
    Cx_total <- sum(neighbors$Cx_ij, na.rm = TRUE)
    Cy_total <- sum(neighbors$Cy_ij, na.rm = TRUE)

    vec_mag <- sqrt(Cx_total^2 + Cy_total^2)

    theta_math <- atan2(Cy_total, Cx_total) * 180 / pi
    theta_geo <- (90 - theta_math) %% 360

    circle_area_m2 <- pi * neighbor_radius^2
    BA_ha <- neighbors$BA / (circle_area_m2 / 10000) # convert m2 to ha

    BAx_total <- sum(neighbors$BAx_ij, na.rm = TRUE)
    BAy_total <- sum(neighbors$BAy_ij, na.rm = TRUE)

    BA_vec_mag <- sqrt(BAx_total^2 + BAy_total^2) #magnitude = strength of direnctional basal area pressure

    theta_math_BA <- atan2(BAy_total, BAx_total) * 180 / pi
    theta_geo_BA <- (90 - theta_math_BA) %% 360 #azimuth = direction of crowding pressure

    # ---- Dominant competitor
    idx_dom <- which.max(neighbors$CI_ij)
    dx_dom <- neighbors$dx[idx_dom]
    dy_dom <- neighbors$dy[idx_dom]

    theta_math_dom <- atan2(dy_dom, dx_dom) * 180 / pi
    theta_geo_dom <- (90 - theta_math_dom) %% 360

    idx_dom_BA <- which.max(neighbors$BA_ij)
    dx_dom_BA <- neighbors$dx[idx_dom_BA]
    dy_dom_BA <- neighbors$dy[idx_dom_BA]

    theta_math_dom_BA <- atan2(dy_dom_BA, dx_dom_BA) * 180 / pi
    theta_geo_dom_BA <- (90 - theta_math_dom_BA) %% 360

    # ---- Compile results
    data.frame(
      focal_id = this_id,
      CI_H_rad = round(sum(neighbors$CI_ij, na.rm = TRUE), 2),
      CI_H_rad_vec_mag = round(vec_mag, 2),
      CI_H_rad_azimuth = round(theta_geo, 2),
      CI_H_rad_dom = round(max(neighbors$CI_ij, na.rm = TRUE), 2),
      CI_H_rad_dom_azimuth = round(theta_geo_dom, 2),
      CI_BA_rad = round(sum(neighbors$BA, na.rm = TRUE), 2),
      CI_BA_rad_ha = round(sum(BA_ha, na.rm = TRUE), 2),
      CI_BA_rad_vec_mag = round(BA_vec_mag, 2),
      CI_BA_rad_azimuth = round(theta_geo_BA, 2),
      CI_BA_rad_dom = round(max(neighbors$BA_ij, na.rm = TRUE), 2),
      CI_BA_rad_dom_azimuth = round(theta_geo_dom_BA, 2)
    )
  })

  results <- do.call(rbind, results_list)
  return(results)
}


compute_hegyi_rad_multi <- function(crown_data, all_data) {
  modes <- c("1CR", "1.5CR", "2CR", "10m")

  results_list <- lapply(modes, function(m) {
    res <- compute_hegyi_rad_index(
      crown_data = crown_data,
      all_data = all_data,
      radius_mode = m
    )

    # Rename columns (except focal_id)
    colnames(res)[-1] <- paste0(colnames(res)[-1], "_", m)

    return(res)
  })

  # Merge all results by focal_id
  final <- Reduce(
    function(x, y) {
      dplyr::left_join(x, y, by = "focal_id")
    },
    results_list
  )

  return(final)
}
