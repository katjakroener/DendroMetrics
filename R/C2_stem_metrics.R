################################
## Functions for stem metrics ##
################################

#' Fit stem linear axis from stem base to top for a given dataframe
#' of fitted stem circles
#'
#' @param circle_df Data frame containing fitted stem circles with
#' columns `center_x`, `center_y`, and `slice_z`.
#' @param n_avg Number of points to average at the base and top of
#' the stem for axis fitting.
#'
#' @returns A list containing the base and top coordinates, direction
#' vector, zenith and azimuth angles, and a function to predict XY
#' coordinates at a given height.
#'
#' @export
#' @examples
# Draft description (review against code):
# To derive stem lean metrics, the cleaned circle fits were used to define a stem axis.
# Specifically, the X and Y coordinates of the lowest and highest three circle centres
# were averaged to obtain robust stem base and top positions, respectively, while the
# corresponding Z coordinates were taken as the lowest (zero) and highest circle heights.
# The vector connecting the base and top defined the stem axis. Stem lean magnitude was
# quantified as the zenith angle of this vector relative to the vertical, and stem lean
# direction as its azimuth (0–360°, clockwise from north).
fit_stem_axis <- function(circle_df, z0_original = 0, n_avg = 3) {
  circle_df <- circle_df[order(circle_df$slice_z), ]

  valid <- is.finite(circle_df$center_x) &
    is.finite(circle_df$center_y) &
    is.finite(circle_df$slice_z)
  circle_df <- circle_df[valid, ]

  if (nrow(circle_df) < 2) {
    return(NULL)
  }

  # --- Base ---
  base_points <- head(circle_df, n_avg)
  base <- c(
    X = mean(base_points$center_x),
    Y = mean(base_points$center_y),
    slice_z = z0_original
  )

  # --- Top ---
  top_points <- tail(circle_df, n_avg)
  top <- c(
    X = mean(top_points$center_x),
    Y = mean(top_points$center_y),
    slice_z = max(top_points$slice_z)
  )

  #direction vector from base to top
  dir <- as.numeric(top - base)
  names(dir) <- c("dx", "dy", "dz")

  #define length of direction vector for later use in zenith and azimuth calculation
  len <- sqrt(sum(dir^2))

  zenith <- acos(dir["dz"] / len) * 180 / pi
  azimuth <- (atan2(dir["dx"], dir["dy"]) * 180 / pi) %% 360

  predict_xy <- function(Zq) {
    t <- (Zq - base["slice_z"]) / dir["dz"]
    Xq <- base["X"] + t * dir["dx"]
    Yq <- base["Y"] + t * dir["dy"]
    c(X = Xq, Y = Yq)
  }

  list(
    base = base,
    top = top,
    direction = dir,
    zenith = zenith,
    azimuth = azimuth,
    predict_xy = predict_xy
  )
}


#' Compute bending profile along the stem based on fitted
#' circles and stem axis. Circle center distance and direction
#' relative to stem axis are calculated and returned. Stem
#' profile can be resampled to fixed height intervals (step in
#' meters) or relative bins.Resampling means that the distance
#' values are interpolated to either fixed height intervals
#' (e.g., every 1 m) or relative bins (e.g., 10 bins from base to top).
#'
#' @param circle_df Data frame containing fitted stem circles with
#' columns `center_x`, `center_y`, and `slice_z`.
#' @param line_fit List returned by `fit_stem_axis` function.
#' @param mode Resampling mode: "fixed_height" or "bins".
#' @param step Step size in meters for fixed height resampling.
#' @param n_bins Number of bins for relative resampling.
#'
#' @returns A list containing the raw and resampled bending profiles.
#'
#' @export
#' @examples
# Draft description (review against code):
# Stem bend was derived by comparing the fitted circle centres with the straight stem axis connecting the base and top circle centres. For each circle centre, the orthogonal distance to the stem axis and the azimuth of the horizontal offset were calculated. Stem bend magnitude was defined as the median orthogonal distance.
compute_bending_profile <- function(
  circle_df,
  line_fit,
  mode = "fixed_height", # or "bins"
  step = 1,
  n_bins = 10
) {
  circle_df <- circle_df[order(circle_df$slice_z), ]

  valid <- is.finite(circle_df$center_x) &
    is.finite(circle_df$center_y) &
    is.finite(circle_df$slice_z)
  circle_df <- circle_df[valid, ]

  if (nrow(circle_df) < 2) {
    return(NULL)
  }

  # Orthogonal distances
  distances <- numeric(nrow(circle_df))
  directions <- numeric(nrow(circle_df))

  for (j in seq_len(nrow(circle_df))) {
    circle_center <- c(
      circle_df$center_x[j],
      circle_df$center_y[j],
      circle_df$slice_z[j]
    )

    t <- ((circle_center[1] - line_fit$base["X"]) *
      line_fit$direction["dx"] +
      (circle_center[2] - line_fit$base["Y"]) * line_fit$direction["dy"] +
      (circle_center[3] - line_fit$base["slice_z"]) *
        line_fit$direction["dz"]) /
      sum(line_fit$direction^2)

    closest_point <- c(
      line_fit$base["X"] + t * line_fit$direction["dx"],
      line_fit$base["Y"] + t * line_fit$direction["dy"],
      line_fit$base["slice_z"] + t * line_fit$direction["dz"]
    )

    dist <- sqrt(sum((circle_center - closest_point)^2))

    distances[j] <- dist

    if (dist == 0) {
      directions[j] <- NA
    } else {
      vec <- circle_center[1:2] - closest_point[1:2]
      vec <- vec / sqrt(sum(vec^2))
      directions[j] <- (atan2(vec[1], vec[2]) * 180 / pi) %% 360
    }
  }

  profile_df <- data.frame(
    Z = circle_df$slice_z,
    distance = distances,
    direction = directions
  )

  # --- Resampling ---

  if (mode == "fixed_height") {
    z_seq <- seq(min(profile_df$Z), max(profile_df$Z), by = step)

    profile_resampled <- data.frame(
      Z = z_seq,
      distance = approx(
        profile_df$Z,
        profile_df$distance,
        xout = z_seq,
        rule = 2
      )$y
    )
  } else {
    bins <- cut(profile_df$Z, breaks = n_bins)
    profile_resampled <- aggregate(
      distance ~ bins,
      data = profile_df,
      FUN = mean
    )
    names(profile_resampled) <- c("bin", "distance")
  }

  list(
    raw = profile_df,
    resampled = profile_resampled
  )
}


#' Summarize bending profile by calculating median and RMS
#' of the distance values.
#'
#' @param bending_df Data frame containing the bending profile
#' with a column `distance`.
#'
#' @returns A list containing the median and RMS of the
#' distance values as well as the mean direction and the consistency
#' of the bending direction (R value from circular statistics).
#'
#' @export
#' @examples
summarize_bending <- function(bending_df) {
  # --- Magnitude metrics ---
  d <- bending_df$distance

  bend_median <- median(d, na.rm = TRUE)
  bend_rms <- sqrt(mean(d^2, na.rm = TRUE))

  # --- Direction metrics ---
  dir <- bending_df$direction

  # remove NA directions
  dir <- dir[!is.na(dir)]

  if (length(dir) > 0) {
    C <- sum(cos(dir * pi / 180), na.rm = TRUE)
    S <- sum(sin(dir * pi / 180), na.rm = TRUE)

    mean_direction <- (atan2(S, C) * 180 / pi) %% 360

    R <- sqrt(C^2 + S^2) / length(dir)
  } else {
    mean_direction <- NA
    R <- NA
  }

  list(
    bend_median = bend_median,
    bend_rms = bend_rms,
    bend_direction_mean = mean_direction,
    bend_direction_consistency = R
  )
}


#' Compute x and y coordinates of the stem at a given height
#' based on the fitted stem axis.
#'
#' @param line_fit List returned by `fit_stem_axis` function
#' containing the predict_xy function to calculate coordinates
#' at a given height.
#' @param height Numeric value representing the height at which to
#' calculate the stem coordinates.
#'
#' @returns A numeric vector of length 2 containing the x and y
#' coordinates of the stem at the specified height.
#'
#' @export
#' @examples
predict_stem_at_height <- function(line_fit, height) {
  line_fit$predict_xy(height)
}

#' Clean fitted stem circles by removing outliers based on radius and
#' XY jumps. Circles with a radius below a threshold (based on IQR of
#' reference circles) and a relative threshold (e.g., 75% of the maximum
#' radius in the lower part of the stem) are flagged for removal. Additionally,
#' circles with large XY jumps between consecutive slices (based on a MAD-based
#' threshold) are also flagged for removal, but only in the lower part of the stem.
#' The function returns a list containing the original data with flags, the
#' cleaned data, and the original z0 value.
#'
#' The z-based thresholds for radius and jump checks can be tuned by adjusting the
#' `z_check_frac`, `z_ref_lower`, and `z_ref_upper` parameters, which define the
#' fractions of the stem height used for the checks and reference calculations.
#'
#' The IQR multiplier for radius outlier detection and the multiplier for jump
#' detection can be adjusted using the `iqr_mult` and `jump_mult` parameters,
#' respectively.
#'
#' @param circle_df Data frame containing fitted stem circles with columns
#' `center_x`, `center_y`, and `slice_z`.
#' @param z_check_frac Numeric value between 0 and 1 specifying the fraction of
#' the stem height used for the radius check (default is 0.10, meaning the bottom
#' 10% of the stem).
#' @param z_ref_lower Numeric value between 0 and 1 specifying the lower bound of
#' the reference region for radius checks (default is 0.10).
#' @param z_ref_upper Numeric value between 0 and 1 specifying the upper bound of
#' the reference region for radius checks (default is 0.30).
#' @param iqr_mult Numeric value specifying the multiplier for the IQR-based radius
#' outlier threshold (default is 1.5).
#' @param jump_mult Numeric value specifying the multiplier for the MAD-based jump
#' outlier threshold (default is 3).
#'
#' @returns A list containing the original data frame with flags for removal, the
#' cleaned data frame with outliers removed, the original z0 value, and the
#' thresholds used for radius and jump checks.
#'
#' @export
#' @examples
# Draft description (review against code):
# The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 1.5 × IQR) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.
# WIP: the caller currently passes iqr_mult = 0.7; reconcile with the draft's 1.5 before interpreting results.
clean_circles <- function(
  circle_df,
  z_check_frac = 0.10,
  z_ref_lower = 0.10,
  z_ref_upper = 0.30,
  iqr_mult = 1.5,
  jump_mult = 3
) {
  #order by slice_z and remove rows with non-finite values
  df <- circle_df[order(circle_df$slice_z), ]
  df <- df[
    is.finite(df$slice_z) &
      is.finite(df$radius) &
      is.finite(df$center_x) &
      is.finite(df$center_y),
  ]

  # keep original z0 for later use
  z0_original <- min(df$slice_z, na.rm = TRUE) # keep this

  # calculate z-based thresholds for radius and jump checks
  z_min <- min(df$slice_z)
  z_max <- max(df$slice_z)
  z_rng <- z_max - z_min
  z_check_cut <- z_min + z_check_frac * z_rng
  z_ref_lo <- z_min + z_ref_lower * z_rng
  z_ref_hi <- z_min + z_ref_upper * z_rng

  # --- radius check ---
  in_check <- df$slice_z <= z_check_cut
  in_ref <- df$slice_z >= z_ref_lo & df$slice_z <= z_ref_hi
  ref_r <- df$radius[in_ref]
  q1 <- quantile(ref_r, 0.25, na.rm = TRUE)
  q3 <- quantile(ref_r, 0.75, na.rm = TRUE)
  low_thr <- q1 - iqr_mult * (q3 - q1)

  base_max <- max(df$radius[in_check], na.rm = TRUE)
  rel_thr <- 0.75 * base_max # tune 0.7–0.85

  flag_radius <- in_check & (df$radius < low_thr) & (df$radius < rel_thr)

  # --- XY jump check in base ---
  dx <- diff(df$center_x)
  dy <- diff(df$center_y)
  step_pair <- sqrt(dx^2 + dy^2) # length n-1, jump between i and i+1

  # threshold
  step_ref <- step_pair[df$slice_z[-1] > z_check_cut]
  if (sum(is.finite(step_ref)) < 5) {
    step_ref <- step_pair
  }
  s_med <- median(step_ref, na.rm = TRUE)
  s_mad <- mad(step_ref, constant = 1.4826, na.rm = TRUE)
  jump_thr <- s_med + jump_mult * s_mad

  # assign jump to FIRST point of pair (jump 1->2 flags row 1, 2->3 flags row 2, ...)
  flag_jump <- c(step_pair > jump_thr, FALSE)

  # only allow jump-based removal in first 3 circles
  first_n <- seq_len(min(3, nrow(df)))
  keep_jump <- rep(FALSE, nrow(df))
  keep_jump[first_n] <- TRUE

  flag_jump <- flag_jump & keep_jump
  flag_jump[is.na(flag_jump)] <- FALSE

  df$flag_remove <- flag_radius | flag_jump

  list(
    data_flagged = df,
    data_clean = df[!df$flag_remove, ],
    z0_original = z0_original,
    low_threshold = low_thr,
    jump_threshold = jump_thr
  )
}

#' Compute stem structure metrics for a list of trees based on their
#' fitted stem circles and tree data. The function processes each tree,
#' fits a stem axis, computes the bending profile, and extracts summary
#' bending metrics, and the stem position at the crown centroid height.
#'
#' Currently applying raw bending profiles for summary metrics.
#'
#' @param tree_list List of LAS objects, each representing an individual
#' tree's point cloud.
#' @param circle_list List of data frames, each containing the fitted
#' stem circles for a tree.
#' @param tree_data Data frame containing tree-level information, including
#' TreeID, and crown_centroid_Z.
#' @param resample_mode Character string specifying the resampling mode
#' ("fixed_height" or "bins") for the bending profile.
#' @param step Numeric value specifying the step size for fixed height
#' resampling.
#' @param n_bins Integer specifying the number of bins for bin-based
#' resampling.
#' @param n_avg Integer specifying the number of slices to average at the
#' stem top and bottom when fitting the stem axis.
#' @param axis_mode Character string specifying the mode for fitting the
#' stem axis used for predicting the stem position at crown height. Either
#' "top_fraction" to fit the axis based on a specified top fraction of the
#' stem or "global" to use the axis fitted on the entire stem.
#' @param top_fraction Numeric value between 0 and 1 specifying the fraction
#' of the stem to use for fitting the local axis when `axis_mode` is set to
#' "top_fraction". The default is 0.1, meaning the top 10% of the stem will be
#' used for fitting the local axis.
#'
#' @returns A list containing a stem metrics data and
#' a data frame with the bending profiles for all trees in long format.
#'
#' @export
#' @examples
# Draft description (review against code):
# The stem position at crown-centroid height was determined by fitting a straight stem axis to the upper 10% of stem circles, with a minimum of three circles, and extracting the XY-coordinates at the crown-centroid height.
compute_stem_structure_metrics <- function(
  tree_list,
  circle_list, # list of circle_df per tree (same order)
  tree_data, # df with TreeID, HCC_Z
  resample_mode = "fixed_height",
  step = 1,
  n_bins = 10,
  n_avg = 3,
  axis_mode = "top_fraction", #or "global"
  top_fraction = 0.1
) {
  #results <- list()
  summary_results <- list()
  bending_profiles <- list()

  for (i in seq_along(tree_list)) {
    tree_name <- names(tree_list)[i]
    circle_df <- circle_list[[i]]

    # --- Clean circle_df ---
    circle_df <- circle_df[order(circle_df$slice_z), ]

    valid <- is.finite(circle_df$center_x) &
      is.finite(circle_df$center_y) &
      is.finite(circle_df$slice_z)
    circle_df <- circle_df[valid, ]

    # #plot tree_list[[i]] with fit circles
    # tree_points <- tree_list[[i]]
    # plot_tree_with_circles(tree_points, circle_df)

    #clean circle_df
    results_outliers <- clean_circles(
      circle_df,
      z_check_frac = 0.10,
      z_ref_lower = 0.10,
      z_ref_upper = 0.30,
      iqr_mult = 0.7,
      jump_mult = 3
    )
    circle_df <- results_outliers$data_clean
    z0_original <- results_outliers$z0_original

    # --- Validate circle_df ---
    if (
      is.null(circle_df) ||
        !is.data.frame(circle_df) ||
        nrow(circle_df) < 5 ||
        all(is.na(circle_df$slice_z))
    ) {
      message(
        "Skipping tree: ",
        tree_name,
        " (no or not enough (<5) valid circles)"
      )

      next
    }

    # --- Stem range ---
    z_min <- z0_original
    z_max <- max(circle_df$slice_z, na.rm = TRUE)

    # --- Axis ---
    line_fit_global <- fit_stem_axis(
      circle_df,
      z0_original = z0_original,
      n_avg = n_avg
    )

    # --- Bending ---
    bend <- compute_bending_profile(
      circle_df,
      line_fit_global,
      mode = resample_mode,
      step = step,
      n_bins = n_bins
    )

    bend_summary <- summarize_bending(bend$raw)

    # --- Stem projection ---
    hcc <- tree_data$crown_centre_3D_Z[tree_data$TreeID == tree_name]

    if (axis_mode == "top_fraction") {
      # number of slices to use
      n_top <- max(3, floor(top_fraction * nrow(circle_df)))
      # use top fraction of stem for axis fitting
      circle_df_top <- tail(circle_df, n_top)
      # fit local axis at stem top, n_avg slices will be averaged for base and top of local axis
      line_fit_local <- fit_stem_axis(
        circle_df_top,
        z0_original = circle_df_top$slice_z[1], # use actual z of top fraction as base for local axis
        n_avg = min(n_avg, floor(n_top / 2))
      )

      line_fit_for_hcc <- line_fit_local
    } else {
      line_fit_for_hcc <- line_fit_global
    }

    # --- Predict stem at crown height ---
    stem_xy_hcc <- predict_stem_at_height(line_fit_for_hcc, hcc)

    # --- Prepare bending profile (long format) ---

    bend_profile_df <- bend$raw
    bend_profile_df$TreeID <- tree_name

    # absolute analysed range
    bend_profile_df$stem_range_z_min <- z_min
    bend_profile_df$stem_range_z_max <- z_max

    # relative height (0–1 within analysed stem range)
    bend_profile_df$rel_Z <-
      (bend_profile_df$Z - z_min) / (z_max - z_min)

    # store bending profile
    bending_profiles[[i]] <- bend_profile_df

    # --- Summary row (one per tree) ---
    summary_row <- data.frame(
      TreeID = tree_name,
      stem_range_z_min = round(z_min, 2),
      stem_range_z_max = round(z_max, 2),
      lean_zenith = round(line_fit_global$zenith, 2),
      lean_azimuth = round(line_fit_global$azimuth, 2),
      stem_x_at_hcc = round(stem_xy_hcc[1], 2),
      stem_y_at_hcc = round(stem_xy_hcc[2], 2),
      bend_median = round(bend_summary$bend_median, 2),
      bend_rms = round(bend_summary$bend_rms, 2),
      bend_direction_mean = round(bend_summary$bend_direction_mean, 2),
      bend_direction_consistency = round(
        bend_summary$bend_direction_consistency,
        2
      ),
      max_bend_z = round(bend$raw$Z[which.max(bend$raw$distance)], 2),
      stringsAsFactors = FALSE
    )

    summary_results[[i]] <- summary_row
  }

  # ---- Combine results ----

  summary_df <- do.call(rbind, summary_results)
  bending_profiles_df <- do.call(rbind, bending_profiles)

  return(list(
    summary = summary_df,
    bending_profiles = bending_profiles_df
  ))
}
