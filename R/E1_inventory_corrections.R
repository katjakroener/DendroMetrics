## Function for DBH inventory corrections --------------------------------------

#' Correct outlier and NA DBH values using a GAM model based on tree height.
#' This function identifies outliers in the h/d ratio, based on given quantiles,
#' fits a GAM to the non-outlier data, and then uses the model to predict DBH for
#' trees with outlier or missing DBH values. It also applies a minimum DBH
#' threshold to filter out unrealistic values. The function can optionally
#' exclude a specific tree from the analysis and provides diagnostic plots.
#'
#' @param df Data frame containing the following columns: TreeID, DBH, Height.
#' @param lower_q Quantile for lower threshold of h/d ratio to identify outliers
#' (default: 0.05).
#' @param upper_q Quantile for upper threshold of h/d ratio to identify outliers
#' (default: 0.95).
#' @param min_dbh Minimum DBH threshold to filter out unrealistic values after
#' correction (default: 0.07).
#' @param k Number of knots for the GAM model (default: 6).
#' @param exclude_id TreeID to exclude from the analysis (default: NULL).
#' @param make_plot Logical flag to indicate whether to create diagnostic plots
#' (default: TRUE).
#'
#' @returns A list containing:
#' 1) data: the corrected data frame with original and corrected DBH values
#' 2) model: the fitted GAM model object
#' 3) plot: the combined diagnostic plot (if make_plot = TRUE)
#' @export
#'
#' @examples
correct_dbh_gam <- function(
  df,
  lower_q = 0.05,
  upper_q = 0.95,
  min_dbh = 0.07,
  k = 6,
  exclude_id = NULL,
  make_plot = TRUE,
  correct_na = TRUE,
  correct_na_height = NA
) {
  # Print message and end if tree height is missing for any tree
  if (any(is.na(df$Height))) {
    cat("Error: Missing tree height for the following trees:\n")
    print(df |> dplyr::filter(is.na(Height)) |> dplyr::select(TreeID))
    return(NULL)
  }

  #exclude specific tree if needed
  #if exclude id isnt NULL and it does not contain NAs
  if (!is.null(exclude_id) && !any(is.na(exclude_id))) {
    df <- df |> dplyr::filter(!TreeID %in% exclude_id)
  }

  
  # Debugging prints
  cat("Debug: correct_na =", correct_na, "length =", length(correct_na), "\n")
  cat("Debug: correct_na_height =", correct_na_height, "is.na =", is.na(correct_na_height), "\n")
  cat("Debug: df dimensions =", dim(df), "\n")
  
  # Check if Height and DBH exist
  if (!("Height" %in% names(df))) {
    stop("Error: 'Height' column not found in input data")
  }
  if (!("DBH" %in% names(df))) {
    stop("Error: 'DBH' column not found in input data")
  }
  
  # Check if Height and DBH are vectors
  if (is.function(df$Height)) {
    stop("Error: 'Height' is a function, not a column")
  }
  if (is.function(df$DBH)) {
    stop("Error: 'DBH' is a function, not a column")
  }
  
  # --------------------------------------------------
  # 1️⃣ Compute h/d ratio & flag outliers
  # --------------------------------------------------
  df <- df |>
    dplyr::mutate(h_d_ratio = Height / DBH)

  lower_thr <- quantile(df$h_d_ratio, lower_q, na.rm = TRUE)
  upper_thr <- quantile(df$h_d_ratio, upper_q, na.rm = TRUE)

  df <- df |>
    dplyr::mutate(
      is_outlier = h_d_ratio < lower_thr |
        h_d_ratio > upper_thr,
      needs_correction = if (correct_na) {
        (is.na(DBH) & (is.na(correct_na_height) | Height > correct_na_height)) | is_outlier
      } else {
        is_outlier
      },
      correction_type = dplyr::case_when(
        is.na(DBH) ~ "corrected_NA",
        is_outlier ~ "corrected_outlier",
        TRUE ~ "original"
      )
    )

  # --------------------------------------------------
  # 2️⃣ Create clean modeling dataset
  # --------------------------------------------------
  df_model <- df |>
    dplyr::filter(!is.na(DBH) & !is_outlier)

  # --------------------------------------------------
  # 3️⃣ Fit ONE GAM
  # --------------------------------------------------
  gam_fit <- mgcv::gam(Height ~ s(DBH, k = k), data = df_model)

  # --------------------------------------------------
  # 4️⃣ Invert GAM to estimate DBH
  # --------------------------------------------------
  #predict_dbh <- function(height_value, model, dbh_range) {
  #  f <- function(dbh) {
  #    predict(model,
  #            newdata = data.frame(DBH = dbh)) - height_value
  #  }
  #  tryCatch(
  #    uniroot(f,
  #            lower = dbh_range[1],
  #            upper = dbh_range[2])$root,
  #    error = function(e) NA
  #  )
  #}

  # Function to predict DBH from height using the fitted GAM, with bounds checking
  predict_dbh <- function(height_value, model, dbh_range) {
    # Define the function to find the root (predicted height - actual height)
    f <- function(dbh) {
      predict(model, newdata = data.frame(DBH = dbh)) - height_value
    }

    # Get predicted heights at the bounds of the DBH range
    pred_min <- predict(model, newdata = data.frame(DBH = dbh_range[1]))
    pred_max <- predict(model, newdata = data.frame(DBH = dbh_range[2]))

    # If the height value is outside the predicted range, return the
    #corresponding bound
    if (height_value < pred_min) {
      return(dbh_range[1])
    }
    if (height_value > pred_max) {
      return(dbh_range[2])
    }

    tryCatch(
      uniroot(f, lower = dbh_range[1], upper = dbh_range[2])$root,
      error = function(e) NA
    )
  }

  dbh_range <- c(0, max(df_model$DBH, na.rm = TRUE))

  df$DBH_corrected <- df$DBH

  rows_to_correct <- which(df$needs_correction)

  for (i in rows_to_correct) {
    df$DBH_corrected[i] <-
      round(predict_dbh(df$Height[i], gam_fit, dbh_range), 2)
  }

  #which trees still have NA DBH, print message with TreeID and height
  if (any(is.na(df$DBH_corrected))) {
    cat("Trees with NA DBH after correction:\n")
    print(df |> dplyr::filter(is.na(DBH_corrected)) |> dplyr::select(TreeID, Height))
  }

  ##which trees have DBH < min_dbh, print message with TreeID, height and
  ##corrected DBH
  #if (any(df$DBH_corrected < min_dbh, na.rm = TRUE)) {
  #  cat("Trees with DBH < minimum threshold after correction:\n")
  #  print(df |> dplyr::filter(DBH_corrected < min_dbh) |>
  #          dplyr::select(TreeID, Height, DBH_corrected))
  #}

  # --------------------------------------------------
  # 5️⃣ Apply minimum DBH threshold
  # --------------------------------------------------

  df_final <- df |>
    dplyr::filter(
      !is.na(DBH_corrected) &
        DBH_corrected >= min_dbh
    )

  # Print message about number of trees removed due to DBH < min_dbh and NA DBH
  #after correction
  num_removed <- length(which(df$DBH_corrected < min_dbh))
  cat(paste0(
    num_removed,
    " trees removed due to DBH < minimum threshold (",
    min_dbh,
    " cm)\n"
  ))
  
  num_na <- sum(is.na(df$DBH_corrected))
  cat(paste0(num_na, " trees removed due to NA DBH after correction\n"))
  
  if (num_removed + num_na > nrow(df) - nrow(df_final)) {
    cat(
      "Warning: More trees removed than expected based on the original data.\n"
    )
  }
  
  # Print message about number of trees corrected for NA and outlier DBH values
  num_corrected_na <- sum(df$correction_type == "corrected_NA", na.rm = TRUE)
  if (correct_na) {
    cat(paste0(num_corrected_na, " trees had NA DBH values corrected\n"))
  } else {
    cat("NA DBH correction was disabled (no trees had NA DBH values corrected)\n")
  }
  
  num_corrected_outliers <- sum(
    df$correction_type == "corrected_outlier",
    na.rm = TRUE
  )
  cat(paste0(
    num_corrected_outliers,
    " trees had outlier DBH values corrected\n"
  ))

  # Factor levels (clean legend behaviour)
  df$correction_type <- factor(
    df$correction_type,
    levels = c("original", "corrected_outlier", "corrected_NA")
  )

  df_final$correction_type <- factor(
    df_final$correction_type,
    levels = levels(df$correction_type)
  )

  if (!make_plot) {
    return(list(data = df_final, model = gam_fit))
  }

  cols <- c(
    "original" = "black",
    "corrected_outlier" = "red",
    "corrected_NA" = "blue"
  )

  # --------------------------------------------------
  # PLOTS
  # --------------------------------------------------

  p1 <- ggplot2::ggplot(df, ggplot2::aes(DBH, Height)) +
    ggplot2::geom_point(ggplot2::aes(color = correction_type, size = 2)) +
    ggplot2::stat_smooth(
      data = df_model,
      method = "gam",
      formula = y ~ mgcv::s(x, k = k),
      se = FALSE,
      color = "darkgreen"
    ) +
    ggplot2::scale_color_manual(values = cols) +
    ggplot2::geom_vline(xintercept = min_dbh, linetype = "dashed") +
    ggplot2::ggtitle("Before correction") +
    ggplot2::theme_minimal()

  p2 <- ggplot2::ggplot(df_final, ggplot2::aes(DBH_corrected, Height)) +
    ggplot2::geom_point(ggplot2::aes(color = correction_type, size = 2)) +
    ggplot2::stat_smooth(
      method = "gam",
      formula = y ~ mgcv::s(x, k = k),
      se = FALSE,
      color = "darkgreen"
    ) +
    ggplot2::scale_color_manual(values = cols) +
    ggplot2::geom_vline(xintercept = min_dbh, linetype = "dashed") +
    ggplot2::ggtitle("After correction (DBH ≥ threshold)") +
    ggplot2::theme_minimal()

  p3 <- ggplot2::ggplot(df, ggplot2::aes(h_d_ratio)) +
    ggplot2::geom_histogram(bins = 30, fill = "grey70") +
    ggplot2::geom_vline(
      xintercept = c(lower_thr, upper_thr),
      color = "red",
      linetype = "dashed"
    ) +
    ggplot2::ggtitle("h/d ratio distribution") +
    ggplot2::theme_minimal()

  p4 <- ggplot2::ggplot(df_final, ggplot2::aes(DBH_corrected, fill = correction_type)) +
    ggplot2::geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::ggtitle("Corrected DBH distribution") +
    ggplot2::theme_minimal()

  combined_plot <- patchwork::wrap_plots(p1, p2, p3, p4, ncol = 2)

  return(list(
    data = df_final,
    model = gam_fit,
    plot = combined_plot
  ))
}
