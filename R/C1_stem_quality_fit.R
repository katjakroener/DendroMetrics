library(CspStandSegmentation)
library(data.table)
library(rgl)

#manuscript methods draft
#To compute the stem-related metrics, first the stem needed to be defined. The section of the stem was defined from the stem base to the manually annotated stem height for broadleaved trees and the manually annotated crown base height for conifers. We used a custom function to fit stem circles to height slices of tree point clouds to fit stem circles to 0.3 m thick slices along the stem section  (StemInventory-branch in the CspStandSegmetnation R-package, Larysch et al. (2025). The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 1.5 × IQR) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.

##### initial dbh fit #####

# na2true <- function(x) {
#   ifelse(is.na(x) | is.infinite(x), TRUE, x)
# }

# fit_circle_slice <- function(slice, use_stem_segmentation = FALSE) {
#   # 'slice' is a data.table with columns X, Y, Planarity, Verticality

#   if (nrow(slice) < 3) {
#     return(rep(NA_real_, 3))
#   } else if (nrow(slice) < 100 | use_stem_segmentation) {
#     planes <- slice
#   } else {
#     q <- 1 - sqrt(100 / nrow(slice)) + 0.05

#     planes <- slice[
#       Planarity > quantile(Planarity, q) &
#         Verticality > quantile(Verticality, q)
#     ]
#   }

#   CspStandSegmentation::ransac_circle_fit(
#     planes[, .(X, Y)],
#     n_iterations = 500
#   )$circle
# }

# fit_circles_along_trunk <- function(
#   tree,
#   slices,
#   use_stem_segmentation = FALSE
# ) {
#   tree[
#     slices,
#     on = .(Z >= z_lo, Z < z_hi),
#     {
#       pars <- fit_circle_slice(.SD, use_stem_segmentation)

#       .(
#         r = pars[3L],
#         X = pars[1L],
#         Y = pars[2L]
#       )
#     },
#     by = .EACHI,
#     .SDcols = c("X", "Y", "Planarity", "Verticality")
#   ]
# }

# spline_predict_dbh <- function(
#   tree,
#   slices,
#   increment,
#   max_dbh,
#   use_stem_segmentation = FALSE
# ) {
#   if (nrow(tree) < 3) {
#     return(c(
#       X = mean(tree$X),
#       Y = mean(tree$Y),
#       Z = mean(tree$Z),
#       DBH = NA,
#       quality_flag = 1
#     ))
#   }

#   t_seq <- fit_circles_along_trunk(tree, slices, use_stem_segmentation)

#   names(t_seq)[1:2] <- c("Zmin", "Zmax")

#   Z <- 1.3

#   # remove unrealistic circles
#   t_seq$r[
#     abs(t_seq$r - median(t_seq$r, na.rm = TRUE)) > 2 * sd(t_seq$r, na.rm = TRUE)
#   ] <- NA

#   # growth sanity check
#   for (s in 2:nrow(t_seq)) {
#     if (
#       na2true(
#         t_seq$r[s] >
#           suppressWarnings(min(t_seq$r[1:(s - 1)], na.rm = TRUE) * 1.3)
#       ) |
#         na2true(t_seq$r[s] < 0.04) |
#         all(is.na(t_seq$r[1:s]))
#     ) {
#       t_seq[s, c("X", "Y", "r")] <- NA
#     }
#   }

#   # fallback if too few valid circles
#   if (
#     (sum(!is.na(t_seq$r)) <= 3) |
#       (sum(!is.na(t_seq$X)) <= 3) |
#       (sum(!is.na(t_seq$Y)) <= 3)
#   ) {
#     dbh <- mean(t_seq$r, na.rm = TRUE) * 2

#     if (is.na(dbh) | dbh > max_dbh | dbh < 0) {
#       return(c(
#         X = mean(tree$X),
#         Y = mean(tree$Y),
#         Z = Z,
#         DBH = NA,
#         quality_flag = 2
#       ))
#     } else {
#       return(c(
#         X = mean(tree$X),
#         Y = mean(tree$Y),
#         Z = Z,
#         DBH = dbh,
#         quality_flag = 2
#       ))
#     }
#   }

#   spline_r <- suppressWarnings(
#     with(t_seq[!is.na(t_seq$r), ], smooth.spline(Zmin, r, df = 3))
#   )

#   spline_x <- suppressWarnings(
#     with(t_seq[!is.na(t_seq$X), ], smooth.spline(Zmin, X, df = 20))
#   )

#   spline_y <- suppressWarnings(
#     with(t_seq[!is.na(t_seq$Y), ], smooth.spline(Zmin, Y, df = 20))
#   )

#   r <- as.numeric(predict(spline_r, 1.3 + 0.5 * increment)$y)
#   x <- as.numeric(predict(spline_x, 1.3 + 0.5 * increment)$y)
#   y <- as.numeric(predict(spline_y, 1.3 + 0.5 * increment)$y)

#   dbh <- r * 2

#   if (is.na(dbh) | dbh > max_dbh | dbh < 0) {
#     return(c(
#       X = mean(tree$X),
#       Y = mean(tree$Y),
#       Z = Z,
#       DBH = NA,
#       quality_flag = 3
#     ))
#   } else if (
#     x > (mean(tree$X) + 5) |
#       x < (mean(tree$X) - 5) |
#       y > (mean(tree$Y) + 5) |
#       y < (mean(tree$Y) - 5)
#   ) {
#     return(c(
#       X = mean(tree$X),
#       Y = mean(tree$Y),
#       Z = Z,
#       quality_flag = 3
#     ))
#   } else {
#     return(c(
#       X = x,
#       Y = y,
#       Z = Z,
#       DBH = dbh,
#       quality_flag = 4
#     ))
#   }
# }

fit_dbh_single_tree <- function(
  tree_las,
  increment = 0.2,
  max_dbh = 1.5,
  z_min = 0.3,
  z_max = 10,
  use_stem_segmentation = FALSE,
  n_cores = 1,
  seed = NULL
) {
  # --- Deterministic DBH fitting (RANSAC) ---
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # ---------------------------------------------------------
  # 1️⃣ Ensure geometric features exist
  # ---------------------------------------------------------
  if (!all(c("Planarity", "Verticality") %in% names(tree_las@data))) {
    tree_las <- CspStandSegmentation::add_geometry(
      tree_las,
      n_cores = n_cores
    )
  }

  tree_dt <- data.table::as.data.table(tree_las@data)

  # ---------------------------------------------------------
  # 2️⃣ Create trunk slices automatically
  # ---------------------------------------------------------
  slices <- data.table::data.table(
    z_lo = seq(z_min, z_max - increment, by = increment),
    z_hi = seq(z_min + increment, z_max, by = increment)
  )

  # ---------------------------------------------------------
  # 3️⃣ Define DBH slice at breast height (1.3 m)
  # ---------------------------------------------------------
  dbh_slice <- tree_dt[Z > 1.2 & Z < 1.4]

  if (nrow(dbh_slice) < 3) {
    return(list(
      X = mean(tree_dt$X),
      Y = mean(tree_dt$Y),
      Z = 1.3,
      DBH = NA,
      quality_flag = 0
    ))
  }

  # ---------------------------------------------------------
  # 4️⃣ Run original spline DBH logic
  # ---------------------------------------------------------
  #pars <- CspStandSegmentation:::fi_spline_predict(
  pars <- fi_spline_predict_KK(
    tree = tree_dt,
    slices = slices,
    increment = increment,
    max_dbh = max_dbh,
    use_stem_segmentation = use_stem_segmentation
  )

  # ---------------------------------------------------------
  # 5️⃣ Return clean named output
  # ---------------------------------------------------------
  list(
    X = as.numeric(pars["X"]),
    Y = as.numeric(pars["Y"]),
    Z = as.numeric(pars["Z"]),
    DBH = as.numeric(pars["DBH"]),
    quality_flag = as.numeric(pars["quality_flag"])
  )
}


##### Stem quality fit ######

## Model loader

# .stemq_cache <- new.env(parent = emptyenv())
# .stemq_cache$ctx <- NULL

# get_circle_ctx <- function(ckpt_path = NULL) {
#   print(ckpt_path)

#   if (!is.null(.stemq_cache$ctx)) {
#     return(.stemq_cache$ctx)
#   }

#   if (!is.null(ckpt_path)) {
#     if (!file.exists(ckpt_path)) {
#       stop("Checkpoint file not found at the provided path.")
#     }
#   } else {
#     ckpt_path <- system.file(
#       "R",
#       "CNN_MobileNetV3Large_v1.pt",
#       package = "CspStandSegmentation"
#     )
#     if (ckpt_path == "" || !file.exists(ckpt_path)) {
#       stop("Checkpoint file not found in the package.")
#     }
#   }

#   if (ckpt_path == "" || !file.exists(ckpt_path)) {
#     stop("Checkpoint file not found.")
#   }

#   device <- torch::torch_device(
#     if (torch::cuda_is_available()) "cuda" else "cpu"
#   )

#   obj <- CspStandSegmentation::circlecnn_load_checkpoint(
#     ckpt_path,
#     device = device,
#     use_pretrained = FALSE
#   )

#   obj$model$eval()

#   .stemq_cache$ctx <- list(model = obj$model, device = device)
#   .stemq_cache$ctx
# }

# ## Chip preparation

# prep_chip <- function(
#   pts,
#   center_xy,
#   window_size_m = 2,
#   chip_n = 200L,
#   slice_thickness_m = 0.6,
#   min_points = 50L
# ) {
#   half <- window_size_m / 2
#   keep <- pts$X >= center_xy[1] - half &
#     pts$X < center_xy[1] + half &
#     pts$Y >= center_xy[2] - half &
#     pts$Y < center_xy[2] + half
#   pts <- pts[keep]
#   if (nrow(pts) < min_points) {
#     return(NULL)
#   }
#   res_m <- window_size_m / chip_n
#   col <- pmin(
#     chip_n,
#     pmax(1L, floor((pts$X - (center_xy[1] - half)) / res_m) + 1L)
#   )
#   row <- pmin(
#     chip_n,
#     pmax(1L, floor((pts$Y - (center_xy[2] - half)) / res_m) + 1L)
#   )
#   cell <- (row - 1L) * chip_n + col
#   agg <- data.table::data.table(cell = cell, Z = pts$Z)[,
#     .(n = .N, zspan = diff(range(Z))),
#     by = cell
#   ]
#   dens <- numeric(chip_n * chip_n)
#   zspan <- numeric(chip_n * chip_n)
#   dens[agg$cell] <- sqrt(agg$n)
#   zspan[agg$cell] <- agg$zspan
#   s99 <- stats::quantile(dens[dens > 0], 0.99, na.rm = TRUE, names = FALSE)
#   if (!is.finite(s99) || s99 <= 0) {
#     s99 <- 1
#   }
#   chip <- array(0, dim = c(2L, chip_n, chip_n))
#   chip[1, , ] <- matrix(pmin(1, dens / s99), nrow = chip_n, byrow = TRUE)
#   chip[2, , ] <- matrix(
#     pmin(1, zspan / slice_thickness_m),
#     nrow = chip_n,
#     byrow = TRUE
#   )
#   list(chip = chip, half = half)
# }

# ## Circle prediction

# predict_circle <- function(
#   pts,
#   center_xy,
#   window_size_m = 2,
#   chip_n = 200L,
#   slice_thickness_m = 0.6,
#   min_points = 50L,
#   ckpt_path = NULL
# ) {
#   prep <- prep_chip(
#     pts,
#     center_xy,
#     window_size_m,
#     chip_n,
#     slice_thickness_m,
#     min_points
#   )
#   if (is.null(prep)) {
#     return(list(cx = NA_real_, cy = NA_real_, r = NA_real_, p_stem = NA_real_))
#   }
#   ctx <- get_circle_ctx(ckpt_path)
#   x <- torch::torch_tensor(
#     array(prep$chip, dim = c(1L, dim(prep$chip))),
#     dtype = torch::torch_float()
#   )$to(device = ctx$device)
#   out <- torch::with_no_grad(ctx$model(x))
#   p <- as.numeric(torch::as_array(torch::torch_sigmoid(out$logit_stem)$cpu()))[
#     1
#   ]
#   reg <- as.numeric(torch::as_array(out$reg$cpu()))
#   list(
#     cx = center_xy[1] + reg[1] * prep$half,
#     cy = center_xy[2] + reg[2] * prep$half,
#     r = reg[3] * prep$half,
#     p_stem = p
#   )
# }

# ## Single tree trunk processing
# process_trunk_slices_single <- function(
#   las,
#   x0,
#   y0,
#   z0,
#   dbh0,
#   slice_thickness_m = 0.6,
#   z_max = NULL,
#   p_min = 0.6,
#   ckpt_path = NULL
# ) {
#   pts <- data.table::as.data.table(las@data)[, .(X, Y, Z)]

#   #if z_max is not provided, set it to 1/3 of the tree height
#   if (is.null(z_max)) {
#     message("z_max not provided, setting it to 1/3 of the tree height.")
#     z_max <- max(pts$Z) / 3
#   }

#   #define sequence of slice heights
#   z_seq <- seq(z0, z_max, by = slice_thickness_m)
#   anchor <- c(x0, y0, dbh0 / 2)

#   out <- vector("list", length(z_seq))

#   #loop through slices and predict circle parameters
#   for (i in seq_along(z_seq)) {
#     zi <- z_seq[i]

#     pts_i <- pts[
#       Z >= zi - slice_thickness_m / 2 &
#         Z < zi + slice_thickness_m / 2
#     ]

#     pred <- predict_circle(
#       pts_i,
#       anchor[1:2],
#       slice_thickness_m = slice_thickness_m,
#       ckpt_path = ckpt_path
#     )

#     ok <- is.finite(pred$p_stem) &&
#       pred$p_stem >= p_min &&
#       is.finite(pred$r) &&
#       pred$r > 0

#     if (ok) {
#       anchor <- c(pred$cx, pred$cy, pred$r)

#       out[[i]] <- data.frame(
#         slice_z = zi,
#         center_x = pred$cx,
#         center_y = pred$cy,
#         radius = pred$r,
#         p_stem = pred$p_stem
#       )
#     } else {
#       out[[i]] <- data.frame(
#         slice_z = zi,
#         center_x = NA_real_,
#         center_y = NA_real_,
#         radius = NA_real_,
#         p_stem = pred$p_stem
#       )
#     }
#   }

#   data.table::rbindlist(out)
# }

# add_stem_metrics <- function(df) {
#   valid <- df[!is.na(df$radius) & df$radius > 0.05, ]
#   if (nrow(valid) < 3) {
#     return(list(curvature_ratio = NA_real_, taper = NA_real_))
#   }
#   curv_rat <- tryCatch(
#     {
#       sx <- smooth.spline(valid$slice_z, valid$center_x, spar = 0.4)$y
#       sy <- smooth.spline(valid$slice_z, valid$center_y, spar = 0.4)$y
#       sz <- valid$slice_z
#       arc_len <- sum(sqrt(diff(sx)^2 + diff(sy)^2 + diff(sz)^2))
#       chord_len <- sqrt(
#         (sx[length(sx)] - sx[1])^2 +
#           (sy[length(sy)] - sy[1])^2 +
#           (sz[length(sz)] - sz[1])^2
#       )
#       (arc_len - chord_len) / chord_len
#     },
#     error = function(e) NA_real_
#   )
#   taper_val <- tryCatch(
#     -coef(lm((valid$radius * 2) ~ valid$slice_z))[2] * 100,
#     error = function(e) NA_real_
#   )
#   list(curvature_ratio = curv_rat * 100, taper = taper_val)
# }

#tree_list = tree_list
#tree_data = state$tree_data
#ckpt_path = ckpt_path
#slice_thickness_m = 0.3
#cbh_notes = cbh_notes
#plot_results = plot_results
#seed = seed
#p_min = p_min

# Draft description (review against code):
# Stem-related metrics were derived from circles fitted to stem cross-sections in 0.3 m height slices using the StemInventory-branch of the CspStandSegmentation  (Larysch et al., 2025).
# The stem section extended from the stem base to the manually annotated stem height in broadleaved trees and to the manually annotated crown base height in conifers.
# We used a CNN trained to fit stem circles to height slices of tree point clouds to fit stem circles to 0.3 m thick slices along the stem section  (StemInventory-branch in the CspStandSegmetnation R-package, Larysch et al., 2022).
# JF: maybe we describe this: "with a custom AI based circle fitting model"
compute_all_stem_circles <- function(
  tree_list,
  tree_data,
  ckpt_path = metric_checkpoint(),
  cbh_notes = NULL,
  slice_thickness_m = 0.3,
  plot_results = FALSE,
  seed = NULL,
  p_min = 0.6
) {
  circle_list <- list()

  for (i in seq_along(tree_list)) {
    tree <- tree_list[[i]]
    tree_name <- names(tree_list)[i]

    message("Processing ", tree_name)

    dbh_pars <- fit_dbh_single_tree(tree, seed = seed)

    #set dbh_pars$Z to 1.3
    dbh_pars$Z <- 1.3

    # #for debugging, print dbh_pars
    # cat(
    #   "DBH fit for",
    #   tree_name,
    #   "- X:",
    #   dbh_pars$X,
    #   "Y:",
    #   dbh_pars$Y,
    #   "Z:",
    #   dbh_pars$Z,
    #   "DBH:",
    #   dbh_pars$DBH,
    #   "Quality flag:",
    #   dbh_pars$quality_flag,
    #   "\n"
    # )

    sh <- tree_data$sh[tree_data$TreeID == tree_name]

    # default upper limit
    upper_limit <- sh

    # check bifurcation notes
    if (!is.null(cbh_notes)) {
      tree_numeric_id <- as.numeric(sub(".*_", "", tree_name))

      bif_height <- cbh_notes$height_stem_bifurcation[
        cbh_notes$TreeID == tree_numeric_id
      ]

      if (
        length(bif_height) > 0 &&
          !is.na(bif_height) &&
          bif_height < sh
      ) {
        upper_limit <- bif_height
      }
    }

    # #for debugging, print tree name, sh, bifurcation height, and upper limit
    # cat(
    #   "Tree:",
    #   tree_name,
    #   "sh:",
    #   sh,
    #   "BIF:",
    #   if (exists("bif_height")) bif_height else "NA",
    #   "Upper:",
    #   upper_limit,
    #   "\n"
    # )

    #fit circles along trunk slices
    #stem_result <- CspStandSegmentation:::.process_trunk_slices(
    stem_result <- process_trunk_slices_KK(
      tree_pts = tree@data,
      x0 = dbh_pars$X,
      y0 = dbh_pars$Y,
      z0 = 0,
      dbh0 = dbh_pars$DBH,
      slice_thickness_m = slice_thickness_m,
      z_max_rel = upper_limit,
      p_min = p_min,
      ckpt_path = ckpt_path
    )

    #store result in list with tree name as key
    circle_list[[tree_name]] <- stem_result

    if (plot_results) {
      plot_tree_with_circles(tree, stem_result)
    }
  }

  return(circle_list)
}


#tree_pts = tree@data
#x0 = dbh_pars$X
#y0 = dbh_pars$Y
#z0 = 0 #using z=0 here, but should be DBH height -> 1.3 ?
#dbh0 = dbh_pars$DBH
#slice_thickness_m = slice_thickness_m
#z_max_rel = upper_limit
##ckpt_path = ckpt_path
#p_min = p_min

predict_circle_cpu <- local({
  model <- NULL
  loaded_path <- NULL
  cpu <- NULL
  prep_chip <- NULL

  function(
    pts,
    center_xy,
    window_size_m = 2,
    chip_n = 200L,
    slice_thickness_m = 0.6,
    min_points = 50L,
    ckpt_path = metric_checkpoint()
  ) {
    ckpt_path <- normalizePath(ckpt_path, winslash = "/", mustWork = TRUE)
    if (is.null(model) || !identical(loaded_path, ckpt_path)) {
      metric_check_stem_csp()
      cpu <<- torch::torch_device("cpu")
      loaded <- CspStandSegmentation::circlecnn_load_checkpoint(
        ckpt_path,
        device = cpu,
        use_pretrained = FALSE
      )
      loaded$model$eval()
      model <<- loaded$model
      prep_chip <<- getFromNamespace(".prep_chip", "CspStandSegmentation")
      loaded_path <<- ckpt_path
    }
    prep <- prep_chip(
      pts,
      center_xy,
      window_size_m,
      chip_n,
      slice_thickness_m,
      min_points
    )

    if (is.null(prep)) {
      return(list(
        cx = NA_real_,
        cy = NA_real_,
        r = NA_real_,
        p_stem = NA_real_
      ))
    }

    x <- torch::torch_tensor(
      array(prep$chip, dim = c(1L, dim(prep$chip))),
      dtype = torch::torch_float()
    )$to(device = cpu)

    out <- torch::with_no_grad(model(x))

    p <- as.numeric(
      torch::as_array(torch::torch_sigmoid(out$logit_stem)$cpu())
    )[1]
    reg <- as.numeric(torch::as_array(out$reg$cpu()))

    list(
      cx = center_xy[1] + reg[1] * prep$half,
      cy = center_xy[2] + reg[2] * prep$half,
      r = reg[3] * prep$half,
      p_stem = p
    )
  }
})

##Adapted version of .process_trunk slices
process_trunk_slices_KK <- function(
  tree_pts,
  x0,
  y0,
  z0,
  dbh0,
  slice_thickness_m = 0.6,
  z_max_rel = 10,
  p_min = 0.6,
  ckpt_path = metric_checkpoint()
) {
  #predict_circle <- getFromNamespace(
  #  ".predict_circle",
  #  "CspStandSegmentation"
  #)

  z_seq <- seq(z0, z0 + z_max_rel, by = slice_thickness_m)
  anchor <- c(x0, y0, dbh0 / 2)
  out <- vector("list", length(z_seq))
  for (i in seq_along(z_seq)) {
    zi <- z_seq[i]
    pts_i <- tree_pts[
      Z >= zi - slice_thickness_m / 2 & Z < zi + slice_thickness_m / 2
    ]

    pred <- predict_circle_cpu(
      pts_i,
      anchor[1:2],
      slice_thickness_m = slice_thickness_m,
      ckpt_path = ckpt_path
    )

    #quality check: is.finite -> check for NA, p_stem >= p_min -> check for low confidence, r > 0 -> check for negative radius
    ok <- is.finite(pred$p_stem) &&
      pred$p_stem >= p_min &&
      is.finite(pred$r) &&
      pred$r > 0
    if (i == 1L) {
      ok <- ok &&
        is.finite(dbh0) &&
        sqrt((pred$cx - x0)^2 + (pred$cy - y0)^2) <= dbh0
      if (ok) {
        anchor <- c(pred$cx, pred$cy, pred$r)
        out[[i]] <- data.frame(
          slice_z = zi,
          center_x = pred$cx,
          center_y = pred$cy,
          radius = pred$r,
          p_stem = pred$p_stem
        )
      } else {
        out[[i]] <- data.frame(
          slice_z = zi,
          center_x = x0,
          center_y = y0,
          radius = dbh0 / 2,
          p_stem = pred$p_stem
        )
      }
    } else if (ok && is.finite(anchor[3])) {
      d <- sqrt((pred$cx - anchor[1])^2 + (pred$cy - anchor[2])^2)
      r_gate <- max(anchor[3], 0.3) # minimum radius for gating (meters)
      if (d <= 2 * r_gate) {
        anchor <- c(pred$cx, pred$cy, pred$r)
        out[[i]] <- data.frame(
          slice_z = zi,
          center_x = pred$cx,
          center_y = pred$cy,
          radius = pred$r,
          p_stem = pred$p_stem
        )
      } else {
        out[[i]] <- data.frame(
          slice_z = zi,
          center_x = NA_real_,
          center_y = NA_real_,
          radius = NA_real_,
          p_stem = pred$p_stem
        )
      }
    }
  }
  data.table::rbindlist(out)
}


##### Plotting ######

plot_tree_with_circles <- function(tree_las, slices_df) {
  pts <- data.table::as.data.table(tree_las@data)

  rgl::open3d()
  rgl::plot3d(pts$X, pts$Y, pts$Z, col = "darkgreen", size = 2)

  valid <- slices_df[!is.na(radius)]

  for (i in seq_len(nrow(valid))) {
    theta <- seq(0, 2 * pi, length.out = 100)

    x <- valid$center_x[i] + valid$radius[i] * cos(theta)
    y <- valid$center_y[i] + valid$radius[i] * sin(theta)
    z <- rep(valid$slice_z[i], length(theta))

    rgl::lines3d(x, y, z, col = "red", lwd = 3)
  }
}


fi_spline_predict_KK <- function(
  tree,
  slices,
  increment,
  max_dbh,
  use_stem_segmentation = FALSE
) {
  if (nrow(tree) < 3) {
    return(c(
      X = mean(tree$X),
      Y = mean(tree$Y),
      Z = mean(tree$Zref),
      DBH = NA,
      quality_flag = 1
    ))
  }

  t_seq <- fi_fit_circles_KK(
    tree,
    slices,
    use_stem_segmentation = use_stem_segmentation
  )
  names(t_seq)[1:2] <- c("Zmin", "Zmax")

  Z <- mean(tree$Zref - tree$Znorm) + 1.3

  t_seq$r[
    abs(t_seq$r - median(t_seq$r, na.rm = TRUE)) > 2 * sd(t_seq$r, na.rm = TRUE)
  ] <- NA

  for (s in 2:nrow(t_seq)) {
    if (
      CspStandSegmentation::fi_na2true(
        t_seq$r[s] >
          suppressWarnings(min(t_seq$r[1:(s - 1)], na.rm = TRUE) * 1.3)
      ) |
        CspStandSegmentation::fi_na2true(t_seq$r[s] < 0.04) |
        all(is.na(t_seq$r[1:s]))
    ) {
      t_seq[s, c("X", "Y", "r")] <- NA
    }
  }

  if (
    (sum(!is.na(t_seq$r)) <= 3) |
      (sum(!is.na(t_seq$X)) <= 3) |
      (sum(!is.na(t_seq$Y)) <= 3)
  ) {
    dbh <- mean(t_seq$r, na.rm = TRUE) * 2
    if (is.na(dbh) | dbh > max_dbh | dbh < 0) {
      return(c(
        X = mean(tree$X),
        Y = mean(tree$Y),
        Z = Z,
        DBH = NA,
        quality_flag = 2
      ))
    }
    return(c(
      X = mean(tree$X),
      Y = mean(tree$Y),
      Z = Z,
      DBH = dbh,
      quality_flag = 2
    ))
  }

  spline_r <- suppressWarnings(with(
    t_seq[!is.na(t_seq$r), ],
    smooth.spline(Zmin, r, df = 3)
  ))
  spline_x <- suppressWarnings(with(
    t_seq[!is.na(t_seq$X), ],
    smooth.spline(Zmin, X, df = 20)
  ))
  spline_y <- suppressWarnings(with(
    t_seq[!is.na(t_seq$Y), ],
    smooth.spline(Zmin, Y, df = 20)
  ))

  r <- as.numeric(predict(spline_r, 1.3 + 0.5 * increment)$y)
  x <- as.numeric(predict(spline_x, 1.3 + 0.5 * increment)$y)
  y <- as.numeric(predict(spline_y, 1.3 + 0.5 * increment)$y)
  dbh <- r * 2

  if (is.na(dbh) | dbh > max_dbh | dbh < 0) {
    return(c(
      X = mean(tree$X),
      Y = mean(tree$Y),
      Z = Z,
      DBH = NA,
      quality_flag = 3
    ))
  } else if (
    x > (mean(tree$X) + 5) |
      x < (mean(tree$X) - 5) |
      y > (mean(tree$Y) + 5) |
      y < (mean(tree$Y) - 5)
  ) {
    return(c(X = mean(tree$X), Y = mean(tree$Y), Z = Z, quality_flag = 3))
  }

  c(X = x, Y = y, Z = Z, DBH = dbh, quality_flag = 4)
}


# fi_fit_circles_KK <- function(tree, slices, use_stem_segmentation = FALSE) {
#   tree[
#     slices,
#     on = .(Z >= z_lo, Z < z_hi),
#     {
#       pars <- fi_fit_circle_KK(
#         .SD,
#         use_stem_segmentation = use_stem_segmentation
#       )
#       .(
#         r = pars[3L],
#         X = pars[1L],
#         Y = pars[2L]
#       )
#     },
#     by = .EACHI,
#     .SDcols = c("X", "Y", "Planarity", "Verticality")
#   ]
# }

fi_fit_circles_KK <- function(tree, slices, use_stem_segmentation = FALSE) {
  # Function to check and remove NAs with messaging
  check_and_clean_data <- function(data, cols, z_lo, z_hi) {
    # Count NAs in each column
    na_counts <- data[, lapply(.SD, function(x) sum(is.na(x))), .SDcols = cols]

    # Print message if NAs are found
    if (any(unlist(na_counts) > 0)) {
      message("NAs detected in slice Z between ", z_lo, " and ", z_hi, ":")
      for (col in names(na_counts)) {
        if (na_counts[[col]] > 0) {
          message("  ", col, ": ", na_counts[[col]], " NAs")
        }
      }

      # Remove rows with any NAs in the specified columns
      original_rows <- nrow(data)
      data <- data[complete.cases(data[, ..cols]), ]
      removed_rows <- original_rows - nrow(data)

      if (removed_rows > 0) {
        message(
          "Removed ",
          removed_rows,
          " rows with NAs from slice Z between ",
          z_lo,
          " and ",
          z_hi
        )
      }
    }

    return(data)
  }

  # Process each slice
  result <- tree[
    slices,
    on = .(Z >= z_lo, Z < z_hi),
    {
      # Check and clean the data for this slice
      clean_data <- check_and_clean_data(
        .SD,
        c("X", "Y", "Planarity", "Verticality"),
        z_lo,
        z_hi
      )

      # If no data remains after cleaning, return NA values
      if (nrow(clean_data) == 0) {
        message(
          "No valid data points remaining in slice Z between ",
          z_lo,
          " and ",
          z_hi
        )
        .(r = NA_real_, X = NA_real_, Y = NA_real_)
      } else {
        # Fit circle to cleaned data
        pars <- tryCatch(
          {
            fi_fit_circle_KK(
              clean_data,
              use_stem_segmentation = use_stem_segmentation
            )
          },
          error = function(e) {
            message(
              "Error in fi_fit_circle_KK for slice Z between ",
              z_lo,
              " and ",
              z_hi,
              ": ",
              e$message
            )
            .(r = NA_real_, X = NA_real_, Y = NA_real_)
          }
        )

        # Return the results
        if (is.null(pars) || any(is.na(pars))) {
          message(
            "Invalid parameters returned for slice Z between ",
            z_lo,
            " and ",
            z_hi
          )
          .(r = NA_real_, X = NA_real_, Y = NA_real_)
        } else {
          .(r = pars[3L], X = pars[1L], Y = pars[2L])
        }
      }
    },
    by = .EACHI
  ]

  return(result)
}


fi_fit_circle_KK <- function(slice, use_stem_segmentation = FALSE) {
  if (nrow(slice) < 3) {
    return(rep(NA_real_, 3))
  } else if (nrow(slice) < 100 | use_stem_segmentation) {
    planes <- slice
  } else {
    raw_q <- 1 - sqrt(100 / nrow(slice)) + 0.05
    q <- min(max(raw_q, 0), 0.999)
    planes <- slice[
      Planarity > quantile(Planarity, q) &
        Verticality > quantile(Verticality, q)
    ]
  }

  CspStandSegmentation::ransac_circle_fit(
    planes[, .(X, Y)],
    n_iterations = 500
  )$circle
}
