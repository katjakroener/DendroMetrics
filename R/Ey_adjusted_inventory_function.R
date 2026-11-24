######################
## Forest inventory ##
## adjusted version ##
######################

## adjusted forest inventory function:
forest_inventory_KK <- function(
  tls,
  use_stem_segmentation = FALSE,
  semantic_type = "forainet",
  slice_min = 0.3,
  slice_max = 4,
  increment = 0.2,
  width = 0.1,
  max_dbh = 1,
  n_cores = max(c(1, parallel::detectCores() / 2 - 1))
) {
  #check if las has TreeID attribute
  if (!"TreeID" %in% names(tls)) {
    stop("The las object does not contain a TreeID attribute")
  }

  # #if "Znorm" does not exist, but "Z_norm" does, create "Znorm"
  # if (!"Znorm" %in% names(tls) & "Z_norm" %in% names(tls)) {
  #   tls = lidR::add_lasattribute(
  #     tls,
  #     tls$Z_norm,
  #     "Znorm",
  #     desc = "Z normalized"
  #   )
  # }

  #filter out points with TreeID == NA or TreeID == 0
  tls <- lidR::filter_poi(tls, !is.na(TreeID) & TreeID > 0)

  # --------------------------------------------------
  # 1️⃣ Ensure normalized height exists
  # --------------------------------------------------

  if (!"Znorm" %in% names(tls)) {
    tls_norm <- lidR::normalize_height(
      lidR::classify_ground(tls, lidR::csf()),
      lidR::tin()
    )

    tls <- lidR::add_lasattribute(
      tls,
      tls_norm$Z,
      "Znorm",
      "Z normalized"
    )
  }

  # --------------------------------------------------
  # 2️⃣ Apply optional stem segmentation
  # --------------------------------------------------

  if (use_stem_segmentation) {
    if (!"PredSemantic" %in% names(tls)) {
      stop("PredSemantic column not found but use_stem_segmentation = TRUE")
    }

    if (semantic_type == "forainet") {
      semantic_stem_nr <- 8
    } else if (semantic_type == "mathisle") {
      semantic_stem_nr <- 2
    } else {
      stop("Unknown semantic_type")
    }

    tls_stem <- lidR::filter_poi(
      tls,
      PredSemantic == semantic_stem_nr
    )
  } else {
    # No semantic filtering
    tls_stem <- tls
  }

  # --------------------------------------------------
  # 3️⃣ Create DBH slice
  # --------------------------------------------------

  dbh_slice <- lidR::filter_poi(
    tls_stem,
    Znorm > slice_min &
      Znorm < slice_max
  )

  # if (use_stem_segmentation == TRUE) {
  #   #check which semantic type
  #   if (semantic_type == "forainet") {
  #     semantic_stem_nr = 8
  #   } else if (semantic_type == "mathisle") {
  #     semantic_stem_nr = 2
  #   }

  #   #filter by PredSemantic
  #   tls_stem = lidR::filter_poi(tls, PredSemantic == semantic_stem_nr)
  # } else {
  #   tls_stem = tls
  # }

  #check if las has Zref or Znorm attribute
  #if ("Zref" %in% names(tls_stem)) {
  #
  #  dbh_slice <- lidR::filter_poi(tls_stem, Z > slice_min & Z <
  #                                  slice_max)
  #} else if ("Znorm" %in% names(tls_stem)) {
  # if ("Znorm" %in% names(tls_stem)) {
  #   dbh_slice <- lidR::filter_poi(
  #     tls_stem,
  #     Znorm > slice_min &
  #       Znorm < slice_max
  #   )
  # } else {
  #   tls_norm <- lidR::normalize_height(
  #     lidR::classify_ground(tls, lidR::csf()),
  #     lidR::tin()
  #   )
  #   tls <- lidR::add_lasattribute(tls, tls_norm$Z, "Znorm", "Z normalized")
  #   ##filter by PredSemantic
  #   tls_stem = lidR::filter_poi(tls, PredSemantic == semantic_stem_nr)
  #   dbh_slice <- lidR::filter_poi(
  #     tls_stem,
  #     Znorm > slice_min & Znorm < slice_max
  #   )
  # }

  #plot(dbh_slice)

  #generate sequence of slice heights
  seq <- seq(slice_min, slice_max, by = increment)
  seq <- data.frame(
    id = 1:length(seq),
    Zmin = seq -
      width *
        0.5,
    Zmax = seq + width * 0.5
  )
  #function to convert NA and Inf to TRUE
  na2true <- function(x) ifelse(is.na(x) | is.infinite(x), TRUE, x)

  #aggregate number of points per stem
  points_per_stem <- aggregate(
    dbh_slice$TreeID,
    by = list(dbh_slice$TreeID),
    FUN = length
  )

  t1 <- Sys.time()
  #only keep trees with >3 slices (i.e. >3*width points)
  IDs <- points_per_stem$Group.1[points_per_stem$x > 3]

  #create list of las objects, one per tree
  las_list <- list()
  for (i in 1:length(IDs)) {
    las_list[[i]] <- lidR::filter_poi(tls_stem, TreeID == IDs[i])
  }

  #prepare for fitting
  print("Fit a DBH value to every tree:")
  require(foreach)
  cl = parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)

  #foreach loop over all trees
  dbh_results <- foreach::foreach(
    tree = las_list,
    .combine = rbind,
    .errorhandling = "remove"
  ) %do% #%dopar%
    {
      #get tree ID
      t <- tree@data$TreeID[1]

      #check if tree has enough points
      if (nrow(tree) < 3) {
        #if less than 3 points, return NA
        dbh <- NA
        return(data.frame(
          TreeID = t,
          X = mean(tree$X),
          Y = mean(tree$Y),
          DBH = dbh,
          quality_flag = 1
        ))
        warning(paste("too little points in tree", t))
      }

      #filter out points below 1.3 m
      seq <- seq(slice_min, slice_max, by = increment)

      seq <- data.frame(
        id = 1:length(seq),
        Zmin = seq -
          width * 0.5,
        Zmax = seq + width * 0.5
      )

      #create empty columns for results
      t_seq <- cbind(seq, X = NA, Y = NA, r = NA)
      rs <- numeric()
      xs <- numeric()
      ys <- numeric()

      #loop over all slices
      for (s in seq$id) {
        #get slice
        slice <- lidR::filter_poi(
          tree,
          Znorm > t_seq$Zmin[s] &
            Znorm < t_seq$Zmax[s]
        )

        #check if slice has enough points
        if (nrow(slice) < 3) {
          rs <- c(rs, NA)
          xs <- c(xs, NA)
          ys <- c(ys, NA)
          next
        } else if (nrow(slice) < 100) {
          planes <- slice
        } else {
          slice <- CspStandSegmentation::add_geometry(slice)

          #choose points with high planarity and verticality
          planes <- lidR::filter_poi(
            slice,
            Planarity > quantile(Planarity, 0.95) &
              Verticality > quantile(Verticality, 0.95)
          )
          q <- 0.95
          while (nrow(planes) < 100) {
            q <- q - 0.05
            planes <- lidR::filter_poi(
              slice,
              Planarity > quantile(Planarity, q) &
                Verticality > quantile(Verticality, q)
            )
            if (q < 0.2) {
              planes <- slice
              break
            }
          }
        }
        #fit circle to slice
        planes <- slice
        circle <- CspStandSegmentation::ransac_circle_fit(
          planes@data[, c("X", "Y")],
          n_iterations = 500
        )
        #store results
        rs <- c(rs, circle$circle[3])
        xs <- c(xs, circle$circle[1])
        ys <- c(ys, circle$circle[2])
      }

      #store results in dataframe
      t_seq$r <- rs
      t_seq$X <- xs
      t_seq$Y <- ys
      t_seq$r[
        abs(t_seq$r - median(t_seq$r, na.rm = TRUE)) >
          2 * sd(t_seq$r, na.rm = TRUE)
      ] <- NA

      #remove outliers: if radius is >30% larger than all previous radii or <4 cm
      for (s in 2:nrow(t_seq)) {
        if (
          na2true(
            t_seq$r[s] >
              suppressWarnings(
                min(
                  t_seq$r[
                    1:(s -
                      1)
                  ],
                  na.rm = TRUE
                ) *
                  1.3
              )
          ) |
            na2true(t_seq$r[s] < 0.04) |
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

        ##print message
        #print(paste("1: Tree DBH = ", round(dbh, 2)))

        if (is.na(dbh) | dbh > max_dbh | dbh < 0) {
          #df_test = data.frame(TreeID = t, X = mean(tree$X),
          #                     Y = mean(tree$Y), DBH = NA, quality_flag = 2)

          #print(paste("2: ", df_test))

          return(data.frame(
            TreeID = t,
            X = mean(tree$X),
            Y = mean(tree$Y),
            DBH = NA,
            quality_flag = 2
          ))
        } else {
          #df_test = data.frame(TreeID = t, X = mean(tree$X),
          #                     Y = mean(tree$Y), DBH = dbh, quality_flag = 2)
          #print(paste("3: ", df_test))

          return(data.frame(
            TreeID = t,
            X = mean(tree$X),
            Y = mean(tree$Y),
            DBH = dbh,
            quality_flag = 2
          ))
        }
      } else {
        ## only if there are >3 valid slices, fit splines:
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

        r <- as.numeric(predict(spline_r, 1.3)$y)
        x <- as.numeric(predict(spline_x, 1.3)$y)
        y <- as.numeric(predict(spline_y, 1.3)$y)

        dbh <- r * 2

        #print(paste("4: Tree DBH = ", round(dbh, 2)))

        if (is.na(dbh) | dbh > max_dbh | dbh < 0) {
          #print("c")

          #df_test = data.frame(TreeID = t, X = mean(tree$X),
          #                     Y = mean(tree$Y), DBH = NA, quality_flag = 3)
          #print(paste("5: \n", df_test))

          return(data.frame(
            TreeID = t,
            X = mean(tree$X),
            Y = mean(tree$Y),
            DBH = NA,
            quality_flag = 3
          ))
        } else {
          #df_test = data.frame(TreeID = t, X = x, Y = y,
          #                     DBH = dbh, quality_flag = 4)
          #print(paste("6: \n", df_test))

          return(data.frame(
            TreeID = t,
            X = x,
            Y = y,
            DBH = dbh,
            quality_flag = 4
          ))
        }
      }
    }

  #print(paste("test: ", dbh_results))

  parallel::stopCluster(cl)
  dbh_slice <- lidR::add_attribute(
    dbh_slice,
    dbh_slice@data$Z -
      dbh_slice@data$Znorm,
    "Zdiff"
  )
  tree_pos_height <- aggregate(
    dbh_slice$Zdiff,
    by = list(dbh_slice$TreeID),
    FUN = mean
  )
  names(tree_pos_height) <- c("TreeID", "Z")
  heights <- aggregate(
    tls@data$Z,
    by = list(tls@data$TreeID),
    FUN = function(x) max(x) - min(x)
  )
  names(heights) <- c("TreeID", "Height")
  print("Tree heights calculated.")
  convhull_area <- function(xy) {
    xy <- as.data.frame(xy)
    if (nrow(xy) < 3) {
      return(NA)
    }
    ch <- chull(xy)
    return(abs(
      0.5 *
        sum(
          xy[ch, 1] *
            c(tail(xy[ch, 2], -1), head(xy[ch, 2], 1)) -
            c(tail(xy[ch, 1], -1), head(xy[ch, 1], 1)) * xy[ch, 2]
        )
    ))
  }
  print("Calculating convex hull areas.")
  pb = txtProgressBar(min = 0, max = length(IDs), initial = 0, style = 3)
  i <- 1
  cpa <- data.frame(TreeID = numeric(), ConvexHullArea = numeric())
  for (t in IDs) {
    tree <- lidR::filter_poi(tls, TreeID == t & Znorm > 0.5)
    if (nrow(tree) < 3) {
      cpa <- rbind(cpa, data.frame(TreeID = t, ConvexHullArea = NA))
      next
    }
    cpa <- rbind(
      cpa,
      data.frame(
        TreeID = t,
        ConvexHullArea = convhull_area(tree@data[,
          c("X", "Y")
        ])
      )
    )
    setTxtProgressBar(pb, i)
    i <- i + 1
  }
  dbh_results <- merge(dbh_results, heights, by = "TreeID")
  dbh_results <- merge(dbh_results, cpa, by = "TreeID")
  dbh_results <- merge(dbh_results, tree_pos_height, by = "TreeID")

  #print(paste("7: ", dbh_results$DBH))

  return(dbh_results)
}
