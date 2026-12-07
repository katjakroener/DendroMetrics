##############################
## D1 Compute alphashapes & ##
##    crown complementarity ##
##############################

library(RANN)
library(alphashape3d)
library(rgl)
library(VoxR)
library(dplyr)
library(future.apply)

## Adapted from Jens van der Zee (2021)

## Function to compute tree pair alphashapes -----------------------------------

#' Function to compute alpha shapes for two trees, based on crown points and a
#' bounding box defined by nearest neighbor search. Two alpha shapes are
#' computed for points of each tree within the bounding box, and returned as a
#' list.
#'
#' @param tree1 LAS object for tree 1.
#' @param tree2 LAS object for tree 2.
#' @param names A character vector of length 2 with tree names for verbose output.
#' @param cbh A numeric vector of length 2 with crown base heights for tree 1
#' and tree 2, used to filter crown points.
#' @param normalize Logical, whether to normalize the coordinates of both trees
#' by subtracting the minimum coordinates of both trees, to ensure they are in
#' the same (local) coordinate space.
#' @param dist_filter Numeric, distance threshold for nearest neighbor search
#' to define bounding box limits. Only points within this distance from the
#' other tree's points will be considered for the bounding box.
#' @param voxres Numeric, voxel resolution for voxelization of crown points
#' before alpha shape computation. Smaller values will capture more detail but
#' increase computation time.
#' @param alpha Numeric, alpha parameter for alpha shape computation.
#' @param plot Logical, whether to plot the alpha shapes and crown points for
#' visual inspection.
#'
#' @returns A list containing the alpha shapes for tree 1 and tree 2, which can
#' be used for subsequent shape complementarity analysis.
#' @export
#'
#' @examples
# Draft description (review against code):
# Crown complementarity was quantified for structural neighbour pairs following van der Zee et al. (2021).
# For each tree pair, crown points above crown base height were voxelized at 5 cm resolution, and a pair-specific bounding box around the potential contact zone was defined from reciprocal nearest-neighbour points between the two voxelized crowns (search distance: 3 m). Tree-specific alphashapes were then computed for the crown points within this bounding box (alpha = 1). Surface triangle centroids and unit normals were extracted from the resulting crown surfaces.
compute_alphashapes <- function(
  tree1,
  tree2,
  names = NULL,
  cbh = NULL,
  normalize = FALSE,
  dist_filter = 3,
  voxres,
  alpha = 1,
  verbose = TRUE,
  plot = FALSE
) {
  if (verbose) {
    cat("Processing tree pair:", names[1], "and", names[2], "\n")
  }

  ## Select crown points and voxelize them ---

  crown1 <- tree1 %>%
    lidR::filter_poi(Z > cbh[1])
  crown2 <- tree2 %>%
    lidR::filter_poi(Z > cbh[2])

  #as dataframes
  crown1 <- as.data.frame(crown1@data[, c("X", "Y", "Z")])
  crown2 <- as.data.frame(crown2@data[, c("X", "Y", "Z")])

  #if normalize, normalize to minimum coords of both
  if (normalize) {
    min_coords <- pmin(apply(crown1, 2, min), apply(crown2, 2, min))
    crown1 <- sweep(crown1, 2, min_coords)
    crown2 <- sweep(crown2, 2, min_coords)
  }

  ##select crown points and voxelize them
  #crown1 <- crownSelect(tree1)[[1]]
  #crown2 <- crownSelect(tree2)[[1]]

  voxtree1 <- VoxR::vox(crown1, voxres)
  voxtree2 <- VoxR::vox(crown2, voxres)

  ## --- NN search for bounding box ---
  nn12 <- RANN::nn2(voxtree1[, 1:3], voxtree2[, 1:3], k = 1)
  idx12 <- nn12$nn.idx[nn12$nn.dists < dist_filter]
  nnb <- voxtree1[unique(idx12), , drop = FALSE]

  nn21 <- RANN::nn2(voxtree2[, 1:3], voxtree1[, 1:3], k = 1)
  idx21 <- nn21$nn.idx[nn21$nn.dists < dist_filter]
  nnbrev <- voxtree2[unique(idx21), , drop = FALSE]

  neighbourpts <- rbind(nnb, nnbrev)
  colnames(neighbourpts) <- c("x", "y", "z", "nb")

  if (nrow(neighbourpts) < 5) {
    warning("Not enough neighboring points found for bounding box definition.")
    return(list(NULL, NULL))
  }

  ## --- Bounding box limits ---
  minz <- min(neighbourpts$z)
  maxz <- max(neighbourpts$z)

  cent1 <- c(mean(voxtree1$x), mean(voxtree1$y), 0)
  cent2 <- c(mean(voxtree2$x), mean(voxtree2$y), 0)

  dir <- c(cent2[1] - cent1[1], cent2[2] - cent1[2], 0)
  unitdir <- dir / dir[1]

  slope <- (cent2[2] - cent1[2]) / (cent2[1] - cent1[1])
  icpt <- cent1[2] - cent1[1] * slope
  perpslope <- -1 / slope

  # Euclidean distance function
  varmat_base <- matrix(c(-slope, 1, -perpslope, 1), 2, 2, byrow = TRUE)

  eucdist <- function(p1, cent) {
    perpicpt <- p1[2] - (perpslope * p1[1])
    valmat <- matrix(c(icpt, perpicpt), 2, 1)
    its <- solve(varmat_base, valmat)
    dist <- sqrt((its[1] - cent[1])^2 + (its[2] - cent[2])^2)
    xdif_pos <- ifelse(its[1] - cent[1] > 0, 1, 0)
    c(dist, xdif_pos, its)
  }

  dist_cent1 <- t(apply(neighbourpts, 1, eucdist, cent = cent1))
  dist_cent2 <- t(apply(neighbourpts, 1, eucdist, cent = cent2))

  ## --- Point selection for bounding box limits ---
  select_point <- function(dist_mat, centA, centB) {
    if (length(unique(dist_mat[, 2])) == 2) {
      if (centA[1] > centB[1]) {
        dist_mat <- dist_mat[dist_mat[, 2] == 1, , drop = FALSE]
      } else {
        dist_mat <- dist_mat[dist_mat[, 2] == 0, , drop = FALSE]
      }
      pt <- dist_mat[which.max(dist_mat[, 1]), , drop = FALSE]
    } else {
      pt <- dist_mat[which.min(dist_mat[, 1]), , drop = FALSE]
    }
    as.numeric(unique(pt))[3:4]
  }

  # Select points for bounding box limits ---
  cl_to_cent1 <- select_point(dist_cent1, cent1, cent2)
  cl_to_cent2 <- select_point(dist_cent2, cent2, cent1)

  dist2line <- function(rowid) {
    (icpt + slope * rowid[1] - rowid[2]) / sqrt(slope^2 + 1)
  }

  dist2line_list <- apply(neighbourpts, 1, dist2line)

  offpoint1 <- neighbourpts[which.max(dist2line_list), , drop = FALSE]
  offpoint2 <- neighbourpts[which.min(dist2line_list), , drop = FALSE]

  perp <- c(unitdir[2], -unitdir[1], 0)

  offset1 <- as.numeric(unitdir %*% c(cl_to_cent1, 0))
  offset2 <- as.numeric(unitdir %*% c(cl_to_cent2, 0))
  offset3 <- as.numeric(perp %*% as.numeric(offpoint1[1:3]))
  offset4 <- as.numeric(perp %*% as.numeric(offpoint2[1:3]))

  ## --- Point selection in the box ---
  subset_box <- function(voxtree) {
    keep <- voxtree[, 3] > minz & voxtree[, 3] < maxz

    proj_main <- voxtree$x * unitdir[1] + voxtree$y * unitdir[2]
    proj_perp <- voxtree$x * perp[1] + voxtree$y * perp[2]

    if (offset1 > offset2) {
      keep <- keep & proj_main < offset1 & proj_main > offset2
    } else {
      keep <- keep & proj_main > offset1 & proj_main < offset2
    }

    keep <- keep & proj_perp < offset3 & proj_perp > offset4

    voxtree[keep, , drop = FALSE]
  }

  voxbox1 <- subset_box(voxtree1)
  voxbox2 <- subset_box(voxtree2)

  unit_norm <- sqrt(unitdir[1]^2 + unitdir[2]^2)
  perp_norm <- sqrt(perp[1]^2 + perp[2]^2)

  len <- abs((offset1 - offset2) / unit_norm)
  wid <- abs((offset3 - offset4) / perp_norm)
  hgt <- maxz - minz

  boxvol <- len * wid * hgt

  ## --- Alpha shapes ---
  pts1 <- as.matrix(voxbox1[, 1:3])
  pts2 <- as.matrix(voxbox2[, 1:3])

  if (is.null(pts1) || nrow(pts1) < 5 || is.null(pts2) || nrow(pts2) < 5) {
    return(NULL)
  }

  concHull1 <- alphashape3d::ashape3d(pts1, alpha, pert = TRUE, eps = 1e-6)
  concHull2 <- alphashape3d::ashape3d(pts2, alpha, pert = TRUE, eps = 1e-6)

  #emptyvol <- (boxvol -
  #               (volume_ashape3d(concHull1) +
  #                  volume_ashape3d(concHull2))) / boxvol

  #Optional, plot the alpha shapes and crown points
  if (plot) {
    rgl::open3d()
    plot(concHull1, meshColor = "faces")
    plot(concHull2, clear = FALSE, meshColor = "faces", col = rgb(0, 0, 1, 0.4))
    rgl::points3d(crown1, col = "orange", size = 3)
    rgl::points3d(crown2, col = "cadetblue1", size = 3)
  }

  # Return the alpha shapes for both trees
  list(concHull1, concHull2)
}


## Function to compute shape complementarity -----------------------------------

#' Function to compute the shape complementarity between two tree crowns, based
#' on closest points and their surface normals.
#'
#' @param conchulls A list of two alpha shapes representing the contact zones
#' between the two crowns, as returned by `compute_alphashapes()`.
#' @param plot Logical, whether to plot the alpha shapes and the normal vectors.
#' Default is FALSE.
#'
#' @returns A list containing mean similarity, median similarity,
#' weighted similarity, mean distance, and median distance between the two crowns.
#' @export
#'
#' @examples
# Draft description (review against code):
# Crown complementarity was quantified for automatically identified structural neighbouring tree pairs with sufficient crown contact following van der Zee et al. (2021). This analysis was only conducted where the neighbours of sample trees were manually segmented and tree neighbouring pairs with structural crown contact. Facing triangles of the crown alphashapes (alpha = 1) were identified by reciprocal nearest-neighbour matching. Complementarity was expressed as the cosine similarity of unit surface normals of paired facing triangles averaged for each tree pair, ranging from minus one for fully opposed normals to one for perfectly aligned normals. Similarity values below zero therefore reflect overlapping crowns and values above zero non-overlapping crowns with shape similarity increasing towards one. Additionally, we recorded the average distance between paired facing triangles.
# Facing triangles were identified by reciprocal nearest-neighbour matching of triangle centroids, and complementarity was calculated as the cosine similarity of paired unit normals, ranging from −1 to 1. For each tree pair, complementarity was summarized by the mean similarity; the mean inter-triangle distance was also recorded.
shape_complementarity <- function(conchulls, plot = FALSE) {
  #concave hulls of the contact zones of the two tree crowns
  conc1 <- conchulls[[1]]
  conc2 <- conchulls[[2]]

  # --- Surface normals ---
  norms1 <- alphashape3d::surfaceNormals(conc1)
  norms2 <- alphashape3d::surfaceNormals(conc2)

  # Check if normals are available and not empty
  if (
    is.null(norms1$centers) ||
      is.null(norms2$centers) ||
      nrow(norms1$centers) == 0 ||
      nrow(norms2$centers) == 0
  ) {
    return(list(
      mean_similarity = NA,
      median_similarity = NA,
      weighted_similarity = NA,
      mean_distance = NA,
      median_distance = NA,
      contact_area = 0
    ))
  }

  centers1 <- norms1$centers
  centers2 <- norms2$centers
  normals1 <- norms1$normals
  normals2 <- norms2$normals

  # --- FIRST NN SEARCH ---
  nn_cents1 <- RANN::nn2(centers1, centers2, k = 1)
  nn_cents2 <- RANN::nn2(centers2, centers1, k = 1)

  idx1 <- unique(nn_cents1$nn.idx)
  idx2 <- unique(nn_cents2$nn.idx)

  # Selected centers
  nnb1 <- centers1[idx1, , drop = FALSE]
  nnb2 <- centers2[idx2, , drop = FALSE]

  normals1_sel <- normals1[idx1, , drop = FALSE]
  normals2_sel <- normals2[idx2, , drop = FALSE]

  # --- SECOND NN SEARCH ---
  nnb1_norm <- RANN::nn2(centers2, nnb1, k = 1)
  nnb2_norm <- RANN::nn2(centers1, nnb2, k = 1)

  centpairs1 <- centers2[nnb1_norm$nn.idx, , drop = FALSE]
  centpairs2 <- centers1[nnb2_norm$nn.idx, , drop = FALSE]

  normpairs1 <- normals2[nnb1_norm$nn.idx, , drop = FALSE]
  normpairs2 <- normals1[nnb2_norm$nn.idx, , drop = FALSE]

  dists1 <- nnb1_norm$nn.dists
  dists2 <- nnb2_norm$nn.dists

  # --- Normalize normals (vectorized) ---
  normals1_u <- normals1_sel / sqrt(rowSums(normals1_sel^2))
  normals2_u <- normals2_sel / sqrt(rowSums(normals2_sel^2))

  normpairs1_u <- -normpairs1 / sqrt(rowSums(normpairs1^2))
  normpairs2_u <- -normpairs2 / sqrt(rowSums(normpairs2^2))

  # --- Dot products ---
  dotp_vec1 <- rowSums(normals1_u * normpairs1_u)
  dotp_vec2 <- rowSums(normals2_u * normpairs2_u)

  mean_s <- (mean(dotp_vec1) + mean(dotp_vec2)) / 2
  median_s <- (median(dotp_vec1) + median(dotp_vec2)) / 2

  # --- Distance weighted similarity ---
  weighted1 <- dotp_vec1 / dists1
  weighted2 <- dotp_vec2 / dists2

  weighted1 <- weighted1[is.finite(weighted1)]
  weighted2 <- weighted2[is.finite(weighted2)]

  weighted_s <- (median(weighted1) + median(weighted2)) / 2

  # --- Distance statistics ---
  all_dists <- c(dists1, dists2)
  mean_dist <- mean(all_dists, na.rm = TRUE)
  median_dist <- median(all_dists, na.rm = TRUE)

  # --- Contact area computation  ---
  areas1_sel <- sqrt(rowSums(normals1_sel^2))
  areas2_sel <- sqrt(rowSums(normals2_sel^2))

  contact_area1 <- sum(areas1_sel, na.rm = TRUE)
  contact_area2 <- sum(areas2_sel, na.rm = TRUE)

  joint_contact_area <- round(mean(c(contact_area1, contact_area2)), 2)

  # --- Plotting ---
  if (plot) {
    ## tree1 -> tree2
    scale_factor <- 0.5 * mean(all_dists, na.rm = TRUE)

    vec1_end <- nnb1 + normals1_u * scale_factor
    vec2_end <- nnb2 + normals2_u * scale_factor

    vecmat1 <- gdata::interleave(nnb1, vec1_end)
    vecmat2 <- gdata::interleave(nnb2, vec2_end)

    rgl::open3d()
    plot(conc1)
    rgl::segments3d(vecmat1, col = "green", size = 3)
    plot(conc2, clear = FALSE, col = rgb(0, 0, 1, 0.4))
    rgl::segments3d(vecmat2, col = "purple", size = 3)

    ## tree2 -> tree1

    addit_1 <- centpairs1 + normpairs1
    addit_2 <- centpairs2 + normpairs2

    # use interleave to
    vecmat_1 <- gdata::interleave(centpairs1, addit_1)
    vecmat_2 <- gdata::interleave(centpairs2, addit_2)

    rgl::open3d()
    plot(conc1)
    rgl::segments3d(vecmat_1, col = "green", size = 5)
    plot(conc2, clear = FALSE, col = rgb(0, 0, 1, 0.5))
    rgl::segments3d(vecmat_2, col = "purple", size = 5)
  }

  # --- Return results ---
  return(list(
    mean_similarity = mean_s,
    median_similarity = median_s,
    weighted_similarity = weighted_s,
    mean_distance = mean_dist,
    median_distance = median_dist,
    contact_area = joint_contact_area
  ))
}


## Function to processing for multiple tree pairs ------------------------------

#' Process multiple tree pairs to compute crown complementarity metrics.
#'
#' @param tree_pairs A data frame containing pairs of tree IDs (focal_id and
#' neighbor_id) for which to compute complementarity.
#' @param read_path_las Directory path where the LAS files for individual trees
#' are stored.
#' @param files A character vector of filenames for the LAS files, typically
#' obtained by listing the files in `read_path_las` with a specific pattern.
#' @param tree_data A data frame containing tree information, including TreeID
#' and cbh (crown base height) for each tree, which is used to filter crown
#' points for alpha shape computation.
#'
#' @returns A data frame with complementarity metrics (mean similarity,
#' median similarity, weighted similarity, mean distance, median distance) for
#' each tree pair.
#' @export
#'
#' @examples
crown_complementarity_multiple <- function(
  tree_pairs,
  read_path_las,
  files,
  tree_data,
  redo_normalize = FALSE,
  plot_contactzone = FALSE
) {
  results_list <- list()

  for (i in 1:nrow(tree_pairs)) {
    focal_id <- tree_pairs$focal_id[i]
    neighbor_id <- tree_pairs$neighbor_id[i]

    # Read the corresponding LAS files for the focal and neighbor trees
    #file_focal = files[grepl(paste0("_", focal_id, ".las$"), files)]
    file_focal <- files[
      grepl(paste0("_", focal_id, "_"), basename(files))
    ]
    focal_tree <- lidR::readLAS(file_focal)
    #file_neighbor = files[grepl(paste0("_", neighbor_id, ".las$"), files)]
    file_neighbor <- files[
      grepl(paste0("_", neighbor_id, "_"), basename(files))
    ]
    neighbor_tree <- lidR::readLAS(file_neighbor)

    #get cbh values from tree data
    cbh_focal <- tree_data$cbh[tree_data$TreeID == focal_id]
    cbh_neighbor <- tree_data$cbh[tree_data$TreeID == neighbor_id]

    #if redo_normalize = TRUE, redo coordinate normalization
    if (redo_normalize) {
      coord_offsets_focal <- tree_data[
        tree_data$TreeID == focal_id,
        c("offset_x", "offset_y", "offset_z")
      ]
      coord_offsets_neighbor <- tree_data[
        tree_data$TreeID == neighbor_id,
        c("offset_x", "offset_y", "offset_z")
      ]
      focal_tree@data$X <- focal_tree@data$X + coord_offsets_focal$offset_x
      focal_tree@data$Y <- focal_tree@data$Y + coord_offsets_focal$offset_y
      focal_tree@data$Z <- focal_tree@data$Z + coord_offsets_focal$offset_z
      neighbor_tree@data$X <- neighbor_tree@data$X +
        coord_offsets_neighbor$offset_x
      neighbor_tree@data$Y <- neighbor_tree@data$Y +
        coord_offsets_neighbor$offset_y
      neighbor_tree@data$Z <- neighbor_tree@data$Z +
        coord_offsets_neighbor$offset_z

      cbh_focal <- cbh_focal + coord_offsets_focal$offset_z
      cbh_neighbor <- cbh_neighbor + coord_offsets_neighbor$offset_z
    }

    # Compute complementarity for the pair
    alphashapes <- compute_alphashapes(
      focal_tree,
      neighbor_tree,
      names = c(focal_id, neighbor_id),
      cbh = c(cbh_focal, cbh_neighbor),
      normalize = TRUE,
      dist_filter = 3,
      voxres = 0.05,
      alpha = 1,
      verbose = TRUE,
      plot = FALSE
    )

    results <- shape_complementarity(
      conchulls = alphashapes,
      plot = plot_contactzone
    )

    # Store results in a list
    results_list[[i]] <- data.frame(
      focal_id = focal_id,
      neighbor_id = neighbor_id,
      mean_similarity = round(results$mean_similarity, 2),
      median_similarity = round(results$median_similarity, 2),
      weighted_similarity = round(results$weighted_similarity, 2),
      mean_distance_ashape = round(results$mean_distance, 2),
      median_distance_ashape = round(results$median_distance, 2),
      contact_area = results$contact_area
    )
  }

  # Combine results into a single data frame
  final_results <- do.call(rbind, results_list)
  return(final_results)
}


## Function to processing for multiple tree pairs in parallel ------------------

#' This function processes multiple tree pairs to compute crown complementarity metrics in
#' parallel, using the `future.apply` package for parallel execution. It takes a data frame
#' of tree pairs, reads the corresponding LAS files, computes alpha shapes and shape
#' complementarity for each pair, and returns a data frame with the results.
#'
#' @param tree_pairs A data frame containing pairs of tree IDs (focal_id and neighbor_id),
#' as results from the identify_structural_neighbors function, for which to compute complementarity.
#' @param read_path_las The path to the directory containing the LAS files of the individual trees.
#' @param files A list of all LAS files in the directory.
#' @param tree_data A data frame containing tree data. It should include at least the columns "TreeID",
#' "cbh", and optionally "offset_x", "offset_y", "offset_z" if coordinate normalization needs to be redone.
#' @param dist_filter The distance filter for alpha shape computation. Only points within this distance
#' from the other tree's points will be considered for the bounding box.
#' @param voxres The voxel resolution for alpha shape computation (default is 0.05).
#' @param redo_normalize Logical, whether to redo coordinate normalization based on offsets in
#' tree_data. If TRUE, it will adjust the coordinates of the LAS points by adding the offsets
#' from tree_data for each tree.
#' @param alpha The alpha parameter for alpha shape computation (default is 1).
#' @param processing_type The type of processing to use ("parallel" or "sequential"). Set to
#' "sequential" to run without parallelization, which can be useful for debugging or if parallel
#' processing is not desired.
#' @param workers The number of worker processes to use for parallel processing.
#'
#' @returns A data frame with complementarity metrics (mean similarity, median similarity,
#' weighted similarity, mean distance, median distance, contact area) for each tree pair.
#'
#' @export
#' @examples
crown_complementarity_parallel <- function(
  tree_pairs,
  read_path_las,
  files,
  tree_data,
  dist_filter = 3,
  voxres = 0.05,
  redo_normalize = FALSE,
  alpha = 1,
  processing_type = "parallel",
  workers = parallel::detectCores() - 1
) {
  if (processing_type == "parallel") {
    plan(multisession, workers = workers)
  } else {
    plan(sequential)
  }

  results_list <- future.apply::future_lapply(
    seq_len(nrow(tree_pairs)),
    function(i) {
      tryCatch(
        {
          focal_id <- tree_pairs$focal_id[i]
          neighbor_id <- tree_pairs$neighbor_id[i]

          # ---- Find LAS files
          file_focal <- files[
            grepl(paste0("_", focal_id, "_"), basename(files))
          ]
          file_neighbor <- files[
            grepl(paste0("_", neighbor_id, "_"), basename(files))
          ]

          # Optional safety check
          if (length(file_focal) == 0 || length(file_neighbor) == 0) {
            return(NULL)
          }

          # ---- Read LAS
          #read with suppressed warnings
          focal_tree <- suppressWarnings(lidR::readLAS(file_focal))
          neighbor_tree <- suppressWarnings(lidR::readLAS(file_neighbor))

          # ---- Get CBH
          cbh_focal <- tree_data$cbh[tree_data$TreeID == focal_id]
          cbh_neighbor <- tree_data$cbh[tree_data$TreeID == neighbor_id]

          # ---- Redo coordinate normalization if requested
          # is necessary if tree LAS have been normalized on tree level and individual trees have different offsets?
          if (redo_normalize) {
            coord_offsets_focal <- tree_data[
              tree_data$TreeID == focal_id,
              c("offset_x", "offset_y", "offset_z")
            ]
            coord_offsets_neighbor <- tree_data[
              tree_data$TreeID == neighbor_id,
              c("offset_x", "offset_y", "offset_z")
            ]

            focal_tree@data$X <- focal_tree@data$X +
              coord_offsets_focal$offset_x
            focal_tree@data$Y <- focal_tree@data$Y +
              coord_offsets_focal$offset_y
            focal_tree@data$Z <- focal_tree@data$Z +
              coord_offsets_focal$offset_z

            neighbor_tree@data$X <- neighbor_tree@data$X +
              coord_offsets_neighbor$offset_x
            neighbor_tree@data$Y <- neighbor_tree@data$Y +
              coord_offsets_neighbor$offset_y
            neighbor_tree@data$Z <- neighbor_tree@data$Z +
              coord_offsets_neighbor$offset_z

            cbh_focal <- cbh_focal + coord_offsets_focal$offset_z
            cbh_neighbor <- cbh_neighbor + coord_offsets_neighbor$offset_z
          }

          # ---- Compute alphashapes
          alphashapes <- compute_alphashapes(
            focal_tree,
            neighbor_tree,
            names = c(focal_id, neighbor_id),
            cbh = c(cbh_focal, cbh_neighbor),
            normalize = TRUE,
            dist_filter = dist_filter,
            voxres = voxres,
            alpha = alpha,
            verbose = FALSE,
            plot = FALSE
          )

          # ---- Check alpha shapes
          if (
            is.null(alphashapes) ||
              is.null(alphashapes[[1]]) ||
              is.null(alphashapes[[2]])
          ) {
            return(data.frame(
              focal_id = focal_id,
              neighbor_id = neighbor_id,
              mean_similarity = NA,
              median_similarity = NA,
              weighted_similarity = NA,
              mean_distance_ashape = NA,
              median_distance_ashape = NA,
              contact_area = 0
            ))
          }

          # ------ Compute shape complementarity
          results <- shape_complementarity(
            conchulls = alphashapes,
            plot = FALSE
          )

          # ------ Return results as data frame
          data.frame(
            focal_id = focal_id,
            neighbor_id = neighbor_id,
            mean_similarity = round(results$mean_similarity, 2),
            median_similarity = round(results$median_similarity, 2),
            weighted_similarity = round(results$weighted_similarity, 2),
            mean_distance_ashape = round(results$mean_distance, 2),
            median_distance_ashape = round(results$median_distance, 2),
            contact_area = results$contact_area
          )
        },
        error = function(e) {
          warning(paste(
            "Pair failed:",
            tree_pairs$focal_id[i],
            tree_pairs$neighbor_id[i],
            "-",
            e$message
          ))

          return(data.frame(
            focal_id = tree_pairs$focal_id[i],
            neighbor_id = tree_pairs$neighbor_id[i],
            mean_similarity = NA,
            median_similarity = NA,
            weighted_similarity = NA,
            mean_distance_ashape = NA,
            median_distance_ashape = NA,
            contact_area = 0
          ))
        }
      )
    },
    future.seed = TRUE
  )

  plan(sequential)

  # Remove NULL results safely
  final_results <- do.call(
    rbind,
    Filter(Negate(is.null), results_list)
  )

  return(final_results)
}
