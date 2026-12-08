############################################
## B4 Compute crown shape and orientation ##
############################################


#' Function to compute crown shape and main axis orientation metrics for 
#' individual tree crowns based on PCA.
#'
#' Crown points at or above crown base height are centred and subjected to PCA.
#' For eigenvalues ordered from largest to smallest (lambda1, lambda2, lambda3),
#' anisotropy is (lambda1 - lambda3) / lambda1, linearity is (lambda1 - lambda2)
#' / lambda1, and planarity is (lambda2 - lambda3) / lambda1. The first
#' eigenvector is oriented upwards and describes the main crown axis. Its zenith
#' is measured from vertical, and its azimuth clockwise from +Y toward +X
#' (north toward east when the coordinates follow this convention). Reported
#' metrics and axis components are rounded to two decimal places.
#'
#' @param tree_list List of LAS files for individual trees to be processed. 
#' @param data Data frame with tree-level information, including TreeID and cbh.
#' @param verbose Logical, whether to print progress messages. Default is TRUE.
#'
#' @returns An updated data frame with new columns for crown shape and 
#' orientation metrics: crown_anisotropy, crown_linearity, crown_planarity, main
#' axis orientation (X, Y, Z), crown lean angles (zenith and azimuth).
#' @export
#'
#' @examples
compute_crown_pca <- function(tree_list = tree_list,
                              data = NULL,
                              verbose = TRUE
    ){
  
  #if data is provided, check if it has the required coluns
  if(!is.null(data)){
    if(!all(c("TreeID", "cbh") %in% 
            colnames(data))){
      stop("data must have columns 'TreeID' and 'cbh'")
    }
  } else {
    stop("Error: data is required for computing crown volume asymmetry. 
          Please provide a data frame with TreeID, stem base coordinates and cbh.")
  }
  
  
  #create new columns with NA in data frame to store results
  if(!"crown_anisotropy" %in% colnames(data)){
    data$crown_anisotropy <- NA
  }
  if(!"crown_linearity" %in% colnames(data)){
    data$crown_linearity <- NA
  }
  if(!"crown_planarity" %in% colnames(data)){
    data$crown_planarity <- NA
  }
  if(!"crown_main_axis_X" %in% colnames(data)){
    data$crown_main_axis_X <- NA
  }
  if(!"crown_main_axis_Y" %in% colnames(data)){
    data$crown_main_axis_Y <- NA
  }
  if(!"crown_main_axis_Z" %in% colnames(data)){
    data$crown_main_axis_Z <- NA
  }
  if(!"crown_lean_zenith" %in% colnames(data)){
    data$crown_lean_zenith <- NA
  }
  if(!"crown_lean_azimuth" %in% colnames(data)){
    data$crown_lean_azimuth <- NA
  }
  
  
  for(i in seq_along(tree_list)) {
    
    this_id <- names(tree_list)[i]
    
    if (verbose) cat("Processing TreeID:", this_id, 
                     " (", i, "/", length(tree_list), ")\n")
    
    # Get tree points from list
    tree_points <- tree_list[[i]]
    
    # Keep only crown points (points above cbh / scbh)
    crown_points <- tree_points %>%
      lidR::filter_poi(Z >= data$cbh[data$TreeID == this_id])
    
    #if crown_points is empty, skip to next iteration and print message
    if(nrow(crown_points) <= 10){
      print(paste("No crown points found for Tree ID:", this_id))
      next
    }
    
    #Extract XYZ coordinates
    xyz <- as.data.frame(crown_points@data[, c("X", "Y", "Z")])
    summary(xyz)
    
    
    #Center data (required for PCA)
    xyz_centered <- scale(xyz, center = TRUE, scale = FALSE)
    summary(xyz_centered)
    
    
    #Perform PCA
    pca <- prcomp(xyz_centered)
    
    #Extract eigenvalues and eigenvectors
    lambda <- pca$sdev^2      #eigenvalues
    v1 <- pca$rotation[,1]    #first eigenvector (main axis)
    if(v1[3] < 0) v1 <- -v1   #ensure main axis points upwards (positive Z)
    
    
    #compute crown main axis lean (angle from vertical) and direction
    vertical <- c(0,0,1)
    crown_lean_zenith <- acos(sum(v1 * vertical)) * 180/pi
    crown_lean_azimuth <- atan2(v1[1], v1[2]) * 180 / pi  #azimuth angle in degrees
    if(crown_lean_azimuth < 0){
      crown_lean_azimuth <- crown_lean_azimuth + 360   
    }
    
    ##for i == 1 visualize the PCA results for the first tree
    #if(i == 1){
    #  
    #  #Color points by height (Z) for visualization
    #  z_vals <- xyz_centered[,3]
    #  cols <- colorRampPalette(c("blue", "green", "yellow", "red"))(100)
    #  # rescale Z to 1–100
    #  z_scaled <- as.numeric(cut(z_vals, breaks = 100))
    #  
    #  #if this_id contains "Ü" replace "Ü" with UE
    #  if(grepl("Ü", this_id)) {
    #    this_id_save = gsub("Ü", "UE", this_id)
    #  }  else{
    #    this_id_save = this_id
    #  }
    #  
    #  #Plot 3D points with PCA axes
    #  rgl::plot3d(
    #    xyz_centered,
    #    col = cols[z_scaled],
    #    size = 3,
    #    main = paste("TreeID:", this_id_save)
    #  )
    #  #Add PCA axes
    #  scale_factor <- max(dist(xyz_centered)) * 0.5
    #  pca_axis1 <- rbind(c(0,0,0), v1 * scale_factor)
    #  pca_axis2 <- rbind(c(0,0,0), pca$rotation[,2] * scale_factor)
    #  pca_axis3 <- rbind(c(0,0,0), pca$rotation[,3] * scale_factor)
    #  rgl::segments3d(pca_axis1, col = "red", lwd = 3)
    #  rgl::segments3d(pca_axis2, col = "green", lwd = 3)
    #  rgl::segments3d(pca_axis3, col = "blue", lwd = 3)
    #}
    
    
    #Store results in data frame
    # Anisotropy = deviation from spherical shape
    data$crown_anisotropy[data$TreeID == this_id] <- round((lambda[1] - 
                                                          lambda[3]) / lambda[1], 2)
    # Linearity = similarity to a line
    data$crown_linearity[data$TreeID == this_id] <- round((lambda[1] - 
                                                          lambda[2]) / lambda[1], 2)
    # Planarity = similarity to a plane
    data$crown_planarity[data$TreeID == this_id] <- round((lambda[2] - 
                                                          lambda[3]) / lambda[1], 2)
    # Main axis orientation (unit vector)
    data$crown_main_axis_X[data$TreeID == this_id] <- round(v1[1], 2)
    data$crown_main_axis_Y[data$TreeID == this_id] <- round(v1[2], 2)
    data$crown_main_axis_Z[data$TreeID == this_id] <- round(v1[3], 2)
    # Crown lean angles
    data$crown_lean_zenith[data$TreeID == this_id] <- round(crown_lean_zenith, 2)
    data$crown_lean_azimuth[data$TreeID == this_id] <- round(crown_lean_azimuth, 2)
  
  } #End of tree loop
  
  #Return updated dataframe
  return(data)
}




