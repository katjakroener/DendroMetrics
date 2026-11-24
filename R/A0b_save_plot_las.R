######################
# A0b Save plot las ##
######################


save_plot_las = function(plot_path, 
                         tree_path, 
                         tree_pattern,
                         id_name = "TreeID",
                         plot_name,
                         plot_filename = paste0(plot_name, "_plot.laz")) {
  
  files <- list.files(path = tree_path, pattern = tree_pattern, ignore.case = TRUE)
  if (!length(files)) stop("No individual tree files found in ", tree_path)
  
  #read all files and store in list
  tree_list <- list()
  for (file_name in files) {
    tree_las <- lidR::readLAS(file.path(tree_path, file_name))
    if (lidR::is.empty(tree_las)) {   # check for empty LAS
      warning(paste(file_name, "is empty! Skipping."))
      next
    }
    
    tree_name <- tools::file_path_sans_ext(file_name)
    #extract only treeID (last part after underscore)
    tree_name <- gsub(".*_(\\d+)$", "\\1", tree_name)
    
    tree_list[[tree_name]] <- tree_las
  }
  
  if (!length(tree_list)) stop("No non-empty individual tree files found in ", tree_path)
  # Merge all individual tree LAS objects into one plot-level LAS object
  plot_las = las_merge_adapted(tree_list, oci = TRUE, id_name = id_name)
  
  #write plot-level LAS to disk
  lidR::writeLAS(plot_las, file.path(plot_path, plot_filename))
  
  #return plot-level LAS object
  return(plot_las)
}




las_merge_adapted <- function(..., oci = FALSE, id_name = "TreeID",
                              fill = FALSE){
  
  is_las <- function(x) lidR::is(x, "LAS")
  if(length(list(...)) == 1 && is.list(...)) {
    las_list <- list(...)[[1]]} else {
      las_list <- list(...)
    }
  
  # check if only las objects are passed
  if(!all(sapply(las_list, is_las))) stop("All inputs must be LAS objects")
  
  # check if the crs is the same
  crs <- lapply(las_list, function(x) lidR::st_crs(x))
  wkt <- sapply(crs, function(x) x$wkt)
  if(any(is.na(wkt))) warning("Some inputs do not have a CRS")
  # check if all crs are the same
  if(length(unique(wkt)) > 1) stop("All inputs must have the same CRS")
  
  # add original cloud index to each object
  if(oci){
    for(i in seq_along(las_list)){
      #get name of the list element
      name <- as.numeric(names(las_list)[i])
      #las_test = las_list[[i]]
      
      #if id_name exists as attribute, remove it to avoid conflicts
      if(id_name %in% names(las_list[[i]]@data)){
        las_list[[i]]@data[[id_name]] <- NULL
      }
      
      las_test = las_list[[i]]
      #add name as original cloud index to the las object
      las_list[[i]] <- las_list[[i]] |> lidR::add_lasattribute(name, id_name, 
                                        "TreeID after merging (OCI")
      
      #las_list[[i]] <- las_list[[i]] |> lidR::add_lasattribute(i, "oci", "original cloud index")
    }
  }
  
  # rbind all data by the minimum set of columns
  las_1 <- las_list[[1]]
  if(fill){
    las_1@data <- data.table::rbindlist(lapply(las_list, function(x) x@data), fill = TRUE)
  } else {
    # build a minimum set of columns
    cols <- lapply(las_list, function(x) colnames(x@data))
    # find the intersection of columns
    cols <- Reduce(intersect, cols)
    las_1@data <- do.call(rbind, lapply(las_list, function(x) x@data[,..cols]))
  }
  
  # quantize the data
  las_1 <- las_1 |> lidR::las_quantize() |> lidR::las_update()
  
  # remove extra byte arguments from header which do not exist any longer
  exbytes_header <- names(las_1@header@VLR$Extra_Bytes$`Extra Bytes Description`)
  exbytes_data <- names(las_1@data)
  exbytes <- setdiff(exbytes_header, exbytes_data)
  if(length(exbytes) > 0){
    for(i in exbytes){
      las_1@header@VLR$Extra_Bytes$`Extra Bytes Description`[[i]] <- NULL
    }
  }
  
  # quantize the data
  las_1 <- las_1 |> lidR::las_quantize() |> lidR::las_update()
  
  # remove extra byte arguments from header which do not exist any longer
  exbytes_header <- names(las_1@header@VLR$Extra_Bytes$`Extra Bytes Description`)
  exbytes_data <- names(las_1@data)
  exbytes <- setdiff(exbytes_header, exbytes_data)
  if(length(exbytes) > 0){
    for(i in exbytes){
      las_1@header@VLR$Extra_Bytes$`Extra Bytes Description`[[i]] <- NULL
    }
  }
  
  return(las_1)
}

