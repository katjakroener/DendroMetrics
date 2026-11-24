##############################
# A0a Save individual trees ##
##############################

#library(lidR)

save_indiv_trees <- function(
  plot_file,
  plot_name,
  ID_name,
  species,
  save_path,
  i = 1,
  exclude_ids = NULL
) {
  #read plot point cloud
  las <- lidR::readLAS(plot_file)

  tree_ids <- unique(las@data[[ID_name]])
  tree_ids <- tree_ids[!(tree_ids %in% exclude_ids)]

  #create output path if it doesn't exist
  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
  }

  #loop through tree ids
  for (tree_id in tree_ids) {
    #subset las for the current TreeID
    tree_las <- filter_poi(las, get(ID_name) == tree_id)

    #if tree_las is empty, print warning and return
    if (is.empty(tree_las)) {
      warning(paste("TreeID", tree_ids[1], "is empty. Skipping."))
      next
    }

    #create output filename
    output_file_name <- file.path(
      paste0(save_path, plot_name, "_", species[i], "_", tree_id, ".las")
    )

    #write the subset to a LAS file
    writeLAS(tree_las, output_file_name)
  }
}
