##############################
# A0a Save individual trees ##
##############################

save_indiv_trees <- function(
  plot_file,
  plot_name,
  ID_name,
  species,
  save_path,
  i = 1,
  exclude_ids = NULL,
  species_by_id = NULL,
  overwrite = TRUE
) {
  #read plot point cloud
  las <- lidR::readLAS(plot_file)

  tree_ids <- unique(las@data[[ID_name]])
  tree_ids <- tree_ids[!is.na(tree_ids) & !(tree_ids %in% exclude_ids)]

  # Sample-specific species override the plot's fallback species.
  tree_species <- rep(species[i], length(tree_ids))
  if (!is.null(species_by_id)) {
    matched <- match(as.character(tree_ids), names(species_by_id))
    tree_species[!is.na(matched)] <- species_by_id[matched[!is.na(matched)]]
  }
  if (anyNA(tree_species) || any(!nzchar(tree_species))) {
    stop("Every tree needs a species code or a plot-level fallback.")
  }
  output_files <- file.path(save_path, paste0(plot_name, "_", tree_species, "_", tree_ids, ".las"))
  if (!overwrite && any(file.exists(output_files))) {
    stop("Individual tree files already exist; use a fresh working copy or set overwrite = TRUE.")
  }

  #create output path if it doesn't exist
  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
  }

  #loop through tree ids
  for (j in seq_along(tree_ids)) {
    tree_id <- tree_ids[j]
    #subset las for the current TreeID
    tree_las <- lidR::filter_poi(las, get(ID_name) == tree_id)

    #if tree_las is empty, print warning and return
    if (lidR::is.empty(tree_las)) {
      warning(paste("TreeID", tree_id, "is empty. Skipping."))
      next
    }

    #create output filename
    output_file_name <- output_files[j]

    #write the subset to a LAS file
    lidR::writeLAS(tree_las, output_file_name)
  }
}
