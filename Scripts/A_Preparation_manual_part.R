###########################
## A Preparation script ##
###########################

## TO DO ##
#' 01: add structure for special case (Rieder) with individual plot per sample tree
#' 02: add option to adjust/add species information based on single tree info for mixed stands

## Set up ----------------------------------------------------------------------

#load libraries
#if loaded, detach CspStandSegmentation
source("R/metric_paths.R")
metric_root <- metric_data_root()
metric_load_csp("TREE_SPACE_CSP_MAIN_LIBRARY")
library(lidR)
library(dplyr)
library(shiny)
library(plotly)
library(tibble)
library(htmlwidgets)
library(webshot2)
library(mgcv)
library(patchwork)
library(ggplot2)
library(sf)
library(tibble)

#load functions
source("R/A0a_save_individual_trees.R")
source("R/A0b_save_plot_las.R")
source("R/A1_normalize_tree_coords.R")
source("R/A2_CBH_annotation_tool.R")
source("R/A3_downsample_crowns.R")
source("R/X_find_neighbors.R")
source("R/E1_inventory_corrections.R")
source("R/Ex_neighborhood_functions.R")
source("R/Ey_adjusted_inventory_function.R")
source("R/Ez_Neighborhood_helper.R")


## Configurations ------------------------------------------------------------------
config <- list(
  base_path = metric_root,
  dataset_name = "LB",
  plot_name = "BA_32",
  main_species = "QR",
  read_pattern = "_plot.laz",
  tree_pattern = "\\.las$",
  radius_proximity = 10,
  # min_radius = 3,
  DBH_threshold = 0.1,
  # needs_segmentation = FALSE,
  # inventory_option = 2,
  make_plots = TRUE
)

#create paths
read_path <- paste0(
  config$base_path,
  config$dataset_name,
  "/",
  config$plot_name,
  "/"
)
save_path_intermediate <- paste0(read_path, "intermediate_results/")
read_path_tree_las <- paste0(read_path, "individual_trees/downsampled/")
save_path <- paste0(read_path, "individual_trees/")
save_pattern_norm <- "_norm.las"
save_path_norm <- paste0(save_path, "normalized/")
save_pattern_downs <- "_norm_downsC.las"
save_path_downs <- paste0(save_path, "downsampled/")


#if intermediate results folder does not exist, create it
if (!dir.exists(save_path_intermediate)) {
  dir.create(save_path_intermediate)
}


## Read and prepare csv data ----------------------------------------------------------

input_data <- prepare_input_data(read_path, config, i = 1)
#remove all NAs from input_data$id_0
input_data$id_0 <- input_data$id_0[!is.na(input_data$id_0)]

#sample_ids = input_data$tree_data$TreeID
#sample_ids = read.csv(paste0(read_path, "SampleIDs.csv"), sep = ";")

exclude_ids <- input_data$id_0

#read metadata
meta_data <- read.csv(
  paste0(config$base_path, "Metadata_master.csv"),
  sep = "\t"
)
#if ncol is 1, try again with sep = ";"
if (ncol(meta_data) == 1) {
  meta_data <- read.csv(
    paste0(config$base_path, "Metadata_master.csv"),
    sep = ";"
  )
}
#head(meta_data)
meta_data_plot <- meta_data %>% dplyr::filter(plot_name == config$plot_name)
head(meta_data_plot)


## 02 Inventory corrections -----------------------------------------------

#read inventory again
inventory <- read.csv(file.path(save_path_intermediate, "A_inventory.csv"))

#remove all trees with Height below 10 m
inventory <- inventory[inventory$Height >= 10, ]

##edit DBH of TreeID XX to YY
#inventory$DBH[inventory$TreeID == "1056"]  <- 0.21
#set Height of TreeID 1039 to 36.2
#inventory$Height[inventory$TreeID == "9"] <- 0.09
##remove tree ID 46 from inventory
inventory <- inventory[inventory$TreeID != "1000", ]

inventory <- inventory[inventory$TreeID != "1119", ]

 ## Inventory corrections
inventory_data <- apply_inventory_gam_correction(
  inventory = inventory,
  #id_0 = input_data$id_0,
  id_0 = NA,
  quantile_l = 0.0,
  quantile_u = 0.8,
  min_dbh = config$DBH_threshold,
  make_plots = config$make_plots,
  correct_na = TRUE,
  correct_na_height = 20
)

#remove the row with TreeID 1078
#inventory_data <- inventory_data[inventory_data$TreeID != "1107", ]

# #set all wit hHeight > 40 to DBH = NA and mark as needs_correction = TRUE
# inventory_data$DBH[inventory_data$Height > 40] <- NA
# #plot DBH vs Height
# plot(inventory_data$DBH, inventory_data$Height)
# #set those with correction type = "corrected_outlier" & Height > 30 to DBH NA
# inventory_data$DBH[inventory_data$correction_type == "corrected_outlier" &
#   inventory_data$Height > 30] <- NA

# #manually correct some dbh values
#inventory_data$DBH[inventory_data$TreeID == "1"] <- 0.57
# inventory_data$correction_type <- as.character(inventory_data$correction_type)
# inventory_data$correction_type[inventory_data$TreeID == "878"] <- "manual_correction"

# #add an inventory row
# #TreeID 0, DBH 1.0, X -25.39675, Y -11.4905, Height 22.86
# inventory_data = rbind(inventory_data, c(0, -25.39675, -11.4905, 22.86,
#         FALSE, TRUE, "manual_correction", 1.0))

## CBH / species corrections
inventory_data <- apply_cbh_species_corrections(
  inventory_data = inventory_data,
  exclude_ids = input_data$exclude_ids,
  species_changes_df = input_data$species_changes_df,
  main_species = config$main_species
)


#get individual tree files
tree_files <- list.files(
  path = save_path_norm,
  pattern = save_pattern_norm,
  full.names = TRUE
)
# #create empty df to store species information
# species_info <- data.frame(
#   TreeID = character(),
#   Species = character(),
#   stringsAsFactors = FALSE
# )
# #loop through and extract species from scalar field
# for (tree_file in tree_files) {
#   #get TreeID from filename (pattern "site_plot_species_TreeID_norm.las
#   tree_id <- gsub(".*_(\\d+)_norm\\.las$", "\\1", basename(tree_file))
#   #print message
#   message(paste("Reading file:", tree_id))
#   las <- readLAS(tree_file)
#   if (is.empty(las)) {
#     warning(paste(tree_file, "is empty! Skipping."))
#     next
#   }
#   species_code <- unique(las@data$tree_species)
#   species_info <- rbind(
#     species_info,
#     data.frame(TreeID = tree_id, Species = species_code)
#   )
# }
# head(species_info)

# #create df of the pattern: species_code: 6, species_name: "lade"
# species_lookup <- data.frame(
#   species_code = c(
#     6,
#     8,
#     10,
#     11,
#     15,
#     22,
#     25,
#     50,
#     51,
#     52,
#     58,
#     60,
#     63,
#     67,
#     69,
#     77,
#     87,
#     106
#   ),
#   species_name = c(
#     "ilaq",
#     "prpa",
#     "PA",
#     "abal",
#     "PS",
#     "PM",
#     "taba",
#     "FS",
#     "QR",
#     "qupe",
#     "acps",
#     "frex",
#     "algl",
#     "cabe",
#     "jure",
#     "prav",
#     "ulgl",
#     "coav"
#   )
# )
# #match species_code to species_name
# species_info$species <- species_lookup$species_name[match(
#   species_info$Species,
#   species_lookup$species_code
# )]
# #replace NA with "unknown"
# species_info$species[is.na(species_info$species)] <- "unknown"
# species_data <- species_info

## OR
# match species from csv
species_data <- read.csv(
  paste0(read_path, "All_trees_species_info.csv"),
  sep = ";"
)
unique(species_data$species)
head(species_data)
head(inventory_data)
#replace all LD with lade
#species_data$species <- gsub("LD", "lade", species_data$species)
#match species to inventory_data based on TreeID
inventory_data$Species <- species_data$species[match(
  inventory_data$TreeID,
  species_data$TreeID
)]
head(inventory_data)


#read sample tree IDs
sample_ids <- read.csv(paste0(read_path, "SampleIDs.csv"), sep = ";")
#if ncol is 1, try again with sep = ","
if (ncol(sample_ids) == 1) {
  sample_ids <- read.csv(paste0(read_path, "SampleIDs.csv"), sep = ",")
}


##manually add a row:
##TreeID 304, X: 481082.44725, Y: 5314004.6265, Z: 811.054883,
##DBH: 45, Height 30.88, everything else NA
#inventory_data <- rbind(
#  inventory_data,
#  data.frame(
#    TreeID = "15",
#    X = -12.01,
#    Y = -10.29,
#     Height = 28.96,
#     is_outlier = FALSE,
#     needs_correction = FALSE,
#     correction_type = "original",
#    DBH = 0.47,
#    Species = "FS"
#  )
#)

# #replace DBH for 304 to 0.45
# inventory_data$DBH[inventory_data$TreeID == "329"] <- 0.38

## Flag edge trees
inventory_data <- mark_edge_trees(
  inv_data = inventory_data,
  buffer_size = 10,
  #sample_tree_data = input_data$tree_data,
  sample_tree_data = sample_ids,
  plot_inventory = config$make_plots
)
head(inventory_data)

write.csv(
  inventory_data,
  file.path(save_path_intermediate, "B_inventory_corrected.csv"),
  row.names = FALSE
)

#read inventory again
inventory_data <- read.csv(file.path(
  save_path_intermediate,
  "B_inventory_corrected.csv"
))


### Merge
#all_data <- merge(
#  inventory_data,
#  input_data$tree_data,
#  by = "TreeID",
#  all.x = TRUE
#) %>%
#  dplyr::rename(DBH = DBH.x) %>%
#  dplyr::select(-DBH.y)

########################################################################

## for hood datasets:

#list all files in intermediate results with pattern "inventory"
inventory_files <- list.files(
  path = save_path_intermediate,
  pattern = "inventory",
  full.names = TRUE
)
#exclude all that include pattern "corrected"
inventory_files <- inventory_files[!grepl("corrected", inventory_files)]
##exclude all that include pattern corrected and all with the same IDs as those
##get IDs (numeric parts) of those with pattern "corrected"
#corrected_files <- inventory_files[grepl("corrected", inventory_files)]
#corrected_ids <- as.numeric(gsub(".*_(\\d+)\\.csv_corrected.csv", "\\1", basename(corrected_files)))
##remove those with corrected_ids from inventory_files
#inventory_files <- inventory_files[!as.numeric(gsub(".*_(\\d+)\\.csv", "\\1", basename(inventory_files))) %in% corrected_ids]

#remove the 27th, 19th, 2nd and 3rd file
#inventory_files = inventory_files[-c(27, 19, 2, 3)]

#manually run through all files and correct inventory if necessary

i <- 38

#read inventory
inventory <- read.csv(file.path(inventory_files[i]))
#print message
message(paste("Reading inventory file:", basename(inventory_files[i])))

head(inventory)

#remove all trees with Height < 10
inventory_sub <- inventory[inventory$Height >= 10, ]

#remove row of TreeID = 1000
inventory_sub <- inventory_sub[inventory_sub$TreeID != "1000", ]

#change DBH manually
#inventory_sub$DBH[inventory_sub$TreeID == "1113"] <- 0.15

##add row manually
#inventory_sub <- rbind(
#  inventory_sub,
#  data.frame(
#    TreeID = "1",
#    X = 14.41,
#    Y = 7.58,
#    DBH = 0.45,
#    Height = 32.3
#  )
#)

#remove last row of inventory_sub
#inventory_sub <- inventory_sub[-(nrow(inventory_sub)-1), ]

#inventory_sub <- inventory_sub[inventory_sub$TreeID != "1040", ]

#change height of id 1041 to 34.89
#inventory_sub$Height[inventory_sub$TreeID == "1206"] <- 27.8

## Inventory corrections
inventory_data <- apply_inventory_gam_correction(
  inventory = inventory_sub,
  #id_0 = input_data$id_0,
  id_0 = NA,
  quantile_l = 0.18,
  quantile_u = 1,
  min_dbh = config$DBH_threshold,
  make_plots = config$make_plots,
  correct_na = TRUE,
  correct_na_height = 20
)
head(inventory_data)


#remove line with id = 1097
#inventory_data <- inventory_data[inventory_data$TreeID != "1080", ]

##add line with TreeID 1351 from inventory and set DBH to 0.5
#inventory_data <- rbind(
#  inventory_data,
#  data.frame(inventory[inventory$TreeID == "1061", c("TreeID", "X", "Y", "Height")],
#             is_outlier = FALSE,
#             needs_correction = FALSE,
#             correction_type = "original",
#             DBH = 0.49)
#)
####plot Height vs DBH
#plot(y = inventory_data$Height, x = inventory_data$DBH)

#manually correct some dbh values
#inventory_data$DBH[inventory_data$TreeID == "1146"] <- 0.1
#inventory_data$correction_type <- as.character(inventory_data$correction_type)
#inventory_data$correction_type[inventory_data$TreeID == "1178"] <- "manual_correction"

##if the first TreeID in inventory_data does not match the inventory_filename, print warning
inventory_id <- gsub(".*_(\\d+)\\.csv", "\\1", basename(inventory_files[i]))
#if(inventory_data$TreeID[1] != inventory_id) {
#  warning(paste(
#    "First TreeID",
#    inventory_data$TreeID[1],
#    "in inventory_data does not match inventory_filename for file",
#    basename(inventory_files[i]),
#    "."
#  ))
#}
##manually check and then replace TreeID with inventory_id if needed
#inventory_data$TreeID[1] <- as.numeric(inventory_id)

#check if inventory_id is in inventory_data$TreeID, if not, print warning
if (!as.numeric(inventory_id) %in% inventory_data$TreeID) {
  warning(paste(
    "Inventory ID",
    inventory_id,
    "not found in inventory_data for file",
    basename(inventory_files[i]),
    "."
  ))
}


#read sample tree IDs
sample_ids <- read.csv(paste0(read_path, "SampleIDs.csv"), sep = ";")
#if ncol is 1, try again with sep = ","
if (ncol(sample_ids) == 1) {
  sample_ids <- read.csv(paste0(read_path, "SampleIDs.csv"), sep = ",")
}


## Flag edge trees
inventory_data <- mark_edge_trees(
  inv_data = inventory_data,
  buffer_size = 10,
  #sample_tree_data = input_data$tree_data,
  sample_tree_data = sample_ids,
  plot_inventory = config$make_plots
)
head(inventory_data)
tail(inventory_data)


write.csv(
  inventory_data,
  file.path(
    save_path_intermediate,
    paste0(basename(inventory_files[i]), "_corrected.csv")
  ),
  row.names = FALSE
)


#color SampleTree TRUE/FALSE
plot(inventory_data$X, inventory_data$Y, col = ifelse(inventory_data$sample_tree, "red", "black"))
#add TreeID labels
text(inventory_data$X, inventory_data$Y, labels = inventory_data$TreeID, cex = 0.6,
     #adjust x and y position of text
     pos = 4, offset = 0.5)



#######################################################################

## 03 Find proximity neighbors -------------------------------------------------

#read inventory_data in again
inventory_data <- read.csv(file.path(
  save_path_intermediate,
  "B_inventory_corrected.csv"
))


# Read plot las
plot_las <- load_plot_las_clean(read_path, config)

## Prepare sample trees
#sample_tree_data <- prepare_sample_tree_data(
#  all_data = all_data,
#  min_hull_distance = 5
#)

sample_tree_data <- inventory_data %>%
  filter(sample_tree == TRUE) %>%
  select(TreeID, X, Y, DBH, Height)

# Compute proximity neighbors
proximity_neighbors <- compute_proximity_neighbors(
  plot_las = plot_las,
  sample_tree_data = sample_tree_data,
  id_0 = input_data$id_0,
  radius_proximity = config$radius_proximity,
  save_path = save_path_intermediate,
  voxel_size = 0.2
)


#if necessary, load proximity neighbors from saved file (RData)
proximity_neighbors <- get(load(file.path(
  save_path_intermediate,
  "Ea_proximity_neighbors.RData"
)))

#ids_for_cbh_old = ids_for_cbh

#get long list of sample trees and their neighbors
ids_for_cbh <- tibble::tibble(
  TreeID = unique(c(names(proximity_neighbors), unlist(proximity_neighbors)))
) %>%
  dplyr::filter(!is.na(TreeID))

#which TreeIDs in ids_for_cbh are not in inventory_data$TreeID?
ids_for_cbh$TreeID[!ids_for_cbh$TreeID %in% inventory_data$TreeID]
#check for duplicates
ids_for_cbh$TreeID[duplicated(ids_for_cbh$TreeID)]


##which ids are in ids_for_cbh but not in ids_for_cbh_old?
#ids_for_cbh = ids_for_cbh$TreeID[!ids_for_cbh$TreeID %in% ids_for_cbh_old$TreeID]

## 04 Crown base height annotation ---------------------------------------------

#rename files if needed (species in filename not matching tree_data)
file_names <- list.files(path = save_path_norm, pattern = save_pattern_norm)

for (file_name in file_names) {
  tree_name <- gsub(save_pattern_norm, "", file_name)
  #remove everything before last underscore to get TreeID
  tree_id <- gsub(".*_", "", tree_name)
  #if no match between id and ids in tree_data, skip
  if (!tree_id %in% species_data$TreeID) {
    warning(paste(
      "TreeID in filename does not match any TreeID in species_data for file",
      file_name,
      ". Skipping."
    ))
    next
  }
  #get species from tree_data based on tree_id
  species_df <- species_data$species[match(tree_id, species_data$TreeID)]
  #get species from tree_name (pattern "site_plot_species_TreeID")
  species_file <- strsplit(tree_name, "_")[[1]][3]
  #if they don't match, rename file to include species from tree_data
  #if species_df is NA, skip
  if (is.na(species_df)) {
    warning(paste(
      "Species in species_data is NA for tree",
      tree_id,
      ". Skipping."
    ))
    next
  } else if (species_df != species_file) {
    warning(paste(
      "Species in filename does not match tree_data for tree",
      tree_id,
      ". Renaming file to include species from tree_data."
    ))
    #create new file name with species from tree_data
    #pattern: "site_plot_species_TreeID_norm_downsC.las"
    new_file_name <- parts <- strsplit(tree_name, "_")[[1]]
    prefix <- paste(parts[1:min(2, length(parts))], collapse = "_")
    norm_clean <- sub("^_+", "", save_pattern_norm)
    new_file_name <- paste(prefix, species_df, tree_id, norm_clean, sep = "_")
    file.rename(
      from = file.path(save_path_norm, file_name),
      to = file.path(save_path_norm, new_file_name)
    )
  }
}


# Rename: "site_plot_FS_TreeID_norm.las" -> "site_plot_PM_TreeID_norm.las"
for (file_path in file_names) {
  # normalize path without requiring it to exist yet
  dir_name <- save_path_norm
  # split path + filename
  old_name <- file_path
  # remove suffix pattern (e.g., "_norm.las") to edit stem
  stem <- sub(paste0(save_pattern_norm, "$"), "", old_name)
  # replace species code between underscores (FS -> PM)
  # If you know old species is FS:
  new_stem <- sub("_(FS)_", paste0("_", config$main_species, "_"), stem)
  # rebuild filename
  new_name <- paste0(new_stem, save_pattern_norm)
  # rename only if changed
  if (!identical(new_name, old_name)) {
    file.rename(
      from = file.path(dir_name, old_name),
      to = file.path(dir_name, new_name)
    )
  }
}

################################################################################

#for hood datasets:

#read sample tree IDs
sample_ids <- read.csv(paste0(read_path, "SampleIDs.csv"), sep = ";")
#if ncol is 1, try again with sep = ","
if (ncol(sample_ids) == 1) {
  sample_ids <- read.csv(paste0(read_path, "SampleIDs.csv"), sep = ",")
}


ids_for_cbh <- sample_ids
#ids_for_cbh <- sample_ids$TreeID

################################################################################



#keep only those which are not in sample_ids for now
#ids_for_cbh <- ids_for_cbh[!ids_for_cbh$TreeID %in% sample_ids$TreeID, ]

#extent files with save_path_norm
#tree_files <- file.path(save_path_norm, tree_files)
#list all files in save_path_norm
tree_files <- list.files(
  path = save_path_norm,
  pattern = save_pattern_norm,
  full.names = TRUE
)

#keep only tree_files in ids_for_cbh
tree_files <- tree_files[sapply(tree_files, function(x) {
  tree_id <- gsub(".*_(\\d+)_norm\\.las$", "\\1", basename(x))
  as.numeric(tree_id) %in% as.numeric(ids_for_cbh$TreeID)
})]

# #take only subs of ~ 100 trees
# tree_files = tree_files[c(1:100)]

# # downsample trees for annotation tool (to speed up rendering in Shiny)
# max_pts <- 50000
# tree_list_downsampled <- lapply(tree_list_normalized, function(las) {

#  n <- npoints(las)

#  if (n <= max_pts) return(las)

#  las[sample(seq_len(n), max_pts)]
# })

##rename files according to species prior to this!!!!!
tree_files_orig <- tree_files
tree_files <- tree_files_orig[1:length(tree_files_orig)]
tree_files
#done:
## Run CBH annotation tool
shinyApp(ui, server)


## prepare cbh_notes

#read cbh annotations
cbh_data <- read.csv(
  paste0(read_path, "crown_base_heights.csv"),
  sep = ","
)
#get TreeID (short)
cbh_data$TreeID_long <- cbh_data$TreeID
cbh_data$TreeID <- sapply(strsplit(cbh_data$TreeID, "_"), function(x) {
  x[length(x)]
})
head(cbh_data)

#create df with all TreeIDs and empty columns for notes, TreeID, exclude_reason, species,
#secondary_crown_rel
cbh_notes <- data.frame(
  TreeID = sapply(strsplit(basename(tree_files_orig), "_"), function(x) {
    x[length(x) - 1]
  }),
  exclude_reason = NA,
  species = NA,
  secondary_crown_rel = NA
)


#mark all with cbh = NA as exclude_reason = "X"
cbh_notes$exclude_reason[is.na(cbh_data$cbh)] <- "X"
#mark all with scbh != NA as secondary_crown_rel = "TRUE"
cbh_notes$secondary_crown_rel[!is.na(cbh_data$scbh)] <- "TRUE"
head(cbh_notes)

#match species from species_data to cbh_notes based on TreeID
cbh_notes$species <- species_data$species[match(
  cbh_notes$TreeID,
  species_data$TreeID
)]
head(cbh_notes)

write.csv(
  cbh_notes,
  paste0(read_path, "cbh_notes.csv"),
  row.names = FALSE
)


## quickly review the html shots to take notes
# folder with your saved html snapshots
snap_dir <- normalizePath(
  paste0(read_path, "cbh_annotation_images"),
  mustWork = TRUE
)

# IMPORTANT: filenames only (no full paths)
html_files <- sort(list.files(
  snap_dir,
  pattern = "\\.html$",
  full.names = FALSE
))
#html_files <- html_files

# register static path once
addResourcePath("snaps", snap_dir)


shinyApp(ui2, server2)


## 05 Create tree_data ---------------------------------------------------------

# Read cbh results and create tree_data with sample_tree TRUE/FALSE, and species information
# also correct species and exclude ids in tree_data based on cbh notes
cbh_results <- read.csv(
  paste0(read_path, "crown_base_heights.csv"),
  sep = "\t"
)
#if cbh_results has only 1 column try again with sep = ";"
if (ncol(cbh_results) == 1) {
  cbh_results <- read.csv(
    paste0(read_path, "crown_base_heights.csv"),
    sep = ";"
  )
}
head(cbh_results)

cbh_notes <- read.csv(paste0(read_path, "cbh_notes.csv"), sep = ";")
#fill all empty cells in cbh_notes with NA
cbh_notes[cbh_notes == ""] <- NA
head(cbh_notes)

#read stem and offset data for all trees
stem_and_offsets <- read.csv(
  paste0(
    read_path,
    "stem_bases_and_offsets.csv"
  ) 
) #, sep=";"
head(stem_and_offsets)
#if exists, remove "_norm" suffix from stem_and_offsets$TreeID
stem_and_offsets$TreeID <- gsub("_norm", "", stem_and_offsets$TreeID)
#create TreeID_short
stem_and_offsets$TreeID_short <- sapply(
  strsplit(stem_and_offsets$TreeID, "_"),
  function(x) {
    x[length(x)]
  }
)

tree_data <- cbh_results %>%
  #create TreeID_short by removing everything before last underscore in TreeID
  mutate(
    TreeID_short = sapply(strsplit(TreeID, "_"), function(x) {
      x[length(x)]
    })
  ) %>%
  mutate(
    SampleTree = TreeID_short %in% sample_ids$TreeID,
    #exclude trees in exclude_ids list
    ExcludeTree = TreeID_short %in% exclude_ids,
    #exclude trees with exclude_reason not NA in cbh_notes
    ExcludeTree = ExcludeTree |
      !is.na(cbh_notes$exclude_reason[match(TreeID_short, cbh_notes$TreeID)]),
    #add species information from metadata
    Species = meta_data_plot$dominant_species,
    # adjust species according to cbh notes (if species column not empty, replace with that)
    Species = ifelse(
      !is.na(cbh_notes$species[match(TreeID_short, cbh_notes$TreeID)]),
      cbh_notes$species[match(TreeID_short, cbh_notes$TreeID)],
      Species
    )
  ) %>%
  # #merge with stem and offset data
  # merge(
  #   stem_and_offsets,
  #   by = "TreeID",
  #   all.x = TRUE
  # ) %>%
  #merge with stem and offset data
  merge(
    stem_and_offsets,
    by = "TreeID_short",
    all.x = TRUE
  ) %>%
  #remove TreeID.y and rename TreeID.x to TreeID
  rename(TreeID = TreeID.x) %>%
  dplyr::select(-TreeID.y) %>%
  #adjust TreeID to new species if needed (pattern "site_plot_species_TreeID")
  mutate(
    TreeID = ifelse(
      !is.na(cbh_notes$species[match(TreeID_short, cbh_notes$TreeID)]),
      paste0(
        strsplit(TreeID, "_")[[1]][1],
        "_",
        strsplit(TreeID, "_")[[1]][2],
        "_",
        cbh_notes$species[match(TreeID_short, cbh_notes$TreeID)],
        "_",
        TreeID_short
      ),
      TreeID
    )
  ) %>%
  #remove tree_height.x and rename tree_height.y to tree_height
  dplyr::select(-tree_height.x) %>%
  rename(tree_height = tree_height.y)

#if exist, remove X, X.1, X.2 columns
if ("X" %in% colnames(tree_data)) {
  tree_data <- tree_data %>%
    dplyr::select(-X)
  if ("X.1" %in% colnames(tree_data)) {
    tree_data <- tree_data %>%
      dplyr::select(-X.1)
    if ("X.2" %in% colnames(tree_data)) {
      tree_data <- tree_data %>%
        dplyr::select(-X.2)
    }
  }
}
head(tree_data)

#remove those with TreeID_short in c(2, 4, 6, 8, 14, 18)
#tree_data <- tree_data[!tree_data$TreeID_short %in% c(2, 4, 6, 8, 14, 18), ]

write.csv(
  tree_data,
  paste0(read_path, paste0(config$plot_name, "_tree_data.csv")),
  row.names = FALSE
)


## 06 Downsampling crowns via FPS ----------------------------------------------

## Optionally, if starting from here: load normalized trees from saved .las files

#get all files with pattern .las
file_list <- list.files(path = save_path_norm, pattern = save_pattern_norm)
tree_list_normalized <- list()

#read all files and store in list
for (file_name in file_list) {
  tree_name <- tools::file_path_sans_ext(file_name)
  #print message
  message(paste("Reading file:", file_name))

  #remove _norm from name
  tree_name <- gsub("\\_norm$", "", tree_name)

  las <- readLAS(paste0(save_path_norm, file_name))

  if (is.empty(las)) {
    # check for empty LAS
    warning(paste(file_name, "is empty! Skipping."))
    next
  }

  #las@data <- las@data[, .(X, Y, Z)]

  tree_list_normalized[[tree_name]] <- las
}

#read CBH data
tree_data <- read.csv(paste0(
  read_path,
  paste0(config$plot_name, "_tree_data.csv")
))


#in tree_data create column "cbh_analysis" which uses cbh as default
# but uses scbh if in cbh_notes for the respective TreeID "secondary_crown_rel" = TRUE
tree_data2 <- tree_data %>%
  mutate(TreeID_short = as.character(TreeID_short)) %>%
  left_join(
    cbh_notes %>%
      dplyr::select(TreeID, secondary_crown_rel) %>%
      mutate(TreeID = as.character(TreeID)),
    by = c("TreeID_short" = "TreeID")
  ) %>%
  mutate(
    cbh_analysis = ifelse(
      !is.na(secondary_crown_rel) & secondary_crown_rel,
      scbh,
      cbh
    )
  ) %>%
  dplyr::select(-secondary_crown_rel) %>%
  rename(
    cbh_notanalysis = cbh, # old cbh
    cbh = cbh_analysis
  ) # analysis cbh becomes cbh
head(tree_data2)

#remove row with TreeID == 7
#tree_data2 <- tree_data2[tree_data2$TreeID_short != "7", ]


#write updated tree_data with cbh_analysis as cbh
write.csv(
  tree_data2,
  paste0(read_path, paste0(config$plot_name, "_tree_data2.csv")),
  row.names = FALSE
)

#save runtime
start_time <- Sys.time()
# Run the function
fds_crowns(
  tree_list = tree_list_normalized,
  cbh_data = tree_data2,
  #fps_n = 2000,
  spacing = 0.5, #in m
  save_las = TRUE,
  save_pattern = save_pattern_downs,
  save_path = save_path_downs,
  verbose = TRUE
)
end_time <- Sys.time()
runtime <- end_time - start_time
print(paste("Runtime:", runtime))


#rename files if needed (species in filename not matching tree_data)
file_names <- list.files(path = save_path_downs, pattern = save_pattern_downs)
for (file_name in file_names) {
  tree_name <- gsub(save_pattern_downs, "", file_name)
  #remove everything before last underscore to get TreeID
  tree_id <- gsub(".*_", "", tree_name)
  #if no match between id and ids in tree_data, skip
  if (!tree_id %in% tree_data$TreeID_short) {
    warning(paste(
      "TreeID in filename does not match any TreeID in tree_data for file",
      file_name,
      ". Skipping."
    ))
    next
  }
  #get species from tree_data based on tree_id
  species_df <- tree_data$Species[match(tree_id, tree_data$TreeID_short)]
  #get species from tree_name (pattern "site_plot_species_TreeID")
  species_file <- strsplit(tree_name, "_")[[1]][3]
  #if they don't match, rename file to include species from tree_data
  if (species_df != species_file) {
    warning(paste(
      "Species in filename does not match tree_data for tree",
      tree_id,
      ". Renaming file to include species from tree_data."
    ))
    #create new file name with species from tree_data
    #pattern: "site_plot_species_TreeID_norm_downsC.las"
    new_file_name <- parts <- strsplit(tree_name, "_")[[1]]
    prefix <- paste(parts[1:min(2, length(parts))], collapse = "_")
    downs_clean <- sub("^_+", "", save_pattern_downs)
    new_file_name <- paste(prefix, species_df, tree_id, downs_clean, sep = "_")
    file.rename(
      from = file.path(save_path_downs, file_name),
      to = file.path(save_path_downs, new_file_name)
    )
  }
}
