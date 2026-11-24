

# Set patterns and paths for reading and saving data
batch_name = 2
read_pattern = "\\.las$"
read_path = paste0("Z:/SpaceExploration_KK/Data/Test_for_Coding/Sample_trees/Batch_", 
                   batch_name)




#in read path list all filenames with pattern
files <- list.files(path = read_path, pattern = read_pattern)


#rename all files from pattern "site_plot_ID.las" to "site_plot_species_ID.las"
species = "FS"
new_files <- gsub(pattern = "(.*)_(.*)_(.*).las", 
                  replacement = paste0("\\1_\\2_", species, "_\\3.las"), files)
#rename files in read path
file.rename(from = paste0(read_path, "/", files), to = paste0(read_path, "/", new_files))




