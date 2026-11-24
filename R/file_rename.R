#setwd
setwd("Z:/Waldagil_Data/SpaceExploration_KK/Data/Data_Analysis/SpaceExplorationData/LB/WA_88/individual_trees/downsampled")

#get all filenames
files <- list.files(pattern = "\\.las$", full.names = TRUE)
#get all with pattern Quersp
files_q <- list.files(pattern = "Quercus", full.names = TRUE)
#replace Quersp with QR 
files_q_new <- gsub("Quercus petraea", "QR", files_q)
#rename the files
for (i in seq_along(files_q_new)) {
  file.rename(files_q[i], files_q_new[i])
}

