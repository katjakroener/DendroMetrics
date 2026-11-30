# Exercise real multisession workers using a tiny synthetic LAS plot.
library(future)
library(future.apply)
source('R/X_find_neighbors.R')
out <- tempfile('structural-parallel-')
dir.create(out)
set.seed(12)
n <- 20L
points <- data.frame(X = c(runif(n, 0, 1), runif(n, 2, 3)),
                     Y = runif(2 * n, 0, 1), Z = runif(2 * n, 0, 4))
las <- lidR::LAS(points)
las <- lidR::add_lasattribute(las, c(rep(1L, n), rep(2L, n)), 'TreeID', 'Tree ID')
lidR::writeLAS(las, file.path(out, 'plot.las'))
tree_data <- data.frame(TreeID = 1:2, Species = c('A', 'B'), cbh = 0,
                        offset_z = 0, tree_height = 4)
identify_structural_neighbors_parallel(
  read_path = out, las_file = 'plot.las', tree_data = tree_data,
  neighbor_lists = list('1' = 2L, '2' = 1L), processing_type = 'parallel',
  workers = 2, output_path = out, min_unobstructed_slices = 3
)
combined <- read.csv(file.path(out, 'structural_neighbors.csv'))
stopifnot(setequal(combined$focal_id, c(1, 2)), nrow(combined) == 2)
cat('Multisession structural workers loaded lidR and sf and saved both focals.\n')
