library(terra)


#downloaded DEM-30 from:
#https://portal.opentopography.org/raster?opentopoID=OTSDEM.032021.4326.3
#to be used for individual trees without forest environment data

# files <- list.files("path/to/folder",
#                     pattern = "\\.tif$",
#                     full.names = TRUE)

# rasters <- lapply(files, rast)

# dem_merged <- do.call(merge, rasters)
# dem_merged <- do.call(mosaic, rasters)

# writeRaster(dem_merged,
#             "dem_centraleurope.tif",
#             overwrite=TRUE)

dem <- rast("C:/Users/Kroener/Downloads/rasters_COP30/output_hh.tif")

crs(dem)
res(dem)

plot(dem)

#dem <- project(dem, "EPSG:3035")

slope <- terrain(dem, v = "slope", unit = "degrees")
aspect <- terrain(dem, v = "aspect", unit = "degrees")

plot(slope)
plot(aspect)

points_df <- data.frame(
  x = c(-0.251484, 7.045837),
  y = c(45.094864, 43.880355)
)

pts <- vect(points_df, geom = c("x", "y"), crs = crs(dem))

values <- extract(c(slope, aspect), pts)

values
