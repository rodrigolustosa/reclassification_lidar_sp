# ---------------------------------------------------------------------------- #
# Name         : Reclassification of LiDAR data from Sao Paulo
# Description  : Empirically reclassify LiDAR data from 2020 of the Municipality
#                of Sao Paulo (Nuvem de pontos MDS 2020)
# Developed by : Rodrigo Lustosa
# Writing date : 21 May 2026 16:50 (GMT CEST)
# ---------------------------------------------------------------------------- #

# initialization ----------------------------------------------------------

# packages
library(lidR)
library(tidyverse)
library(terra)
library(data.table)

# directory and file names
proj_name  <- "vila_mariana"
dir_data   <- "dados/geosampa/2020"
dir_mds    <- "MDS"
# dir_mdt    <- "MDT"
dir_output <- "products"
# file_name <- "3316-222/MDS_3316-222_1000.laz" # sul oeste
# file_name <- "3316-231/MDS_3316-231_1000.laz" # sul leste
# file_name <- "3314-454/MDS_3314-454_1000.laz" # norte oeste
# file_name <- "3314-463/MDS_3314-463_1000.laz" # norte leste



# functions ---------------------------------------------------------------

most_frequent <- function(x, na.rm = FALSE) {
  if (na.rm) x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}



# read data ---------------------------------------------------------------

# read MDS
dir_path <- file.path(dir_data, proj_name, dir_mds)
files_names <- list.files(dir_path,pattern = ".laz")
n <- length(files_names)
las_tiles <- vector("list", n)
# ctg <- readLAScatalog(file.path(dir_path,files_names))
for (i in 1:n) {
  path <- file.path(dir_path,files_names[i])
  las_tiles[[i]] <- readLAS(path)
}



# computations ------------------------------------------------------------

# merge tiles
las <- las_tiles[[1]]
# agora <- now()
for (i in 2:n) {
  las <- rbind(las,las_tiles[[i]])
}
# remove duplicated pixels
las@data <- unique(las@data, by = c("X", "Y", "Z"))
las <- las_update(las) # update header
# now() - agora

# validation
# las_check(las)

# NDVI
ndvi <- (las$NIR - las$R)/(las$NIR + las$R)
las <- add_attribute(las, ndvi, "ndvi")

# las without topography
las_norm <- normalize_height(las, algorithm = tin())



# buildings and vegetation height -----------------------------------------

# new normalized las object for changes in classification
las_norm_2 <- las_norm
# las_norm_2$Classification <- las_norm$Classification

## improve buildings classification ----

### Reclassification #01 ----

# points with ndvi > 0.3 are vegetation (exceptions usually will be reclassified as buildings)
las_norm_2$Classification[las_norm_2$ndvi > 0.3 & las_norm_2$Z >=  1 & las_norm_2$Z < 10] <- 3L
las_norm_2$Classification[las_norm_2$ndvi > 0.3 & las_norm_2$Z >= 10 & las_norm_2$Z < 20] <- 4L
las_norm_2$Classification[las_norm_2$ndvi > 0.3 & las_norm_2$Z >= 20                    ] <- 5L
# plot(las_norm_2, color = "Classification", axis = T)
# plot(filter_poi(las_norm_2,las_norm_2$ndvi > 0), color = "Classification",axis = T)

### Reclassification #02 ----

# every point above 40m is a building
las_norm_2$Classification[las_norm_2$Z >= 40] <- 6L
# plot(las_norm_2, color = "Classification", axis = T)

### Reclassification #03 ----

# compute maximum ndvi in a radius of 5m (only for pixels above 13m)
ndvi_max_prov <- point_metrics(las_norm_2[las_norm_2$Z > 13 - 5], ~max(ndvi), r = 5)
ndvi_max_5m <- las_norm_2$Classification*0
ndvi_max_5m[las_norm_2$Z > 13 - 5] <- ndvi_max_prov$V1
# ndvi_max_prov <- point_metrics(las_norm_2[!(las_norm_2$Classification %in% c(2,8))], ~max(ndvi), r = 5)
# ndvi_max_5m <- las_norm_2$Classification*0
# ndvi_max_5m[!(las_norm_2$Classification %in% c(2,8))] <- ndvi_max_prov$V1
las_norm_2 <- add_attribute(las_norm_2, ndvi_max_5m, "ndvi_max_5m")

# every point above 13m and with no point with ndvi greater than 0.08 within 5m is a building
# Z > 13 to avoid ground, cars and cables
las_norm_2$Classification[las_norm_2$Z > 13 & las_norm_2$ndvi_max_5m < 0.08] <- 6L
# plot(filter_poi(las_norm_2,las_norm_2$Z > 13 & ndvi_max_5m < 0.08),
#      color = "Classification", axis = T, legend = T)
# plot(filter_poi(las_norm_2,las_norm_2$Z > 13 & ndvi_max_5m < 0.08),
#      color = "ndvi_max_5m", axis = T, legend = T)
# plot(las_norm_2, color = "Classification", axis = T)

# every point above 25m and every point within 5m with ndvi less than 0.3 is a building
las_norm_2$Classification[las_norm_2$Z > 25 & las_norm_2$ndvi_max_5m < 0.3] <- 6L
# plot(filter_poi(las_norm_2,las_norm_2$Z > 25 & ndvi_max_5m < 0.3),
#      color = "Classification", axis = T, legend = T)
# plot(las_norm_2, color = "Classification", axis = T)

# every point above 28m and every point within 5m with ndvi less than 0.35 is a building
las_norm_2$Classification[las_norm_2$Z > 28 & las_norm_2$ndvi_max_5m < 0.35] <- 6L
# plot(filter_poi(las_norm_2,las_norm_2$Z > 28 & ndvi_max_5m < 0.35),
#      color = "Classification", axis = T, legend = T)
# plot(las_norm_2, color = "Classification", axis = T)

### Reclassification #04 ----

# detect points bellow or above buildings (margin of 0.5m in horizontal)
las_norm_2_flat <- las_norm_2
las_norm_2_flat$Z <- las_norm_2_flat$Z*0
las_norm_2_flat <- add_attribute(las_norm_2_flat, las_norm_2_flat$Classification == 6, "buildings")
buildings_prop <- point_metrics(las_norm_2_flat, ~max(buildings), r = 0.5)
# las_norm_2 <- add_attribute(las_norm_2, buildings_prop$V1,"buildings_prop")
# plot(las_norm_2, color = "buildings_prop",axis = T, legend = T) 

# detect max building height (margin of 0.5m in horizontal)
Z_buildings <- las_norm_2$Z*(las_norm_2$Classification == 6)
las_norm_2_flat <- add_attribute(las_norm_2_flat, Z_buildings, "Z_buildings")
# las_norm_2_flat <- add_attribute(las_norm_2_flat, las_norm_2_flat$Classification == 6, "Z_building")
buildings_height <- point_metrics(las_norm_2_flat, ~max(Z_buildings), r = 0.5)

# # mean ndvi in 2m
# ndvi_med_2m <- point_metrics(las_norm_2, ~mean(ndvi), r = 2)$V1
# las_norm_2 <- add_attribute(las_norm_2, ndvi_med_2m, "ndvi_med_2m")

# # points above or bellow buildings are buildings
# las_norm_2$Classification <- las_norm_2_flat$Classification
# las_norm_2$Classification[buildings_prop$V1 == 1] <- 6L

# points above or bellow buildings and with ndvi < 0 are buildings
las_norm_2$Classification[buildings_prop$V1 == 1 & las_norm_2$ndvi < 0 & las_norm_2$Z >= 0.5] <- 6L
# plot(las_norm_2, color = "Classification", axis = T)
# plot(filter_poi(las_norm_2,las_norm_2$Classification != 6), color = "Classification", axis = T)

# points bellow buildings are buildings
las_norm_2$Classification[buildings_prop$V1 == 1 & las_norm_2$Z <= buildings_height$V1 & las_norm_2$Z >= 0.5] <- 6L
# plot(las_norm_2, color = "Classification", axis = T)
# plot(filter_poi(las_norm_2,las_norm_2$Classification != 6), color = "Classification", axis = T)

## improve vegetation classification ----

las_trees <- las_norm_2[las_norm_2$Classification %in% 3:5]

### stats ----

# max ndvi in 5m
ndvi_max_5m <- point_metrics(las_trees, ~max(ndvi), r = 5)$V1
las_trees <- add_attribute(las_trees, ndvi_max_5m, "ndvi_max_5m")
# plot(las_trees, color = "ndvi_max_5m",axis = T, legend = T)
# # mean ndvi in 2m
# ndvi_med_2m <- point_metrics(las_trees, ~mean(ndvi), r = 2)$V1
# las_trees <- add_attribute(las_trees, ndvi_med_2m, "ndvi_med_2m")
# mean distance of nearest points
# las_trees <- knn_distance(las_trees, k =  3,name = "distance_k_03")
las_trees <- knn_distance(las_trees, k = 50,name = "distance_k_50")

# # cluster min and max Z
# las_trees_minZ <- point_metrics(las_trees, ~min(Z), r = 5)
# las_trees <- add_attribute(las_trees, las_trees_minZ$V1, "cluster_min_Z")
# las_trees_minZ3 <- point_metrics(las_trees, ~min(cluster_min_Z), r = 5)
# las_trees <- add_attribute(las_trees, las_trees_minZ3$V1, "cluster_min_Z_2")
# metrics for object height
minZ_1m <- point_metrics(las_trees, ~min(Z), r = 1)
las_trees <- add_attribute(las_trees, minZ_1m$V1, "minZ_1m")
maxZ_1m <- point_metrics(las_trees, ~max(Z), r = 1)
las_trees <- add_attribute(las_trees, maxZ_1m$V1, "maxZ_1m")
# minZ_1m_2 <- point_metrics(las_trees, ~min(minZ_1m), r = 1)
# las_trees <- add_attribute(las_trees, minZ_1m_2$V1, "minZ_1m")
# maxZ_1m_2 <- point_metrics(las_trees, ~max(maxZ_1m), r = 1)
# las_trees <- add_attribute(las_trees, maxZ_1m_2$V1, "maxZ_1m")
# cluster_height_index <- las_trees$minZ_1m/(las_trees$maxZ_1m - las_trees$minZ_1m)
cluster_height_index <- 1/(las_trees$maxZ_1m - las_trees$minZ_1m)
las_trees <- add_attribute(las_trees, cluster_height_index, "cluster_height_index")

### Reclassification #01 ----
# remove floating pixels, electric cables and similar with cluster height

las_trees$Classification[las_trees$cluster_height_index > 3] <- 1L
# plot(las_trees, color = "Classification",axis = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5), color = "Classification", axis = T)
# plot(las_trees, color = "cluster_height_index",axis = T, legend = T)
# plot(filter_poi(las_trees,las_trees$cluster_height_index > 3),color = "ndvi", axis = T, legend = T)
# plot(filter_poi(las_trees,las_trees$cluster_height_index < 3), color = "ndvi", axis = T, legend = T)

las_trees$Classification[las_trees$cluster_height_index > 1 & las_trees$ndvi_max_5m < 0.05] <- 1L
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5), color = "ndvi_max_5m", axis = T, legend = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5 & !(las_trees$ndvi_max_5m < 0.05 &
#                   las_trees$cluster_height_index > 1)), color = "ndvi_max_5m", axis = T, legend = T)

las_trees$Classification[las_trees$ndvi_max_5m < -0.02] <- 1L
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5), color = "ndvi_max_5m", axis = T, legend = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5 & las_trees$ndvi_max_5m > -0.02), 
#      color = "ndvi_max_5m", axis = T, legend = T)

### Reclassification #02 ----
# remove floating pixels, electric cables and similar with points distance

las_trees$Classification[las_trees$distance_k_50 > 2] <- 1L
# plot(las_trees, color = "Classification",axis = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5), color = "distance_k_50", axis = T, legend = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5 & las_trees$distance_k_50 < 2), 
#      color = "distance_k_50", axis = T, legend = T)

las_trees$Classification[las_trees$distance_k_50 > 1.5 & las_trees$ndvi < 0.27] <- 1L
# plot(las_trees, color = "Classification",axis = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5), color = "distance_k_50", axis = T, legend = T)
# plot(filter_poi(las_trees,las_trees$Classification %in% 3:5 & 
#                   !(las_trees$distance_k_50 > 1.5 & las_trees$ndvi < 0.27)),
#      color = "distance_k_50", axis = T, legend = T)

## add provisory data to main data ----

las_norm_2$Classification[las_norm_2$Classification %in% 3:5] <- las_trees$Classification
las$Classification <- las_norm_2$Classification
# plot(las       , color = "Classification",axis = T)
# plot(las_norm  , color = "Classification",axis = T)
# plot(las_norm_2, color = "Classification",axis = T)
# plot(filter_poi(las_norm_2,las_norm_2$Classification != 1), color = "Classification",axis = T)

# clear RAM
gc()



# build rasters -----------------------------------------------------------

## main rasters ----

# Digital Elevation Model
# dem <- rasterize_terrain(las, res = 1, algorithm = tin()) # Triangulated interpolation (good general choice)
dem <- rasterize_terrain(las, res = 1, algorithm = knnidw()) # smoother, interpolated surface
# dem <- rasterize_terrain(las, res = 1, algorithm = kriging()) # more advanced, slower

# Digital Surface Model
# dsm <- rasterize_canopy(las, res = 1, algorithm = p2r()) # point-to-raster (simple and fast)
dsm <- rasterize_canopy(las, res = 1, algorithm = pitfree()) # better for forests (reduces canopy “holes”)

# Canopy Height Model
chm <- rasterize_canopy(las_norm, res = 1, algorithm = pitfree())
# chm <- dsm - dem
# chm_trees <- rasterize_canopy(las_trees_d3, res = 1)

# bands
# agora <- now()
multispectral <- pixel_metrics(las, ~list(
  R = round(mean(R)),
  G = round(mean(G)),
  B = round(mean(B)),
  NIR = round(mean(NIR))
), res = 1)
# now() - agora

# total number of pixels
n_ras <- pixel_metrics(las, ~list(n = length(Z)), res = 1)

# predominant class
class_ras <- pixel_metrics(las, ~list(
  Classification = most_frequent(Classification)
  # Classification = max(Classification)
), res = 1)

# NDVI
ndvi_ras <- pixel_metrics(las, ~list(ndvi = mean(ndvi)), res = 1)

gc()

## buildings rasters ----

# filter data
las_norm_2_build <- filter_poi(las_norm_2,las_norm_2$Classification == 6)

# Canopy Height Model
chm_build <- rasterize_canopy(las_norm_2_build, res = 1)

# chm_trees <- rasterize_canopy(las_trees_d3, res = 1)

## vegetation rasters ----

# filter data
las_norm_2_veg   <- filter_poi(las_norm_2,las_norm_2$Classification %in% 3:5)

# Canopy Height Model
chm_veg <- rasterize_canopy(las_norm_2_veg, res = 1)

# # trees position
# ttops <- locate_trees(las_norm_2_veg, lmf(ws = 15, shape = "circular",hmin = 5))
# # plot(chm_veg)
# # plot(ttops, add = T, pch = 16, cex = .5, color = "black")

# # trees IDs for lidar data
# las_norm_2_veg <- segment_trees(las_norm_2_veg, dalponte2016(chm = chm_veg,treetops = ttops,max_cr = 15))
# plot(las_norm_2_veg, color = "treeID")

# NDVI
ndvi_veg_ras <- pixel_metrics(las_norm_2_veg, ~list(ndvi = mean(ndvi)), res = 1)



# save files --------------------------------------------------------------

dir_path_output <- file.path(dir_data, proj_name, dir_output)

path <- file.path(dir_path_output,"DEM.tif")
writeRaster(dem, path, overwrite = TRUE)

path <- file.path(dir_path_output,"DSM.tif")
writeRaster(dsm, path, overwrite = TRUE)

path <- file.path(dir_path_output,"CHM.tif")
writeRaster(chm, path, overwrite = TRUE)

path <- file.path(dir_path_output,"multispectral.tif")
writeRaster(multispectral, path, overwrite = TRUE)

path <- file.path(dir_path_output,"ndvi.tif")
writeRaster(ndvi_ras, path, overwrite = TRUE)

path <- file.path(dir_path_output,"las_classification.tif")
writeRaster(class_ras, path, overwrite = TRUE)


path <- file.path(dir_path_output,"vegetation_height.tif")
writeRaster(chm_veg, path, overwrite = TRUE)

path <- file.path(dir_path_output,"building_height.tif")
writeRaster(chm_build, path, overwrite = TRUE)

path <- file.path(dir_path_output,"vegetation_ndvi.tif")
writeRaster(ndvi_veg_ras, path, overwrite = TRUE)



# other -------------------------------------------------------------------

# Classification legend
# 0 = never classified
# 1 = unclassified
# 2 = ground
# 3–5 = vegetation (low <10m / medium <20m / high >20m)
# 6 = buildings
# 8 = ground? but more chaotic
# 9 = water

# ---------------------------------------------------------------------------- #