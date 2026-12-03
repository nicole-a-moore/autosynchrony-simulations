## measure spatial synchrony of air surface temperatures
library(tidyverse)
library(raster)
library(terra)

#################################################
###          air surface temperature          ###
#################################################
## read in air surface temperature tile file names 
files_tas <-  readRDS("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_sp_files.rds")
s_filenames <-  str_replace_all(files_tas, "spatial_temps", 's-detrended')

lat <- seq(from = 89.5, to = -89.5, length.out = 180) 
lon <-seq(from = 0.5, to = 359.5, length.out = 360) 

## read in and mosaic the files 
lon_index = 0
lat_index = 0
file = 1 
while(file <= length(files_tas)) {
  
  ## read in the file
  cur = stack(files_tas[file])
  
  ## transpose
  cur = flip(t(cur), direction = "x")
  
  ## set x and y coordinates 
  extent(cur) = extent(
    min(lon[(lon_index+1):(lon_index+60)]) - 0.5,
    max(lon[(lon_index+1):(lon_index+60)]) + 0.5,
    min(lat[(lat_index+1):(lat_index+60)]) - 0.5,
    max(lat[(lat_index+1):(lat_index+60)]) + 0.5
  )
  
  ## mosaic
  if(file == 1) {
    all_mosaic = cur
  } 
  else {
    all_mosaic = mosaic(all_mosaic, cur, fun = mean)
  }
  
  ## advance lat and long indecies to move to next chunk
  if (file == 6) {
    lat_index <- lat_index + 60
    lon_index <- 0
  }
  else if (file == 12) {
    lat_index <- lat_index + 60
    lon_index <- 0
  }
  else {
    lon_index <- lon_index + 60
  }
  
  file = file + 1
  
  print(paste0("On file number: ", file))
}

## save raster
writeRaster(
  all_mosaic,
  filename = "/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_temperature-mosaic.grd",
  format = "raster",
  overwrite = TRUE
)

rm(list = c("all_mosaic"))

## read in and mosaic the seasonally-detrended files 
lon_index = 0
lat_index = 0
file = 1 
while(file <= length(s_filenames)) {
  
  ## read in the file
  cur = stack(s_filenames[file])
  
  ## transpose
  cur = flip(t(cur), direction = "x")
  
  ## set x and y coordinates 
  extent(cur) = extent(
    min(lon[(lon_index+1):(lon_index+60)]) - 0.5,
    max(lon[(lon_index+1):(lon_index+60)]) + 0.5,
    min(lat[(lat_index+1):(lat_index+60)]) - 0.5,
    max(lat[(lat_index+1):(lat_index+60)]) + 0.5
  )
  
  ## mosaic
  if(file == 1) {
    all_mosaic_s = cur
  } 
  else {
    all_mosaic_s = mosaic(all_mosaic_s, cur, fun = mean)
  }
  
  ## advance lat and long indecies to move to next chunk
  if (file == 6) {
    lat_index <- lat_index + 60
    lon_index <- 0
  }
  else if (file == 12) {
    lat_index <- lat_index + 60
    lon_index <- 0
  }
  else {
    lon_index <- lon_index + 60
  }
  
  file = file + 1
  
  print(paste0("On file number: ", file))
}

## save raster
writeRaster(
  all_mosaic_s,
  filename = "/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended-temperature-mosaic.grd",
  format = "raster",
  overwrite = TRUE
)

rm(list = c("all_mosaic_s"))

## function to resample resolution of mosaic 
resample_resolution <- function(rasterstack, filename, resolutions) {
  for (res in resolutions) {
    ## create global template
    template <- raster(
      xmn = 0, xmx = 360,
      ymn = -90, ymx = 90,
      resolution = res,
      crs = crs(all_mosaic)
    )
    
    ## resample all temperature layers
    all_mosaic_res <- resample(
      all_mosaic,
      template,
      method = "bilinear"
    )
    
    ## save output
    writeRaster(
      all_mosaic_res,
      filename = str_replace_all(filename, ".grd", paste0("-", res, "deg.grd")),
      overwrite = TRUE
    )
    
    print(all_mosaic_res)
  }
}
## resolutions to generate
resolutions <- c(2, 3)

## resample the temperatures to 2 degree x 2 degree grid, then 3 degree x 3 degree grid 
all_mosaic <- brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_temperature-mosaic.grd")
resample_resolution(rasterstack = all_mosaic, 
                    filename = "/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_temperature-mosaic.grd",
                    res = resolutions)
rm(list = c("all_mosaic", "all_mosaic_res"))

all_mosaic_s <- brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended-temperature-mosaic.grd")
resample_resolution(rasterstack = all_mosaic, 
                    filename = "/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended-temperature-mosaic.grd",
                    res = resolutions)
rm(list = c("all_mosaic_s", "all_mosaic_res"))

## function to calculate pairwise pearson correlations 
calculate_pairwise_pearson <- function(rasterstack, filename) {
  ## calculate average pairwise pearson correlations within 9 cell neighbourhoods
  ## convert raster to matrix
  ## rows = cells, columns = time steps
  vals <- getValues(rasterstack)
  
  ## get raster dimensions
  nr <- nrow(rasterstack)
  nc <- ncol(rasterstack)
  
  ## initialize output matrix
  cor_mosaic <- matrix(
    NA_real_,
    nrow = nr * nc,
    ncol = 8
  )
  
  ## neighbouring cell offsets
  neighbours <- list(
    c(-1, -1), c(-1, 0), c(-1, 1),
    c(0, -1),            c(0, 1),
    c(1, -1),  c(1, 0),  c(1, 1)
  )
  
  ## calculate correlations
  for (i in 1:nr) {
    for (j in 1:nc) {
      
      ## correct focal cell index
      cell <- cellFromRowCol(rasterstack, i, j)
      
      focal <- vals[cell, ]
      
      if (all(is.na(focal))) next
      
      for (k in seq_along(neighbours)) {
        
        ni <- i + neighbours[[k]][1]
        nj <- j + neighbours[[k]][2]
        
        ## check boundaries
        if (ni < 1 || ni > nr || nj < 1 || nj > nc) next
        
        ## correct neighbouring cell index
        neighbour_cell <- cellFromRowCol(rasterstack, ni, nj)
        
        neighbour <- vals[neighbour_cell, ]
        
        ## calculate Pearson correlation
        valid <- complete.cases(focal, neighbour)
        
        if (sum(valid) >= 3) {
          cor_mosaic[cell, k] <- cor(
            focal[valid],
            neighbour[valid],
            method = "pearson"
          )
        }
      }
    }
  }
  
  ## calculate mean correlation across neighbours
  mean_cor <- rowMeans(cor_mosaic, na.rm = TRUE)
  
  mean_cor[is.nan(mean_cor)] <- NA
  
  ## convert to raster
  cor_raster <- raster(rasterstack, layer = 1)
  values(cor_raster) <- mean_cor
  
  ## save results
  writeRaster(
    cor_raster,
    filename = filename,
    overwrite = TRUE
  )
  
  return(cor_raster)
}

## call function on normal and seasonally-detrended temperature mosaics
all_mosaic = brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_temperature-mosaic.grd")
cor_raster = calculate_pairwise_pearson(rasterstack = all_mosaic, 
                                        filename = "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor.tiff")
rm(list = c("all_mosaic"))

all_mosaic_s = brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended-temperature-mosaic.grd")
cor_raster_s = calculate_pairwise_pearson(rasterstack = all_mosaic_s, 
                                        filename = "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor.tiff")
rm(list = c("all_mosaic_s"))

plot(cor_raster)
plot(cor_raster_s)

## 2 degree resolution 
all_mosaic = brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_temperature-mosaic-2deg.grd")
cor_raster = calculate_pairwise_pearson(rasterstack = all_mosaic, 
                                        filename = "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor_2deg.tiff")
rm(list = c("all_mosaic"))

all_mosaic_s = brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended-temperature-mosaic-2deg.grd")
cor_raster_s = calculate_pairwise_pearson(rasterstack = all_mosaic_s, 
                                          filename = "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor_2deg.tiff")
rm(list = c("all_mosaic_s"))

plot(cor_raster)
plot(cor_raster_s)

## 3 degree resolution
all_mosaic = brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_temperature-mosaic-3deg.grd")
cor_raster = calculate_pairwise_pearson(rasterstack = all_mosaic, 
                                        filename = "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor_3deg.tiff")
rm(list = c("all_mosaic"))

all_mosaic_s = brick("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended-temperature-mosaic-3deg.grd")
cor_raster_s = calculate_pairwise_pearson(rasterstack = all_mosaic_s, 
                                          filename = "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor_3deg.tiff")
rm(list = c("all_mosaic_s"))

## compare across scales
cor = raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor.tiff")
cor2 = raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor_2deg.tiff")
cor3 = raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor_3deg.tiff")

plot(cor)
plot(cor2)
plot(cor3)

