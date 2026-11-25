# measure pearson correlation between Berkeley Earth temps within study areas 
library(terra)

## try method on simulated time series first
grids = list.files("/Volumes/NIKKI2/output_both-edges_no-change/asymptotic_negative/env-grids", full.names = T)
grids_short = list.files("/Volumes/NIKKI2/output_both-edges_no-change/asymptotic_negative/env-grids")

## read in one with p=1, beta=2
## read in one with p=0, beta=2
## read in one with p=0.5, beta=2

for(i in 1:length(grids)) {
  grid = rast(grids[i])
  
  ## get predicted sync and beta
  beta = str_split_fixed(grids_short[i], "_b", 3)[,3]
  beta = str_split_fixed(beta,  "_icp", 2)[,1]
  p = str_split_fixed(grids_short[i], "_rep1_p", 2)[,2]
  p = str_split_fixed(p,  "_b", 2)[,1]
  
  ## transformn into cells x time matrix
  vals <- values(grid, mat = TRUE)
  
  ## remove cells with any NA
  vals <- vals[complete.cases(vals), ]
  
  ## make dataframe from grid where rows = time, cols = cells
  ts_mat <- t(vals)
  
  # # if too many cells, subsample
  # set.seed(1)
  # n_sample <- min(1000, ncol(ts_mat))
  # ts_mat <- ts_mat[, sample(ncol(ts_mat), n_sample)]
  
  # correlation among cells
  cors <- cor(ts_mat)
  
  # mean synchrony
  mean_sync <- mean(cors[upper.tri(cors)])
  
  ## save
  if(i==1) {
    results = data.frame(p = p, beta = beta, mean_sync = mean_sync)
  }
  else {
    results = rbind(results, data.frame(p = p, beta = beta, mean_sync = mean_sync))
  }
  print(i)
}

results






## 1. crop spatially-detrended berkeley earth temperature spatial chunks by study areas 
names <- readRDS("/Volumes/NIKKI2/CMIP5-GCMs/BerkeleyEarth/BerkeleyEarth_sp_files.rds")
s_filenames <-  str_replace_all(names, "spatial_temps", 's-detrended')

## for each study area 
sa = 1
while(sa <= length(bs)) {
  sa_poly = bs[sa]
  
  #plot(sa_poly)
  
  ## loop through se detrended temps and extract 
  lat <- seq(from = 89.5, to = -89.5, length.out = 180) 
  lon <-seq(from = -179.5, to = 179.5, length.out = 360) 
  
  ## retrieve spatial chunk from nc file
  lon_index = 1
  lat_index = 1
  count = 1
  out <- vector("list", length(s_filenames))
  while(count <= length(s_filenames)) {
    
    s_open = nc_open(s_filenames[count])
    s_detrended_tas = ncvar_get(s_open, "var1_1")
    nc_close(s_open)

    ## rasterize
    r <- rast(s_detrended_tas)
    
    ext(r) <- c(lon[lon_index], lon[lon_index+59], lat[lat_index+59], lat[lat_index])
    crs(r) <- "EPSG:4326"
    
    #plot(r)
    
    ## extract data from cells overlapping polygon
    # crop/mask to polygon
    # cells whose centers fall in polygon
    cells <- cells(r[[1]], vect(sa_poly))[,2]
    
    # extract all layers for those cells
    vals <- values(r, mat = TRUE)[cells, ]
    
    ## get rid of nan ones
    vals = vals[which(!is.nan(vals[,1])),]
    
    out[[count]] <- vals
    
    if (count %in% c(6, 12)) {
      lat_index <- lat_index + 60
      lon_index <- 1
    }
    else {
      lon_index <- lon_index + 60
    }
    
    ## move to next spatial chunk 
    count = count + 1
    
  }
  
  
 
  
}




## 2. calculate parwise pearson corr between each time series
## correlation <- cor(data$x, data$y, method = 'pearson')

## 3. summarize: 
## mean, extremes


## try: measuring using Kendall's w? read fred guichard paper about synchrony package 
## test on grid of autocorrelated time series generated with different levels of synchrony (1 and 0?)

## but for sure that any measure of synchrony will be confounded by study area size? larger study areas cature places further away and hence have lower synchrony 


## to do: 
## backup presentation draft 
## push to github 