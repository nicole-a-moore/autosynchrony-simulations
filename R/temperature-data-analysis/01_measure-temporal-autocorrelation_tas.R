### preparing data and analyzing temporal autocorrelation of berkeley earth historical observations of air temperature 
library(tidyverse)
library(ncdf4)
library(easyNCDF)
library(raster)
library(broom)
library(foreach)
library(doParallel)

## detect cores
starts <- rep(100, 40)
fx <- function(nstart) kmeans(Boston, 4, nstart=nstart)
numCores <- detectCores()
numCores

registerDoParallel(numCores)  # use multicore, set to the number of our cores


#################################################
###                 filenames                  ## 
#################################################
path = "/Volumes/NIKKI2/BerkeleyEarth/"

filenames <- c("Complete_TAVG_Daily_LatLong1_1880.nc",
               "Complete_TAVG_Daily_LatLong1_1890.nc",
               "Complete_TAVG_Daily_LatLong1_1900.nc",
               "Complete_TAVG_Daily_LatLong1_1910.nc",
               "Complete_TAVG_Daily_LatLong1_1920.nc",
               "Complete_TAVG_Daily_LatLong1_1930.nc",
               "Complete_TAVG_Daily_LatLong1_1940.nc",
               "Complete_TAVG_Daily_LatLong1_1950.nc",
               "Complete_TAVG_Daily_LatLong1_1960.nc",
               "Complete_TAVG_Daily_LatLong1_1970.nc",
               "Complete_TAVG_Daily_LatLong1_1980.nc",
               "Complete_TAVG_Daily_LatLong1_1990.nc",
               "Complete_TAVG_Daily_LatLong1_2000.nc",
               "Complete_TAVG_Daily_LatLong1_2010.nc",
               "Complete_TAVG_Daily_LatLong1_2020.nc")

#################################################
###            resample observations           ## 
#################################################
r <- raster(ymx = 90, ymn = -90, xmn = 0, xmx = 360, res = 1) 
names_tas <- c()
i=1
while (i < length(filenames)+1) {
  # open file, get time variable
  file = paste(path, filenames[i], sep = "")
  nc <- nc_open(file)
  year <- ncvar_get(nc, "year")
  month <- ncvar_get(nc, "month")
  day <- ncvar_get(nc, "day")
  nc_close(nc)

  time <- paste(year, month, day, sep = "/")
  
  ## rasterize tas:
  tas <- stack(file, varname="temperature")
  clim <- stack(file, varname="climatology")

  extent(tas) <- c(0, 360, -90, 90)
  extent(clim) <- c(0, 360, -90, 90)

  if (any(str_detect(time, "2/29"))) {
    ly_days <- which(str_detect(time, "2/29"))
    ly_days <- ly_days[!ly_days %in% which(str_detect(time, "12/29"))]
    tas <- tas[[-ly_days]]
    time <- time[-ly_days]
  }
  
  ## add climatology to anomaly
  tas <- tas + clim

  #####      STANDARDIZE TO 1X1 DEGREE GRID   #####
  ## raster object of desired resolution/extent
  rtas <- resample(tas, r, method = 'bilinear',
                     filename = paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/resampled_tas_",
                                      filenames[i], sep = ""), overwrite = T)
  names_tas <- append(names_tas, paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/resampled_tas_", filenames[i], 
                                       sep = ""))
  
  
  print(paste0("Done file number: ", i), stdout())
  i = i+1
}

saveRDS(names_tas, "/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/tas_filenames.rds")


## get paths and filenames 
files_tas <- readRDS("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/tas_filenames.rds")

## make date vector
## first date: 1880/1/1
## last date: 2022/07/31
dates <- paste(rep(seq(1880, 2022), each = 365), ".", rep(seq(1:365), 141), sep = "")
dates <- dates[1:which(dates == "2022.212")]

first_date = which(dates == "1982.1")
last_date = which(dates == "2022.1")

dates_new = dates[first_date:last_date]

reorganize_GCM(filenames = files_tas)

## detrend and make spatial chunks 
reorganize_GCM <- function(filenames) {

  #####       REORGANIZE INTO SPATIAL CHUNKS      #####
  ## to detrend and perform sliding spectral analysis, need the whole time series for each location at once
  ## to satisfy this requirement while avoiding memory exhaustion, reorganize data
  ## go from time chunks spanning all of space to spatial chunks spanning all of time
  ## break into 8 x 60 degree lat x 60 degree lon chunks with data from 1850-2100
  lon_index = 0
  lat_index = 90
  count = 1
  sp_files <- c()
  while (count <= 18) {
    ## get lat and lon bounds to extract in between:
    lon_bound1 <- lon_index 
    lon_bound2 <- lon_index + 60
    lat_bound1 <- lat_index
    lat_bound2 <- lat_index - 60
    
    ## loop through resampled GCM files, extracting data within spatial chunk and appending 
    file = 1
    while (file < length(filenames)+1) {
      temps <- stack(filenames[file])
      
      ## crop to new extent within bounds of spatial chunk
      extent <- extent(lon_bound1, lon_bound2, lat_bound2, lat_bound1)
      cropped <- crop(temps, extent)
      
      ## add cropped raster to rest from the GCM:
      if(file == 1) {
        spatial_temps <- cropped
      }
      else {
        spatial_temps <- stack(spatial_temps, cropped)
      }
      ## estimating time left
      print(paste0("file: ", file))
      file = file + 1
    }
    
    ## turn into an array:
    temps_df <- as.array(spatial_temps)  
    
    ## crop to just desired date range
    temps_df = temps_df[,,first_date:last_date]
  
    ## loop through cells in spatial chunk, removing outliers and interpolating missing vals in time series
    l_detrended_temps <- s_detrended_temps <- temps_df
    x = 1 ## longitude
    while (x < ncol(temps_df) + 1) {
      y = 1 ## latitude
      while (y < nrow(temps_df)+1) {
        ## get local time series 
        local_ts <- data.frame(time = 1:(length(temps_df[1,1,])), 
                               temp = temps_df[y,x,])
        
        # ggplot(local_ts, aes(x = time, y = temp)) + geom_line() +
        #   geom_smooth(method = "lm")
        
        if (!length(which(is.na(local_ts$temp))) == nrow(local_ts)) {
          #####     REMOVING OUTLIERS    #####  
          ## temperature remove values > 60C (333.15K)
          local_ts$temp[which(local_ts$temp > 60)] <- NA
          
          ##### CHECK IF MORE THAN 10% MISSING #####
          if(!length(which(is.na(local_ts$temp))) > length(dates_new)*0.1) {
            #####     LINEARLY AND SEASONALLY DETREND TIME SERIES IN EACH RASTER CELL    #####
            ## create empty objects
            local_ts$md <- str_split_fixed(dates_new, "\\.", n=2)[,2]
            
            ts_df <- local_ts %>%
              group_by(md) %>%
              do(mutate(., temp_profile = mean(.$temp, na.rm=TRUE))) %>% ## compute temp climatology for each day of year
              ungroup() %>%
              mutate(s_detrended_temp = temp - temp_profile) %>% ## create column representing seasonally detrended
              arrange(., time)
            
            ## run linear regression for grid cell
            l_output <- lm(ts_df, formula = temp ~ time)
            s_output <- lm(ts_df, formula = s_detrended_temp ~ time)
            
            ## extract residuals and add to detrended temps objects:
            na_indecies <- which(is.na(local_ts$temp))
            na_indecies <- data.frame(num = local_ts$time) %>%
              mutate(is_na = ifelse(num %in% na_indecies, TRUE, FALSE))
            
            not_na <- filter(na_indecies, !is_na)
            not_na$l_temps <- l_output$residuals
            not_na$s_temps <- s_output$residuals
            
            detrended <- left_join(na_indecies, not_na, by = c("num", "is_na"))
            s_detrended = detrended$s_temps
            l_detrended = detrended$l_temps
            og_temps = local_ts$temp
            
            #####  INTERPOLATING MISSING TEMPS   #####
            ## interpolate if temps are missing
            if(length(which(is.na(s_detrended))) != 0 & length(which(is.na(s_detrended)))!= length(s_detrended)) {
              l_detrended <- imputeTS::na_kalman(l_detrended, smooth = TRUE, model = "StructTS")
              s_detrended <- imputeTS::na_kalman(s_detrended, smooth = TRUE, model = "StructTS")
              og_temps <- imputeTS::na_kalman(og_temps, smooth = TRUE, model = "StructTS")
              
              ## if first values are missing, get rid of poorly interpolated temps
              if(first(which(is.na(detrended$s_temps))) == 1) {
                l_detrended[first(which(is.na(detrended$s_temps))):(first(which(!is.na(detrended$s_temps)))-1)] = NA
                s_detrended[first(which(is.na(detrended$s_temps))):(first(which(!is.na(detrended$s_temps)))-1)] = NA
                og_temps[first(which(is.na(local_ts$temp))):(first(which(!is.na(local_ts$temp)))-1)] = NA
                
              }
            }
            
            ## save time series 
            temps_df[y,x,] <- og_temps
            l_detrended_temps[y,x,] <- l_detrended
            s_detrended_temps[y,x,] <- s_detrended 
          }
          else {
            ## save time series 
            temps_df[y,x,] <- rep(NA, length(dates_new))
            l_detrended_temps[y,x,] <- rep(NA, length(dates_new))
            s_detrended_temps[y,x,] <- rep(NA, length(dates_new))
          }
          
          print(paste("Done detrending and interpolating x ", x,  " y ", y, " of chunk #", count, sep = ""))
        }
        y = y + 1
      }
      x = x + 1
    }
    
    ## save:
    sp_files[count] <- paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_spatial_temps_lon-", lon_bound1,"-", lon_bound2,
                             "_lat-", lat_bound1, "-", lat_bound2, ".nc", sep = "")
    ArrayToNc(temps_df, file_path = paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_spatial_temps_lon-", lon_bound1,"-", lon_bound2,
                                          "_lat-", lat_bound1, "-", lat_bound2,".nc", sep = ""))
    ArrayToNc(l_detrended_temps, file_path = paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_l-detrended_lon-", lon_bound1,"-", lon_bound2,
                                                   "_lat-", lat_bound1, "-", lat_bound2,".nc", sep = ""))
    ArrayToNc(s_detrended_temps, file_path = paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_s-detrended_lon-", lon_bound1,"-", lon_bound2,
                                                   "_lat-", lat_bound1, "-", lat_bound2,".nc", sep = ""))
  
    ## advance lat and lon indecies to move to next spatial chunk
    if (count %in% c(6, 12)) {
      lat_index <- lat_index - 60
      lon_index <- 0
    }
    else {
      lon_index <- lon_index + 60
    }
    
    ## move to next spatial chunk 
    count = count + 1
  }
  
  saveRDS(sp_files, paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_sp_files.rds", sep = ""))
  ## returns list of spatial chunk filenames 
  return(sp_files)
}



## calculate spectral exponent after getting rid of sea in tas
sp_files_tas <- readRDS("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_sp_files.rds")

##############################################
#####              FUNCTIONS:           ######
##############################################
## function that creates a parabolic window for a given series
## uses Eke 2000, Eq. 6: W(j) = 1 - (2j/(N+1) - 1)^2 for j = 1,...,N
parabolic_window <- function(series, N) {
  j = c(1:N)
  W = c()
  for (i in j) {
    W[i] = 1 - ((2*j[i])/(N+1) - 1)^2
  }
  #plot(W)
  return(W)
}

## function that bridge detrends a windowed series
## calculates line connecting the first and last points of the series
## then subtracts that line from data 
bridge_detrender <- function(windowed_series, N) {
  ## regress to get equation of line:
  data <- data.frame(x = c(1, N), y = windowed_series[c(1,N)])
  eq = lm(y ~ x, data = data) 
  coeffs = eq$coeff
  #plot(windowed_series)
  #abline(a = windowed_series[1], b = coeffs[2])
  
  ## subtract the line from the data
  df <- data.frame(x = 1:N)
  predictions <- predict(eq, df)
  windowed_series = windowed_series - predictions
  #plot(windowed_series) 
  
  return(windowed_series)
}

## function to calculate spectral exponent over a time series window using periodogram
spectral_exponent_calculator_PSD <- function(ts_window, l) {
  # Fourier transform the time series window: 
  dft <- fft(ts_window)/l
  amp <- sqrt(Im(dft[-1])^2 + Re(dft[-1])^2) ## get rid of first term (represents DC component - y axis shift)
  amp <- amp[1:(l/2)]	## remove second half of amplitudes (negative half)
  freq <- 1:(l/2)/l ## sampling frequency = period(1 day, 2 days, 3 days.... L/2 days) / length of time series 
  
  ## create periodogram data by squaring amplitude of FFT output
  spectral <- data.frame(freq = freq, power = amp^2)
  
  # plot spectrum:
  # gg = spectral %>%
  #   filter(freq < 1/8*max(spectral$freq)) %>%
  #   ggplot(aes(x = freq, y = power)) + geom_line() +
  #   scale_y_log10() + scale_x_log10() + geom_smooth(method = "lm")

  ## get estimate of spectral exponent over time series window:
  ## fit slope to low freqeuncies
  model_output_low <- spectral %>%
    filter(freq < 1/8*max(spectral$freq)) %>%
    lm(., formula = log10(power) ~ log10(freq)) %>%
    tidy(.) %>%
    filter(term == "log10(freq)")
  
  ## fit slope to high frequencies
  model_output_high <- spectral %>%
    filter(freq >= 1/8*max(spectral$freq)) %>%
    lm(., formula = log10(power) ~ log10(freq)) %>%
    tidy(.) %>%
    filter(term == "log10(freq)")
  
  ## fit slope for species with generation times < 1year
  model_output_all <- spectral %>%
    lm(., formula = log10(power) ~ log10(freq)) %>%
    tidy(.) %>%
    filter(term == "log10(freq)")
  
  return(list(-model_output_low$estimate, -model_output_high$estimate, -model_output_all$estimate))
}

## function to calculate spectral exponent over a time series window using average wavelet coefficient method
spectral_exponent_calculator_AWC <- function(ts_window, N) {
  ## a. compute wavelet transform
  wavelets <- biwavelet::wt(data.frame(time = 1:N, val = ts_window), do.sig = F)
  
  ## b. calculate arithmetic mean with respect to the translation coefficient (b)
  data <- data.frame(avg_wavelet_coeff = rowMeans(sqrt(wavelets$power)), period = wavelets$period)
  
  # # plot average coefficients versus period on a log–log plot
  # ggplot(data = data, aes(x = period, y = avg_wavelet_coeff)) +
  #   geom_point() +
  #   scale_x_log10() + scale_y_log10() +
  #   theme_light() +
  #   labs(x = "Period", y = "Average wavelet coefficient")
  
  ## c. calculate beta by calculating slope 
  lm <- lm(log(avg_wavelet_coeff) ~ log(period), 
           data = data)
  ## slope equal to H + 1/2
  b = 2*(as.numeric(lm$coefficients[2]) - 1/2) + 1
  
  return(b)
}
## function to calculate spectral exponent over a time series within sliding windows of varying widths (from 5-10 years) with a time step of one year 
## takes as input:
##      - a detrended time series
##      - its latitude and longitude vectors 
## returns a list containing: 
##      - matrix of change in spectral exponents using each window width
##      - data frame of spectral exponents within each sliding window across all locations and for all window widths 

calculate_spectral_exponent <- function(names) {

  l_filenames <- str_replace_all(names, "spatial_temps", 'l-detrended')
  s_filenames <-  str_replace_all(names, "spatial_temps", 's-detrended')
  
  lat <- seq(from = 89.5, to = -89.5, length.out = 180) 
  lon <-seq(from = 0.5, to = 359.5, length.out = 360) 
  
  lon_index = 0
  lat_index = 0
  count = 1
  while(count < length(l_filenames)+1) {
    
    ## retrieve spatial chunk from nc file
    l_open = nc_open(l_filenames[count])
    l_detrended_tas = ncvar_get(l_open, "var1_1")
    nc_close(l_open)
    
    s_open = nc_open(s_filenames[count])
    s_detrended_tas = ncvar_get(s_open, "var1_1")
    nc_close(s_open)
    
    spec_exp_list <- list()
    x = 1 ## longitude
    while (x < ncol(l_detrended_tas)+1) {
      y = 1 ## latitude
      
      ## parallelize:
      spec_exp_list[[x]] <- foreach(y=1:60, combine=rbind)  %dopar% {
        l_local_ts <- l_detrended_tas[y,x,] ## get the local detrended time series
        s_local_ts <- s_detrended_tas[y,x,]
        
        ## if no time series, skip to next latitude
        if(length(which(is.na(l_local_ts))) == length(l_local_ts)) {
          data.frame("s_exp_PSD_low_all" = NA, 
                     "s_exp_PSD_high_all" = NA, 
                     "s_exp_PSD_all_all" = NA,
                     "l_exp_PSD_low_all" = NA,
                     "l_exp_PSD_high_all" = NA,
                     "l_exp_PSD_all_all" = NA,
                     "lat" = NA,
                     "lon" = NA)
        }
        else {
          local_ts <- data.frame(time = 1:length(l_local_ts), ## add integer time 
                                 l_temp = l_local_ts,
                                 s_temp = s_local_ts,
                                 date = dates_new) %>% ## add a date column
            mutate(year = str_split_fixed(.$date, 
                                          pattern = "\\.", n = 2)[,1]) %>% ## add a year column
            group_by(year) ## group by year
          
          #########################################
          ##     CALCULATE SPECTRAL EXPONENT     ##
          #########################################
          ## calculate spectral exponent across all years
          ## get length of non-NA values
          L = length(which(!is.na(local_ts$l_temp)))
          first = first(which(!is.na(local_ts$l_temp)))

          ## preprocess the time series:
          ## a. subtracting mean
          ts_s_all <- local_ts$s_temp[first:nrow(local_ts)] - mean(local_ts$s_temp[first:nrow(local_ts)])
          ts_l_all <- local_ts$l_temp[first:nrow(local_ts)] - mean(local_ts$l_temp[first:nrow(local_ts)])
     
          ## b. windowing - multiply by a parabolic window
          window_s <- parabolic_window(series = ts_s_all, N = L)
          window_l <- parabolic_window(series = ts_l_all, N = L)
          ts_s_all <- ts_s_all*window_s
          ts_l_all <- ts_l_all*window_l
      
          ## c. bridge detrending (endmatching)
          ## ie. subtracting from the data the line connecting the first and last points of the series
          ts_s_all <- bridge_detrender(windowed_series = ts_s_all, N = L)
          ts_l_all <- bridge_detrender(windowed_series = ts_l_all, N = L)
       
          ## calculate spectral exponent in window using PSD and AWC methods
          s_exp_PSD_all <- spectral_exponent_calculator_PSD(ts_s_all, l = L)
          l_exp_PSD_all <- spectral_exponent_calculator_PSD(ts_l_all, l = L)
      
          s_exp_PSD_low_all <- s_exp_PSD_all[[1]]
          s_exp_PSD_high_all <- s_exp_PSD_all[[2]]
          s_exp_PSD_all_all <- s_exp_PSD_all[[3]]
          
          l_exp_PSD_low_all <- l_exp_PSD_all[[1]]
          l_exp_PSD_high_all <- l_exp_PSD_all[[2]]
          l_exp_PSD_all_all <- l_exp_PSD_all[[3]]
        
          ## create data frame to save values 
          spectral_exponent_df <- data.frame("s_exp_PSD_low_all" = s_exp_PSD_low_all, 
                                                   "s_exp_PSD_high_all" = s_exp_PSD_high_all, 
                                                   "s_exp_PSD_all_all" = s_exp_PSD_all_all,
                                                   "l_exp_PSD_low_all" = l_exp_PSD_low_all,
                                                   "l_exp_PSD_high_all" = l_exp_PSD_high_all,
                                                   "l_exp_PSD_all_all" = l_exp_PSD_all_all,
                                                   "lat" = lat[y + lat_index],
                                                   "lon" = lon[x + lon_index])
          spectral_exponent_df
        }
      }
      ## get rid of NA rows:
      temp <- do.call("rbind", spec_exp_list[[x]])
      spec_exp_list[[x]] = temp[rowSums(is.na(temp)) != ncol(temp), ]
      
      print(paste("Calculating spectral exponent for lon = ", lon[x + lon_index], sep = ""))
      
      x = x + 1
    }
   
    ## bind rows in list into data frame
    spec_exp_df <- data.frame(do.call(rbind, spec_exp_list), stringsAsFactors = FALSE)
    
    ## convert numbers to numeric
    spec_exp_df[,c(1:8)] <- sapply(spec_exp_df[,c(1:8)], as.numeric)
    
    ## add filename to list:
    if(count == 1) {
      se_filenames <- paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_spec-exp_long-", 
                            lon_index,"-", lon_index + 60, "_lat-",
                            90-lat_index,"-", 90-lat_index-60,
                            ".csv", sep = "")
    }
    else {
      se_filenames <- append(se_filenames,
                             paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/BerkeleyEarth_spec-exp_long-", 
                                   lon_index,"-", lon_index + 60,"_lat-",
                                   90-lat_index,"-", 90-lat_index-60,  
                                   ".csv", sep = ""))
    }
    
    ## save spectral exponent for this chunk:
    write.csv(spec_exp_df, se_filenames[count], row.names = FALSE)
    
    ## advance lat and long indecies to move to next chunk
    if (count == 6) {
      lat_index <- lat_index + 60
      lon_index <- 0
    }
    else if (count == 12) {
      lat_index <- lat_index + 60
      lon_index <- 0
    }
    else {
      lon_index <- lon_index + 60
    }
    
    spec_exp_df <- c()
    
    count = count + 1
  }
  
  saveRDS(se_filenames, paste("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/se_filenames.rds", sep = ""))
  
  return(se_filenames)
}

se_filenames_tas <- readRDS("/Volumes/NIKKI2/temperature-data-analysis/BerkeleyEarth/se_filenames.rds")



######################################################################################################################
#####    make data frame that has lat, lon, first ts noise colour, whole ts noise colour, and change in colour  ######
######################################################################################################################
se_filenames = se_filenames_tas
file = 1
while (file <= length(se_filenames)) {
  
  if(file.exists(se_filenames[[file]])) {
    if(file == 1){
      data <- read.csv(se_filenames[[file]]) %>%
        select(lat, lon, 
               l_exp_PSD_high_all, l_exp_PSD_low_all, l_exp_PSD_all_all,
               s_exp_PSD_high_all, s_exp_PSD_low_all, s_exp_PSD_all_all) %>%
        unique() 
    }
    else {
      data <- read.csv(se_filenames[[file]]) %>%
        select(lat, lon, 
               l_exp_PSD_high_all, l_exp_PSD_low_all, l_exp_PSD_all_all,
               s_exp_PSD_high_all, s_exp_PSD_low_all, s_exp_PSD_all_all) %>%
        unique() %>%
        rbind(., data)
    }
  }
  
  file = file + 1
}

saveRDS(data, "outputs/data-processed/temperature-data-analysis/BerkeleyEarth_noise-colour.rds")
