## map temporal autocorrelation and synchrony of NOAA and Berkeley Earth data
library(tidyverse)
library(raster)
  
############################################
#####  map temporal autocorrelation   ######
############################################
## read in data 
be <- readRDS("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_noise-colour.rds")
noaa <- readRDS("outputs/data-processed/temperature-data-analysis/NOAA-OISST_noise-colour.rds")

## change longitude coordinates for NOAA data so it matches BE data 
noaa$lon = ifelse(noaa$lon <= 180, noaa$lon + 180, noaa$lon - 180)

## Berkeley Earth
##################
## plot low spectral exponent measured across entire time period on a map
be %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

be %>%
  ggplot(aes(x = lon, y = lat, fill = l_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

## NOAA
##################
noaa %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

noaa %>%
  ggplot(aes(x = lon, y = lat, fill = l_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

## TOGETHER
##################
spec_exp_s <- noaa %>%
  rbind(., be) %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 3)) +
  labs(fill = "Spectral\nexponent") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")

spec_exp_l <- noaa %>%
  rbind(., be) %>%
  ggplot(aes(x = lon, y = lat, fill = l_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 3)) +
  labs(fill = "Spectral\nexponent") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")

spec_exp_s
spec_exp_l

#####################################
#####  map spatial synchrony   ######
#####################################
## read in data 
be <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor.tiff")
be_s <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor.tiff")
noaa <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_mean_pairwise_cor.tiff")
noaa_s <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_s-detrended_mean_pairwise_cor.tiff")

## turn into dataframe
be = rasterToPoints(be)
colnames(be) <- c("lon", "lat", "avg_synchrony")
be_s = rasterToPoints(be_s)
colnames(be_s) <- c("lon", "lat", "avg_s_detrended_synchrony")
noaa = rasterToPoints(noaa)
colnames(noaa) <- c("lon", "lat", "avg_synchrony")
noaa_s = rasterToPoints(noaa_s)
colnames(noaa_s) <- c("lon", "lat", "avg_s_detrended_synchrony")

## map


