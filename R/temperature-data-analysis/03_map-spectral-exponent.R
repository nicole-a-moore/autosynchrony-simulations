## map spectral exponent of NOAA and Berkeley Earth data
library(tidyverse)

## read in data 
be <- readRDS("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_noise-colour.rds")
noaa <- readRDS("outputs/data-processed/temperature-data-analysis/NOAA-OISST_noise-colour.rds")

## change longitude coordinates for NOAA data so it matches BE data 
noaa$lon = ifelse(noaa$lon <= 180, noaa$lon + 180, noaa$lon - 180)
  
##################################
#####    probably garbage   ######
##################################
## Berkeley Earth
##################
## plot low spectral exponent measured across entire time period on a map
be %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_all_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

be %>%
  ggplot(aes(x = lon, y = lat, fill = l_exp_PSD_all_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

## NOAA
##################
noaa %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_all_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

noaa %>%
  ggplot(aes(x = lon, y = lat, fill = l_exp_PSD_all_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

## TOGETHER
##################
noaa %>%
  rbind(., be) %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_all_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  labs(fill = "Spectral exponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

