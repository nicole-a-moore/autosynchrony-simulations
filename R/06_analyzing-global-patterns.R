## script to measure temporal autocorrelation and spatial synchrony of historical air and sea surface temperatures


## Berkeley Earth and NOAA-OISST data:
## from 1982/01/01 - 2022/01/01

## things to think about:
## - i think we need to analyze them both over the same time frame, since otherwise spectral exponent will represent something different (it will be regressed across a different set of frequencies)
## - to measure spatial sychrony, will need to measure cross correlation of cells within neighbourhood at each time point and then take an average across time 
## - will need to vary cell size (or neighbourhood size?)

##############################
## TEMPORAL AUTOCORRELATION ##
##############################
noaa <- readRDS("outputs/data-processed/temperature-data-analysis/NOAA_noise-colour.rds")
be <- readRDS("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_noise-colour.rds")

noaa
be

noaa %>%
  ggplot(., aes(x = lon, y = lat, fill = estimate)) +
  geom_raster() +
  coord_fixed() +
  theme_void() +
  facet_wrap(~gcm) +
  scale_fill_gradient2(low = "#7A81CD", high = "#FF5C7A", mid = "#FFFFFF",
                       midpoint = 0, limits = c(-0.04, 0.04), na.value = "grey") +
  labs(fill = "Change in\nspectral exponent") +
  theme(panel.background = element_rect(fill = "#ECECEC", colour = "#ECECEC"))


##############################
##     SPATIAL SYNCHRONY    ##
##############################