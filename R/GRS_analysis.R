### bioshifts analysis 
## forget sdms for a second, and let's do a simple analysis to have something to present 

## q: can mismatch between isotherm shift velocity and range shift rate be explained by temporal autocorrelation and spatial synchrony? 
## measure: mean temporal autocorrelation of temperature across the spp specific study area
## measure: mean degree of pairwise cross correlation in temperature between cell and 8 neighbours
## measure: shift rate - isotherm shift velocity? 

## start with just trailing edge since effect seems to be bigger
## filter based on climate expectation (expect contraction)
## is there greater mismatch when temporal autocorrelation is high and asynchrony is high? 

library(tidyverse)
library(sf)
#devtools::install_github("Bioshifts/BioShiftR", force = T)
# install.packages("devtools")
library(BioShiftR)

## read in bioshifts 
#download_polygons(type = "SP", polygon_folder = "data-raw/bioshiftsv3")
#download_polygons(type = "SA", polygon_folder = "data-raw/bioshiftsv3")

## get all shift observations with species-specific polygons 
bs = get_shifts() %>% add_polygons(type = "SP", polygon_folder = "data-raw/bioshiftsv3")

colnames(bs)

## get list of data without sp specific velocities
empty = bs[which(st_is_empty(bs)),]

## add climate velocity
bs <- bs %>% add_cv(type = "SP")

## get rid of ones which have empty geometries 
bs = bs[which(!st_is_empty(bs)),]

## filter to terrestrial, latitudinal, trailing edge shifts 
bs <- bs %>%
  filter(eco == "Ter", param == "TE", type == "LAT")

## filter to ones where contraction is expected 
bs <- filter(bs, cv_temp_mean >= 0)

## how many different study areas? 
length(unique(paste0(bs$article_id, bs$poly_id)))
## 25 - okay not so bad 

## how much variation in climate velocity?
hist(bs$cv_temp_mean)
## and range shifts?
hist(bs$calc_rate)

## get rid of ones that are more than 1sd from mean in wrong direction
bs <- filter(bs, calc_rate >= (mean(bs$calc_rate) - sd(bs$calc_rate)))

## calculate difference between isotherm shift and shift rate
hist(bs$cv_temp_mean - bs$calc_rate)

## + = contracting faster than expected 
## - = contracting slower than expected


## next: measure autocorrelation across study areas 

## read in data on spectral exponent of air temperature
beta <- readRDS("outputs/data-processed/BerkeleyEarth_noise-colour.rds")

## fix longitude values
beta$lon = beta$lon - 180

## plot low spectral exponent measured across entire time period on a map
sub = beta %>%
  select(lon, lat, s_spec_exp_PSD_all) %>%
  unique()

beta %>%
  ggplot(aes(x = lon, y = lat, fill = s_spec_exp_PSD_all)) +
  geom_raster() +
  coord_fixed() +
  #scale_fill_gradient2(high = "red", low = "lightgray", na.value = "white", limits = c(-0.25, 3)) +
  scale_fill_viridis(option="inferno", limits = c(-0.25, 3), direction = -1) +
  labs(fill = "Spectral\nexponent") +
  theme(panel.background = element_rect(fill = "white", colour = "white"), 
        panel.grid = element_blank())

## rasterize 
beta_r = rast(sub)
plot(beta_r)

bs = vect(bs)

i = 1
while(i <= length(bs)) {
  ## intersect map with species-specific study polygons
  extraction = terra::extract(beta_r, bs[i])
  
  ## calculate mean beta, 5th and 95th percentiles
  mean = mean(extraction$s_spec_exp_PSD_all, na.rm = T)
  p95 = quantile(extraction$s_spec_exp_PSD_all, 0.95, na.rm = T)
  p5 = quantile(extraction$s_spec_exp_PSD_all, 0.05, na.rm = T)
  
  ## save 
  bs$beta_mean[i] = mean
  bs$beta_p95[i] = p95
  bs$beta_p5[i] = p5
  bs$beta_ncells = nrow(extraction)
  print(i)
  i = i + 1
}


## take a look
hist(bs$beta_mean)

## plot 
bs %>%
  as.data.frame() %>%
  ggplot(aes(y = calc_rate, x = beta_mean)) +
  geom_point() +
  geom_smooth(method = "lm")




