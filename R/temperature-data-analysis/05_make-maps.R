## map temporal autocorrelation and synchrony of NOAA and Berkeley Earth data
library(tidyverse)
library(raster)
library(grDevices)
library(scales)

###########################################################
#####  map places with expected trailing edge lags   ######
###########################################################
## i.e., high asynchrony & high autocorrelation

## read in temporal autocorrelation data 
## use seasonally-detrended version 
be_se <- readRDS("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_noise-colour.rds")
noaa_se <- readRDS("outputs/data-processed/temperature-data-analysis/NOAA-OISST_noise-colour.rds")

## change longitude coordinates for NOAA data so it matches BE data 
noaa_se$lon = ifelse(noaa_se$lon <= 180, noaa_se$lon + 180, noaa_se$lon - 180)

## read in spatial synchrony data 
## use 1 deg x 1 deg, non-detrended map to start
be_pc <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor.tiff")
noaa_pc <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_mean_pairwise_cor.tiff")

## turn into dataframe
be_pc = as.data.frame(rasterToPoints(be_pc))
colnames(be_pc) <- c("lon", "lat", "avg_synchrony")
noaa_pc = as.data.frame(rasterToPoints(noaa_pc))
colnames(noaa_pc) <- c("lon", "lat", "avg_synchrony")

## normalize values between 0-1 using min-max scaling 
be_se$spec_exp_scaled = (be_se$s_exp_PSD_low_all - min(be_se$s_exp_PSD_low_all))/(max(be_se$s_exp_PSD_low_all) - min(be_se$s_exp_PSD_low_all))
noaa_se$spec_exp_scaled = (noaa_se$s_exp_PSD_low_all - min(noaa_se$s_exp_PSD_low_all))/(max(noaa_se$s_exp_PSD_low_all) - min(noaa_se$s_exp_PSD_low_all))
be_pc$avg_synchrony_scaled = (be_pc$avg_synchrony - min(be_pc$avg_synchrony))/(max(be_pc$avg_synchrony) - min(be_pc$avg_synchrony))
noaa_pc$avg_synchrony_scaled = (noaa_pc$avg_synchrony - min(noaa_pc$avg_synchrony))/(max(noaa_pc$avg_synchrony) - min(noaa_pc$avg_synchrony))

## plot autocorrelation
noaa_se %>%
  rbind(., be_se) %>%
  ggplot(aes(x = lon, y = lat, fill = spec_exp_scaled)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 1)) +
  labs(fill = "Temporal autocorrelation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude") +
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

pal_auto <- colorRampPalette(c("#F6D7C3", "#E58B78", "#B2182B"))(100)

noaa_se %>%
  rbind(., be_se) %>%
  ggplot(aes(x = lon, y = lat, fill = s_exp_PSD_low_all)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_gradientn(colours = pal_auto, limits = c(0, 3)) +
  labs(fill = "Spectral \nexponent") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude") +
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

## plot synchrony
noaa_pc %>%
  rbind(., be_pc) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_synchrony_scaled)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako",  limits = c(0,1)) +
  labs(fill = "Spatial synchrony") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude") +
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

pal_syn <- colorRampPalette(c("#F6D7C3", "#C5C9D8", "#8CBAD5"))(100)

noaa_pc %>%
  rbind(., be_pc) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_gradientn(colours = pal_syn) +
  labs(fill = "Spatial synchrony") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude") +
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))


## combine them both in a bivariate map
## join data into one dataframe
be_se <- be_se %>% 
  filter(!paste(lat, lon) %in% paste(noaa_se$lat, noaa_se$lon))
df1 <- rbind(be_se, noaa_se)
be_pc <- be_pc %>% 
  filter(!paste(lat, lon) %in% paste(noaa_pc$lat, noaa_pc$lon))
df2 <- rbind(be_pc, noaa_pc)

df <- left_join(df1, df2, by = c("lat", "lon"))

# pal <- matrix(c(
#   "#4986C1", "#435787", "#3E2949",   # low syn
#   "#8AA1C7", "#806A8B", "#78314B",  # medium syn
#   "#CABED0", "#BD7C90", "#AE3B4F" # high syn
# ), nrow = 3, byrow = TRUE)

pal <- matrix(c(
  ## low spatial synchrony
  "#F6D7C3", "#E58B78", "#B2182B",
  ## medium spatial synchrony
  "#C5C9D8", "#9A829F", "#674A78",
  ## high spatial synchrony
  "#8CBAD5", "#4D83B5", "#243B6B"
), nrow = 3, byrow = TRUE)

bivar_col <- function(x, y) {
  ## interpolate horizontally across each row
  row_cols <- lapply(1:3, function(i) {
    ramp <- grDevices::colorRamp(pal[i, ], space = "Lab")
    rgb_vals <- ramp(x)
    
    grDevices::rgb(
      rgb_vals[, 1],
      rgb_vals[, 2],
      rgb_vals[, 3],
      maxColorValue = 255
    )
  })
  
  ## interpolate vertically between the three rows
  vapply(seq_along(x), function(i) {
    
    ramp <- grDevices::colorRamp(
      vapply(row_cols, `[`, character(1), i),
      space = "Lab"
    )
    
    col <- ramp(y[i])
    
    grDevices::rgb(
      col[1], col[2], col[3],
      maxColorValue = 255
    )
    
  }, character(1))
}

x = df$spec_exp_scaled
y = df$avg_synchrony_scaled

## generate colours
df$colour <- bivar_col(x, y)

## plot
map = df %>%
  ggplot(aes(x = lon, y = lat, fill = colour)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_identity() +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude") +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

## make a legend 
legend_df <- expand.grid(
  spec_exp = seq(0, 1, length.out = 200),
  syn = seq(0, 1, length.out = 200)
)

legend_df$colour <- bivar_col(
  legend_df$spec_exp,
  legend_df$syn
)

legend <- legend_df %>%
  ggplot(aes(spec_exp, syn, fill = colour)) +
  geom_raster() +
  scale_fill_identity() +
  labs(
    x = "Temporal autocorrelation",
    y = "Spatial synchrony"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank(), 
        axis.text = element_blank()) +
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0)) 

ggsave(map, path = "outputs/figures/for-paper/figure5",
       filename = "map_for_fig5.png", height = 3.5, width = 6)
ggsave(legend, path = "outputs/figures/for-paper/figure5",
       filename = "legend_for_fig5.png", height = 2, width = 2)


############################################
#####  map temporal autocorrelation   ######
############################################
## read in data 
be <- readRDS("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_noise-colour.rds")
noaa <- readRDS("outputs/data-processed/temperature-data-analysis/NOAA-OISST_noise-colour.rds")

## change longitude coordinates for NOAA data so it matches BE data 
noaa$lon = ifelse(noaa$lon <= 180, noaa$lon + 180, noaa$lon - 180)

## PLOT TOGETHER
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
  labs(y = "Latitude", x = "Longitude") +
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))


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
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

spec_exp_s
spec_exp_l

ggsave(spec_exp_l, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_tempautocorr_l-detrended.png", height = 3.5, width = 6)
ggsave(spec_exp_s, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_tempautocorr_s-detrended.png", height = 3.5, width = 6)

#####################################
#####  map spatial synchrony   ######
#####################################
## read in data 
be <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor.tiff")
be_s <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor.tiff")
noaa <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_mean_pairwise_cor.tiff")
noaa_s <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_s-detrended_mean_pairwise_cor.tiff")

## turn into dataframe
be = as.data.frame(rasterToPoints(be))
colnames(be) <- c("lon", "lat", "avg_synchrony")
be_s = as.data.frame(rasterToPoints(be_s))
colnames(be_s) <- c("lon", "lat", "avg_s_detrended_synchrony")
noaa = as.data.frame(rasterToPoints(noaa))
colnames(noaa) <- c("lon", "lat", "avg_synchrony")
noaa_s = as.data.frame(rasterToPoints(noaa_s))
colnames(noaa_s) <- c("lon", "lat", "avg_s_detrended_synchrony")

## PLOT TOGETHER
##################
syn_s <- noaa_s %>%
  rbind(., be_s) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_s_detrended_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako", limits = c(0, 1)) +
  labs(fill = "Avg. local\ncross-correlation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

syn <- noaa %>%
  rbind(., be) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako",  limits = c(0, 1)) +
  labs(fill = "Avg. local\ncross-correlation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

syn_s
syn

ggsave(syn, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_synchrony_nondetrended.png", height = 3.5, width = 6)
ggsave(syn_s, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_synchrony_s-detrended.png", height = 3.5, width = 6)

## now at 2 degree resolution 
## read in data 
be <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor_2deg.tiff")
be_s <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor_2deg.tiff")
noaa <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_mean_pairwise_cor_2deg.tiff")
noaa_s <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_s-detrended_mean_pairwise_cor_2deg.tiff")

## turn into dataframe
be = as.data.frame(rasterToPoints(be))
colnames(be) <- c("lon", "lat", "avg_synchrony")
be_s = as.data.frame(rasterToPoints(be_s))
colnames(be_s) <- c("lon", "lat", "avg_s_detrended_synchrony")
noaa = as.data.frame(rasterToPoints(noaa))
colnames(noaa) <- c("lon", "lat", "avg_synchrony")
noaa_s = as.data.frame(rasterToPoints(noaa_s))
colnames(noaa_s) <- c("lon", "lat", "avg_s_detrended_synchrony")

## PLOT TOGETHER
##################
syn_s <- noaa_s %>%
  rbind(., be_s) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_s_detrended_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako", limits = c(0, 1)) +
  labs(fill = "Avg. local\ncross-correlation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

syn <- noaa %>%
  rbind(., be) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako",  limits = c(0, 1)) +
  labs(fill = "Avg. local\ncross-correlation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

syn_s
syn

ggsave(syn, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_synchrony_nondetrended_2deg.png", height = 3.5, width = 6)
ggsave(syn_s, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_synchrony_s-detrended_2deg.png", height = 3.5, width = 6)


## now at 3 degree resolution 
## read in data 
be <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_mean_pairwise_cor_3deg.tiff")
be_s <- raster("outputs/data-processed/temperature-data-analysis/BerkeleyEarth_s-detrended_mean_pairwise_cor_3deg.tiff")
noaa <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_mean_pairwise_cor_3deg.tiff")
noaa_s <- raster("outputs/data-processed/temperature-data-analysis/NOAA-OISST_s-detrended_mean_pairwise_cor_3deg.tiff")

## turn into dataframe
be = as.data.frame(rasterToPoints(be))
colnames(be) <- c("lon", "lat", "avg_synchrony")
be_s = as.data.frame(rasterToPoints(be_s))
colnames(be_s) <- c("lon", "lat", "avg_s_detrended_synchrony")
noaa = as.data.frame(rasterToPoints(noaa))
colnames(noaa) <- c("lon", "lat", "avg_synchrony")
noaa_s = as.data.frame(rasterToPoints(noaa_s))
colnames(noaa_s) <- c("lon", "lat", "avg_s_detrended_synchrony")

## PLOT TOGETHER
##################
syn_s <- noaa_s %>%
  rbind(., be_s) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_s_detrended_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako", limits = c(0, 1)) +
  labs(fill = "Avg. local\ncross-correlation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

syn <- noaa %>%
  rbind(., be) %>%
  ggplot(aes(x = lon, y = lat, fill = avg_synchrony)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_viridis_c(option = "mako",  limits = c(0, 1)) +
  labs(fill = "Avg. local\ncross-correlation") +
  theme(panel.background = element_rect(fill = "grey50", colour = "grey85"), 
        panel.grid = element_blank()) +
  scale_x_continuous(expand = c(0,0), breaks = c(0, 60, 120, 180, 240, 300, 360), 
                     labels = c("-180°", "-120°", "-60°", "0°", "60°", "120°", "180°")) +
  scale_y_continuous(expand = c(0,0), breaks = c(-90, -60, -30, 0, 30, 60, 90), 
                     labels = c("-90°", "-60°", "-30°", "0°", "30°", "60°", "90°")) +
  labs(y = "Latitude", x = "Longitude")+
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key = element_rect(fill = "transparent", colour = NA))

syn_s
syn

ggsave(syn, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_synchrony_nondetrended_3deg.png", height = 3.5, width = 6)
ggsave(syn_s, path = "outputs/figures/for-paper/supplementary-figures",
       filename = "map_synchrony_s-detrended_3deg.png", height = 3.5, width = 6)

