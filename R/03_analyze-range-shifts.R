## analyze range shift simulation data
library(tidyverse)
library(viridis)
library(cowplot)
select = dplyr::select


###########################################
##               functions               ##
###########################################
## read in function that plots snapshots of ranges over time from raw data 
source("R/functions/plot_range.R")

## write function that plots a chosen set of parameters and replicates
plot_shift_params <- function(all_sims, 
                              p = c(),
                              beta = c(), 
                              d = c(), 
                              d_dist = c(), 
                              shift_rate = c(), 
                              icp = c(), 
                              K = c(), 
                              r = c(),
                              sigma = c(),
                              rep = c(), param = c("q5_y", "q95_y")) {
  # p = c()
  # beta = c()
  # d = c()
  # d_dist = c()
  # shift_rate = c()
  # icp = c()
  # K = c()
  # sigma = c()
  # rep = c()
  # r = c()
  # param = c("q5_y", "q95_y")

  if(length(p) == 0) {
    p_arg = unique(all_sims$p)
  } else {
    p_arg = p
  }
  if(length(beta) == 0) {
    beta_arg = unique(all_sims$beta)
  }else {
    beta_arg = beta
  }
  if(length(d) == 0) {
    d_arg = unique(all_sims$d)
  }else {
    d_arg = d
  }
  if(length(d_dist) == 0) {
    d_dist_arg = unique(all_sims$d_dist)
  }else {
    d_dist_arg = d_dist
  }
  if(length(shift_rate) == 0) {
    shift_rate_arg = unique(all_sims$shift_rate)
  }else {
    shift_rate_arg = shift_rate
  }
  if(length(icp) == 0) {
    icp_arg = unique(all_sims$icp)
  }else {
    icp_arg = icp
  }
  if(length(K) == 0) {
    K_arg = unique(all_sims$K)
  }else {
    K_arg = K
  }
  if(length(sigma) == 0) {
    sigma_arg = unique(all_sims$sigma)
  }else {
    sigma_arg = sigma
  }
  if(length(rep) == 0) {
    rep_arg = unique(all_sims$rep)
  }else {
    rep_arg = rep
  } 
  if(length(r) == 0) {
    r_arg = unique(all_sims$r_max)
  }else {
    r_arg = r
  }
  
  ## plot range shift parameters for specified simulations
  params <- all_sims %>%
    filter(p %in% p_arg, beta %in% beta_arg, d %in% d_arg, shift_rate %in% shift_rate_arg,
           icp %in% icp_arg, d_dist %in% d_dist_arg, K %in% K_arg, rep %in% rep_arg, 
           sigma %in% sigma_arg, r_max %in% r_arg) 
  
  ## get max time step
  n_ts = max(params$t)
  
  ## plot
 
    line = data.frame(t = 1:n_ts, Nt = c(rep(100, length.out = 500), shift_rate_arg*(1:(n_ts-500)) + 100))
    
    icp0.1_d1 = params %>%
      filter(icp == 0.1, d_dist == 1, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = "Dispersal distance: 1") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.7_d1 = params %>%
      filter(icp == 0.7, d_dist == 1, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.1_d4 = params %>%
      filter(icp == 0.1, d_dist == 4, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = "Dispersal distance: 4") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.7_d4 = params %>%
      filter(icp == 0.7, d_dist == 4, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.1_d7 = params %>%
      filter(icp == 0.1, d_dist == 7, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = "Dispersal distance: 7") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.7_d7 = params %>%
      filter(icp == 0.7, d_dist == 7, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    legend = cowplot::get_legend(icp0.1_d4)
    empty = ggplot() +
      theme_void()
    
    icp0.1_d4 <- icp0.1_d4 + theme(legend.position = "none")
    
    plot1 = plot_grid(icp0.1_d1, icp0.7_d1,
                      icp0.1_d4, icp0.7_d4,
                      icp0.1_d7, icp0.7_d7,
              nrow = 3,
              rel_widths = c(5,5))
  
    icp0.1_d1 = params %>%
      filter(icp == 0.1, d_dist == 1, sigma == 0.2) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.7_d1 = params %>%
      filter(icp == 0.7, d_dist == 1, sigma == 0.2) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.1_d4 = params %>%
      filter(icp == 0.1, d_dist == 4, sigma == 0.2) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.7_d4 = params %>%
      filter(icp == 0.7, d_dist == 4, sigma == 0.2) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.1_d7 = params %>%
      filter(icp == 0.1, d_dist == 7, sigma == 0.2) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    icp0.7_d7 = params %>%
      filter(icp == 0.7, d_dist == 7, sigma == 0.2) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             sigma = paste("Standard deviation = ", sigma),
             icp = paste("ICP = ", icp),
             p = ifelse(p == 0, "Asynchronous", "Synchronous"),
             p = factor(p, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
      filter(parameter %in% param) %>% 
      mutate(period = paste(period)) %>%
      mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
             p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
      ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
      geom_line(aes(group = group)) + 
      #geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt, group = shift_rate)) +
      theme_bw() +
      theme(legend.position = "none") +
      #geom_smooth(method = "lm", aes(group = period)) +
      scale_x_continuous(limits = c(0, 2000)) +
      scale_y_continuous(limits = c(0, 400)) +
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(icp~p)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    plot2 = plot_grid(icp0.1_d1, icp0.7_d1,
                      icp0.1_d4, icp0.7_d4,
                      icp0.1_d7, icp0.7_d7,
                      nrow = 3,
                      rel_widths = c(5,5))
  
   plot = plot_grid(empty, empty, empty, 
              plot1, plot2, legend, nrow = 2,
              rel_widths = c(5,5,0.4),
              rel_heights = c(0.3, 5, 5), 
              label_x = 0, hjust = 0, 
              labels = c("Standard deviation = 0.1", "Standard deviation = 0.2"))
  
  return(plot)
}


########################################################
##         plot range edge shifts over time           ##
########################################################
## get simulation shift data file folder names
folders = list.files("/Volumes/NIKKI2/output/asymptotic_negative/shift-data", full.names = T)

## choose desired replicates to plot range edge trajectories of:
reps = c(1:20)

## filter folders to just those replicates 
folders_reps = str_split_fixed(folders, "rep", 2)[,2] 
folders_reps = folders[which(folders_reps %in% reps)]

## get all filenames
files = list.files(folders_reps, full.names = T)

## read in and store data from relicates 
sims_reps <- c()
for(i in 1:length(files)) {
  print(paste0("Reading in simulation results for file no. ", i))
  sims_reps = rbind(sims_reps, read.csv(files[i]))
}

## make some new variables for plotting
sims_reps <- sims_reps %>%
  mutate(synchrony = ifelse(p == 0, "Asynchronous", "Synchronous"),
         synchrony = factor(synchrony, levels = c("Asynchronous", "Synchronous"), ordered = T))

## make a figure displaying difference between synchronous/asynchronous noise and different colours of noise for a single replicate
sims_reps %>%
  filter(parameter %in% c("q95_y", "q5_y"), rep==1) %>% 
  mutate(group = paste(beta, parameter)) %>%
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group), alpha = 0.9) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  theme_bw() +
  scale_x_continuous(limits = c(00, 2000)) +
  scale_y_continuous(limits = c(0, 500)) +
  labs(x = "Time (generations)", y = "Range edge position (row)", colour = "Spectral\nexponent β") +
  facet_grid(~synchrony)  +
  scale_colour_viridis(option="inferno", limits = c(-0.25, 3), direction = -1) +
  theme(panel.grid = element_blank(),
        strip.background =element_rect(fill="white")) 

## make a version with shadow that shows other replicates
plot_data = sims_reps %>%
  filter(parameter %in% c("q95_y", "q5_y")) %>% 
  mutate(group = paste(beta, parameter)) %>%
  group_by(group, t, parameter, synchrony)

example = plot_data %>%
  filter(rep == 8 & beta != 3) %>%
  rbind(filter(plot_data, rep == 9 & beta == 3))
  
data <- filter(plot_data, rep %in% c(7:17)) %>%
  filter(!(rep == 15 & beta == 3)) %>%
  filter(!(rep == 13 & beta == 3)) %>%
  filter(!(rep == 11 & beta == 2.5)) %>%
  filter(!(rep == 8 & beta == 3)) %>%
  rbind(filter(plot_data, rep == 2 & beta == 3)) %>% 
  rbind(filter(plot_data, rep == 3 & beta == 3)) %>% 
  rbind(filter(plot_data, rep == 4 & beta == 3)) %>% 
  rbind(filter(plot_data, rep == 5 & beta == 2.5)) %>% 
  group_by(group, t, parameter, synchrony) %>%
  mutate(max_across_replicates = max(measurement), 
         min_across_replicates = min(measurement)) %>%
  ungroup() 
  
fig4 = data %>%
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  scale_x_continuous(limits = c(0, 2000),  expand = c(0,0)) +
  scale_y_continuous(limits = c(60, 470), expand = c(0,0)) +
  facet_grid(~synchrony)  +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 3)) +
  geom_ribbon(inherit.aes = F, 
              aes(x = t, ymax = max_across_replicates, ymin = min_across_replicates, fill = beta,
                  group = group), alpha = 0.1) +
  scale_colour_viridis_c(option = "rocket", direction = -1, limits = c(0, 3)) +
  geom_line(data = example, 
            aes(group = group), alpha = 0.9) + 
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.background =element_rect(fill="white"))+
  labs(x = "Time (generations)", y = "Range edge position (row)", colour = "Spectral\nexponent",
       fill = "Spectral\nexponent") 
fig4

## save plot 
ggsave(fig4, path = "outputs/figures/for-paper/figure4/", filename = "figure4_sim-example.pdf", height = 3, width = 7)

## plot 10 replicates of the same colour of noise
plot_data %>%
  filter(beta == 3) %>%
  mutate(group = paste(beta, parameter, rep)) %>%
  ggplot(aes(x = t, y = measurement, group = group)) +
  scale_x_continuous(limits = c(00, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  facet_grid(~synchrony) +
  geom_ribbon(inherit.aes = F, 
              aes(x = t, ymax = max_across_replicates, ymin = min_across_replicates, 
                  group = group), alpha = 0.1) +
  geom_line(aes(group = group), alpha = 0.9) + 
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.background =element_rect(fill="white"))+
  labs(x = "Time (generations)", y = "Range edge position (row)", colour = "Spectral\nexponent β",
       fill = "Spectral\nexponent β") 

## plot contours of abundance 
sims_reps %>%
  filter(parameter %in% c("abd_q95", "abd_q5", "q95_y", "q5_y"), rep==1, beta == 3) %>% 
  mutate(group = paste(beta, parameter)) %>%
  ggplot(aes(x = t, y = measurement, colour = parameter, group = group)) +
  geom_line(aes(group = group), alpha = 0.9) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  theme_bw() +
  scale_x_continuous(limits = c(00, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Row", colour = "Spectral\nexponent β") +
  facet_grid(d~synchrony)  +
  theme(panel.grid = element_blank(),
        strip.background =element_rect(fill="white")) +
  geom_line(data = expectation, aes(x = x, y = y), inherit.aes = F, colour = "red") +
  geom_line(data = expectation, aes(x = x, y = y2), inherit.aes = F, colour = "red") 

### plot range snapshots over time 
plot_range(path = "outputs/figures/range-shift-snapshots",
           data_location = "/Volumes/NIKKI2/output_both-edges_for-gifs",
           beta = 1.5,
           p = 0,
           d = 0.1,
           r = 1,
           d_dist = 4,
           shift_rate = 0.2,
           icp = 0.7,
           K = 200,
           sigma = 0.2,
           rep = 6,
           fitness_gradient = "asymptotic_negative")

###########################################
##         measure & plots lags          ##
###########################################
## get simulation shift data file names
folders = list.files("/Volumes/NIKKI2/output/asymptotic_negative/shift-data", full.names = T)

## get all filenames
files = list.files(folders, full.names = T)

metrics_all <- c()
for(i in 1:length(files)) {
  
  ## read in the file 
  cur_sim = read.csv(files[i])
  
  ## calculate lag metrics 
  metrics = cur_sim %>%
    filter(parameter %in% c("q5_y", "q95_y"), t >= 500) %>%
    group_by(parameter) %>%
    mutate(t_500 = ifelse(t == 500, measurement, NA)) %>%
    mutate(t_500 = max(t_500, na.rm = T)) %>%
    mutate(exp_position = (t-500)*shift_rate + t_500) %>%
    filter(t != 500) %>%
    mutate(lag = measurement - exp_position, 
           mean_lag_per_sim = mean(lag), 
           sd_lag = sd(lag),
           sd_edge = sd(measurement)) %>%
    select(-t, -measurement, -exp_position, -lag) %>%
    distinct()
  
  metrics_all <- rbind(metrics_all, metrics)
  
  print(paste0("Calculating metrics for file no. ", i))
}

## add some variables for plotting 
metrics_all <- metrics_all %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, ld, d_dist, sigma, shift_rate, rep),
                          p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  mutate(d_dist = factor(d_dist),
         p = factor(p),
         beta = ifelse(p == 0, beta - 0.03, beta + 0.03)) %>% ## add offset for plotting together without overlap
  mutate(synchrony = ifelse(p == 0, "Asynchronous", "Synchronous"),
         synchrony = factor(synchrony, levels = c("Asynchronous", "Synchronous"), ordered = T))

## plot lags 
## leading edge 
le_lag = metrics_all %>%
  filter(parameter == "q95_y") %>% ## filter to just leading edge 
  group_by(beta, synchrony) %>%
  reframe(mean_lag = mean(mean_lag_per_sim),
          sd_mean_lag = sd(mean_lag_per_sim)) %>%
  ggplot(aes(x = beta, y = mean_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_lag - sd_mean_lag, ymax = mean_lag + sd_mean_lag)) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Mean leading edge\nestablishment lag (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(140, -140))

ggsave(le_lag, path = "outputs/figures/for-paper/figure5", filename = "le-lag.pdf", height = 2.5, width = 5)

## make extra panel showing means across high and low autocorrelation
le_lag_mean = metrics_all %>%
  filter(parameter == "q95_y") %>% ## filter to just leading edge 
  mutate(autocorrelation = ifelse(beta <= 1, 0.5, 0.6),
         autocorrelation = ifelse(p == 0, autocorrelation - 0.01, autocorrelation + 0.01)) %>%
  group_by(autocorrelation, synchrony) %>%
  reframe(mean_lag = mean(mean_lag_per_sim),
          sd_mean_lag = sd(mean_lag_per_sim)) %>%
  ggplot(aes(x = autocorrelation, y = mean_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_lag - sd_mean_lag, ymax = mean_lag + sd_mean_lag)) +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none") + 
  labs(x = "Temporal autocorrelation", y = "Mean leading edge\nestablishment lag (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(140, -140)) +
  scale_x_continuous(limits = c(0.4, 0.7), breaks = c(0.5, 0.6),
                     labels = c("Low temporal\nautocorrelation", "High temporal\nautocorrelation"))

ggsave(le_lag_mean, path = "outputs/figures/for-paper/figure5", filename = "le-lag_mean.pdf", height = 2.5, width = 2)

## trailing edge 
te_lag = metrics_all %>%
  filter(parameter == "q5_y") %>% ## filter to just trailing edge 
  group_by(beta, synchrony) %>%
  reframe(mean_lag = mean(mean_lag_per_sim),
          sd_mean_lag = sd(mean_lag_per_sim)) %>%
  ggplot(aes(x = beta, y = mean_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_lag - sd_mean_lag, ymax = mean_lag + sd_mean_lag)) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Mean trailing edge\nextinction lag (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(140, -140))

ggsave(te_lag, path = "outputs/figures/for-paper/figure5", filename = "te-lag.pdf", height = 2.5, width = 5)

## make extra panel showing means across high and low autocorrelation
te_lag_mean = metrics_all %>%
  filter(parameter == "q5_y") %>% ## filter to just trailing edge 
  mutate(autocorrelation = ifelse(beta <= 1, 0.5, 0.6),
         autocorrelation = ifelse(p == 0, autocorrelation - 0.01, autocorrelation + 0.01)) %>%
  group_by(autocorrelation, synchrony) %>%
  reframe(mean_lag = mean(mean_lag_per_sim),
          sd_mean_lag = sd(mean_lag_per_sim)) %>%
  ggplot(aes(x = autocorrelation, y = mean_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_lag - sd_mean_lag, ymax = mean_lag + sd_mean_lag)) +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none") + 
  labs(x = "Temporal autocorrelation", y = "Mean trailing edge\nextinction lag (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(140, -140)) +
  scale_x_continuous(limits = c(0.4, 0.7), breaks = c(0.5, 0.6),
                     labels = c("Low temporal\nautocorrelation", "High temporal\nautocorrelation"))

ggsave(te_lag_mean, path = "outputs/figures/for-paper/figure5", filename = "te-lag_mean.pdf", height = 2.5, width = 2)


## plot variability
## leading edge
le_var = metrics_all %>%
  filter(parameter == "q95_y") %>%
  group_by(beta, synchrony) %>%
  summarise(mean_sd_lag = mean(sd_lag),
            sd_among_replicates = sd(sd_lag),
            se = sd(sd_lag) / sqrt(n()),
            n = n()) %>%
  ggplot(aes(x = beta, y = mean_sd_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_sd_lag + sd_among_replicates, ymax = mean_sd_lag - sd_among_replicates)) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Avg. variation in\nleading edge position (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(0, 60), breaks = c(0, 10, 20, 30, 40, 50, 60),
                     labels = c("   0", "   10", "   20", "    35", "    40", "    50","    60"))

ggsave(le_var, path = "outputs/figures/for-paper/figure5", filename = "le-var.pdf", height = 2.5, width = 5)


## make extra panel showing means across high and low autocorrelation
le_var_mean = metrics_all %>%
  filter(parameter == "q95_y") %>% ## filter to just leading edge 
  mutate(autocorrelation = ifelse(beta <= 1, 0.5, 0.6),
         autocorrelation = ifelse(p == 0, autocorrelation - 0.01, autocorrelation + 0.01)) %>%
  group_by(autocorrelation, synchrony) %>%
  summarise(mean_sd_lag = mean(sd_lag),
            sd_among_replicates = sd(sd_lag),
            se = sd(sd_lag) / sqrt(n()),
            n = n()) %>%
  ggplot(aes(x = autocorrelation, y = mean_sd_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_sd_lag + sd_among_replicates, ymax = mean_sd_lag - sd_among_replicates)) +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none") + 
  labs(x = "Temporal autocorrelation", y = "Avg. variation in\nleading edge position (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(0, 60), breaks = c(0, 10, 20, 30, 40, 50, 60),
                     labels = c("   0", "   10", "   20", "    35", "    40", "    50","    60")) +
  scale_x_continuous(limits = c(0.4, 0.7), breaks = c(0.5, 0.6),
                     labels = c("Low temporal\nautocorrelation", "High temporal\nautocorrelation"))

ggsave(le_var_mean, path = "outputs/figures/for-paper/figure5", filename = "le-var_mean.pdf", height = 2.5, width = 2)

## trailing edge 
te_var = metrics_all %>%
  filter(parameter == "q5_y") %>%
  group_by(beta, synchrony) %>%
  summarise(mean_sd_lag = mean(sd_lag),
            sd_among_replicates = sd(sd_lag),
            se = sd(sd_lag) / sqrt(n()),
            n = n()) %>%
  ggplot(aes(x = beta, y = mean_sd_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_sd_lag + sd_among_replicates, ymax = mean_sd_lag - sd_among_replicates)) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Avg. variation in\ntrailing edge position (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(0, 60), breaks = c(0, 10, 20, 30, 40, 50, 60),
                     labels = c("   0", "   10", "   20", "    35", "    40", "    50","    60"))

ggsave(te_var, path = "outputs/figures/for-paper/figure5", filename = "te-var.pdf", height = 2.5, width = 5)

## make extra panels showing means across high and low autocorrelation
te_var_mean = metrics_all %>%
  filter(parameter == "q5_y") %>% ## filter to just trailing edge 
  mutate(autocorrelation = ifelse(beta <= 1, 0.5, 0.6),
         autocorrelation = ifelse(p == 0, autocorrelation - 0.01, autocorrelation + 0.01)) %>%
  group_by(autocorrelation, synchrony) %>%
  summarise(mean_sd_lag = mean(sd_lag),
            sd_among_replicates = sd(sd_lag),
            se = sd(sd_lag) / sqrt(n()),
            n = n()) %>%
  ggplot(aes(x = autocorrelation, y = mean_sd_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_sd_lag + sd_among_replicates, ymax = mean_sd_lag - sd_among_replicates)) +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none") + 
  labs(x = "Temporal autocorrelation", y = "Avg. variation in\ntrailing edge position (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  scale_y_continuous(limits = c(0, 60), breaks = c(0, 10, 20, 30, 40, 50, 60),
                     labels = c("   0", "   10", "   20", "    35", "    40", "    50","    60")) +
  scale_x_continuous(limits = c(0.4, 0.7), breaks = c(0.5, 0.6),
                     labels = c("Low temporal\nautocorrelation", "High temporal\nautocorrelation"))

ggsave(te_var_mean, path = "outputs/figures/for-paper/figure5", filename = "te-var_mean.pdf", height = 2.5, width = 2)

#### SCRAP
le_bootstrap = metrics_all %>%
filter(parameter == "q95_y") %>% ## filter to just leading edge 
  group_by(beta, synchrony) %>%
  reframe(
    mean_sd_lag = mean(sd_lag),
    bootstrap_means = list(replicate(
      1000,
      mean(sample(sd_lag, replace = TRUE))
    )),
    lower_ci = quantile(bootstrap_means[[1]], 0.025),
    upper_ci = quantile(bootstrap_means[[1]], 0.975)
  ) %>%
  select(-bootstrap_means) 

le_var = metrics_all %>%
  ggplot(aes(x = beta, y = mean_sd_lag, colour = synchrony)) +
  geom_hline(yintercept = 0) +
  geom_point() +
  geom_linerange(aes(ymin = mean_sd_lag - lower_ci, ymax = mean_sd_lag + upper_ci)) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Avg. variation in\nleading edge position (rows)",
       colour = "") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) 
+
  scale_y_continuous(limits = c(0, 50), breaks = c(0, 10, 20, 30, 40, 50),
                     labels = c("   0", "   10", "   20", "    35", "    40", "    50"))

#########################################################
##         plot results from sensitivity analyses      ##
#########################################################
#### PLOT RANGES OVER TIME FOR SOME REPS x PARAM COMBINATIONS
p = plot_shift_params(all_sims, p = c(0, 1), r = c(1), d = 0.1, sigma = c(0.1, 0.2), shift_rate = 0.2)

## save plot 
ggsave(p, path = "outputs/figures/", filename = "figureS1_simulations-all_asymptotic-zero.png", height = 7, width = 15)

########################################
##         no climate change          ##
########################################
################################################
##         dispersal & icp parameters         ##
################################################
