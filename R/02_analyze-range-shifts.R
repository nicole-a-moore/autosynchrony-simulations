## analyze range shift simulation data
library(tidyverse)
library(cowplot)
select = dplyr::select


###########################################
##               functions               ##
###########################################
calculate_shift_params <- function(simulation) {
  
  ## for each time step, calculate: 
  ## LEADING EDGE
  ## - y position of furthest occupied cell 
  ## - mean y position of furthest 10 occupied cells 
  ## - 95% of occupancy
  ## TRAILING EDGE
  ## - y position of furthest occupied cell  
  ## - mean y position of furthest 10 occupied cells 
  ## - 5% of occupancy
  ## CENTROID
  ## - mean y value occupancy
  ## - abuncance weighted mean y value of occupancy
  
  params = simulation %>%
    filter(Nt != 0) %>%
    group_by(t) %>%
    summarize(max_y = max(y), 
              q95_y = quantile(y, c(0.95)),
              min_y = min(y),
              q5_y = quantile(y, c(0.05)),
              abd_centroid = weighted.mean(y, Nt),
              mean_y = mean(y)) 
  
  params2 = simulation %>%
    filter(Nt != 0) %>% 
    group_by(t) %>%
    arrange(-y) %>%
    slice(1:10) %>%
    summarize(mean_max_y = mean(y))
  
  params3 = simulation %>%
    filter(Nt != 0) %>% 
    group_by(t) %>%
    arrange(y) %>%
    slice(1:10) %>%
    summarize(mean_min_y = mean(y))
  
  mid_occ_lat = simulation[which(simulation$Nt != 0),]
  mid_occ_lat = mean(mid_occ_lat$y, na.rm = TRUE)
  
  params <- left_join(params, params2, by = "t") %>% left_join(., params3, by = "t") 
  
  ## add back info about simulation:
  info = simulation %>%
    select(p, beta, shift_rate) %>%
    unique() 
  
  params$p = info$p
  params$beta = info$beta
  params$shift_rate = info$shift_rate
  
  ## gather different parameters 
  params <- params %>%
    gather(key = "parameter", value = "measurement", c("max_y", "min_y", "mean_y", "q95_y", "q5_y",
                                                     "mean_max_y", "mean_min_y", "abd_centroid")) 

  ## if there is data past the shifting period
  if(max(params$t) > 500) {
    
    rates <- params %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      filter(period == "shifting") %>% 
      group_by(parameter) %>%
      do(broom::tidy(lm(measurement ~ t, data = .), conf.int = TRUE)) %>%
      filter(term == "t") %>%
      rename(shift_rate_estimate = estimate) %>%
      ungroup() %>%
      select(-term)
    
    params = left_join(params, rates, by = c("parameter"))
    
    
    return(params)
  }
  else {
    params$shift_rate_estimate = params$std.error = params$statistic = params$p.value = NA
    params$conf.low = params$conf.high = NA  
  }
  
  return(params)
}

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
    
    p1_d1 = params %>%
      filter(p ==1, d_dist == 1, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      facet_grid(p~d~icp)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p0_d1 = params %>%
      filter(p ==0, d_dist == 1, sigma == 0.1) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 1") +
      facet_grid(p~d~icp)  +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p1_d4 = params %>%
      filter(p ==1, d_dist == 4, sigma == 0.1) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(p~d~icp) +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p0_d4 = params %>%
      filter(p ==0, d_dist == 4,  sigma == 0.1) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 4") +
      facet_grid(p~d~icp)  +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p1_d7 = params %>%
      filter(p ==1, d_dist == 7,  sigma == 0.1) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      facet_grid(p~d~icp) +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p0_d7 = params %>%
      filter(p ==0, d_dist == 7,  sigma == 0.1) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 7") +
      facet_grid(p~d~icp)  +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2) +
      theme(panel.grid = element_blank())
    
    legend = cowplot::get_legend(p1_d4)
    empty = ggplot() +
      theme_void()
    
    p1_d4 <- p1_d4 + theme(legend.position = "none")
    
    plot1 = plot_grid(p0_d1, p1_d1,
              p0_d4, p1_d4,
              p0_d7, p1_d7,
              nrow = 3,
              rel_widths = c(5,5))
  
    p1_d1 = params %>%
      filter(p ==0, d_dist == 1, sigma == 0.1) %>% 
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      facet_grid(p~d~icp)+
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p0_d1 = params %>%
      filter(p ==0, d_dist == 1, sigma == 0.2) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta",  title = " ") +
      facet_grid(p~d~icp)  +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2) +
      theme(panel.grid = element_blank())
    
    p1_d4 = params %>%
      filter(p ==1, d_dist == 4, sigma == 0.2) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
      facet_grid(p~d~icp) +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p0_d4 = params %>%
      filter(p ==0, d_dist == 4,  sigma == 0.2) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta",  title = " ") +
      facet_grid(p~d~icp)  +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p1_d7 = params %>%
      filter(p ==1, d_dist == 7,  sigma == 0.2) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      facet_grid(p~d~icp) +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
      theme(panel.grid = element_blank())
    
    p0_d7 = params %>%
      filter(p ==0, d_dist == 7,  sigma == 0.2) %>%
      arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
      mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
      mutate(d_dist = as.character(d_dist),
             icp = paste("ICP = ", icp),
             p = paste("p = ", p)) %>%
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
      labs(x = "Time", y = "Latitude", colour = "Beta",  title = " ") +
      facet_grid(p~d~icp)  +
      scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2) +
      theme(panel.grid = element_blank())
    
    legend = cowplot::get_legend(p1_d4)
    empty = ggplot() +
      theme_void()
    
    p1_d4 <- p1_d4 + theme(legend.position = "none")
    
    plot2 = plot_grid(p0_d1, p1_d1,
              p0_d4, p1_d4,
              p0_d7, p1_d7,
              nrow = 3,
              rel_widths = c(5,5))
  
   plot = plot_grid(empty, empty, empty, 
              plot1, plot2, legend, nrow = 2,
              rel_widths = c(5,5,0.2),
              rel_heights = c(0.3, 5, 5), 
              label_x = 0,
              labels = c("Standard deviation = 0.2", "Standard deviation = 0.5"))
  
  return(plot)
}

source("R/functions/plot_range.R")

############################################################
##               process simulation results               ##
############################################################
## process results from each simulation separately, measuring range edge parameters over time
## set up filenames

dir = "/Volumes/NIKKI/range-shift-simulations_no-change/asymptotic_zero/sim-results"
files = list.files(dir, full.names = T)
folders = list.files(dir)

new_dir = "/Volumes/NIKKI/range-shift-simulations_no-change/asymptotic_zero/shift-data"
if(!dir.exists(new_dir)) {
  dir.create(new_dir)
}

## for each file
f = 1
while(f <= length(files)) {
  
  print(paste0("On simulation no. ", f))
  
  ## read in file
  cur_file = read.csv(files[f])
  
  ## calculate position of range edge in each time step
  ## estimate rate at which edge shifts with linear regression
  shift_data = calculate_shift_params(simulation = cur_file)
  
  ## get rep, dipsersal distance, dispersal proportion, icp, K, rmax
  ## and add info to shift data
  split = str_split_fixed(folders[f], "_", 13)
  
  shift_data$icp = substr(split[,4], 4,6)
  shift_data$K = substr(split[,5], 2,5)
  shift_data$d = substr(split[,6], 2,4)
  shift_data$r_max = substr(split[,7], 2,3)
  shift_data$d_dist = substr(split[,8], 7,7)
  shift_data$sigma = substr(split[,9], 6,9)
  shift_data$rep = unique(as.numeric(str_split_fixed(substr(split[,13], 4, nchar(split[,13])), ".csv", 2)[,1]))
  shift_data$fitness_gradient = unique(cur_file$fitness_gradient)
  
  ## save shift data 
  write.csv(shift_data, paste0(new_dir, "/shift-data_",
                               folders[f]), row.names = F)

  f = f + 1
}


#########################################################
##               plot simulation results               ##
#########################################################
#### PLOT SIMULATION RESULTS TOGETHER 

## read in and combine all simulation shift data
files = list.files("/Volumes/NIKKI/range-shift-simulations_no-change/linear_decline/shift-data", full.names = T)

all_sims <- c()
for(i in 1:length(files)) {
  print(paste0("On file no. ", i))
  all_sims = rbind(all_sims, read.csv(files[i]))
}


#### PLOT RANGES OVER TIME FOR SOME REPS x PARAM COMBINATIONS
plot_shift_params(all_sims, p = c(0,1), r = c(1), d = 0.1, sigma = c(0.1, 0.2))

all_sims %>%
  mutate(group = paste(p, beta, parameter)) %>%
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  theme_bw() +
  #theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 1") +
  facet_grid(p~d~icp)  +
  scale_color_gradient2(low = "lightgrey", high = "brown", mid = "red", midpoint = 2)+
  theme(panel.grid = element_blank())

## make a figure displaying difference between synchronous/asynchronous and different colours of noise
box <- data.frame(t = 1:500, y1 = rep(0, 500), y2 = rep(400, 500))

fig4 = all_sims %>%
  filter(sigma == 0.2, icp == 0.7, d == 0.1, d_dist == 4, r_max == 1,
         parameter %in% c("q95_y", "q5_y")) %>% 
  mutate(group = paste(beta, parameter),
         synchrony = ifelse(p == 0, "Asynchronous", "Synchronous"),
         synchrony = factor(synchrony, levels = c("Synchronous", "Asynchronous"), ordered = T)) %>%
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group), alpha = 0.9) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  theme_bw() +
  #theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(500, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Row", colour = "Spectral\nexponent β") +
  facet_grid(~synchrony)  +
  scale_color_gradient2(low = "lightgrey", high = "darkred", mid = "red", midpoint = 2)+
  theme(panel.grid = element_blank(),
        strip.background =element_rect(fill="white")) 

## save plot 
ggsave(fig4, path = "outputs/figures/", filename = "figure4_sim-example.png", height = 3, width = 7)

### plot range snapshofts over time 
plot_range(path = "outputs/figures/range-shift-snapshots",
           beta = 1,
           p = 1,
           d = 0.1,
           d_dist = 7,
           shift_rate = 0.2,
           icp = 0.7,
           K = 200,
           sigma = 0.2,
           rep = 1)


## analyze long-term and short-term shift rate and variability in shift velocity

## first, measure overall shift distance 
## leading edge 
test = all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(t %in% c(500, 1500)) %>%
  filter(parameter == "q95_y") %>%
  group_by(p, beta, parameter, icp, K, d, d_dist, r_max, sigma, rep) %>% 
  mutate(shift_distance = max(measurement) - min(measurement)) %>%
  group_by(beta, p, sigma, icp) %>%
  summarise(mean_shift_distance = mean(shift_distance, na.rm = T),
            sd_shift_distance = sd(shift_distance, na.rm = T))

test %>%
  ggplot(aes(x = beta, y = mean_shift_distance, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)

test %>%
  ggplot(aes(x = beta, y = sd_shift_distance, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)

## trailing edge 
test = all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(t %in% c(500, 1500)) %>%
  filter(parameter == "q5_y") %>%
  group_by(p, beta, parameter, icp, K, d, d_dist, r_max, sigma, rep) %>% 
  mutate(shift_distance = max(measurement) - min(measurement)) %>%
  group_by(beta, p, sigma, icp) %>%
  summarise(mean_shift_distance = mean(shift_distance, na.rm = T),
            sd_shift_distance = sd(shift_distance, na.rm = T))

test %>%
  ggplot(aes(x = beta, y = mean_shift_distance, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)

test %>%
  ggplot(aes(x = beta, y = sd_shift_distance, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)


## now, measure instantaneous shift velocity

test = all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(t >= 500, t <= 1500) %>%
  filter(parameter == "q95_y") %>%
  arrange(p, beta, parameter, icp, K, d, d_dist, r_max, sigma, rep, t) %>% 
  group_by(p, beta, parameter, icp, K, d, d_dist, r_max, sigma, rep) %>%
  mutate(inst_shift_rate = lag(measurement) - measurement)

test %>% 
  filter(icp == 0.7) %>%
  ggplot(aes(x = beta, y = inst_shift_rate, colour = p)) +
  geom_point() +
  facet_wrap(sigma~p)

test = all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(t >= 500, t <= 1500) %>%
  filter(parameter == "q95_y") %>%
  arrange(p, beta, parameter, icp, K, d, d_dist, r_max, sigma, rep, t) %>% 
  group_by(p, beta, parameter, icp, K, d, d_dist, r_max, sigma, rep) %>%
  mutate(inst_shift_rate = measurement - lag(measurement)) %>%
  group_by(beta, p, sigma) %>%
  summarise(mean_inst_shift_rate = mean(inst_shift_rate, na.rm = T),
            sd_inst_shift_rate = sd(inst_shift_rate, na.rm = T))

test %>% 
  ggplot(aes(x = beta, y = mean_inst_shift_rate, colour = p)) +
  geom_pointrange(aes(ymin = (mean_inst_shift_rate - sd_inst_shift_rate), 
                      ymax = (mean_inst_shift_rate + sd_inst_shift_rate))) +
  facet_wrap(~sigma)

## things to figure out: how to deal with bounded-ness 
test %>% 
  ggplot(aes(x = beta, y = mean_inst_shift_rate, colour = p)) +
  geom_point() +
  facet_wrap(~sigma)

test %>% 
  ggplot(aes(x = beta, y = sd_inst_shift_rate, colour = p)) +
  geom_point() +
  facet_wrap(~sigma)

## now measure: avg. and sd difference between position of the range edge and position at t=500  

## leading edge
test = all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(parameter == "q95_y", t >= 500) %>%
  group_by(p, beta, icp, K, d, d_dist, r_max, sigma, rep) %>%
  mutate(t_500 = ifelse(t == 500, measurement, NA)) %>%
  mutate(t_500 = max(t_500, na.rm = T),
         exp_tracking = (t-500)*shift_rate + t_500) %>% 
  filter(t != 500) %>%
  group_by(beta, p, sigma, icp) %>%
  mutate(measurement_diff = measurement - t_500,
         exp_diff = measurement - exp_tracking) %>%
  summarize(avg_diff = mean(measurement_diff),
              sd_diff = sd(measurement_diff),
            avg_exp_diff = mean(exp_diff),
            sd_exp_diff = sd(exp_diff))
test %>%
  ggplot(aes(x = beta, y = avg_diff, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)
test %>%
  ggplot(aes(x = beta, y = sd_diff, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)
test %>%
  ggplot(aes(x = beta, y = avg_exp_diff, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)
## red noise = less lag on avg.
test %>%
  ggplot(aes(x = beta, y = sd_diff, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)

## trailing edge
test = all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(parameter == "q5_y", t >= 500) %>%
  group_by(p, beta, icp, K, d, d_dist, r_max, sigma, rep) %>%
  mutate(t_500 = ifelse(t == 500, measurement, NA)) %>%
  mutate(t_500 = max(t_500, na.rm = T)) %>%
  filter(t != 500) %>%
  group_by(beta, p, sigma, icp) %>%
  mutate(measurement_diff = measurement - t_500) %>%
  summarize(avg_diff = mean(measurement_diff),
            sd_diff = sd(measurement_diff))
test %>%
  ggplot(aes(x = beta, y = avg_diff, colour = p)) +
  geom_point() +
  facet_grid(icp~sigma)

all_sims %>%
  filter(d == 0.1, sigma == 0.2) %>%
  filter(beta %in% c(0,2)) %>%
  filter(parameter == "q95_y", t >= 500) %>%
  group_by(p, beta, icp, K, d, d_dist, r_max, sigma, rep) %>%
  mutate(t_500 = ifelse(t == 500, measurement, NA)) %>%
  mutate(t_500 = max(t_500, na.rm = T),
         exp_tracking = (t-500)*shift_rate + 100 + 40) %>%
  filter(t != 500) %>%
  mutate(measurement_diff = measurement - t_500,
         exp_diff = measurement - exp_tracking,
         sd_exp_diff = sd(exp_diff),
         avg_exp_diff = mean(exp_diff),
         avg_diff = mean(measurement_diff), 
         sd_diff = sd(measurement_diff)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  mutate(p = factor(p)) %>%
  ggplot(aes(x = t, y = exp_diff)) +
  geom_line(aes(colour = beta, group = group, linetype = p)) +
  facet_grid(d_dist~icp) +
  scale_colour_gradient(low = "grey", high = "red3")


## draft results plot:
calc_metrics = all_sims %>%
  filter(d == 0.1) %>%
  filter(parameter %in% c("q5_y", "q95_y"), t >= 500) %>%
  group_by(p, beta, icp, K, d, d_dist, r_max, sigma, rep, parameter) %>%
  mutate(t_500 = ifelse(t == 500, measurement, NA)) %>%
  mutate(t_500 = max(t_500, na.rm = T),
         exp_tracking = (t-500)*shift_rate + 100 + 40) %>%
  filter(t != 500) %>%
  mutate(measurement_diff = measurement - t_500,
         exp_diff = measurement - exp_tracking,
         sd_exp_diff = sd(exp_diff),
         avg_exp_diff = mean(exp_diff),
         avg_diff = mean(measurement_diff), 
         sd_diff = sd(measurement_diff)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  mutate(d_dist = factor(d_dist),
         p = factor(p),
         beta = ifelse(p == 0, beta - 0.07, beta + 0.07),
         d_dist = ifelse(d_dist == 1, "Low dispersal distance", 
                         ifelse(d_dist == 4, "Intermediate dispersal distance",
                                ifelse(d_dist == 7, "High dispersal distance",
                                       d_dist))),
         icp = ifelse(icp == 0.1, "Undercompensating", 
                         ifelse(icp == 0.7, "Overcompensating", icp)),
         icp = factor(icp, ordered = T, levels = c("Undercompensating", "Overcompensating")),
         d_dist = factor(d_dist, ordered = T, levels = c("Low dispersal distance", "Intermediate dispersal distance", 
                                                         "High dispersal distance")))

## leading edge
calc_metrics %>%
  filter(parameter == "q95_y", sigma == 0.2, r_max == 1) %>%
  ggplot(aes(x = beta, y = avg_exp_diff, colour = p)) +
  geom_hline(yintercept = 0) +
  geom_pointrange(aes(ymin = (avg_exp_diff - sd_exp_diff), 
                      ymax = (avg_exp_diff + sd_exp_diff))) +
  facet_grid(icp ~ d_dist) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Mean distance of range edge from climate expectation",
       colour = "Synchrony") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) 

## trailing edge 
calc_metrics %>%
  filter(parameter == "q5_y", sigma == 0.2, r_max == 1) %>%
  ggplot(aes(x = beta, y = avg_exp_diff, colour = p)) +
  geom_hline(yintercept = 0) +
  geom_pointrange(aes(ymin = (avg_exp_diff - sd_exp_diff), 
                      ymax = (avg_exp_diff + sd_exp_diff))) +
  facet_grid(icp ~ d_dist) +
  theme_bw() +
  theme(panel.grid = element_blank()) + 
  labs(x = "Spectral exponent", y = "Mean distance of range edge from climate expectation",
       colour = "Synchrony") +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) 



line = data.frame(t = 1:(max(all_sims$t)), Nt = c(rep(100, length.out = 500), unique(all_sims$shift_rate)*(1:(2000-500)) + 100))

## choose a parameter 
param = c("q95_y", "q5_y")

## low standard deviation of noise 
p1_d1 = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==1, d_dist == 1, sigma == 0.2) %>% 
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  mutate(period = paste(period)) %>%
  filter(parameter %in% param) %>% 
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  mutate(beta = as.numeric(beta)) %>%
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
  facet_grid(p~d~icp) +
  scale_colour_gradient(low = "grey", high = "red3") 

p0_d1 = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==0, d_dist == 1, sigma == 0.2) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  mutate(period = paste(period)) %>%
  filter(parameter %in% param) %>% 
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 1") +
  facet_grid(p~d~icp)  +
  scale_colour_gradient(low = "grey", high = "red3") 

p1_d4 = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==1, d_dist == 4, sigma == 0.2) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
  facet_grid(p~d~icp) +
  scale_colour_gradient(low = "grey", high = "red3") 


p0_d4 = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==0, d_dist == 4,  sigma == 0.2) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 4") +
  facet_grid(p~d~icp)  +
  scale_colour_gradient(low = "grey", high = "red3") 

p1_d7 = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==1, d_dist == 7,  sigma == 0.2) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
  facet_grid(p~d~icp)  +
  scale_colour_gradient(low = "grey", high = "red3") 


p0_d7 = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==0, d_dist == 7,  sigma == 0.2) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 7") +
  facet_grid(p~d~icp)  +
  scale_colour_gradient(low = "grey", high = "red3") 


legend = cowplot::get_legend(p1_d4)
empty = ggplot() +
  theme_void()

p1_d4 <- p1_d4 + theme(legend.position = "none")

plot_grid(p0_d1, p1_d1,empty,
          p0_d4, p1_d4,legend,
          p0_d7, p1_d7,empty,
          nrow = 3,
          rel_widths = c(5,5,1))

## save 
ggsave(path = "outputs/figures/range-shift-sims-summary", 
       filename = "egdes-over-time_low-standard-deviation_neg.png", width = 10, height = 8)


## high standard deviation of noise 
p1_d1_high = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==1, d_dist == 1, sigma == 0.5) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
  facet_grid(p~d~icp)  +
  scale_colour_gradient(low = "grey", high = "red3") 

p0_d1_high = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==0, d_dist == 1, sigma == 0.5) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 1") +
  facet_grid(p~d~icp) +
  scale_colour_gradient(low = "grey", high = "red3") 


p1_d4_high = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==1, d_dist == 4, sigma == 0.5) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
  facet_grid(p~d~icp) +
  scale_colour_gradient(low = "grey", high = "red3") 

p0_d4_high = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==0, d_dist == 4,  sigma == 0.5) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 4") +
  facet_grid(p~d~icp) +
  scale_colour_gradient(low = "grey", high = "red3") 

p1_d7_high = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==1, d_dist == 7,  sigma == 0.5) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta", title = " ") +
  facet_grid(p~d~icp) +
  scale_colour_gradient(low = "grey", high = "red3") 

p0_d7_high = all_sims %>%
  filter(beta <= 2) %>%
  filter(p ==0, d_dist == 7,  sigma == 0.5) %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  mutate(period = ifelse(t < 500, "stable", "shifting")) %>%
  mutate(beta = as.character(beta),
         d_dist = as.character(d_dist),
         icp = paste("ICP = ", icp),
         p = paste("p = ", p)) %>%
  filter(parameter %in% param) %>% 
  mutate(period = paste(period)) %>%
  mutate(beta = as.numeric(beta)) %>%
  mutate(group = paste(param, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>% 
  ggplot(aes(x = t, y = measurement, colour = beta, group = group)) +
  geom_line(aes(group = group)) + 
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt)) +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  scale_x_continuous(limits = c(0, 2000)) +
  scale_y_continuous(limits = c(0, 400)) +
  labs(x = "Time", y = "Latitude", colour = "Beta",  title = "Dispersal distance: 7") +
  facet_grid(p~d~icp)  +
  scale_colour_gradient(low = "grey", high = "red3") 

legend = cowplot::get_legend(p1_d4_high)
empty = ggplot() +
  theme_void()

p1_d4_high <- p1_d4_high + theme(legend.position = "none")

plot_grid(p0_d1_high, p1_d1_high,empty,
          p0_d4_high, p1_d4_high,legend,
          p0_d7_high, p1_d7_high,empty,
          nrow = 3,
          rel_widths = c(5,5,1))

## save 
ggsave(path = "outputs/figures/range-shift-sims-summary", 
       filename = "egdes-over-time_high-standard-deviation_neg.png", width = 10, height = 8)

## plot: 
## 3 phase plots 
## final position of leading and trailing edge for each simulation 
## 



