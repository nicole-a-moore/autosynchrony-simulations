## creates plots of a set of stable ranges and saves them to a folder 
plot_range = function(path,
                      data_location,
                      p,
                      beta,
                      d,
                      r,
                      d_dist,
                      shift_rate,
                      icp,
                      K,
                      sigma,
                      rep,
                      fitness_gradient) {


  ## read in files and combine
  dir = paste0(data_location, "/", fitness_gradient, "/raw-sims/p", p, "_b", beta, "_icp", icp, "_K", K, "_d", 
         d, "_r", r, "_d-dist", d_dist, "_sigma", sigma, "_shift-rate", shift_rate, "/rep", rep)
  
  ## get list of output files 
  files = list.files(dir, full.names = T)
  
  range_shift = c()
  i=1
  while(i <= length(files)) {
    range_shift = rbind(range_shift, read.csv(files[i]))
    i = i + 1
  }
  
  ## get grid dimensions
  nrow = length(unique(range_shift$y))
  ncol = length(unique(range_shift$x))

  ## and simulation length 
  n_ts = length(unique(range_shift$t))
  
  ## calculate location of max suitability over time
  ## distance at which r < 0 
  ## for these parameters, 41
  max_suit = data.frame(time = 1:n_ts,
                        max_suit = c(rep(41, length.out = 500), shift_rate*(1:(n_ts-500)) + 41))
  
  time = 500
  while(time <= 2000) {
    
    ## filter to time t
    cur = range_shift %>%
      filter(t == time) 
    
    ## calculate metrics
    params = cur %>%
      filter(Nt != 0) %>%
      summarize(q95_y = quantile(y, c(0.95)),
                q5_y = quantile(y, c(0.05)),
                max_y = max(y, na.rm = T),
                min_y = min(y, na.rm = T))
    
    params2 = cur %>%
      filter(Nt != 0) %>%
      arrange(-y) %>%
      slice_head(n = 5) %>%
      mutate(meanmax_y = mean(y, na.rm = T)) 
    
    params3 = cur %>%
      filter(Nt != 0) %>%
      arrange(y) %>%
      slice_head(n = 5) %>%
      mutate(meanmim_y = mean(y, na.rm = T))
    
    params$meanmim_y = unique(params3$meanmim_y)
    params$meanmax_y = unique(params2$meanmax_y)
    
    mid_occ_lat = cur[which(cur$Nt != 0),]
    mid_occ_lat = mean(mid_occ_lat$y, na.rm = TRUE)
    
    if(!length(which(cur$Nt == 0)) == length(cur$Nt)) {
      ## plot raster
      plot = cur %>% 
        ## make 0 into NA
        mutate(layer = ifelse(Nt == 0, NA, Nt)) %>%
        ggplot(aes(x = x, y = y, fill = layer)) +
        geom_raster() +
        coord_fixed() +
        theme_void() +
        labs(fill = "") +
        scale_fill_continuous(limits = c(0, 300), type = "viridis", na.value = "white",
                              alpha = 0.8) +
        theme(panel.border = element_rect(colour = "black", fill = NA)) +
        geom_hline(yintercept = params$q95_y, colour = "darkblue", alpha = 1, size = 0.5) +
        geom_hline(yintercept = params$q5_y, colour = "darkred", alpha = 1, size = 0.5) +
        scale_x_continuous(limits = c(-5, 15)) 
      
      legend = get_legend(plot)
      
      plot = plot + theme(legend.position = "none")
      
      dir =  paste0(path, "/p", p, "_b", beta, "_icp", icp, "_K", K, "_d", d, "_r", r, "_d-dist", d_dist,
                    "_sigma", sigma, "_shift-rate", shift_rate, "_rep", rep)
      if(dir.exists(dir) == FALSE) {
        dir.create(path = dir)
      }
      
      ## save legend 
      if(time == 500) {
        ggsave(legend, path = dir, filename = "legend.png", height = 3, width = 2)
      }
      
      # +
        # geom_hline(yintercept = params$max_y, colour = "blue", alpha = 1, size = 0.5) +
        # geom_hline(yintercept = params$min_y, colour = "red", alpha = 1, size = 0.5) +
        # geom_hline(yintercept = params$meanmax_y, colour = "blue", linetype = "dotted", alpha = 1, size = 0.5) +
        # geom_hline(yintercept = params$meanmin_y, colour = "red", linetype = "dotted", alpha = 1, size = 0.5) 
      
    
      filename = paste0(dir, "/t", time, ".png")
      ## save plot
      ggsave(plot, filename = filename, height = 7, width = 1)
    }
    else {
      time = length(unique(range_shift$t))
    }
    
    print(time)
    time = time + 1
  }
  
}

