calculate_shift_params_consec <- function(simulation) {
  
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
  ## - abundance weighted mean y value of occupancy
  
  ## ABUUDANCE CONTOURS
  ## - 95%, 80%, 75%, 50%, 25%, 10%, 5% of abundance
  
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
  
  params_consec = simulation %>%
    group_by(y) %>%
    arrange(t, .by_group = TRUE) %>%
    mutate(
      established = Nt != 0 &
        lag(Nt != 0, 1, default = FALSE) &
        lag(Nt != 0, 2, default = FALSE)
    ) %>%
    ungroup() %>%
    filter(established) %>%
    group_by(t) 
  
  params_consec1 <- params_consec %>%
    summarize(max_y_occ = max(y), 
              q95_y_occ = quantile(y, c(0.95)),
              min_y_occ = min(y),
              q5_y_occ = quantile(y, c(0.05)),
              abd_centroid_occ = weighted.mean(y, Nt),
              mean_y_occ = mean(y))
  
  params_consec2 <- params_consec %>%
    arrange(-y) %>%
    slice(1:10) %>%
    summarize(mean_max_y_occ = mean(y))
  
  params_consec3 <- params_consec %>%
    arrange(y) %>%
    slice(1:10) %>%
    summarize(mean_min_y_occ = mean(y))
  
  weighted.quantile <- function(x, w, probs = c(0.25, 0.5, 0.75), na.rm = TRUE) {
    if (na.rm) {
      keep <- !is.na(x) & !is.na(w)
      x <- x[keep]
      w <- w[keep]
    }
    ord <- order(x)
    x <- x[ord]
    w <- w[ord]
    
    # Compute cumulative normalized weights and interpolate
    cum_w <- (cumsum(w) - 0.5 * w) / sum(w)
    approx(cum_w, x, xout = probs, rule = 2)$y
  }
  
  abd_contours <- simulation %>%
    filter(Nt != 0) %>%
    group_by(t) %>%
    summarize(abd_q95 = weighted.quantile(y, Nt, 0.95),
              abd_q90 = weighted.quantile(y, Nt, 0.90),
              abd_q75 = weighted.quantile(y, Nt, 0.75),
              abd_q50 = weighted.quantile(y, Nt, 0.50),
              abd_q25 = weighted.quantile(y, Nt, 0.25),
              abd_q10 = weighted.quantile(y, Nt, 0.10),
              abd_q5 = weighted.quantile(y, Nt, 0.05))
  
  params <- left_join(params, params_consec1, by = "t") %>% 
    left_join(., params_consec2, by = "t") %>%
    left_join(., params_consec3, by = "t") %>%
    left_join(., abd_contours)
  
  ## add back info about simulation:
  info = simulation %>%
    select(p, beta, shift_rate) %>%
    unique() 
  
  params$p = info$p
  params$beta = info$beta
  params$shift_rate = info$shift_rate
  
  
  #### PLOT ####
  # params %>%
  #   ggplot(aes(x = t, y = q5_y)) +
  #   geom_line(colour = 'black') +
  #   geom_line(aes(x = t, y = q5_y_occ), colour = 'red') +
  #   scale_y_continuous(limits = c(0, 400))
  
  
  ## gather different parameters 
  params <- params %>%
    gather(key = "parameter", value = "measurement", c("max_y", "min_y", "mean_y", "q95_y", "q5_y",
                                                       "mean_max_y", "mean_min_y", "abd_centroid",
                                                       "max_y_occ", "min_y_occ", "mean_y_occ", "q95_y_occ", "q5_y_occ",
                                                       "mean_max_y_occ", "mean_min_y_occ", "abd_centroid_occ",
                                                       "abd_q95", "abd_q90", "abd_q75", "abd_q50", "abd_q25", 
                                                       "abd_q10", "abd_q5")) 
  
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
