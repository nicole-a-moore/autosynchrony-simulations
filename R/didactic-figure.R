## making committee meeting didactic figure 
library(tidyverse)
library(terra)
library(tidyterra)
theme_set(theme_bw())

## source function for generating noise 
source("R/functions/generate_noise.R")

## generate two time series 
beta_0 = generate_noise(beta = 0,
                        p = 0,
                        n_ts = 1, 
                        L1 = 500,
                        L2 = 365*5,
                        sigma = 0.5)
beta_1 = generate_noise(beta = 1,
                       p = 0,
                       n_ts = 1, 
                       L1 = 500,
                       L2 = 365*5,
                       sigma = 0.5)

## save data 
# saveRDS(beta_0, "outputs/figures/for-paper/figure1/beta_0.rds")
# saveRDS(beta_1, "outputs/figures/for-paper/figure1/beta_1.rds")

beta_0 = readRDS( "outputs/figures/for-paper/figure1/beta_0.rds")
beta_1 = readRDS( "outputs/figures/for-paper/figure1/beta_1.rds")

beta_0_df = data.frame(time = 1:1500, signal =  unlist(beta_0[[1]])[501:2000], beta = 0)
beta_1_df = data.frame( time = 1:1500, signal = unlist(beta_1[[1]])[501:2000], beta = 1)

ts_plot = beta_0_df %>%
  rbind(beta_1_df) %>%
  mutate(beta = as.character(beta)) %>%
  filter(time <= 365*5) %>%
  ggplot(aes(x = time, y = signal, colour = beta)) +
  geom_line(linewidth = 0.25) +
  theme(panel.grid = element_blank(), 
        rect = element_rect(fill = "transparent"),
        panel.background = element_rect(fill = "transparent")) +
  scale_colour_manual(values = c("grey75", "black")) +
  theme(legend.position = "none") +
  labs(x = "Time (days)", y = "Environment")


## plot spectra
spectra_0 = as.data.frame(beta_0[[3]])
spectra_1 = as.data.frame(beta_1[[3]])

spectra_0 %>%
  ggplot(aes(x = freq, y = power)) + 
  geom_line() +
  scale_y_log10() + 
  scale_x_log10() + 
  geom_smooth(method = "lm") 
  
spectrum_plot = spectra_1 %>%
  ggplot(aes(x = freq, y = power)) + 
  geom_line(aes(x = freq, y = power), data = spectra_0, colour = "grey75", linewidth = 0.5) +
  geom_smooth(method = "lm", se = F, colour = "grey75",
              aes(x = freq, y = power), data = spectra_0,  linewidth = 0.6) +
  geom_line(linewidth = 0.5,  alpha = 0.7) +
  scale_y_log10(breaks = c(0.0000001, 0.00001, 0.001, 0.1),
                labels = c("0.0000001", "0.00001", "0.001", "0.1")) + 
  scale_x_log10(breaks = c(0.001, 0.01, 0.1, 1),
                labels = c("0.001", "0.01", "0.1", "1")) +
  geom_smooth(method = "lm", se = F, colour = "black", linewidth = 0.5) +
  labs(x = "Frequency", y = "Power") +
  geom_vline(xintercept = 1/3650, linetype = "dotted") +
  geom_vline(xintercept = 1/365, linetype = "dotted") +
  geom_vline(xintercept = 1/31, linetype = "dotted")  +
  theme(panel.grid = element_blank(), 
        rect = element_rect(fill = "transparent"),
        panel.background = element_rect(fill = "transparent")) 

ggsave(ts_plot, width = 4, height = 2, path = "outputs/figures/for-paper/figure1", filename = "ts_plot.png")
ggsave(spectrum_plot, width = 4, height = 3, path = "outputs/figures/for-paper/figure1", filename = "spectrum_plot.png")


## make plot for synchrony
beta_1_sync = generate_noise(beta = 1.5,
                        p = 0,
                        n_ts = 2, 
                        L1 = 500,
                        L2 = 365*5,
                        sigma = 0.5)
## save data 
# saveRDS(beta_1_sync, "outputs/figures/for-paper/figure1/beta_1_sync.rds")

beta_1_sync = readRDS( "outputs/figures/for-paper/figure1/beta_1_sync.rds")

ts = beta_1_sync[[1]]
first = unlist(ts[[1]])
second = unlist(ts[[2]])


beta_1_sync_df1 = data.frame(time = 1:1500, signal =  first[501:2000], beta = 0)
beta_1_sync_df2 = data.frame( time = 1:1500, signal = second[501:2000], beta = 1)


beta_1_sync_df1 %>%
  mutate(beta = as.character(beta)) %>%
  filter(time <= 365) %>%
  ggplot(aes(x = time, y = signal)) +
  geom_line(linewidth = 0.25, colour = "black") +
  geom_line(data = beta_1_sync_df2 %>% filter(time <= 365), aes(x = time, y = signal), colour = "red") +
  theme(panel.grid = element_blank(), 
        rect = element_rect(fill = "transparent"),
        panel.background = element_rect(fill = "transparent")) +
  theme(legend.position = "none") +
  labs(x = "Time (days)", y = "Environment")



beta_1_async = generate_noise(beta = 1.5,
                              p = 0.9,
                              n_ts = 2, 
                              L1 = 500,
                              L2 = 365*5,
                              sigma = 0.5)


## save data 
# saveRDS(beta_1_async, "outputs/figures/for-paper/figure1/beta_1_async.rds")

beta_1_async = readRDS( "outputs/figures/for-paper/figure1/beta_1_async.rds")

ts = beta_1_async[[1]]
first = unlist(ts[[1]])
second = unlist(ts[[2]])

beta_1_async_df1 = data.frame(time = 1:1500, signal =  first[501:2000], beta = 0)
beta_1_async_df2 = data.frame(time = 1:1500, signal = second[501:2000], beta = 1)


synchrony_plot <- beta_1_async_df1 %>%
  mutate(beta = as.character(beta)) %>%
  filter(time <= 365) %>%
  ggplot(aes(x = time, y = signal)) +
  geom_line(linewidth = 0.25, colour = "black") +
  geom_line(data = beta_1_async_df2 %>% filter(time <= 365), aes(x = time, y = signal+0.5), colour = "#1875a5ff") +
  theme(panel.grid = element_blank(), 
        rect = element_rect(fill = "transparent"),
        panel.background = element_rect(fill = "transparent")) +
  theme(legend.position = "none") +
  labs(x = "Time (days)", y = "Environment")


beta_1_sync_df1 <- filter(beta_1_sync_df1, time<= 365) 
beta_1_sync_df1_new = beta_1_sync_df1

beta_1_sync_df1_new$signal<- c(beta_1_sync_df1$signal[201:365], beta_1_sync_df1$signal[1:200]) 

asynchrony_plot = beta_1_async_df1 %>%
  mutate(beta = as.character(beta)) %>%
  filter(time <= 365) %>%
  ggplot(aes(x = time, y = signal)) +
  geom_line(linewidth = 0.25, colour = "black") +
  geom_line(data = beta_1_sync_df1_new %>% filter(time <= 365), aes(x = time, y = signal +1), colour = "#4fb2e5ff") +
  theme(panel.grid = element_blank(), 
        rect = element_rect(fill = "transparent"),
        panel.background = element_rect(fill = "transparent")) +
  theme(legend.position = "none") +
  labs(x = "Time (days)", y = "Environment")


ggsave(asynchrony_plot, width = 3, height = 2, path = "outputs/figures/for-paper/figure1", filename = "asynchrony_plot.png")
ggsave(synchrony_plot, width = 3, height = 2, path = "outputs/figures/for-paper/figure1", filename = "synchrony_plot.png")



## figure explaining simulation 
## parameters that specify shape of latitudinal variation in intrinsic rate of increase (r)
## shape is sigmoidal, as was done in Mustin et al. 2013
h = 10 ## half-saturation constant; defines the distance at which Eit = 0.5
s = -3 ## shape parameter; defines direction (negative = negative slope) and shape (s > 1 gives signmoid)
Emax = 1 ## set Emax to max r

L = 2000
nrow = 500
ncol = 10
r = 1
beta = 0
sigma = 0.2
K = 200
shift_rate = 0.1

## count number of populations:
n_pops = nrow*ncol # number of grid cells

fitness_gradient = "asymptotic_negative"

make_plot <- function(fitness_gradient, row) {
  
  if(fitness_gradient == "asymptotic_negative") {
    asymptote = 0.1
  } else {
    asymptote = 0
  }
  
  ## cellular lattice of microcosms
  lattice_N_it = array(dim = c(nrow,ncol,L))
  lattice_E_it = matrix(ncol = ncol, nrow = nrow)
  
  ## position optimum climatic conditions as row 200 on the lattice (Emax)
  opt = 200
  lattice_E_it[opt,1:10] = Emax + asymptote
  
  if(fitness_gradient %in% c("asymptotic_negative", "asymptotic_zero")) {
    ## assume that conditions decline sigmoidally away from this optimum in both directions
    lattice_E_it[1:(opt-1),] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(opt-1)])
    lattice_E_it[(opt+1):nrow,] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-opt)]
    #plot(x = 1:nrow, y = lattice_E_it[1:nrow,1])
  }
  else if(fitness_gradient == "linear_decline") {
    ## make conditions decline linearly beginning 50 cells from optimum
    lattice_E_it[1:(opt-1),] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(opt-1)])
    lattice_E_it[(opt+1):nrow,] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-opt)]
    
    lattice_E_it[(opt+50):nrow,] = (1:length((opt+50):nrow)*-0.0005 + lattice_E_it[(opt+50):nrow,])
    lattice_E_it[1:(opt-50),] = rev(1:(opt-50)*-0.0005) + lattice_E_it[1:(opt-50),] 
    #plot(x = 1:nrow, y = lattice_E_it[1:nrow,1])
  }
  
  ## replicate latitudinal gradient L times 
  lattice_E_it_array <- replicate(L, lattice_E_it)
  
  ## after stable period of 500 time steps, shift climate optimum by shift_rate 
  #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,1])
  q = 1
  new_opt = 0
  while(q <= (L-500)) {
    ## if optimum is still on grid
    if(new_opt < (nrow-1)) {
      step = floor(shift_rate*q)
      new_opt = opt + step
      
      if(fitness_gradient %in% c("asymptotic_negative", "asymptotic_zero")) {
        #plot(x = 1:nrow, y = lattice_E_it[1:nrow,1])
        lattice_E_it_array[1:(new_opt-1),,(q+500)] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(new_opt-1)])
        lattice_E_it_array[(new_opt+1):nrow,,(q+500)] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-new_opt)]
        lattice_E_it_array[new_opt,1:10,(q+500)] = Emax + asymptote
        #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,q])
      }
      else if(fitness_gradient == "linear_decline") {
        ## make conditions decline linearly beginning 50 cells from optimum
        lattice_E_it_array[1:(new_opt-1),,(q+500)] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(new_opt-1)])
        lattice_E_it_array[(new_opt+1):nrow,,(q+500)] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-new_opt)]
        lattice_E_it_array[new_opt,1:10,(q+500)] = Emax + asymptote
        
        if((new_opt+50) > nrow) {
          lattice_E_it_array[1:(new_opt-50),,(q+500)] = rev((1:length((new_opt-50))*-0.0005)) + lattice_E_it_array[1:(new_opt-50),,(q+500)] 
        }
        else {
          lattice_E_it_array[(new_opt+50):nrow,,(q+500)] = (1:length((new_opt+50):nrow)*-0.0005 + lattice_E_it_array[(new_opt+50):nrow,,(q+500)])
          lattice_E_it_array[1:(new_opt-50),,(q+500)] = rev((1:(new_opt-50))*-0.0005) + lattice_E_it_array[1:(new_opt-50),,(q+500)] 
          #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,q+500])
        }
      }
      
    }
    ## otherwise
    else {
      step = floor(shift_rate*q)
      new_opt = opt + step
      
      if(fitness_gradient %in% c("asymptotic_negative", "asymptotic_zero")) {
        ## assume that conditions decline sigmoidally away from this optimum in both directions
        lattice_E_it_array[1:nrow,,(q+500)] = rev((Emax + asymptote)*((1:new_opt)^s / ((1:new_opt)^s + h^s))[1:nrow])
        # plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,(q+500)])
        
      }
      else if(fitness_gradient == "linear_decline") {
        lattice_E_it_array[1:nrow,,(q+500)] = rev((1:length(1:new_opt)*-0.0005 + Emax)[1:nrow])
      }
    }
    
    q = q + 1
  }
  #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,1000])
  
  ## add the asymptote 
  lattice_E_it_array = lattice_E_it_array - asymptote
  #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,1000])
  
  # make plot of r versus row for didactic figure
  df = data.frame(Row = 1:nrow, r = lattice_E_it_array[1:nrow,1,1], r2 = lattice_E_it_array[1:nrow,1,600],
                  r3 = lattice_E_it_array[1:nrow,1,700], r4 = lattice_E_it_array[1:nrow,1,800],
                  r5 = lattice_E_it_array[1:nrow,1,900])
  gg = df %>%
    ggplot(aes(x = Row, y = r)) +
    theme_bw()+
    theme(panel.grid = element_blank(), panel.border = element_blank()) +
    scale_y_continuous(expand = c(0,0.1), breaks = c(0, 0.25, 0.50, 0.75, 1), labels = c("0.0", 0.25, "0.50", 0.75, "1.0"))+
    scale_x_continuous(expand = c(0, 0.1), labels = c(0, 100, 200, 300, 400, 500), breaks =c(0, 100, 200, 300, 400, 500)) +
    geom_line(aes(y = r5), colour = "lightgrey", alpha = 0.1, linewidth = 1)+
    geom_line(aes(y = r4), colour = "lightgrey", alpha = 0.4, linewidth = 1)+
    geom_line(aes(y = r3), colour = "lightgrey", alpha = 0.7, linewidth = 1)+
    geom_line(aes(y = r2), colour = "grey", linewidth = 1) +
    geom_line(linewidth = 1) +
    coord_flip()

  ## make plot of r during first time period
  ras = rast(lattice_E_it_array[,,1])
  #plot(ras)
  
  gg2 = ras %>%
    ggplot() +
    geom_spatraster(data = ras) +
    theme_bw() +
    scale_fill_viridis_c() +
    labs(fill = "r") +
    theme_void()
  
  # generate noise of given synchrony and autocorrelation
  noise <- generate_noise_nochange(beta = 1,
                                   p = 1,
                                   n_ts = 1, ## number of cells
                                   L = 2000,
                                   sigma = 0.2)
  ## make version with higher sd
  noise = unlist(noise[[1]][[1]])

  # make plot of noise
  df = data.frame(t = 1:2000, Noise = noise)
  
  n = df %>%
    ggplot(aes(x = t, y = Noise)) +
    geom_hline(yintercept = 0, colour = "grey", linetype = "dashed") +
    geom_line(linewidth = 0.2) +
    theme_bw()+
    theme(panel.grid = element_blank(), panel.border = element_blank(),
          axis.line.x = element_line(), axis.line.y = element_line(),
          panel.background = element_rect(fill = "transparent", colour = NA),
          plot.background = element_rect(fill = "transparent", colour = NA),
          legend.background = element_rect(fill = "transparent"),
          legend.box.background = element_rect(fill = "transparent")) +
    labs(y = "Noise")
  
  ## make plot of r across time
  df = data.frame(t = 1:2000, r = lattice_E_it_array[row,1,1:2000])
  
  r_plot = df %>%
    ggplot(aes(x = t, y = r)) +
    geom_hline(yintercept = 0, colour = "grey", linetype = "dashed") +
    geom_line(linewidth = 0.5) +
    theme_bw()+
    theme(panel.grid = element_blank(), panel.border = element_blank(),
          axis.line.x = element_line(), axis.line.y = element_line(),
          panel.background = element_rect(fill = "transparent", colour = NA),
          plot.background = element_rect(fill = "transparent", colour = NA),
          legend.background = element_rect(fill = "transparent"),
          legend.box.background = element_rect(fill = "transparent")) +
    scale_y_continuous(limits = c(-0.5, 1.5))

    ## make plot of r across time
    df = data.frame(t = 1:2000, r = lattice_E_it_array[row,1,1:2000] + noise)

  r_noise_plot = df %>%
      ggplot(aes(x = t, y = r)) +
    geom_hline(yintercept = 0, colour = "grey", linetype = "dashed") +
      geom_line(linewidth = 0.2) +
      theme_bw()+
      theme(panel.grid = element_blank(), panel.border = element_blank(),
            axis.line.x = element_line(), axis.line.y = element_line(),
            panel.background = element_rect(fill = "transparent", colour = NA),
            plot.background = element_rect(fill = "transparent", colour = NA),
            legend.background = element_rect(fill = "transparent"),
            legend.box.background = element_rect(fill = "transparent")) +
    labs(y = "r plus noise")+
    scale_y_continuous(limits = c(-0.5, 1.5))

  return(list(gg, gg2, n, r_plot, r_noise_plot))
}

## plot r fitness gradients 
plots = make_plot(fitness_gradient = "asymptotic_negative", row = 215)

## save plots for asymptotic negative graident
ggsave(plots[[1]], path = "outputs/figures/for-paper/figure3", filename = "r-across-rows_asymptotic-negative.png", width = 2, height = 9)
ggsave(plots[[2]], path = "outputs/figures/for-paper/figure3", filename = "r-across-grid_asymptotic-negative.png", width = 2, height = 9)
ggsave(plots[[3]], path = "outputs/figures/for-paper/figure3", filename = "noise-across-time_asymptotic-negative.png", height = 2, width = 4.5)
ggsave(plots[[4]], path = "outputs/figures/for-paper/figure3", filename = "r-across-time_asymptotic-negative.png", height = 2, width = 4.5)
ggsave(plots[[5]], path = "outputs/figures/for-paper/figure3", filename = "r-noise-across-time_asymptotic-negative.png", height = 2, width = 4.5)

p = make_plot(fitness_gradient = "asymptotic_zero")
plot(p[[2]])
p = make_plot(fitness_gradient = "linear_decline")
plot(p[[2]])


make_plot_all_gradients <- function(fitness_gradient) {
  
  grads = c("asymptotic_negative", "asymptotic_zero", "linear_decline")
  
  df_all <- c()
  grad = 1
  while(grad <= length(grads)) {
    
    fitness_gradient = grads[grad]
    
    if(fitness_gradient == "asymptotic_negative") {
      asymptote = 0.1
    } else {
      asymptote = 0
    }
    
    ## cellular lattice of microcosms
    lattice_N_it = array(dim = c(nrow,ncol,L))
    lattice_r = matrix(ncol = ncol, nrow = nrow)
    lattice_E_it = matrix(ncol = ncol, nrow = nrow)
    
    ## higher proportion dispersing = less pronounced effect of suitability gradient
    lattice_r[1:nrow,1:ncol] <- r ## start with growth rate = max growth rate 
    lattice_N_it[1:(nrow/3),1:ncol,1] <- K/2 ## start with population size = carrying capacity / 2 in 1/3 of grid
    lattice_N_it[is.na(lattice_N_it)] <- 0 ## start with population size = 0 in other half 
    
    ## position optimum climatic conditions as row 100 on the lattice (Emax)
    opt = 200
    lattice_E_it[opt,1:10] = Emax + asymptote
    
    if(fitness_gradient %in% c("asymptotic_negative", "asymptotic_zero")) {
      ## assume that conditions decline sigmoidally away from this optimum in both directions
      lattice_E_it[1:(opt-1),] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(opt-1)])
      lattice_E_it[(opt+1):nrow,] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-opt)]
      #plot(x = 1:nrow, y = lattice_E_it[1:nrow,1])
    }
    else if(fitness_gradient == "linear_decline") {
      ## make conditions decline linearly beginning 50 cells from optimum
      lattice_E_it[1:(opt-1),] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(opt-1)])
      lattice_E_it[(opt+1):nrow,] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-opt)]
      
      lattice_E_it[(opt+50):nrow,] = (1:length((opt+50):nrow)*-0.0005 + lattice_E_it[(opt+50):nrow,])
      lattice_E_it[1:(opt-50),] = rev(1:(opt-50)*-0.0005) + lattice_E_it[1:(opt-50),] 
      #plot(x = 1:nrow, y = lattice_E_it[1:nrow,1])
    }
    
    ## replicate latitudinal gradient L times 
    lattice_E_it_array <- replicate(L, lattice_E_it)
    
    ## after stable period of 500 time steps, shift climate optimum by shift_rate 
    #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,1])
    q = 1
    new_opt = 0
    while(q <= (L-500)) {
      ## if optimum is still on grid
      if(new_opt < (nrow-1)) {
        step = floor(shift_rate*q)
        new_opt = opt + step
        
        if(fitness_gradient %in% c("asymptotic_negative", "asymptotic_zero")) {
          #plot(x = 1:nrow, y = lattice_E_it[1:nrow,1])
          lattice_E_it_array[1:(new_opt-1),,(q+500)] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(new_opt-1)])
          lattice_E_it_array[(new_opt+1):nrow,,(q+500)] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-new_opt)]
          lattice_E_it_array[new_opt,1:10,(q+500)] = Emax + asymptote
          #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,q])
        }
        else if(fitness_gradient == "linear_decline") {
          ## make conditions decline linearly beginning 50 cells from optimum
          lattice_E_it_array[1:(new_opt-1),,(q+500)] = rev((Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(new_opt-1)])
          lattice_E_it_array[(new_opt+1):nrow,,(q+500)] = (Emax + asymptote)*((1:nrow)^s / ((1:nrow)^s + h^s))[1:(nrow-new_opt)]
          lattice_E_it_array[new_opt,1:10,(q+500)] = Emax + asymptote
          
          if((new_opt+50) > nrow) {
            lattice_E_it_array[1:(new_opt-50),,(q+500)] = rev((1:length((new_opt-50))*-0.0005)) + lattice_E_it_array[1:(new_opt-50),,(q+500)] 
          }
          else {
            lattice_E_it_array[(new_opt+50):nrow,,(q+500)] = (1:length((new_opt+50):nrow)*-0.0005 + lattice_E_it_array[(new_opt+50):nrow,,(q+500)])
            lattice_E_it_array[1:(new_opt-50),,(q+500)] = rev((1:(new_opt-50))*-0.0005) + lattice_E_it_array[1:(new_opt-50),,(q+500)] 
            #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,q+500])
          }
        }
        
      }
      ## otherwise
      else {
        step = floor(shift_rate*q)
        new_opt = opt + step
        
        if(fitness_gradient %in% c("asymptotic_negative", "asymptotic_zero")) {
          ## assume that conditions decline sigmoidally away from this optimum in both directions
          lattice_E_it_array[1:nrow,,(q+500)] = rev((Emax + asymptote)*((1:new_opt)^s / ((1:new_opt)^s + h^s))[1:nrow])
          # plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,(q+500)])
          
        }
        else if(fitness_gradient == "linear_decline") {
          lattice_E_it_array[1:nrow,,(q+500)] = rev((1:length(1:new_opt)*-0.0005 + Emax)[1:nrow])
        }
      }
      
      q = q + 1
    }
    #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,1000])
    
    ## add the asymptote 
    lattice_E_it_array = lattice_E_it_array - asymptote
    #plot(x = 1:nrow, y = lattice_E_it_array[1:nrow,1,1000])
    
    # make plot of r versus row for didactic figure
    df = data.frame(Row = 1:nrow, r = lattice_E_it_array[1:nrow,1,1], r2 = lattice_E_it_array[1:nrow,1,550],
                    r3 = lattice_E_it_array[1:nrow,1,600], r4 = lattice_E_it_array[1:nrow,1,650],
                    r5 = lattice_E_it_array[1:nrow,1,700],
                    fitness_gradient = fitness_gradient)
    
    df_all = rbind(df_all, df)
    
    grad = grad + 1
  }
  
  gg = df_all %>%
    ggplot(aes(x = Row, y = r, group = fitness_gradient)) +
    geom_hline(yintercept = 0, colour = "grey", linetype = "dashed") +
    geom_hline(yintercept = -0.1, colour = "grey", linetype = "dashed") +
    geom_line() +
    theme_bw() +
    theme(panel.grid = element_blank(), panel.border = element_blank()) +
    scale_y_continuous(expand = c(0, 0.1), breaks = c(0, 0.25, 0.50, 0.75, 1), labels = c("0.0", 0.25, "0.50", 0.75, "1.0")) +
    scale_x_continuous(expand = c(0.1, 0.1), labels = c(0, 100, 200, 300, 400), breaks = c(0, 100, 200, 300, 400)) 
  # +
  #   geom_line(aes(y = r2, group = fitness_gradient), colour = "grey") +
  #   geom_line(aes(y = r3, group = fitness_gradient), colour = "lightgrey", alpha = 0.7)+
  #   geom_line(aes(y = r4, group = fitness_gradient), colour = "lightgrey", alpha = 0.4)+
  #   geom_line(aes(y = r5, group = fitness_gradient), colour = "lightgrey", alpha = 0.1)
  # 
  return(gg)
}

gg = make_plot_all_gradients()

ggsave(gg, path = "outputs/figures/for-paper/figure3", filename = "r-across-rows_all-fitness-gradients.pdf", height = 1.75, width = 6)



## make didactic figure of how we measured the range edge 

## read in one simulation 
sim <- read.csv("/Volumes/NIKKI2/output_both-edges_no-change/linear_decline/shift-data/shift-data_range-shifts_p1_b0.5_icp0.7_K200_d0.1_r1_d-dist7_sigma0.2_shift-rate0.2_grad-linear_decline_rep1.csv")

t500 = sim %>%
  filter(t == 500)

t500_max = t500$measurement[which(t500$parameter == "q95_y")]
t500_min = t500$measurement[which(t500$parameter == "q5_y")]

line = data.frame(t = 1:2000, Nt_min = c(rep(NA, length.out = 500), 
                                         0.2*(1:(2000-500)) + t500_min),
                      Nt_max = c(rep(NA, length.out = 500), 
                                 0.2*(1:(2000-500)) + t500_max))

ribbon <- sim %>% 
  filter(parameter %in% c("q95_y", "q5_y")) %>%
  select(parameter, measurement, t) %>%
  spread(key = parameter, value = measurement) %>%
  mutate(q5_y = ifelse(t > 550, q5_y + 15, q5_y))

box <- data.frame(t = 1:500, y1 = rep(0, 500), y2 = rep(400, 500))

## change sd for effect

## plot it 
edge_plot = sim %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  filter(parameter %in% c("q95_y", "q5_y")) %>% 
  mutate(measurement = ifelse(parameter == "q5_y" & t > 550, measurement + 15, measurement)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  ggplot(aes(x = t, y = measurement, group = group, colour = parameter)) +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_min), colour = "darkgrey", linetype = "dashed") +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_max), colour = "darkgrey", linetype = "dashed") +
  geom_ribbon(data = ribbon, inherit.aes = F, aes(ymin = q5_y, ymax = q95_y, x = t), 
              fill = "grey", alpha = 0.2) +
  geom_line(aes(group = group)) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  #geom_vline(xintercept = 500, linetype = "dashed", colour = "grey") +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  coord_cartesian(ylim = c(0, 500), xlim = c(0, 2000)) +
  labs(x = "Time", y = "Row", colour = "Beta", title = " ") +
  theme(panel.grid = element_blank()) +
  scale_color_manual(values = c("darkred", "darkblue")) +
  scale_x_continuous(expand = c(0.001, 0.001))+
  scale_y_continuous(expand = c(0.001, 0.001))
  
ggsave(edge_plot, path = "outputs/figures/for-paper/figure3", filename = "r-across-rows_edge-plot.png", height = 2, width = 5)

## zoom in to show measurement 
trailing = sim %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  filter(parameter %in% c("q95_y", "q5_y")) %>% 
  mutate(measurement = ifelse(parameter == "q5_y" & t > 550, measurement + 15, measurement)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  ggplot(aes(x = t, y = measurement, group = group, colour = parameter)) +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_min), colour = "darkgrey", linetype = "dashed") +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_max), colour = "darkgrey", linetype = "dashed") +
  geom_ribbon(data = ribbon, inherit.aes = F, aes(ymin = q5_y, ymax = q95_y, x = t), 
              fill = "grey", alpha = 0.2) +
  geom_line(aes(group = group)) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  #geom_vline(xintercept = 500, linetype = "dashed", colour = "grey") +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  coord_cartesian(ylim = c(200,275), xlim = c(1250, 1600)) +
  labs(x = "Time", y = "Row", colour = "Beta", title = " ") +
  theme(panel.grid = element_blank()) +
  scale_color_manual(values = c("darkred", "darkblue")) +
  scale_x_continuous(expand = c(0.001, 0.001))+
  scale_y_continuous(expand = c(0.001, 0.001)) +
  theme(plot.background = element_rect(fill='transparent', color=NA))

## zoom in to show measurement 
leading = sim %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  filter(parameter %in% c("q95_y")) %>% 
  mutate(measurement = ifelse(parameter == "q5_y" & t > 550, measurement + 15, measurement)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  ggplot(aes(x = t, y = measurement, group = group, colour = parameter)) +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_min-100), colour = "darkgrey", linetype = "dashed") +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_max-7), colour = "darkgrey", linetype = "dashed") +
  geom_ribbon(data = ribbon, inherit.aes = F, aes(ymin = q5_y-100, ymax = q95_y, x = t), 
              fill = "grey", alpha = 0.2) +
  geom_line(aes(group = group)) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  #geom_vline(xintercept = 500, linetype = "dashed", colour = "grey") +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  coord_cartesian(ylim = c(275,345), xlim = c(1250, 1600)) +
  labs(x = "Time", y = "Row", colour = "Beta", title = " ") +
  theme(panel.grid = element_blank()) +
  scale_color_manual(values = c("darkblue")) +
  scale_x_continuous(expand = c(0.001, 0.001))+
  scale_y_continuous(expand = c(0.001, 0.001)) +
  theme(plot.background = element_rect(fill='transparent', color=NA))

## save 
ggsave(leading, path = "outputs/figures/for-paper/figure3", filename = "r-across-rows_leading-edge-plot.png", height = 2, width = 2)
ggsave(trailing, path = "outputs/figures/for-paper/figure3", filename = "r-across-rows_trailing-edge-plot.png", height = 2, width = 2)

## save blank pdf 
blank = ggplot() +
  scale_x_continuous(expand = c(0.001, 0.001), limits = c(0,2000)) +
  scale_y_continuous(expand = c(0.001, 0.001), limits = c(0,400))  +
  theme_bw() +
  theme(plot.background = element_rect(fill='transparent', color=NA),
        legend.position = "none", panel.grid = element_blank())+
  labs(x = "Time", y = "Row", colour = "Beta", title = " ") 

ggsave(blank, path = "outputs/figures/for-paper/figure3", filename = "blank.pdf", height = 2, width = 5)


## make one for GRS talk with expectation
## read in sim with no shift
sim <- read.csv("/Volumes/NIKKI2/output_both-edges_no-change/linear_decline/shift-data/shift-data_range-shifts_p1_b0.5_icp0.7_K200_d0.1_r1_d-dist7_sigma0.2_shift-rate0.2_grad-linear_decline_rep1.csv")

sim %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  filter(parameter %in% c("q95_y", "q5_y")) %>% 
  mutate(measurement = ifelse(parameter == "q5_y" & t > 550, measurement + 15, measurement)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  ggplot(aes(x = t, y = measurement, group = group, colour = parameter)) +
  geom_ribbon(data = ribbon, inherit.aes = F, aes(ymin = q5_y, ymax = q95_y, x = t), 
              fill = "grey", alpha = 0.2) +
  geom_line(aes(group = group)) + 
  #geom_vline(xintercept = 500, linetype = "dashed", colour = "grey") +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  coord_cartesian(ylim = c(0, 400), xlim = c(0, 2000)) +
  labs(x = "Time", y = "Row", colour = "Beta", title = " ") +
  theme(panel.grid = element_blank()) +
  scale_color_manual(values = c("#4fb2e5ff", "#4fb2e5ff")) +
  scale_x_continuous(expand = c(0.001, 0.001))+
  scale_y_continuous(expand = c(0.001, 0.001))

cols = c("#4fb2e5ff", "#1875a5ff")

## read in one with shift 
sim <- read.csv("/Volumes/NIKKI2/output_both-edges_no-change/linear_decline/shift-data/shift-data_range-shifts_p1_b0.5_icp0.7_K200_d0.1_r1_d-dist7_sigma0.2_shift-rate0.2_grad-linear_decline_rep1.csv")

sim2 <- read.csv("/Volumes/NIKKI2/output_both-edges_no-change/linear_decline/shift-data/shift-data_range-shifts_p0_b1.5_icp0.7_K200_d0.1_r1_d-dist7_sigma0.2_shift-rate0.2_grad-linear_decline_rep1.csv")

sim2 %>%
  arrange(beta, p, icp, K, d, d_dist, rep, t) %>%
  filter(parameter %in% c("q95_y", "q5_y")) %>% 
  mutate(measurement = ifelse(parameter == "q5_y" & t > 550, measurement + 15, measurement)) %>%
  mutate(group = paste(parameter, beta, p, icp, K, d, d_dist, rep, sigma, shift_rate, r_max),
         p_beta = paste0("p = ", p, ", beta = ", beta)) %>%  
  ggplot(aes(x = t, y = measurement, group = group, colour = parameter)) +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_min), colour = "darkgrey", linetype = "dashed") +
  geom_line(data = line, inherit.aes = F, aes(x = t, y = Nt_max), colour = "darkgrey", linetype = "dashed") +
  geom_ribbon(data = ribbon, inherit.aes = F, aes(ymin = q5_y, ymax = q95_y, x = t), 
              fill = "grey", alpha = 0.2) +
  geom_line(aes(group = group)) + 
  geom_ribbon(data = box, inherit.aes = F, aes(ymin = y1, ymax = y2, x = t), 
              fill = "white", alpha = 0.8) +
  #geom_vline(xintercept = 500, linetype = "dashed", colour = "grey") +
  theme_bw() +
  theme(legend.position = "none") +
  #geom_smooth(method = "lm", aes(group = period)) +
  coord_cartesian(ylim = c(0, 400), xlim = c(0, 2000)) +
  labs(x = "Time", y = "Row", colour = "Beta", title = " ") +
  theme(panel.grid = element_blank()) +
  scale_color_manual(values = c("darkred", "darkblue")) +
  scale_x_continuous(expand = c(0.001, 0.001))+
  scale_y_continuous(expand = c(0.001, 0.001))


## create noise time series for each cell, L time steps long
lattice_ac_it = array(dim = c(nrow,ncol,L))

# generate noise of given synchrony and autocorrelation
noise <- generate_noise_nochange(beta = beta,
                                 p = p,
                                 n_ts = nrow*ncol, ## number of cells
                                 L = 2000,
                                 sigma = sigma)

# # make plot of noise
# df = data.frame(t = 1:2000, Noise = unlist(noise[[1]][[3]]))
# 
# n = df %>%
#   ggplot(aes(x = t, y = Noise)) +
#   geom_line(linewidth = 0.1) +
#   theme_bw()+
#   theme(panel.grid = element_blank(), panel.border = element_blank(),
#         axis.line.x = element_line(), axis.line.y = element_line(),
#         panel.background = element_rect(fill = "transparent", colour = NA),
#         plot.background = element_rect(fill = "transparent", colour = NA),
#         legend.background = element_rect(fill = "transparent"),
#         legend.box.background = element_rect(fill = "transparent"))

# 
#   ggsave(n, path = "outputs/figures/didactic", filename = "noise-across-time.png", height = 2, width = 4.5)
# 
# ## make plot of r across time
# df = data.frame(t = 1:2000, r = lattice_E_it_array[50,1,1:2000])
# 
# r_plot = df %>%
#   ggplot(aes(x = t, y = r)) +
#   geom_line(linewidth = 0.3) +
#   theme_bw()+
#   theme(panel.grid = element_blank(), panel.border = element_blank(),
#         axis.line.x = element_line(), axis.line.y = element_line(),
#         panel.background = element_rect(fill = "transparent", colour = NA),
#         plot.background = element_rect(fill = "transparent", colour = NA),
#         legend.background = element_rect(fill = "transparent"), 
#         legend.box.background = element_rect(fill = "transparent"))+
#   scale_y_continuous(limits = c(-0.5, 1.5))
# 
# 
#   ggsave(r_plot, path = "outputs/figures/didactic", filename = "r-across-time.png", height = 2, width = 4.5)
# 
#   ## make plot of r across time
#   df = data.frame(t = 1:2000, r = lattice_E_it_array[50,1,1:2000] + unlist(noise[[1]]))
# 
# r_noise_plot = df %>%
#     ggplot(aes(x = t, y = r)) +
#     geom_line(linewidth = 0.1) +
#     theme_bw()+
#     theme(panel.grid = element_blank(), panel.border = element_blank(),
#           axis.line.x = element_line(), axis.line.y = element_line(),
#           panel.background = element_rect(fill = "transparent", colour = NA),
#           plot.background = element_rect(fill = "transparent", colour = NA),
#           legend.background = element_rect(fill = "transparent"), 
#           legend.box.background = element_rect(fill = "transparent")) +
#   labs(y = "r plus noise")+
#   scale_y_continuous(limits = c(-0.5, 1.5))
# 
# 
#   ggsave(r_noise_plot, path = "outputs/figures/didactic", filename = "r-noise-across-time.png", height = 2, width = 4.5)

## verify the degree of autocorrelation and synchrony: 
## calculate mean measured spectral exponent for each time series
beta_star =  mean(sapply(noise[[2]], cbind))

## measure cross correlation:
## first-difference the time series values
ts_all <- data.frame(sapply(noise[[1]], cbind))
diffs <- ts_all[2:(nrow(ts_all)-1),] - ts_all[1:(nrow(ts_all)-2),]

cors <- c()
i=1
while(i <= ncol(diffs)) {
  for(n in ncol(diffs)) {
    if(n != i) {
      cors <- append(cors, cor(diffs[,i], diffs[,n], method = 'pearson'))
    }
  }
  i = i + 1
}
p_star = mean(cors)

## assign noise to each cell in the lattice
df <- data.frame(sapply(noise[[1]], cbind))
n = 1
for(a in 1:nrow) {
  for(b in 1:ncol) {
    lattice_ac_it[a,b,1:L] <- df[,n]
    n = n + 1
  }
}

## let noise affect r for each cell in the lattice
lattice_r_array = (lattice_E_it_array + lattice_ac_it)
#plot(x = 1:nrow, y = lattice_r_array[1:nrow,1,500])
#plot(x = 1:2000, y = lattice_r_array[150,1,1:2000])

## save environmental array as raster
# grid_path = paste0("output_both-edges_no-change/", fitness_gradient, "/env-grids")
# if(!dir.exists(grid_path)) {
#   dir.create(grid_path)
# }
# filename =  paste0(grid_path, "/range-shift-grid_both-edges_asym_rep", rep, "_p", p, "_b", beta, "_icp", icp, "_K", K, "_d", 
#                    d, "_r", r, "_d-dist", d_dist, "_sigma", sigma, "_shift-rate", shift_rate,  ".tif")
#writeRaster(rast(lattice_r_array), filename, overwrite = TRUE)











