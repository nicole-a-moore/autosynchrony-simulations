## test appropriate number of replicates using 100
## see how many are needed to approach the mean when 100 are used
library(tidyverse)

#########################################
##         read in replicates          ##
#########################################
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

metrics <- metrics_all %>%
  mutate(synchrony = ifelse(p == 0, "Asynchronous", "Synchronous"),
         synchrony = factor(synchrony, levels = c("Asynchronous", "Synchronous"), ordered = T))

###################################
##         perform test          ##
###################################
## test what happens to metrics when you subsample n replicates and recalculate 
## vary n
set.seed(123)

n_reps <- c(5, 10, 15, 20, 25, 30)

convergence <- metrics %>%
  filter(parameter %in% c("q95_y", "q5_y")) %>% 
  group_by(beta, synchrony, parameter) %>%
  group_modify(~{
    
    dat <- .x
    
    map_dfr(n_reps, function(n) {
      
      replicate(1000, {
        
        sample_dat <- dat %>%
          slice_sample(n = n, replace = FALSE)  %>%
          reframe(mean_lag = mean(mean_lag_per_sim),
                  sd_mean_lag = sd(mean_lag_per_sim)) 
        
      }, simplify = FALSE) %>%
        bind_rows() %>%
        mutate(n = n)
      
    })
  })

convergence_summary <- convergence %>%
  group_by(beta, synchrony, parameter, n) %>%
  summarise(across(c(mean_lag, sd_mean_lag),
                   list(mean = mean,
                        lower = ~ quantile(.x, 0.025),
                        upper = ~ quantile(.x, 0.975))),
            .groups = "drop") %>%
  mutate(mean_width = mean_lag_upper - mean_lag_lower,
         sd_width = sd_mean_lag_upper - sd_mean_lag_lower)

## plot results
## leading edge
###########################
## converence of mean lag
convergence %>% 
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q95_y") %>%
  ggplot(aes(x = n, y = mean_lag, colour = synchrony)) +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  theme_bw() +
  facet_grid(~beta) +
  labs(x = "Number of simulation replicates", y = "Mean lag estimate")

## convergence of sd of mean lag
convergence %>% 
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q95_y") %>%
  ggplot(aes(x = n, y = sd_mean_lag, colour = synchrony)) +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  theme_bw() +
  facet_grid(~beta) +
  labs(x = "Number of simulation replicates", y = "Sd mean lag estimate")

## subsampling interval width of mean lag 
convergence_summary %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q95_y") %>%
  ggplot(aes(x = n, y = mean_width, colour = synchrony)) +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  labs(x = "Number of simulation replicates",
       y = "Width of 95% subsampling interval",
       colour = "") +
  facet_grid(~beta) +
  theme_bw()

## convergence of sd of mean lag
convergence_summary %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q95_y") %>%
  ggplot(aes(x = n, y = sd_width, colour = synchrony)) +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  labs(x = "Number of simulation replicates",
       y = "Width of 95% subsampling interval",
       colour = "") +
  facet_grid(~beta) +
  theme_bw()

## trailing edge
###########################
## converence of mean lag
convergence %>% 
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q5_y") %>%
  ggplot(aes(x = n, y = mean_lag, colour = synchrony)) +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  theme_bw() +
  facet_grid(~beta) +
  labs(x = "Number of simulation replicates", y = "Mean lag estimate")

## convergence of sd of mean lag
convergence %>% 
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q5_y") %>%
  ggplot(aes(x = n, y = sd_mean_lag, colour = synchrony)) +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  theme_bw() +
  facet_grid(~beta) +
  labs(x = "Number of simulation replicates", y = "Sd mean lag estimate")

## subsampling interval width of mean lag 
convergence_summary %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q5_y") %>%
  ggplot(aes(x = n, y = mean_width, colour = synchrony)) +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  labs(x = "Number of simulation replicates",
       y = "Width of 95% subsampling interval",
       colour = "") +
  facet_grid(~beta) +
  theme_bw()

## convergence of sd of mean lag
convergence_summary %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q5_y") %>%
  ggplot(aes(x = n, y = sd_width, colour = synchrony)) +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  labs(x = "Number of simulation replicates",
       y = "Width of 95% subsampling interval",
       colour = "") +
  facet_grid(~beta) +
  theme_bw()


##############################
##         quantify         ##
##############################
## calculate change in uncertainty with increasing replicates 
## relative reduction in width of the 95% subsampling interval between successive sample sizes
## values below 0.05 = increasing the number of replicates reduces uncertainty by less than 5%
convergence_check <- convergence_summary %>%
  arrange(beta, synchrony, parameter, n) %>%
  group_by(beta, synchrony, parameter) %>%
  mutate(relative_reduction_mean = (lag(mean_width) - mean_width) / lag(mean_width),
         relative_reduction_sd = (lag(sd_width) - sd_width) / lag(sd_width))

## leading edge 
#####################
## mean lag
convergence_check %>%
  filter(n != max(n_reps), n != min(n_reps)) %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q95_y") %>%
  ggplot(aes(x = n, y = relative_reduction_mean, colour = synchrony)) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  facet_wrap(~beta) +
  labs(x = "Number of replicates",
    y = "Relative reduction in interval width", 
    colour = "") +
  theme_bw() +
  scale_y_continuous(limits = c(0,1))

## sd mean lag
convergence_check %>%
  filter(n != max(n_reps), n != min(n_reps)) %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q95_y") %>%
  ggplot(aes(x = n, y = relative_reduction_sd, colour = synchrony)) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  facet_wrap(~beta) +
  labs(x = "Number of replicates",
       y = "Relative reduction in interval width", 
       colour = "") +
  theme_bw() +
  scale_y_continuous(limits = c(0,1))

## trailing edge 
#####################
## mean lag
convergence_check %>%
  filter(n != max(n_reps), n != min(n_reps)) %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q5_y") %>%
  ggplot(aes(x = n, y = relative_reduction_mean, colour = synchrony)) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  facet_wrap(~beta) +
  labs(x = "Number of replicates",
       y = "Relative reduction in interval width", 
       colour = "") +
  theme_bw() +
  scale_y_continuous(limits = c(0,1))

## sd mean lag
convergence_check %>%
  filter(n != max(n_reps), n != min(n_reps)) %>%
  mutate(beta = paste0("Spectral exponent: ", beta)) %>%
  filter(parameter == "q5_y") %>%
  ggplot(aes(x = n, y = relative_reduction_sd, colour = synchrony)) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_line() +
  geom_point() +
  scale_color_manual(values = c("#4fb2e5ff", "#1875a5ff")) +
  facet_wrap(~beta) +
  labs(x = "Number of replicates",
       y = "Relative reduction in interval width", 
       colour = "") +
  theme_bw() +
  scale_y_continuous(limits = c(0,1))






