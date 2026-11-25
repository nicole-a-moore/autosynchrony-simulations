.libPaths( c( "~/projects/def-jsunday/nikkim/sdms/packages" , .libPaths() ) )
library(terra)
library(tidyverse)
terraOptions(threads = 1)

## load simulation function
source("01_simulate-range-shifts_nochange.R")

## list all parameters to vary
beta <-c(0, 0.5, 1, 1.5, 2, 2.5, 3)
p <- c(0, 1)
icp <- c(0.1, 0.7)
d <- c(0.1)
d_dist <- c(1,4,7)
sigma <- c(0.1, 0.2)
K <- c(200)
shift_rate <- c(0.2)
rep <- c(3)
r <- c(1)
fitness_gradient = c("asymptotic_negative", "asymptotic_zero", "linear_decline")

## create list of all combinations of parameters to vary 
sims = expand.grid(beta = beta,
                   p = p,
                   icp = icp,
                   d = d, 
                   d_dist = d_dist,
                   sigma = sigma,
                   K = K,
                   shift_rate = shift_rate,
                   rep = rep,
                   r = r, 
                   fitness_gradient = fitness_gradient)

## pick this job's row
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

## get this job's params
params <- sims[task_id, ]

## run one simulation
simulate_range_shifts_both_edges(
  beta = params$beta,
  p = params$p,
  icp = params$icp,
  d = params$d, 
  d_dist = params$d_dist,
  sigma = params$sigma,
  K = params$K,
  shift_rate = params$shift_rate,
  r = params$r,
  L = 2000, 
  nrow = 400,
  ncol = 10,
  rep = params$rep,
  fitness_gradient = params$fitness_gradient
)