.libPaths( c( "~/projects/def-jsunday/nikkim/sdms/packages" , .libPaths() ) )
library(terra)
library(tidyverse)
terraOptions(threads = 1)

## load simulation function
source("01_simulate-range-shifts.R")

## list all parameters to vary
## DISPERSAL
beta <-c(0, 0.5, 1, 1.5, 2, 2.5, 3)
p <- c(0, 1)
icp <- c(0.7)
d <- c(0.1)
d_dist <- c(1, 9)
ld <- c(0.01)
sigma <- c(0.2)
K <- c(200)
shift_rate <- c(0.1)
rep <- c(1)
r <- c(1:100)
fitness_gradient = c("asymptotic_negative", "linear_decline", "asymptotic_zero")
ncol <- c(10)

## create list of all combinations of parameters to vary 
sims = expand.grid(beta = beta,
                   p = p,
                   icp = icp,
                   d = d, 
                   d_dist = d_dist,
                   ld = ld,
                   sigma = sigma,
                   K = K,
                   shift_rate = shift_rate,
                   rep = rep,
                   r = r, 
                   fitness_gradient = fitness_gradient,
                   ncol = ncol)

## INTRASPECIFIC COMPETITION
beta <-c(0, 0.5, 1, 1.5, 2, 2.5, 3)
p <- c(0, 1)
icp <- c(0.3, 1.1)
d <- c(0.1)
d_dist <- c(4)
ld <- c(0.01)
sigma <- c(0.2)
K <- c(200)
shift_rate <- c(0.1)
rep <- c(1)
r <- c(1:100)
fitness_gradient = c("asymptotic_negative", "linear_decline", "asymptotic_zero")
ncol <- c(10)

sims2 = expand.grid(beta = beta,
                   p = p,
                   icp = icp,
                   d = d, 
                   d_dist = d_dist,
                   ld = ld,
                   sigma = sigma,
                   K = K,
                   shift_rate = shift_rate,
                   rep = rep,
                   r = r, 
                   fitness_gradient = fitness_gradient,
                   ncol = ncol)

## INTRASPECIFIC COMPETITION
beta <-c(0, 0.5, 1, 1.5, 2, 2.5, 3)
p <- c(0, 1)
icp <- c(0.7)
d <- c(0.1)
d_dist <- c(4)
ld <- c(0.01)
sigma <- c(0.2)
K <- c(200)
shift_rate <- c(0)
rep <- c(1)
r <- c(1:100)
fitness_gradient = c("asymptotic_negative", "linear_decline", "asymptotic_zero")
ncol <- c(10)

sims3 = expand.grid(beta = beta,
                    p = p,
                    icp = icp,
                    d = d, 
                    d_dist = d_dist,
                    ld = ld,
                    sigma = sigma,
                    K = K,
                    shift_rate = shift_rate,
                    rep = rep,
                    r = r, 
                    fitness_gradient = fitness_gradient,
                    ncol = ncol)


sims = rbind(sims, sims2) %>%
  rbind(., sims3)

## make all the directories 
paths <- file.path(paste0("output/", sims$fitness_gradient, "/raw-sims/p", sims$p, "_b", sims$beta, "_icp", sims$icp, "_K", sims$K, 
                          "_d", sims$d, "_ld", sims$ld, "_r", sims$r, "_d-dist", sims$d_dist, "_sigma", sims$sigma, "_shift-rate", 
                          sims$shift_rate, "_ncol", sims$ncol, "/rep", sims$rep))

## create folder for output 
for(i in paths) {
  if(!dir.exists(i)) {
    dir.create(i, showWarnings = FALSE, recursive = TRUE)
  }
}

sims$path = paths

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
  ld = params$ld,
  sigma = params$sigma,
  K = params$K,
  shift_rate = params$shift_rate,
  r = params$r,
  L = 2000, 
  nrow = 400,
  ncol = params$ncol,
  rep = params$rep,
  fitness_gradient = params$fitness_gradient,
  path = params$path
)