.libPaths( c( "~/projects/def-jsunday/nikkim/sdms/packages" , .libPaths() ) )
library(terra)
library(tidyverse)
terraOptions(threads = 1)

source("functions/calculate_shift_params.R")

## get fitness gradients 
grad_dirs = list.files("output_both-edges_no-change", full.names = T)
fitness_gradient = list.files("output_both-edges_no-change")

## for each gradient 
for(i in 1:length(grad_dirs)) {
  
  ## make new directory
  files = list.files(paste0(grad_dirs[i], "/sim-results"), full.names = T)
  folders = list.files(paste0(grad_dirs[i], "/sim-results"))
  
  new_dir = paste0("output_both-edges_no-change/", fitness_gradient[i], "/shift-data")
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
    
    ## delete the file 
    file.remove(files[f])
    
    f = f + 1
  }
}

