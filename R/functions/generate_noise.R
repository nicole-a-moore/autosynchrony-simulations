## function to create multiple time series of 1/f noise 
## the time series that are returned are of length L
## have spectral exponent equal to the parameter beta 
## and vary in their synchrony according to the synchrony parameter, p 
## when p = 1, all are synchronous 
## when p = 0, all are asynchronous
## method adapted from Lögdberg & Wennergren and Cuddington & Yodzis
generate_noise <- function(beta, ## spectral exponent, between 0 (low autocorelation) and 1 (high autocorrelation)
                           p, ## synchrony parameter, between 0 (low synchrony) and 1 (high synchrony)
                           n_ts, ## the number of unique time series to create
                           L1, ## the length of each time series 
                           L2, 
                           sigma
){
  
  ## for each requested time series:
  list_ts <- list()
  list_colours <- list()
  x = 1
  while(x <= n_ts) {
  
    ## for the first time series  
    if(x == 1) {
      ## set a shared random element of phase:
      randf <- runif(524288, 0, 2*pi) 
      
      ## first, create time series with beta = 0 p = 1 to generate stable range 
      ## create a series of 1/fB noise as described in Cuddington and Yodzis but without noise
      f = 1:524288 ## frequencies 
      a_stable <- 1/(f^(0/2)) ### amplitudes = 1/f^beta/2 
      
      ## now create noise of specified colour & synchrony 
      ## create a series of 1/fB noise as described in Cuddington and Yodzis but without noise
      f = 1:524288 ## frequencies 
      a <- 1/(f^(beta/2)) ### amplitudes = 1/f^beta/2 
    }
    
    ## apply phase shift
    phases_stable <- randf + (1-0)*runif(524288, 0, 2*pi)
    phases <- randf + (1-p)*runif(524288, 0, 2*pi)
    
    ## calculate wave coeffs and inverse dft
    complex_stable <- a_stable*(cos(phases_stable) + 1i * sin(phases_stable)) ## complex coefficients
    noise_stable <- Re(fft(complex_stable, inverse = TRUE))[1:L1] 
    ## inverse fast fourier transform the coefficients to get the temporal noise series
    ## crop the noise series to first 1 - L1 points
    
    complex <- a*(cos(phases) + 1i*sin(phases)) ## complex coefficients
    noise_shifting <- Re(fft(complex, inverse = TRUE))[1:L2] 
    ## inverse fast fourier transform the coefficients to get the temporal noise series
    ## crop the noise series to first 1 - L2 points
    
    ## remove mean and set standard deviation:
    noise_stable <- noise_stable*1/sqrt(var(noise_stable))*sqrt(sigma^2)
    noise_stable <- noise_stable - mean(noise_stable)
    #plot(x = 1:L1, y = noise_stable)
    noise_shifting <- noise_shifting*1/sqrt(var(noise_shifting))*sqrt(sigma^2)
    noise_shifting <- noise_shifting - mean(noise_shifting)
    #noise_shifting(x = 1:L2, y = noise_shifting)
    noise = c(noise_stable, noise_shifting)
    #plot(x = 1:(L1+L2), y = noise)
    
    ## remove mean from stable and shifting period separately
    noise[1:L1] = noise[1:L1] - mean(noise[1:L1])
    noise[(L1+1):(L2+L1)] = noise[(L1+1):(L2+L1)] - mean(noise[(L1+1):(L2+L1)])
    #plot(x = 1:(L1+L2), y = noise)
    
    ## estimate noise colour from a linear regression of power spectrum:
    l <- length(noise_shifting)
    dft <- fft(noise_shifting)/l
    amp <- sqrt(Im(dft[-1])^2 + Re(dft[-1])^2) ## get rid of first term (represents DC component - y axis shift)
    amp <- amp[1:(l/2)]	## remove second half of amplitudes (negative half)
    freq <- 1:(l/2)/l ## sampling frequency = period(1 day, 2 days, 3 days.... L/2 days) / length of time series 
    
    ## create periodogram data by squaring amplitude of FFT output
    spectral <- data.frame(freq = freq, power = amp^2)
    
    # ggplot2::ggplot(data = spectral, ggplot2::aes(x = freq, y = power)) + ggplot2::geom_line() +
    #   ggplot2::scale_y_log10() + ggplot2::scale_x_log10() + ggplot2::geom_smooth(method = "lm") +
    #   ggplot2::theme_minimal()
    
    true_colour <- lm(data = spectral, log(power) ~ log(freq))
    
    ## save 
    list_ts[[x]] <- noise
    list_colours[[x]] <- as.numeric(true_colour$coefficients[2])
    
    x = x + 1
  }
  
  return(list(list_ts, list_colours))
}

