library(mvtnorm)
library(ggplot2)
library(stringr)
library(tidyr)

# constants
K <- 8
popSize <- 1e6
burnIn <- 24
numUnits <- 2000
numIters <- 500

# sample the potential outcomes 
V <- runif(K, 0, 10)
potentialOutcomes <- rmvnorm(1e6, rep(0, K), diag(V))

# run the adaptive experiment many times
simData <- sapply(1:numIters, FUN = function(iter) {
  
  if(iter %% 100 == 0)
    print(iter)
  
  # pre-sample the units
  unitIds <- sample(1:1e6, numUnits)
  sampledData <- rep_len(list(numeric()), K)
  
  # adaptive experiment loop
  for(i in 1:numUnits) {
    
    # adaptive assignment
    if(i <= burnIn) {
      W <- i %% 8 + 1
    } else {
      
      varEsts <- sapply(sampledData, var)
      ss <- sapply(sampledData, length)
      
      W <- which.max(varEsts/ss/(ss + 1))
    }
    
    # apply the treatment and obtain the outcome
    Y <- potentialOutcomes[unitIds[i], W]
    sampledData[[W]] <- c(sampledData[[W]], Y)
  }
  
  sapply(sampledData, length)
})

# compare against the true Neyman allocation
neyman_df <- tibble(
  arm   = paste("Arm", seq_along(V)),
  value = numUnits * sqrt(V) / sum(sqrt(V))
)

# plot things
data.frame(t(simData)) %>%
  tidyr::pivot_longer(everything(), names_to = "arm", values_to = "value") %>%
  mutate(arm = str_replace(arm, "^X", "Arm ")) %>%
  ggplot(aes(x = arm, y = value)) + 
  geom_boxplot() + 
  geom_point(
    data = neyman_df,
    aes(x = arm, y = value),
    color = "blue",
    size = 3
  ) +
  xlab("Treatment Assignment") +
  ylab("Sample Size") +
  ggtitle(paste0("Adaptive Greedy Neyman Designs: ", numIters, " Iterations"))

