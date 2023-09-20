rm(list = ls())
library(mvtnorm)
library(parallel)
library(Rcpp)

setwd("~/Dropbox/Active Research/Adaptive Online Designs for Multi-Armed Trials/Code/Code v3/")
source("Helper Functions.R")
sourceCpp("numIntegrate.cpp")

######################################################
##                    constants                     ## 
######################################################

set.seed(2022)

riskPath <- FALSE
K <- 10     # number of treatments
N <- 2500   # eventual number of people in the trial 
st <- 250   # number of people in the trial at which point we report results
interval <- N - st      # interval at which to update parameters
numIterations <- 500    # number of iterations

# hyperparameters (no covariance across potential outcomes for now)
means <- runif(K + 1, 0, 1)
variances <- means*(1 - means)
causalEffects <- means[2:(K + 1)] - means[1]

######################################################
##                   sampling loop                  ## 
######################################################

#results <- lapply(1:numIterations, FUN = function(iter) {
results <- mclapply(1:numIterations, FUN = function(iter) {

  # print progress
  if(iter %% 10 == 0)
    system(sprintf('echo "%s"', iter))
  
  # sample all the potential outcomes
  pos <- rmvnorm(N, mean = means, sigma = diag(variances))
  
  ######################################################
  ##         trial design 1: equal allocation         ##
  ######################################################
  
  # vectors to store data as we go
  runningSums <- rep(0, K + 1)
  runningSquareSums <- rep(0, K + 1)
  runningSampleSizes <- rep(0, K + 1)
  
  # run the "trial"
  runningResults.eq <- lapply(1:N, FUN = function(i) {
    
    # iterate through treatments sequentially for each new arrival
    W <- i %% (K + 1)
    
    # get the observed outcome
    Y <- pos[i, W + 1]
    
    # update all the running data
    runningSums[W + 1] <<- runningSums[W + 1] + Y
    runningSquareSums[W + 1] <<- runningSquareSums[W + 1] + Y^2
    runningSampleSizes[W + 1] <<- runningSampleSizes[W + 1] + 1
    
    # return the current estimates 
    meanEsts <- runningSums/runningSampleSizes
    varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2)/runningSampleSizes
    
    list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
         diffInMeansVars = varEsts[-1] + varEsts[1])
  })
  
  data.eq <- meanRisks(runningResults.eq, causalEffects) 

  #######################################################
  ##         trial design 2: neyman allocation         ##
  #######################################################
  
  # vectors to store data as we go
  runningSums <- rep(0, K + 1)
  runningSquareSums <- rep(0, K + 1)
  runningSampleSizes <- rep(0, K + 1)
  probs <- rep(NA, K)
  
  # run the "trial"
  runningResults.ney <- lapply(1:N, FUN = function(i) {
    
    # assignments differ after a burn in period
    if(i < st) 
      W <- i %% (K + 1)
    # choose assignments to minimize estimated statistical risk
    else {
      
      v.ests <- (runningSquareSums/runningSampleSizes - (runningSums/runningSampleSizes)^2)
      W <- which.min(sapply(0:K, FUN = function(k) {
        
        ss <- runningSampleSizes
        ss[k + 1] <- ss[k + 1] + 1
        
        var.ests <- v.ests/ss
        sum(var.ests[-1] + var.ests[1])
      })) - 1
    }
    
    # get the "outcome"
    Y <- pos[i, W + 1]
    
    # update all the running data
    runningSums[W + 1] <<- runningSums[W + 1] + Y
    runningSquareSums[W + 1] <<- runningSquareSums[W + 1] + Y^2
    runningSampleSizes[W + 1] <<- runningSampleSizes[W + 1] + 1
    
    # return the current estimates 
    meanEsts <- runningSums/runningSampleSizes
    varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2)/runningSampleSizes
    
    list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
         diffInMeansVars = varEsts[-1] + varEsts[1])
  })
  
  data.ney <- meanRisks(runningResults.ney, causalEffects) 

  #######################################################
  ##         trial design 3: risk minimization         ##
  #######################################################
  
  # vectors to store data as we go
  runningSums <- rep(0, K + 1)
  runningSquareSums <- rep(0, K + 1)
  runningSampleSizes <- rep(0, K + 1)
  probs <- rep(NA, K)
  
  # run the "trial"
  runningResults.rm <- lapply(1:N, FUN = function(i) {
    
    # assignments differ after a burn in period
    if(i < st) 
      W <- i %% (K + 1)
    # choose assignments to minimize estimated statistical risk
    else {
      
      mean.ests <- runningSums/runningSampleSizes
      v.ests <- (runningSquareSums/runningSampleSizes - (runningSums/runningSampleSizes)^2)
      
      W <- which.min(sapply(0:K, FUN = function(k) {
        
        ss <- runningSampleSizes
        ss[k + 1] <- ss[k + 1] + 1
  
        jsRiskWrapper.rcpp(ss, means, variances)
      })) - 1
    }
    
    # get the "outcome"
    Y <- pos[i, W + 1]
    
    # update all the running data
    runningSums[W + 1] <<- runningSums[W + 1] + Y
    runningSquareSums[W + 1] <<- runningSquareSums[W + 1] + Y^2
    runningSampleSizes[W + 1] <<- runningSampleSizes[W + 1] + 1
    
    # return the current estimates 
    meanEsts <- runningSums/runningSampleSizes
    varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2)/runningSampleSizes
    
    list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
         diffInMeansVars = varEsts[-1] + varEsts[1])
  })
  
  data.rm <- meanRisks(runningResults.rm, causalEffects) 
  
  # return everything
  data.frame(diffEstRisks.eq = data.eq$diffEstRisks, jsEstRisks.eq = data.eq$jsEstRisks,
        diffEstRisks.ney = data.ney$diffEstRisks, jsEstRisks.ney = data.ney$jsEstRisks,
        diffEsts.rm = data.rm$diffEstRisks, jsEstRisks.rm = data.rm$jsEstRisks)
  
}, mc.cores = 5)

# get the averages
paths <- data.frame(sapply(c('diffEstRisks.eq', 'jsEstRisks.eq', 'diffEstRisks.ney', 
                             'jsEstRisks.ney', 'diffEsts.rm', 'jsEstRisks.rm'), FUN = function(name) {
  rowMeans(sapply(results, FUN = function(x) {x[[name]]}))
}))

# plot the risk trajectories
if(riskPath) {
  plot(x = 1:N, y = paths$diffEstRisks.eq, lwd = 3, log = 'y', col = 'blue', type = 'l', 
       ylim = c(1e-3, 5))
  lines(x = 1:N, y = paths$jsEstRisks.eq, lwd = 3, col = 'red')
  lines(x = 1:N, y = paths$diffEstRisks.ney, lwd = 3, col = 'green')
  lines(x = 1:N, y = paths$jsEstRisks.ney, lwd = 3, col = 'purple')
  lines(x = 1:N, y = paths$diffEsts.rm, lwd = 3, col = 'orange')
  lines(x = 1:N, y = paths$jsEstRisks.rm, lwd = 3, col = 'gold')
}

# plot the risk ratios
riskRatios <- paths/matrix(paths[,1], ncol = 6, nrow = N, byrow = FALSE)
plot(x = 1:N, y = riskRatios$diffEstRisks.eq, lwd = 3, col = 'blue', type = 'l', ylim = c(0, 1.6))
lines(x = 1:N, y = riskRatios$jsEstRisks.eq, lwd = 3, col = 'red')
lines(x = 1:N, y = riskRatios$diffEstRisks.ney, lwd = 3, col = 'green')
lines(x = 1:N, y = riskRatios$jsEstRisks.ney, lwd = 3, col = 'purple')
lines(x = 1:N, y = riskRatios$diffEsts.rm, lwd = 3, col = 'orange')
lines(x = 1:N, y = riskRatios$jsEstRisks.rm, lwd = 3, col = 'gold')

