rm(list = ls())
library(here)
library(mvtnorm)
library(parallel)
library(Rcpp)
library(RcppNumerical)
library(tidyverse)
library(profvis)

source(here::here("Code", "Helper_Functions.R"))
source(here::here("Code/Evan Exploratory Separate Code", "Constants.R"))
sourceCpp(here::here("Code", "numIntegrate.cpp"))

# for parallelization
no.cores <- detectCores() - 1

# track speed
time.start <- Sys.time()

######################################################
##                   sampling loop                  ##
######################################################

results <- lapply(1:numIterations, FUN = function(iter) {

  # print progress
  if (iter %% 10 == 0)
    system(sprintf('echo "%s"', iter))

  # sample all the potential outcomes
  set.seed(seed + iter)
  pos <- rmvnorm(N, mean = trueMeans, sigma = diag(trueVars))

  ######################################################
  ##         trial design 1: equal allocation         ##
  ######################################################

  # run the "trial"
  runningResults.eq <- lapply(1:N, FUN = function(i) {

    # construct the objects needed to build the estimates
    pVals <- rep(1/(K + 1), K + 1)
    W <- t(rmultinom(1, 1, pVals))
    list(pVals = pVals,
         W = W,
         Y = sum(pos[i, ] * W))

  })

  # extract summary statistics
  ss.eq <- summaryStats(runningResults.eq, pos)

  # obtain the risks
  results.eq <- meanRisks_ss(ss.eq, causalEffects)

  browser()

  ##########################################################
  ##         trial design 2: EB risk minimization         ##
  ##########################################################

  # prepare for HT estimation
  pVals <- matrix(1/(K + 1), nrow = st, ncol = K + 1) # burn in period
  wVals <- c()
  yVals <- c()
  trainedP <- rep(1/(K+1), K+1)

  # run the "trial"
  runningResults.rm <- lapply(1:N, FUN = function(i) {

    # choose assignments to minimize estimated statistical risk
    if(i > st) {

      # preliminaries
      means <- colMeans(yVals * wVals/pVals[1:(i-1),])
      meanSqs <- colMeans(yVals^2 * wVals/pVals[1:(i-1),])
      priorPs <- pVals[1:(i-1),]

      # do a gradient step on p
      grad <- jsRiskWrapperGradient.ht.cpp(trainedP, priorPs, sum(wVals), means, meanSqs)
      update <- trainedP - lr*grad

      # project onto the constraints
      trainedP <<- update - 1/(K + 1)*(sum(update) - sum(trainedP))
      pVals <<- rbind(pVals, trainedP)

      if(i %% 1000 == 0) {
        print(trainedP)
      }
    }

    # get the treatment assignment
    W <- t(rmultinom(1, 1, pVals[i,]))
    wVals <<- rbind(wVals, W)

    # get the "outcome"
    Y <- sum(pos[i, ] * W)
    yVals <<- c(yVals, Y)

    # return the current estimates
    htEsts <- colMeans(yVals * wVals/pVals[1:i,])



    # get the variance estimate corresponding to each arm
    if(i > 1) {
      means <- colMeans(yVals * wVals/pVals[1:i,])
      meanSqs <- colMeans(yVals^2 * wVals/pVals[1:i,])
      armSqTerms <- meanSqs * colSums(1/pVals[1:i,])
      contrastTerms <- (means[-1] - means[1])^2
      sigma <- 1/i^2*(armSqTerms[-1] + armSqTerms[1] + 1/i*contrastTerms)
    } else{
      sigma <- rep(1, K) # hacky fix for now (USE DROP = FALSE)
    }

    # return means and variances
    list(ests = htEsts[-1] - htEsts[1],
         vars = sigma)
  })

  data.rm <- meanRisks(runningResults.rm, causalEffects)

  # return everything
  return(data.frame(diffEstRisks.eq = data.eq$diffEstRisks,
             jsEstRisks.eq = data.eq$jsEstRisks,
             diffEstRisks.rm = data.rm$diffEstRisks,
             jsEstRisks.rm = data.rm$jsEstRisks))#,


})

# get the averages
paths <- data.frame(
  sapply(c('diffEstRisks.eq', 'jsEstRisks.eq',
           'diffEstRisks.rm', 'jsEstRisks.rm'
           ),
  FUN = function(name) {
  rowMeans(sapply(results, FUN = function(x) {x[[name]]}))
}))

time.stop <- Sys.time()
print(difftime(time.stop, time.start))

# plot the risk trajectories
if (riskPath) {
  plot(x = 1:N, y = paths$diffEstRisks.eq, lwd = 3, log = 'y',
       col = 'blue', type = 'l', ylim = c(1e-3, 5))
  lines(x = 1:N, y = paths$jsEstRisks.eq, lwd = 3, col = 'red')
  lines(x = 1:N, y = paths$diffEstRisks.rm, lwd = 3, col = 'orange')
  lines(x = 1:N, y = paths$jsEstRisks.rm, lwd = 3, col = 'gold')
}

