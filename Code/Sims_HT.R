rm(list = ls())
library(here)
library(mvtnorm)
library(parallel)
library(Rcpp)
library(RcppNumerical)
library(tidyverse)
library(profvis)

source(here::here("Code", "Helper_Functions.R"))
sourceCpp(here::here("Code", "numIntegrate.cpp"))

# TEMP
st <- 100


######################################################
##                    constants                     ##
######################################################

# seed
seed <- 2024
set.seed(seed)

riskPath <- TRUE

K <- 8        # number of active treatments
N <- 5000     # eventual number of people in the trial
numIterations <- 1    # number of iterations

# hyperparameters (no covariance across potential outcomes for now)
trueMeans <- runif(K + 1, 0, 0.2)
trueVars <- trueMeans*(1 - trueMeans)
causalEffects <- trueMeans[2:(K + 1)] - trueMeans[1]
lr <- 1

# for parallelization
no.cores <- detectCores() - 1

# track speed
time.start <- Sys.time()

######################################################
##                   sampling loop                  ##
######################################################

results <- lapply(1:numIterations, FUN = function(iter) {
#results <- mclapply(1:numIterations, FUN = function(iter) {

  # print progress
  if (iter %% 10 == 0)
    system(sprintf('echo "%s"', iter))

  # sample all the potential outcomes
  set.seed(seed + iter)
  pos <- rmvnorm(N, mean = trueMeans, sigma = diag(trueVars))

  ######################################################
  ##         trial design 1: equal allocation         ##
  ######################################################

  # vectors to store data as we go
  runningSums <- rep(0, K + 1)
  runningSquareSums <- rep(0, K + 1)
  runningSampleSizes <- rep(0, K + 1)

  # run the "trial"
  runningResults.eq <- lapply(1:N, FUN = function(i) {

    # randomly sample for each new arrival
    W <- sample(1:(K + 1), 1)

    # get the observed outcome
    Y <- pos[i, W]

    # update all the running data
    runningSums[W] <<- runningSums[W] + Y
    runningSquareSums[W] <<- runningSquareSums[W] + Y^2
    runningSampleSizes[W] <<- runningSampleSizes[W] + 1

    # return the current estimates
    meanEsts <- runningSums/runningSampleSizes
    varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
                runningSampleSizes

    list(ests = meanEsts[-1] - meanEsts[1],
         vars = varEsts[-1] + varEsts[1])
  })
  data.eq <- meanRisks(runningResults.eq, causalEffects)

  ##########################################################
  ##         trial design 3: EB risk minimization         ##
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
      #browser()
      #grad2 <- jsRiskWrapperGradient.ht.cpp(trainedP, priorPs, sum(wVals), means, meanSqs)
      grad <- jsRiskWrapperGradient.ht(trainedP, priorPs, sum(wVals), means, meanSqs)
      update <- trainedP - lr*grad

      # project onto the constraints
      trainedP <<- update - 1/(K + 1)*(sum(update) - sum(trainedP))
      pVals <<- rbind(pVals, trainedP)

      if(i %% 1000 == 0) {
        print(trainedP)
        print(i)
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
      sigma <- rep(1, K) # hacky fix for now
    }

    # return means and variances
    list(ests = htEsts[-1] - htEsts[1],
         vars = sigma)
  })

  data.rm <- meanRisks(runningResults.rm, causalEffects)

  # return everything
  return(data.frame(diffEstRisks.eq = data.eq$diffEstRisks,
             jsEstRisks.eq = data.eq$jsEstRisks,
          #   diffEstRisks.ney = data.ney$diffEstRisks,
          #   jsEstRisks.ney = data.ney$jsEstRisks,
             diffEstRisks.rm = data.rm$diffEstRisks,
             jsEstRisks.rm = data.rm$jsEstRisks))#,
          #   diffEstRisks.co = data.co$diffEstRisks,
          #   jsEstRisks.co = data.co$jsEstRisks))

})#, mc.cores = no.cores)

# get the averages
paths <- data.frame(
  sapply(c('diffEstRisks.eq', 'jsEstRisks.eq',
           #'diffEstRisks.ney', 'jsEstRisks.ney',
           'diffEstRisks.rm', 'jsEstRisks.rm'
           #'diffEstRisks.co', 'jsEstRisks.co'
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
#  lines(x = 1:N, y = paths$diffEstRisks.ney, lwd = 3, col = 'green')
#  lines(x = 1:N, y = paths$jsEstRisks.ney, lwd = 3, col = 'purple')
  lines(x = 1:N, y = paths$diffEstRisks.rm, lwd = 3, col = 'orange')
  lines(x = 1:N, y = paths$jsEstRisks.rm, lwd = 3, col = 'gold')
}

# # plot the risk ratios
# riskRatios <- paths/matrix(paths[,1], ncol = 6, nrow = N, byrow = FALSE)
#
# # wrangling for plotting
# riskRatios$unit <- 1:N
# riskRatiosPlot <- riskRatios %>%
#   pivot_longer(diffEstRisks.eq:jsEstRisks.co) %>%
#   mutate(design = name) %>%
#   separate(name, c("estimator", "allocation"), sep = "EstRisks") %>%
#   relocate(design, .after = unit) %>%
#   mutate(allocation = str_sub(allocation, start = 2, end = 3)) %>%
#   mutate(estimator = forcats::as_factor(estimator)) %>%
#   mutate(allocation = forcats::as_factor(allocation)) %>%
#   mutate(estimator = forcats::fct_recode(estimator,
#     "Difference in Means" = "diff",
#     "James-Stein" = "js"
#   )) %>%
#   mutate(allocation = forcats::fct_recode(allocation,
#     "Equal Allocation" = "eq",
#     "Neyman Allocation" = "ne",
#     "Risk Minimization" = "rm",
#     "Clip-OGD" = "co"
#   ))
#
# # remove any crazy values that make plotting annoying
# ylimits <- c(quantile(riskRatiosLong$value, 0.025, na.rm = TRUE),
#              quantile(riskRatiosLong$value, 0.995, na.rm = TRUE))
#
# ggplot(riskRatiosPlot, aes(x = unit, y = value,
#                            group = design,
#                            color = allocation,
#                            linetype = estimator)) +
#   geom_line() +
#   ggtitle("Risk Ratios") +
#   geom_vline(xintercept = st)
#
# plot(x = 1:N, y = riskRatios$diffEstRisks.eq, lwd = 3, col = 'blue',
#      type = 'l', ylim = c(0, 1.6))
# lines(x = 1:N, y = riskRatios$jsEstRisks.eq, lwd = 3, col = 'red')
# lines(x = 1:N, y = riskRatios$diffEstRisks.ney, lwd = 3, col = 'green')
# lines(x = 1:N, y = riskRatios$jsEstRisks.ney, lwd = 3, col = 'purple')
# lines(x = 1:N, y = riskRatios$diffEsts.rm, lwd = 3, col = 'orange')
# lines(x = 1:N, y = riskRatios$jsEstRisks.rm, lwd = 3, col = 'gold')
# lines(x = 1:N, y = riskRatios$diffEsts.co, lwd = 3, col = 'darkgreen')
# lines(x = 1:N, y = riskRatios$jsEstRisks.co, lwd = 3, col = 'darkblue')
