rm(list = ls())
library(here)
library(mvtnorm)
library(parallel)
library(Rcpp)
library(RcppNumerical)
library(tidyverse)

source(here::here("Code", "Helper_Functions.R"))
sourceCpp(here::here("Code", "numIntegrate.cpp"))

######################################################
##                    constants                     ##
######################################################

seed <- 2022

riskPath <- FALSE
K <- 1    # number of active treatments
N <- 2000   # eventual number of people in the trial
st <- 100   # number of people in the trial at which point we report results
# interval <- N - st      # interval at which to update parameters
numIterations <- 4    # number of iterations
runParallel <- FALSE # whether to run parallel or not

# which algorithms to run
run.eq   <- TRUE # equal allocation
run.ney  <- TRUE # Neyman allocation
run.rm   <- TRUE # risk minimization
run.rmr  <- TRUE # risk minimization with randomness
run.cogd <- TRUE # clip ogd (only works for K = 1)

# hyperparameters (no covariance across potential outcomes for now)
# means <- runif(K + 1, 1, 2)
# variances <- means*(1 - means)
# causalEffects <- means[2:(K + 1)] - means[1]

# fixed hyperparameters: K = 6
means <- c(0, 1, 1, 1, 2, 2, 2)
variances <- c(rep(1, 4), rep(2, 3))
causalEffects <- means[2:(K + 1)] - means[1]

# fixed hyperparameters: K = 1
means <- c(0, 2)
variances <- c(1, 2)
causalEffects <- means[2:(K + 1)] - means[1]

# for parallelization
no.cores <- detectCores() - 1

# track speed
time.start <- Sys.time()
# bonus: unique identifier for simulation run
run <- format(time.start, format = '%Y%m%d_%H%M')

######################################################
##                   sampling loop                  ##
######################################################

<<<<<<< Updated upstream
runLoop <- function(iter) {
=======
results <- lapply(1:numIterations, FUN = function(iter) {
#results <- mclapply(1:numIterations, FUN = function(iter) {
>>>>>>> Stashed changes

  # print progress
  if (iter %% 10 == 0)
  {
    system(sprintf('echo "%s"', iter))
  }

  # sample all the potential outcomes
  set.seed(seed + iter)
  pos <- rmvnorm(N, mean = means, sigma = diag(variances))

  ######################################################
  ##         trial design 1: equal allocation         ##
  ######################################################

  if (run.eq)
  {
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
      varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
        runningSampleSizes

      return(list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
                  diffInMeansVars = varEsts[-1] + varEsts[1]))
    })

    data.eq <- meanRisks(runningResults.eq, causalEffects)

  } else
  {
    data.eq <- list(diffEstRisks = rep(NA, N),
                    jsEstRisks = rep(NA, N))
  }

<<<<<<< Updated upstream
=======
  browser()
  data.eq <- meanRisks(runningResults.eq, causalEffects)
>>>>>>> Stashed changes

  #######################################################
  ##         trial design 2: neyman allocation         ##
  #######################################################

  if (run.ney)
  {
    # vectors to store data as we go
    runningSums <- rep(0, K + 1)
    runningSquareSums <- rep(0, K + 1)
    runningSampleSizes <- rep(0, K + 1)
    probs <- rep(NA, K)

    # run the "trial"
    runningResults.ney <- lapply(1:N, FUN = function(i) {

      # assignments differ after a burn in period
      if (i < st) {
        W <- i %% (K + 1)
      }
      # choose assignments proportional to variances
      else {

        v.ests <- (runningSquareSums/runningSampleSizes -
                     (runningSums/runningSampleSizes)^2)
        W <- which.min(sapply(0:K, FUN = function(k) {

          ss <- runningSampleSizes
          ss[k + 1] <- ss[k + 1] + 1

          var.ests <- v.ests/ss
          return(sum(var.ests[-1] + var.ests[1]))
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
      varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
        runningSampleSizes

      return(list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
                  diffInMeansVars = varEsts[-1] + varEsts[1]))
    })

    data.ney <- meanRisks(runningResults.ney, causalEffects)

  } else
  {
    data.ney <- list(diffEstRisks = rep(NA, N),
                     jsEstRisks = rep(NA, N))
  }


  #######################################################
  ##         trial design 3: risk minimization         ##
  #######################################################

  if (run.rm)
  {
    # vectors to store data as we go
    runningSums <- rep(0, K + 1)
    runningSquareSums <- rep(0, K + 1)
    runningSampleSizes <- rep(0, K + 1)
    probs <- rep(NA, K)

    # run the "trial"
    runningResults.rm <- lapply(1:N, FUN = function(i) {

      # assignments differ after a burn in period
      if (i < st) {
        W <- i %% (K + 1)
      }
      # choose assignments to minimize estimated statistical risk
      else {

        mean.ests <- runningSums/runningSampleSizes
        v.ests <- (runningSquareSums/runningSampleSizes -
                     (runningSums/runningSampleSizes)^2)

        riskFunction <- function(k)
        {
          ss <- runningSampleSizes
          ss[k + 1] <- ss[k + 1] + 1
          return(jsRiskWrapper.rcpp(ss, means, variances))
        }
        risks <- sapply(0:K, riskFunction)
        W <- which.min(risks) - 1
      }

      # get the "outcome"
      Y <- pos[i, W + 1]

      # update all the running data
      runningSums[W + 1] <<- runningSums[W + 1] + Y
      runningSquareSums[W + 1] <<- runningSquareSums[W + 1] + Y^2
      runningSampleSizes[W + 1] <<- runningSampleSizes[W + 1] + 1

      # return the current estimates
      meanEsts <- runningSums/runningSampleSizes
      varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
        runningSampleSizes

      return(list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
                  diffInMeansVars = varEsts[-1] + varEsts[1]))
    })

    data.rm <- meanRisks(runningResults.rm, causalEffects)
  } else
  {
    data.rm <- list(diffEstRisks = rep(NA, N),
                    jsEstRisks = rep(NA, N))
  }

  #######################################################
  ##         trial design 4: risk minimization         ##
  ##         with randomness                           ##
  #######################################################

  if (run.rmr)
  {
    # vectors to store data as we go
    runningSums <- rep(0, K + 1)
    runningSquareSums <- rep(0, K + 1)
    runningSampleSizes <- rep(0, K + 1)
    probs <- rep(NA, K)

    # run the "trial"
    runningResults.rmr <- lapply(1:N, FUN = function(i) {

      # assignments differ after a burn in period
      if (i < st) {
        W <- i %% (K + 1)
      }
      # choose assignments to minimize estimated statistical risk
      else {

        mean.ests <- runningSums/runningSampleSizes
        v.ests <- (runningSquareSums/runningSampleSizes -
                     (runningSums/runningSampleSizes)^2)

        risk.function <- function(k)
        {
          ss <- runningSampleSizes
          ss[k + 1] <- ss[k + 1] + 1
          return(jsRiskWrapper.rcpp(ss, means, variances))
        }
        risks <- sapply(0:K, risk.function)
        probs <- risks/sum(risks)
        W <- which(c(rmultinom(n = 1, size = 1, prob = probs)) == 1) - 1
      }

      # get the "outcome"
      Y <- pos[i, W + 1]

      # update all the running data
      runningSums[W + 1] <<- runningSums[W + 1] + Y
      runningSquareSums[W + 1] <<- runningSquareSums[W + 1] + Y^2
      runningSampleSizes[W + 1] <<- runningSampleSizes[W + 1] + 1

      # return the current estimates
      meanEsts <- runningSums/runningSampleSizes
      varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
        runningSampleSizes

      return(list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
                  diffInMeansVars = varEsts[-1] + varEsts[1]))
    })

    data.rmr <- meanRisks(runningResults.rmr, causalEffects)
  } else
  {
    data.rmr <- list(diffEstRisks = rep(NA, N),
                     jsEstRisks = rep(NA, N))
  }


  #######################################################
  ##         trial design 5: clip-OGD                  ##
  #######################################################

  # only works for binary treatment
  if (K == 1 & run.cogd)
  {
    # vectors to store data as we go
    runningSums <- rep(0, K + 1)
    runningSquareSums <- rep(0, K + 1)
    runningSampleSizes <- rep(0, K + 1)
    probs <- rep(NA, K)

    # P_{t-1}
    P.prev <- 1/2
    # G_{t-1}
    G.prev <- 0
    # set parameters
    eta <- sqrt(1/N)
    alpha <- sqrt(5 * log(N))

    # how to calculate the treatment probability
    projection.operator <- function(c, x)
    {
      return(max(c(c, min(x, 1 - c))))
    }

    # run the "trial"
    runningResults.cogd <- lapply(1:N, FUN = function(i) {

      delta.t <- 1/2 * i^(-1/alpha)
      # treatment probability
      P.t <- projection.operator(delta.t, P.prev - eta * G.prev)
      # treatment assignment
      Z.t <- rbinom(n = 1, size = 1, prob = P.t)
      # get the observed "outcome"
      Y.t <- pos[i, Z.t + 1]
      # gradient estimator
      G.t <- Y.t^2 * ( (-ifelse(Z.t == 1, 1, 0) / (P.t^3) ) +
                         ( ifelse(Z.t == 0, 1, 0) / (1 - P.t^3) ) )
      # get ready for next iteration
      G.prev <- G.t

      # update all the running data
      runningSums[Z.t + 1] <<- runningSums[Z.t + 1] + Y.t
      runningSquareSums[Z.t + 1] <<- runningSquareSums[Z.t + 1] + Y.t^2
      runningSampleSizes[Z.t + 1] <<- runningSampleSizes[Z.t + 1] + 1

      # return the current estimates
      meanEsts <- runningSums/runningSampleSizes
      varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
        runningSampleSizes

      return(list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
                  diffInMeansVars = varEsts[-1] + varEsts[1]))
    })

    # co = clip-ogd
    data.cogd <- meanRisks(runningResults.cogd, causalEffects)
  } else
  {
    data.cogd <- list(diffEstRisks = rep(NA, N),
                      jsEstRisks = rep(NA, N))
  }

  # return everything
  return(data.frame(
    diffEstRisks.eq = data.eq$diffEstRisks,
    jsEstRisks.eq = data.eq$jsEstRisks,
    diffEstRisks.ney = data.ney$diffEstRisks,
    jsEstRisks.ney = data.ney$jsEstRisks,
    diffEstRisks.rm = data.rm$diffEstRisks,
    jsEstRisks.rm = data.rm$jsEstRisks,
    diffEstRisks.rmr = data.rmr$diffEstRisks,
    jsEstRisks.rmr = data.rmr$jsEstRisks,
    diffEstRisks.cogd = data.cogd$diffEstRisks,
    jsEstRisks.cogd = data.cogd$jsEstRisks
  ))

}

<<<<<<< Updated upstream
if (runParallel)
{
  results <- mclapply(1:numIterations, FUN = runLoop, mc.cores = no.cores)
} else
{
  results <- lapply(1:numIterations, FUN = runLoop)
}
=======
})#, mc.cores = no.cores)
>>>>>>> Stashed changes

# get the averages
paths <- data.frame(
  sapply(c('diffEstRisks.eq', 'jsEstRisks.eq',
           'diffEstRisks.ney', 'jsEstRisks.ney',
           'diffEstRisks.rm', 'jsEstRisks.rm',
           'diffEstRisks.rmr', 'jsEstRisks.rmr',
           'diffEstRisks.cogd', 'jsEstRisks.cogd'),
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
  lines(x = 1:N, y = paths$diffEstRisks.ney, lwd = 3, col = 'green')
  lines(x = 1:N, y = paths$jsEstRisks.ney, lwd = 3, col = 'purple')
  lines(x = 1:N, y = paths$diffEsts.rm, lwd = 3, col = 'orange')
  lines(x = 1:N, y = paths$jsEstRisks.rm, lwd = 3, col = 'gold')
}

# plot the risk ratios
riskRatios <- paths/matrix(paths[,1], ncol = 6, nrow = N, byrow = FALSE)
riskRatios$unit <- 1:N
# plot the raw risks
riskData <- paths
riskData$unit <- 1:N

riskPlotOut <- processPlotData(riskData)
riskRatiosPlotOut <- processPlotData(riskRatios)

# focus on the beginning and end of the plots
riskPlotDataEnd <- riskPlotOut$riskPlotData %>%
  filter(unit > N - 500)
riskPlotDataStart <- riskPlotOut$riskPlotData %>%
  filter(unit < 500 & unit > st)

# raw risk over all units
riskPlot1 <- createRiskPlot(
  riskPlotOut$riskPlotData,
  title = paste0("Risks\n", riskPlotOut$subtitle),
  ylab = "Risk",
  st = st
)
# just looking at the end of the series
riskPlot2 <- createRiskPlot(
  riskPlotDataEnd,
  title = paste0("Risks\n", riskPlotOut$subtitle),
  ylab = "Risk",
  st = NULL
)
# just looking at the beginning
riskPlot3 <- createRiskPlot(
  riskPlotDataStart,
  title = paste0("Risks\n", riskPlotOut$subtitle),
  ylab = "Risk",
  st = st
)

riskRatioPlot <- createRiskPlot(
  riskRatiosPlotOut$riskPlotData,
  title = paste0("Risk Ratios\n", riskRatiosPlotOut$subtitle),
  ylab = "Risk Ratio",
  st = st
)

print(riskPlot1)
print(riskPlot2)
print(riskPlot3)
print(riskRatioPlot)

# optional: save plots using run name
# ggsave(riskPlot1, width = 10, height = 8,
#        file = here::here(paste0("risk_raw_all", run, ".png")))
# ggsave(riskPlot2, width = 10, height = 8,
#        file = here::here(paste0("risk_raw_end", run, ".png")))
# ggsave(riskPlot3, width = 10, height = 8,
#        file = here::here(paste0("risk_raw_start", run, ".png")))
# ggsave(riskRatioPlot, width = 10, height = 8,
#        file = here::here(paste0("risk_ratio_all", run, ".png")))
