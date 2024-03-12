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
N <- 200   # eventual number of people in the trial
st <- 100   # number of people in the trial at which point we report results
# KH: this doesn't do anything, correct?
interval <- N - st      # interval at which to update parameters
numIterations <- 20    # number of iterations

# hyperparameters (no covariance across potential outcomes for now)
# means <- runif(K + 1, 0, 1)
# variances <- means*(1 - means)
# causalEffects <- means[2:(K + 1)] - means[1]

# fixed hyperparameters
means <- c(0, 2)
variances <- rep(1, K + 1)
causalEffects <- means[2:(K + 1)] - means[1]

# for parallelization
no.cores <- detectCores() - 1

# track speed
time.start <- Sys.time()

######################################################
##                   sampling loop                  ##
######################################################

<<<<<<< HEAD
<<<<<<< Updated upstream
runLoop <- function(iter) {
=======
results <- lapply(1:numIterations, FUN = function(iter) {
#results <- mclapply(1:numIterations, FUN = function(iter) {
>>>>>>> Stashed changes
=======
#results <- lapply(1:numIterations, FUN = function(iter) {
results <- mclapply(1:numIterations, FUN = function(iter) {
>>>>>>> parent of 54e21ac (Merge pull request #4 from etrrosenman/kh/clipogd)

  # print progress
  if (iter %% 10 == 0)
    system(sprintf('echo "%s"', iter))

  # sample all the potential outcomes
  set.seed(seed + iter)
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
    varEsts <- (runningSquareSums/runningSampleSizes - meanEsts^2) /
                runningSampleSizes

    list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
         diffInMeansVars = varEsts[-1] + varEsts[1])
  })

<<<<<<< HEAD
<<<<<<< Updated upstream
=======
  browser()
  data.eq <- meanRisks(runningResults.eq, causalEffects)
>>>>>>> Stashed changes
=======
  data.eq <- meanRisks(runningResults.eq, causalEffects)
>>>>>>> parent of 54e21ac (Merge pull request #4 from etrrosenman/kh/clipogd)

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
    if (i < st) {
      W <- i %% (K + 1)
    }
    # choose assignments to minimize estimated statistical risk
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
    if (i < st) {
      W <- i %% (K + 1)
    }
    # choose assignments to minimize estimated statistical risk
    else {

      mean.ests <- runningSums/runningSampleSizes
      v.ests <- (runningSquareSums/runningSampleSizes -
                   (runningSums/runningSampleSizes)^2)

      W <- which.min(sapply(0:K, FUN = function(k) {

        ss <- runningSampleSizes
        ss[k + 1] <- ss[k + 1] + 1

        return(jsRiskWrapper.rcpp(ss, means, variances))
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

    list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
         diffInMeansVars = varEsts[-1] + varEsts[1])
  })

  data.rm <- meanRisks(runningResults.rm, causalEffects)

  #######################################################
  ##         trial design 4: clip-OGD                  ##
  #######################################################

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
  runningResults.co <- lapply(1:N, FUN = function(i) {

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

    list(diffInMeansEsts = meanEsts[-1] - meanEsts[1],
         diffInMeansVars = varEsts[-1] + varEsts[1])
  })

  # co = clip-ogd
  data.co <- meanRisks(runningResults.co, causalEffects)

  # return everything
  return(data.frame(diffEstRisks.eq = data.eq$diffEstRisks,
             jsEstRisks.eq = data.eq$jsEstRisks,
             diffEstRisks.ney = data.ney$diffEstRisks,
             jsEstRisks.ney = data.ney$jsEstRisks,
             diffEstRisks.rm = data.rm$diffEstRisks,
             jsEstRisks.rm = data.rm$jsEstRisks,
             diffEstRisks.co = data.co$diffEstRisks,
             jsEstRisks.co = data.co$jsEstRisks))

<<<<<<< HEAD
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
=======
}, mc.cores = no.cores)
>>>>>>> parent of 54e21ac (Merge pull request #4 from etrrosenman/kh/clipogd)

# get the averages
paths <- data.frame(
  sapply(c('diffEstRisks.eq', 'jsEstRisks.eq', 'diffEstRisks.ney',
           'jsEstRisks.ney', 'diffEstRisks.rm', 'jsEstRisks.rm',
           'diffEstRisks.co', 'jsEstRisks.co'),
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

# wrangling for plotting
riskRatios$unit <- 1:N
riskRatiosPlot <- riskRatios %>%
  pivot_longer(diffEstRisks.eq:jsEstRisks.co) %>%
  mutate(design = name) %>%
  separate(name, c("estimator", "allocation"), sep = "EstRisks") %>%
  relocate(design, .after = unit) %>%
  mutate(allocation = str_sub(allocation, start = 2, end = 3)) %>%
  mutate(estimator = forcats::as_factor(estimator)) %>%
  mutate(allocation = forcats::as_factor(allocation)) %>%
  mutate(estimator = forcats::fct_recode(estimator,
    "Difference in Means" = "diff",
    "James-Stein" = "js"
  )) %>%
  mutate(allocation = forcats::fct_recode(allocation,
    "Equal Allocation" = "eq",
    "Neyman Allocation" = "ne",
    "Risk Minimization" = "rm",
    "Clip-OGD" = "co"
  ))

# remove any crazy values that make plotting annoying
ylimits <- c(quantile(riskRatiosLong$value, 0.025, na.rm = TRUE),
             quantile(riskRatiosLong$value, 0.995, na.rm = TRUE))

ggplot(riskRatiosPlot, aes(x = unit, y = value,
                           group = design,
                           color = allocation,
                           linetype = estimator)) +
  geom_line() +
  ggtitle("Risk Ratios") +
  geom_vline(xintercept = st)

plot(x = 1:N, y = riskRatios$diffEstRisks.eq, lwd = 3, col = 'blue',
     type = 'l', ylim = c(0, 1.6))
lines(x = 1:N, y = riskRatios$jsEstRisks.eq, lwd = 3, col = 'red')
lines(x = 1:N, y = riskRatios$diffEstRisks.ney, lwd = 3, col = 'green')
lines(x = 1:N, y = riskRatios$jsEstRisks.ney, lwd = 3, col = 'purple')
lines(x = 1:N, y = riskRatios$diffEsts.rm, lwd = 3, col = 'orange')
lines(x = 1:N, y = riskRatios$jsEstRisks.rm, lwd = 3, col = 'gold')
lines(x = 1:N, y = riskRatios$diffEsts.co, lwd = 3, col = 'darkgreen')
lines(x = 1:N, y = riskRatios$jsEstRisks.co, lwd = 3, col = 'darkblue')
