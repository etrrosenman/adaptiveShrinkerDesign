rm(list = ls())
library(here)
library(mvtnorm)
library(parallel)
library(Rcpp)
library(RcppNumerical)
library(tidyverse)
library(profvis)

######################################################
##          constants and hyperparameters           ##
######################################################

# constants
K <- 8        # number of active treatments
n <- 5e2     # eventual number of people in the trial
N <- 5e5      # super-population size
numDraws <- 10000

meanBounds <- c(0, 0.3)
varBounds <- c(-1, 1)

# causal parameters
trueMeans <- runif(K + 1, meanBounds[1], meanBounds[2])
causalEffects <- trueMeans[-1] - trueMeans[1]

# covariance matrix
A <- matrix(runif((K + 1)^2, varBounds[1], varBounds[2]),
            ncol = K + 1)
Sigma <- t(A) %*% A

# potential outcomes
pos <- rmvnorm(N, mean = trueMeans, sigma = Sigma)

###################################################
##             draw samples randomly             ##
###################################################

samples <- t(sapply(1:numDraws, FUN = function(iter) {

  if(iter %% 500 == 0)
    print(iter)

  # first, figure out who is going into the trial
  participants <- pos[sample(1:N, n),]

  # then, sample the treatments
  treatments <- sample(1:(K + 1), n, replace = TRUE)
  mask <- model.matrix(~factor(treatments) - 1)

  # compute the causal effects
  sampleMeans <- colSums(participants * mask)/colSums(mask)
  as.vector(sampleMeans[-1] - sampleMeans[1])
}))

# do the true means align with the true potential outcome means?
plot(x = causalEffects, y = colMeans(samples), pch = 16)
abline(a = 0, b = 1)

# what about the variances?
empirCov <- cov(samples)
empirVars <- diag(empirCov)
trueVars <- (v <- diag(Sigma)/(n/(K + 1)))[-1] + v[1]

plot(x = trueVars, y = empirVars, pch = 16)
abline(a = 0, b = 1)

# what about the covariances?
trueCov <- diag(diag(Sigma)[-1]/(n/(K + 1))) +
  Sigma[1, 1]/(n/(K + 1))
hist(trueCov/empirCov)
