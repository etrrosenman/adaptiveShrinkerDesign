##################################################################
# Simulations
#
# Mar 2025
##################################################################

library(here)
library(MASS)
library(patchwork)
library(purrr)
library(simhelpers)
library(tidyverse)
library(Rcpp)
library(expm)

source(here::here("R", "sim_functions.R"))
source(here::here("R", "sim_helpers.R"))
source(here::here("R", "sim_helpers_risk.R"))
source(here::here("R", "sim_plots.R"))
sourceCpp(here::here("R", "sim_helpers_risk.cpp"))

##################################################
# Setup
# DGP parameters
##################################################

# set.seed(022831)

# bad seed
# K = 5
# set.seed(022836)

# good seed
# K = 5
# set.seed(022831)

# good seed
# K = 10
# set.seed(022831)

# bad seed
# K = 10
# set.seed(022834)


# good seed
# K = 5
# set.seed(022831)

# number of simulations
n.sims <- 10

# number of active treatments
K <- 10
# total treatments = K + 1

# number of units in each arm
n.k <- 100
# number of units in each simulation
N <- n.k * (K + 1)

# size of first batch
# for BANA: report results after first batch
# for Rosenman: start sequential after first batch
b1 <- K * 4

# mean of control group
mu0 <- 0

# Sigma = covariance of true treatment effects
Sigma <- gen.Sigma(K)

# true treatment effect
tau <- mvrnorm(1, mu = c(rep(2, K)), Sigma = Sigma)

# Omega = covariance matrix of potential outcomes
# this should be diagonal
Omega <- 100*diag(c(1, rep(1, K)))


# Note: currently risk minimization only dominates
# if the control arm has a tiny variance

##################################################
# Simulate and plot
##################################################

exp.results <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
                              riskFunction = calc_bock_risk,
                              print.progress = FALSE)

# calculate mean MSE trajectory across simulation runs
plot.data <- calc.mean.trajectory(exp.results)

# plot results
mse.path.plot <- gen.mse.path.plot(plot.data)
print(mse.path.plot)

