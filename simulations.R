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

source(here::here("R", "sim_functions.R"))
source(here::here("R", "sim_helpers.R"))
source(here::here("R", "sim_helpers_js.R"))
source(here::here("R", "sim_plots.R"))
sourceCpp("code/sim_helpers_js.cpp")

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


# number of "simulations" (repetitions within the same experiment)
# n.sims <- 5

# number of active treatments
K <- 5
# total treatments = K + 1

# number of units in each arm
n.k <- 100
# number of units in each simulation
N <- n.k * (K + 1)

# size of first batch
# for BANA: report results after first batch
# for Rosenman: start sequential after first batch
b1 <- K * 5

# mean of control group
mu0 <- 0

# Sigma = covariance of true treatment effects
Sigma <- gen.Sigma(K)

# true treatment effect
tau <- mvrnorm(1, mu = c(rep(2, K)), Sigma = Sigma)

# Omega = covariance matrix of potential outcomes
# this should be diagonal
# risk minimization only dominates if the control arm has a tiny variance
Omega <- diag(c(1, rep(10, K)))


##################################################
# Simulate and plot
##################################################

exp.data <- run.experiment(N, mu0, tau, Omega, b1,
                           riskFunction = calc_bock_risk)

mse.path.plot <- gen.mse.path.plot(exp.data)

print(mse.path.plot)

# ggplot(sim.data, aes(x = id, y = W)) +
#   geom_point()
