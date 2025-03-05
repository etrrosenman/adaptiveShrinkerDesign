##################################################################
# Simulations
#
# Feb 2025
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

# number of "simulations" (repetitions within the same experiment)
n.sims <- 5

# number of active treatments
K <- 4
# total treatments = K + 1

# number of units in each arm
n.k <- 200
# number of units in each simulation
N <- n.k * (K + 1)

# size of first batch
# for BANA: report results after first batch
# for Rosenman: start sequential after first batch
b1 <- 20

# mean of control group
mu0 <- 0

# true treatment effect
tau <- rep(2, K)

# covariance matrix of estimated treatment effects
Omega <- diag(c(10, rep(1, K)))


##################################################
# Simulate and plot
##################################################

set.seed(022825)

exp.data <- run.experiment(N, mu0, tau, Omega, b1,
                           riskFunction = calc_bock_risk)

mse.path.plot <- gen.mse.path.plot(exp.data)

print(mse.path.plot)

# ggplot(sim.data, aes(x = id, y = W)) +
#   geom_point()
