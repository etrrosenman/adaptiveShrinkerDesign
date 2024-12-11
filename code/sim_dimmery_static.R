##################################################################
# Simulations
# framework of Dimmery et. al. 2019
# Static experiment (non-sequential)
# Dec 2024
##################################################################

library(here)
library(MASS)
library(patchwork)
library(purrr)
library(tidyverse)

source(here::here("code", "sim_helpers.R"))

############################
# Setup
# DGP parameters
############################

# number of "experiments" (treatment effect fixed within an experiment)
n.experiments <- 10
# number of "simulations" (repetitions within the same experiment)
n.sims <- 10

# number of active treatments
K <- 29
# total treatments = K + 1

# number of units in each arm
n.k <- 10
# number of units in each simulation
N <- n.k * (K + 1)

# mean of control group
mu0 <- 2
# treatment effect mean and standard deviation
tau.mean <- 0.5
tau.sd <- 0.1

# covariance of Y
Sigma <- diag(rep(1, K + 1))
# heteroskedastic!
# Sigma <- diag(c(rep(1, 10), rep(5, 10), rep(10, 10)))


############################
# run all experiments
############################

seeds <- 1:n.experiments

sim.output <-
  purrr::map_dfr(
    seeds,
    ~run.one.experiment.static.tau(
      seed = .x,
      N = N,
      tau.mean = tau.mean, tau.sd = tau.sd,
      mu0 = mu0, Sigma = Sigma,
      n.sims = n.sims
    ),
    .id = "expID"
  ) %>%
  mutate(expID = as.integer(expID))

compound.mse <- summarise.output.tau(sim.output)

############################
# plots
############################

tau.fig3 <- gen.fig3(compound.mse)
print(tau.fig3)

tau.fig2 <- gen.fig2(sim.output)
tau.fig2[[1]] + tau.fig2[[2]]
