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

##################################################
# Setup
# DGP parameters
##################################################

# number of "simulations" (repetitions within the same experiment)
n.sims <- 100

# number of active treatments
K <- 29
# total treatments = K + 1

# number of units in each arm
n.k <- 100
# number of units in each simulation
N <- n.k * (K + 1)

# mean of control group
mu0 <- 0

###########################
# Option 1:
# generate list of random tau vectors
# provide list of Sigma matrices
###########################

# number of "experiments" (treatment effect fixed within an experiment)
# n.experiments <- 10
# seeds <- 1:n.experiments
# # treatment effect mean and standard deviation
# tau.mean <- 0
# tau.sd <- 0.1
# # generate tau
# gen.tau <- function(seed, tau.mean, tau.sd)
# {
#   set.seed(seed)
#   tau <- rnorm(K, mean = tau.mean, sd = tau.sd)
#   return(tau)
# }
# tau.list <- purrr::map(
#   seeds, ~gen.tau(seed = .x, tau.mean = tau.mean, tau.sd = tau.sd)
# )
#
# # generate list of fixed Sigma matrices
# # covariance of Y
# Sigma <- diag(rep(1, K + 1))
# Sigma.list <- list()
# for (e in 1:n.experiments) { Sigma.list[[e]] <- Sigma }

###########################
# Option 2:
# provide pre-specified list of tau and Sigma vectors
###########################

# CASE 1:
# only one non-zero effect
# non-zero effect:
#   - has high variance
#   - is large

# CASE 2:
# only one non-zero effect
# non-zero effect:
#   - has high variance
#   - is small

# CASE 3:
# only one non-zero effect
# non-zero effect:
#   - has low variance
#   - is large

# CASE 4:
# only one non-zero effect
# non-zero effect:
#   - has low variance
#   - is small

# treatment effects vector tau
tau.list <- list(
  case1 = c(5, rep(0, K - 1)),
  case2 = c(0.5, rep(0, K - 1)),
  case3 = c(5, rep(0, K - 1)),
  case4 = c(0.5, rep(0, K - 1))
)
# covariance of Y
Sigma.list <- list(
  case1 = diag(c(10, rep(1, K))),
  case2 = diag(c(10, rep(1, K))),
  case3 = diag(c(0.1, rep(1, K))),
  case4 = diag(c(0.1, rep(1, K)))
)

############################
# run all experiments
############################

sim.output <-
  purrr::map2_dfr(
    tau.list,
    Sigma.list,
    ~run.one.experiment.static.tau(
      N = N,
      tau = .x,
      Sigma = .y,
      mu0 = mu0,
      n.sims = n.sims
    ),
    .id = "expID"
  )

compound.mse <- summarise.output.tau(sim.output)

############################
# plots
############################

tau.fig3 <- gen.fig3(compound.mse)
print(tau.fig3)

# tau.fig2 <- gen.fig2(sim.output)
# tau.fig2[[1]] + tau.fig2[[2]]
