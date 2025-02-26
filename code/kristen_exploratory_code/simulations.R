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

source(here::here("code", "sim_helpers.R"))
source(here::here("code", "sim_plots.R"))
source(here::here("code", "sim_helpers_js.R"))

# TODO
# 1. standard evaluations for any estimator + graphs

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
n.k <- 100
# number of units in each simulation
N <- n.k * (K + 1)

# size of first batch
# for BANA: report results after first batch
# for Rosenman: start sequential after first batch
b1 <- 20

# mean of control group
mu0 <- 0

###########################
# Option 1:
# generate list of random tau vectors
# provide list of Sigma matrices
###########################
# # number of "experiments" (treatment effect fixed within an experiment)
# n.experiments <- 10
# # treatment effect mean and standard deviation
# tau.mean <- 0
# tau.sd <- 0.1
# tau.list <- gen.tau.list.random(n.experiments = n.experiments,
#                                 tau.mean = tau.mean, tau.sd = tau.sd)
# sigma <- 1
# Sigma.list <- gen.Sigma.list.fixed(n.experiments = n.experiments,
#                                    K = K, sigma = sigma)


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
# covariance of arms
Sigma.list <- list(
  case1 = diag(c(10, rep(1, K))),
  case2 = diag(c(10, rep(1, K))),
  case3 = diag(c(0.1, rep(1, K))),
  case4 = diag(c(0.1, rep(1, K)))
)

#####
# for debugging
# Sigma <- Sigma.list[[1]]; tau <- tau.list[[1]]
#####

############################
# run all experiments
############################

# # pick the experimental design
# # complete randomization
# run.one.sim.tau <- simhelpers::bundle_sim(
#   gen.data.cr, analyze.data.tau
# )
# # pick the estimators
# estimators <- c("dimmery", "rosenman")
#
# # run the experiment
# sim.output.cr <- purrr::map2_dfr(
#   tau.list, Sigma.list,
#   ~run.one.experiment.tau(
#     N = N, tau = .x, Sigma = .y, mu0 = mu0, b1 = NULL,
#     n.sims = n.sims, estimators = estimators),
#   .id = "expID"
# )
# compound.mse.cr <- summarise.output.tau(sim.output.cr,
#                                         exp.design = "cr")
#
# # pick the experimental design
# # BANA
# run.one.sim.tau <- simhelpers::bundle_sim(
#   gen.data.bana, analyze.data.tau
# )
# # pick the estimators
# estimators <- c("bana", "dimmery", "rosenman")
#
# # run the experiment
# sim.output.bana <- purrr::map2_dfr(
#     tau.list, Sigma.list,
#     ~run.one.experiment.tau(
#       N = N, tau = .x, Sigma = .y, mu0 = mu0, b1 = b1,
#       n.sims = n.sims, estimators = estimators),
#     .id = "expID"
#   )


sim.data <- run.one.experiment.tau

run.one.experiment.tau


sim.data <- gen.data.rm(N, mu0, tau, Sigma, b1)

plot.data <- sim.data %>%
  dplyr::select(id, dm.risk, js.risk) %>%
  pivot_longer(!id, names_to = "risk.type", values_to = "risk")

ggplot(plot.data, aes(x = id, y = risk,
                      colour = risk.type)) +
  geom_line()

run.one.sim.tau <- function()
{
  sim.data <- gen.data.rm(N, mu0, tau, Sigma, b1)
  return(sim.data)
}

# run the experiment
sim.output.rm <- purrr::map2_dfr(
  tau.list, Sigma.list,
  ~run.one.experiment.tau(
    N = N, tau = .x, Sigma = .y, mu0 = mu0, b1 = b1,
    n.sims = n.sims),
  .id = "expID"
)



# pick the experimental design
# risk minimization
# run.one.sim.tau <- simhelpers::bundle_sim(
#   f_generate = gen.data.rm, f_analyze = analyze.data.tau
# )
# pick the estimators
estimators <- c("dimmery", "rosenman")

# run the experiment
sim.output.rm <- purrr::map2_dfr(
  tau.list, Sigma.list,
  ~run.one.experiment.tau(
    N = N, tau = .x, Sigma = .y, mu0 = mu0, b1 = b1,
    n.sims = n.sims, estimators = estimators),
  .id = "expID"
)

############################
# summaries and plots
############################

ggplot(sim.data, aes(x = ))

# compound.mse.bana <- summarise.output.tau(sim.output.bana,
#                                           exp.design = "bana")
compound.mse.rm <- summarise.output.tau(sim.output.rm,
                                        exp.design = "rm")

# compound.mse.data <- bind_rows(compound.mse.bana, compound.mse.cr)

# plot.compound.mse <- gen.plot.compound.mse(compound.mse.data)
# print(plot.compound.mse)
#
# plot.compound.mse <- gen.plot.compound.mse(compound.mse.rm)
# print(plot.compound.mse)

# plot.change.compound.mse <- gen.plot.change.compound.mse(compound.mse.data)
# print(plot.change.compound.mse)

# tau.fig2 <- gen.fig2(sim.output)
# tau.fig2[[1]] + tau.fig2[[2]]
