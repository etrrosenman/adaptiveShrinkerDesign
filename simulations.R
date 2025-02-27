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

source(here::here("R", "sim_helpers.R"))
# source(here::here("R", "sim_plots.R"))
source(here::here("R", "sim_helpers_js.R"))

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

##################################################
# Setup
# DGP parameters part 2
# different treatment effect cases
##################################################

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

case <- 1

# true treatment effect
tau <- tau.list[[case]]

# covariance matrix of estimated treatment effects
Sigma <- Sigma.list[[case]]


##################################################
# Simulate and plot
##################################################

# generate simulated data
sim.data <- gen.data.rm(N, mu0, tau, Sigma, b1, riskFunction = calc.js.risk)

# plot path over time
plot.data <- sim.data %>%
  dplyr::select(id, risk.dm, risk.js) %>%
  pivot_longer(!id, names_to = "risk.type", values_to = "risk") %>%
  # remove burn-in
  filter(id > 100)

risk.path.plot <-
  ggplot(plot.data, aes(x = id, y = risk,
                        colour = risk.type)) +
  geom_line()

print(risk.path.plot)
