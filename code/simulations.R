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

# true treatment effect
tau <- c(5, rep(0, K - 1))

# covariance matrix of estimated treatment effects
Sigma <- diag(c(10, rep(1, K)))

# generate simulated data
sim.data <- gen.data.rm(N, mu0, tau, Sigma, b1)

# plot path over time
plot.data <- sim.data %>%
  dplyr::select(id, dm.risk, js.risk) %>%
  pivot_longer(!id, names_to = "risk.type", values_to = "risk")

risk.path.plot <-
  ggplot(plot.data, aes(x = id, y = risk,
                      colour = risk.type)) +
  geom_line()

print(risk.path.plot)



