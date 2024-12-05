##################################################################
# Simulations
# framework of Dimmery et. al. 2019
# Dec 2024
##################################################################

# TODO
# figure out what scenario Rosenman estimator works better
# Add in error bars

library(MASS)
library(patchwork)
library(purrr)
library(tidyverse)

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
# number of units in each simulation
# NEEDS TO BE DIVISIBLE BY K + 1
N <- 300

# mean of control group
mu0 <- 2

# covariance
# Sigma <- diag(K + 1)
# heteroskedastic!
Sigma <- diag(c(rep(1, 10), rep(5, 10), rep(10, 10)))

############################
# Generate data
############################

gen.data <- function(N, mu, Sigma)
{
  K <- nrow(Sigma) - 1

  # generate true potential outcomes
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # generate W treatment assignment
  # assume completely randomized experiment
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, N/(K + 1))) }
  W <- sample(ind)

  # generate Yobs
  Yobs <- NULL
  for (i in 1:N) { Yobs <- c(Yobs, Y[i, W[i] + 1]) }

  # generate output
  sim.data <- tibble(
    W = W,
    Yobs = Yobs
  )

  return(sim.data)
}

############################
# Calculate Dimmery JS estimator
############################

calc.dimmery.mu.js <- function(Yobs, W)
{
  # naive estimator
  K <- length(table(W)) - 1
  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))

  # STANDARD ERROR estimates
  # IMPORTANT: THIS IS SQUARED STANDARD ERROR NOT VARIANCE
  sigma2.mu.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]) / length(W == .x))

  # dimmery JS
  mbar <- mean(mu.hat)
  s2 <- sum((mu.hat - mbar)^2)
  xi <- purrr::map_dbl(sigma2.mu.hat, ~min(c(.x * (K - 3) / s2, 1)))
  mu.hat.js <- purrr::map2_dbl(xi, mu.hat, ~mbar + (1 - .x) * (.y - mbar))

  # variance estimator
  # curently not used
  # calc.var.mu.k.js <- function(mu.hat.js, sigma2.mu.hat, xi, K, mbar, s2)
  # {
  #   var.est <- (1 - xi) * sigma2.mu.hat +
  #     xi * s2 / K +
  #     2 * xi^2 * (mu.hat.js - mbar)^2 / (K - 3)
  #   return(var.est)
  # }
  # var.mu.hat.js <- purrr::pmap_dbl(
  #   list(mu.hat.js, sigma2.mu.hat, xi),
  #   ~calc.var.mu.k.js(mu.hat.js = ..1,
  #                     sigma2.mu.hat = ..2,
  #                     xi = ..3,
  #                     K = K, mbar = mbar, s2 = s2))
  #
  # results <- rbind(mu.hat.js, var.mu.hat.js)

  return(mu.hat.js)
}

############################
# Calculate Rosenman JS estimator
############################

calc.rosenman.tau.js <- function(Yobs, W)
{
  # naive estimator
  K <- length(table(W)) - 1
  mu.hat.naive <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  tau.hat.naive <- calc.tau.dm(mu.hat.naive)

  # variance estimates
  sigma2.mu.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]))
  n <- purrr::map_dbl(0:K, ~length(W == .x))
  sigma2.tau.hat <- sigma2.mu.hat[2:(K + 1)] / n[2:(K + 1)] +
    sigma2.mu.hat[1] / n[1]

  # Rosenman JS
  tau.hat.js <- tau.hat.naive *
    (1 -  (K - 2) * sigma2.tau.hat / sum(tau.hat.naive^2))

  return(tau.hat.js)
}

############################
# Calculate naive estimators
############################

# calculate mean of each arm
calc.naive.mu <- function(Yobs, W)
{
  K <- length(table(W)) - 1
  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  return(mu.hat)
}

# calculate tau using difference in means
calc.tau.dm <- function(mu.hat)
{
  # difference in means for treatment effects
  tau.hat <- purrr::map_dbl(mu.hat[2:length(mu.hat)], ~.x - mu.hat[1])
  return(tau.hat)
}

############################
# Run one simulation
# calculate mean of each treatment arm mu
############################

run.one.sim.mu <- function(N, mu, Sigma)
{
  # generate data
  sim.data <- gen.data(N, mu, Sigma)

  K <- nrow(Sigma) - 1
  mu.names <- paste0("Mu", 0:K)

  # calculate naive mu
  mu.hat.naive   <- calc.naive.mu(Yobs = sim.data$Yobs, W = sim.data$W)
  names(mu.hat.naive) <- mu.names

  # calculate Dimmery mu
  mu.hat.dimm.js <- calc.dimmery.mu.js(Yobs = sim.data$Yobs, W = sim.data$W)
  names(mu.hat.dimm.js) <- mu.names

  # collect results
  mu.results <- bind_rows(mu.hat.naive,
                          mu.hat.dimm.js) %>%
    add_column(.before = "Mu0",
               estimator = c("naive", "dimmery"))

  return(mu.results)
}

############################
# Run one simulation
# calculate each treatment effect tau
############################

run.one.sim.tau <- function(N, mu, Sigma)
{
  # generate data
  sim.data <- gen.data(N, mu, Sigma)

  K <- nrow(Sigma) - 1
  tau.names <- paste0("Tau", 1:K)

  # calculate naive tau
  mu.hat.naive   <- calc.naive.mu(Yobs = sim.data$Yobs, W = sim.data$W)
  tau.hat.naive <- calc.tau.dm(mu.hat.naive)
  names(tau.hat.naive) <- tau.names

  # calculate Dimmery tau
  mu.hat.dimm.js <- calc.dimmery.mu.js(Yobs = sim.data$Yobs, W = sim.data$W)
  tau.hat.dimm.js <- calc.tau.dm(mu.hat.dimm.js)
  names(tau.hat.dimm.js) <- tau.names

  # calculate Rosenman tau
  tau.hat.rosenman.js <- calc.rosenman.tau.js(Yobs = sim.data$Yobs,
                                              W = sim.data$W)
  names(tau.hat.rosenman.js) <- tau.names

  # collect results
  tau.results <- bind_rows(tau.hat.naive,
                           tau.hat.dimm.js,
                           tau.hat.rosenman.js) %>%
    add_column(.before = "Tau1",
               estimator = c("naive", "dimmery", "rosenman"))

  return(tau.results)
}

############################
# Run one experiment
# calculate mean of each treatment arm mu
# within an experiment, tau is fixed
############################

run.one.experiment.mu <- function(seed, N, mu0, Sigma, n.sims)
{
  # generate treatment effect and arm means
  set.seed(seed)
  tau <- rnorm(K, mean = 0.5, sd = 0.3)
  mu <- c(mu0, mu0 + tau)

  # run across all simulations
  mu.experiment.results <- purrr::map_dfr(
    1:n.sims,
    ~run.one.sim.mu(N, mu, Sigma),
    .id = "simID"
  ) %>%
    mutate(simID = as.integer(simID))

  mu.names <- paste0("Mu", 0:K)
  truth <- tibble(simID = 0, estimator = "truth")
  for (k in 0:K)
  {
    truth <- bind_cols(truth, !!(mu.names[k + 1]) := mu[k + 1])
  }

  mu.experiment.results <- mu.experiment.results %>%
    add_row(truth, .before = 1)

  return(mu.experiment.results)
}

############################
# Run one experiment
# calculate each treatment effect tau
# within an experiment, tau is fixed
############################

run.one.experiment.tau <- function(seed, N, mu0, Sigma, n.sims)
{
  # generate treatment effect and arm means
  set.seed(seed)
  tau <- rnorm(K, mean = 0.5, sd = 0.3)
  mu <- c(mu0, mu0 + tau)

  # run across all simulations
  tau.experiment.results <- purrr::map_dfr(
    1:n.sims,
    ~run.one.sim.tau(N, mu, Sigma),
    .id = "simID"
  ) %>%
    mutate(simID = as.integer(simID))

  tau.names <- paste0("Tau", 1:K)
  truth <- tibble(simID = 0, estimator = "truth")
  for (k in 1:K)
  {
    truth <- bind_cols(truth, !!(tau.names[k]) := tau[k])
  }

  tau.experiment.results <- tau.experiment.results %>%
    add_row(truth, .before = 1)

  return(tau.experiment.results)
}

##################################################################
# Run all simulations
##################################################################

seeds <- 1:n.experiments
sim.output.mu <-
  purrr::map_dfr(
    seeds,
    ~run.one.experiment.mu(seed = .x, N, mu0, Sigma, n.sims),
    .id = "expID"
  ) %>%
  mutate(expID = as.integer(expID))

sim.output.tau <-
  purrr::map_dfr(
    seeds,
    ~run.one.experiment.tau(seed = .x, N, mu0, Sigma, n.sims),
    .id = "expID"
  ) %>%
  mutate(expID = as.integer(expID))


############################
# Summarise and process output
############################

#####
# mu
#####

truth.results.mu <- sim.output.mu %>%
  filter(estimator == "truth")

sim.results.mu <- sim.output.mu %>%
  filter(estimator != "truth")

# calculate squared error (se)
se.results.mu <- NULL
for (e in 1:n.experiments)
{
  exp.output.mu <- sim.results.mu %>%
    filter(expID == e)
  exp.se.results <- map2_dfr(exp.output.mu[, 4:(K + 4)],
                             truth.results.mu[e, 4:(K + 4)],
                             ~(.x - .y)^2)
  exp.se.results <- bind_cols(exp.output.mu[,1:3], exp.se.results)
  se.results.mu <- bind_rows(se.results.mu, exp.se.results)
}

# mean squared error
mse.results.mu <- se.results.mu %>%
  group_by(expID, estimator) %>%
  summarise(across(starts_with("Mu"), mean))

# compound mean squared error
compound.mse.mu <- mse.results.mu %>%
  mutate(compound.mse = rowSums(across(starts_with("Mu")))) %>%
  dplyr::select(expID, estimator, compound.mse)


#####
# tau
#####

truth.results.tau <- sim.output.tau %>%
  filter(estimator == "truth")

sim.results.tau <- sim.output.tau %>%
  filter(estimator != "truth")

# calculate squared error (se)
se.results.tau <- NULL
for (e in 1:n.experiments)
{
  exp.output.tau <- sim.results.tau %>%
    filter(expID == e)
  exp.se.results <- map2_dfr(exp.output.tau[, 4:(K + 3)],
                             truth.results.tau[e, 4:(K + 3)],
                             ~(.x - .y)^2)
  exp.se.results <- bind_cols(exp.output.tau[,1:3], exp.se.results)
  se.results.tau <- bind_rows(se.results.tau, exp.se.results)
}

# mean squared error
mse.results.tau <- se.results.tau %>%
  group_by(expID, estimator) %>%
  summarise(across(starts_with("Tau"), mean))

# compound mean squared error
compound.mse.tau <- mse.results.tau %>%
  mutate(compound.mse = rowSums(across(starts_with("Tau")))) %>%
  dplyr::select(expID, estimator, compound.mse)


############################
# plots
############################

plot.data.mu <- compound.mse.mu %>%
  pivot_wider(names_from = estimator, values_from = compound.mse) %>%
  mutate(dimm.percent.change = 100 * (dimmery - naive)/naive) %>%
  arrange(expID) %>%
  dplyr::select(expID, dimm.percent.change) %>%
  pivot_longer(cols = c(dimm.percent.change),
               names_to = "estimator",
               values_to = "percent.change") %>%
  mutate(estimator = recode(estimator, dimm.percent.change = "Dimmery"))

plot.mu <-
  ggplot(plot.data.mu, aes(x = percent.change,
                             y = expID,
                             colour = estimator)) +
  geom_point() +
  geom_vline(xintercept = 0) +
  xlab("Percent Change in Compound MSE") +
  ylab("Experiment") +
  theme_minimal() +
  scale_y_continuous(breaks = seq(0, n.sims, 1)) +
  ggtitle("Estimation of Mu")

plot.data.tau <- compound.mse.tau %>%
  pivot_wider(names_from = estimator, values_from = compound.mse) %>%
  mutate(dimm.percent.change = 100 * (dimmery - naive)/naive) %>%
  mutate(rose.percent.change = 100 * (rosenman - naive)/naive) %>%
  arrange(expID) %>%
  dplyr::select(expID, dimm.percent.change, rose.percent.change) %>%
  pivot_longer(cols = c(dimm.percent.change, rose.percent.change),
               names_to = "estimator",
               values_to = "percent.change") %>%
  mutate(estimator = recode(estimator, dimm.percent.change = "Dimmery",
                            rose.percent.change = "Rosenman"))

plot.tau <-
  ggplot(plot.data.tau, aes(x = percent.change,
                              y = expID,
                              colour = estimator)) +
  geom_point() +
  geom_vline(xintercept = 0) +
  xlab("Percent Change in Compound MSE") +
  ylab("Experiment") +
  theme_minimal() +
  scale_y_continuous(breaks = seq(0, n.sims, 1)) +
  ggtitle("Estimation of Tau")

plot.mu + plot.tau
