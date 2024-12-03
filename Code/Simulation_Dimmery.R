##################################################################
# KH
# Dec 2024
##################################################################

# TODO
# figure out what scenario Rosenman estimator works better
# Add in error bars

library(MASS)
library(purrr)
library(tidyverse)

set.seed(12030900)

############################
# Setup
# DGP parameters
############################

# simple experiment

# number of simulation repetitions
n.sims <- 20

# number of active treatments
K <- 9
# total treatments = K + 1
# number of units
N <- 2000

# treatment effect
# this is fixed across sims
set.seed(3)
tau <- rnorm(K, mean = 0.5, sd = 0.3)
# mean of control group
mu0 <- 2
mu <- c(mu0, mu0 + tau)

# covariance
Sigma <- diag(K + 1)

############################
# Generate data
############################

gen.data <- function(N, mu, Sigma, K)
{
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
  # IMPORTANT: SQUARED STANDARD ERROR NOT VARIANCE
  sigma2.mu.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x])/length(W == .x))

  # dimmery JS
  mbar <- mean(mu.hat)
  s2 <- sum((mu.hat - mbar)^2)
  xi <- purrr::map_dbl(sigma2.mu.hat, ~min(c(.x * (K - 3) / s2, 1)))
  mu.hat.js <- purrr::map2_dbl(xi, mu.hat, ~mbar + (1 - .x) * (.y - mbar))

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

# calc tau using difference in means
calc.tau.dm <- function(mu.hat)
{
  # difference in means for treatment effects
  tau.hat <- purrr::map_dbl(mu.hat[2:length(mu.hat)], ~.x - mu.hat[1])
  return(tau.hat)
}

############################
# Run one simulation
############################

run.one.sim <- function(N, mu, Sigma, K)
{
  # generate data
  sim.data <- gen.data(N, mu, Sigma, K)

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


##################################################################
# Run all simulations
##################################################################

sim.output <-
  purrr::map_dfr(
    1:n.sims,
    ~run.one.sim(N, mu, Sigma, K),
    .id = "runID"
  ) %>%
  mutate(runID = as.integer(runID))

############################
# Summarise output
############################

mse.output <- sim.output
mse.output[,3:ncol(mse.output)] <- (sim.output[,3:ncol(sim.output)] - tau)^2

mse.output <- mse.output %>%
  mutate(compound.mse = rowSums(across(starts_with("Tau"))))

print(mse.output)

############################
# plots
############################

plot.output <- mse.output %>%
  dplyr::select(runID, estimator, compound.mse) %>%
  pivot_wider(names_from = estimator, values_from = compound.mse) %>%
  mutate(dimm.percent.change = 100 * (dimmery - naive)/naive) %>%
  mutate(rose.percent.change = 100 * (rosenman - naive)/naive) %>%
  arrange(runID) %>%
  dplyr::select(runID, dimm.percent.change, rose.percent.change) %>%
  pivot_longer(cols = c(dimm.percent.change, rose.percent.change),
               names_to = "estimator",
               values_to = "percent.change") %>%
  mutate(estimator = recode(estimator, dimm.percent.change = "Dimmery",
                    rose.percent.change = "Rosenman"))

ggplot(plot.output, aes(x = percent.change, y = runID, colour = estimator)) +
  geom_point() +
  geom_vline(xintercept = 0) +
  xlab("Percent Change in Compound MSE") +
  ylab("Experiment") +
  theme_minimal() +
  scale_y_continuous(breaks = seq(0, n.sims, 1))





