###########################
# generate list of fixed Sigma matrices
# covariance of Y
###########################

gen.Sigma.list.fixed <- function(n.experiments, K, sigma)
{
  Sigma <- diag(rep(sigma, K + 1))
  Sigma.list <- list()
  for (e in 1:n.experiments) { Sigma.list[[e]] <- Sigma }
  return(Sigma.list)
}

###########################
# generate list of random tau vectors
###########################

gen.tau.list.random <- function(n.experiments, tau.mean, tau.sd)
{
  seeds <- 1:n.experiments

  # generate tau
  gen.tau <- function(seed, tau.mean, tau.sd)
  {
    set.seed(seed)
    tau <- rnorm(K, mean = tau.mean, sd = tau.sd)
    return(tau)
  }
  tau.list <- purrr::map(
    seeds, ~gen.tau(seed = .x, tau.mean = tau.mean, tau.sd = tau.sd)
  )

  return(tau.list)
}

############################
# Generate simulated data
# static
############################

gen.data.static <- function(N, mu0, tau, Sigma)
{
  K <- nrow(Sigma) - 1
  mu <- c(mu0, mu0 + tau)

  # generate true potential outcomes
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # generate W treatment assignment
  # assume completely randomized experiment
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, N / (K + 1))) }
  W <- sample(ind)

  # generate Yobs
  Yobs <- NULL
  for (i in 1:N) { Yobs <- c(Yobs, Y[i, W[i] + 1]) }

  # save data
  sim.data <- tibble(
    W = W,
    Yobs = Yobs
  )

  return(sim.data)
}

############################
# Generate simulated data
# BANA: batch adaptive Neyman allocation
# Blackwell 2022
############################

gen.data.bana <- function(N, mu0, tau, Sigma)
{
  K <- nrow(Sigma) - 1
  mu <- c(mu0, mu0 + tau)

  # generate true potential outcomes
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # two batches for BANA
  N1 <- N / 2
  N2 <- N / 2

  #######
  # first batch: b1
  #######

  # generate W treatment assignment with complete randomization
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, N1 / (K + 1))) }
  W.b1 <- sample(ind)

  # generate Yobs
  Yobs.b1 <- NULL
  for (i in 1:N1) { Yobs.b1 <- c(Yobs.b1, Y[i, W.b1[i] + 1]) }

  #######
  # second batch: b2
  #######

  # calculate variances from first batch
  s2 <- purrr::map_dbl(0:K, ~var(Yobs.b1[W.b1 == .x]))
  # calculate treatment probabilities
  pi <- purrr::map_dbl(s2, ~sqrt(.x)/sum(sqrt(s2)))

  # generate W treatment assignment with complete randomization

  # number per treatment arm: take probability * total number per batch
  # and just round...see if it works
  n.per.k <- round(pi * N1)
  if (sum(n.per.k) != N1)
  {
    # if simple rounding doesn't work, adjust the total count
    # using the last arm
    n.per.k[K + 1] <- N1 - sum(n.per.k[1:K])
  }

  # complete randomization
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, n.per.k[k + 1])) }
  W.b2 <- sample(ind)

  # generate Yobs
  Yobs.b2 <- NULL
  for (i in 1:N2) { Yobs.b2 <- c(Yobs.b2, Y[i, W.b2[i] + 1]) }

  # save final data
  sim.data <- tibble(
    W = c(W.b1, W.b2),
    Yobs = c(Yobs.b1, Yobs.b2)
  )

  return(sim.data)
}


############################
# Generate simulated data
# BANA: batch adaptive Neyman allocation
# Blackwell 2022
############################

gen.data.rosenman <- function(N, mu, Sigma)
{
  K <- nrow(Sigma) - 1

  # generate true potential outcomes
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # vectors to store data as we go
  running.sums <- rep(0, K + 1)
  running.square.sums <- rep(0, K + 1)
  running.sample.sizes <- rep(0, K + 1)

  W <- rep(NA, N)

  for (i in 1:N)
  {
    if (i < st)
    {
      W[i] <- i %% (K + 1)
    } else
    {
      mean.ests <- running.sums/running.sample.sizes
      var.ests <- (running.square.sums/running.sample.sizes -
                   (running.sums/running.sample.sizes)^2)

      riskFunction <- function(k)
      {
        ss <- runningSampleSizes
        ss[k + 1] <- ss[k + 1] + 1
        return(jsRiskWrapper.rcpp(ss, means, variances))
      }
      risks <- sapply(0:K, riskFunction)
      W <- which.min(risks) - 1
    }
  }
  s2 <- purrr::map_dbl(0:K, ~var(Yobs.b1[W.b1 == .x]))

  # save final data
  sim.data <- tibble(
    W = c(W.b1, W.b2),
    Yobs = c(Yobs.b1, Yobs.b2)
  )

  return(sim.data)
}

############################
# Estimate Dimmery JS estimator
############################

est.mu.dimmery.js <- function(Yobs, W)
{
  # Yobs = sim.data$Yobs; W = sim.data$W

  # naive estimator
  K <- length(table(W)) - 1
  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))

  # STANDARD ERROR estimates
  # IMPORTANT: THIS IS SQUARED STANDARD ERROR NOT VARIANCE
  sigma2.mu.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]) / sum(W == .x))

  # dimmery James-Stein estimator
  mbar <- mean(mu.hat)
  s2 <- sum((mu.hat - mbar)^2)
  xi <- purrr::map_dbl(sigma2.mu.hat, ~min(c(.x * (K - 1) / s2, 1)))
  mu.hat.js <- purrr::map2_dbl(xi, mu.hat, ~mbar + (1 - .x) * (.y - mbar))

  return(mu.hat.js)
}

# calculate the variance estimator for Dimmery
# not currently in use
# calc.dimmery.var <- function(Yobs, W)
# {
#   # variance estimator
#   # curently not used
#   # calc.var.mu.k.js <- function(mu.hat.js, sigma2.mu.hat, xi, K, mbar, s2)
#   # {
#   #   var.est <- (1 - xi) * sigma2.mu.hat +
#   #     xi * s2 / K +
#   #     2 * xi^2 * (mu.hat.js - mbar)^2 / (K - 3)
#   #   return(var.est)
#   # }
#   # var.mu.hat.js <- purrr::pmap_dbl(
#   #   list(mu.hat.js, sigma2.mu.hat, xi),
#   #   ~calc.var.mu.k.js(mu.hat.js = ..1,
#   #                     sigma2.mu.hat = ..2,
#   #                     xi = ..3,
#   #                     K = K, mbar = mbar, s2 = s2))
#   #
#   # results <- rbind(mu.hat.js, var.mu.hat.js)
# }

############################
# Estimate Rosenman JS estimator
############################

est.tau.rosenman.js <- function(Yobs, W, posPart = TRUE)
{
  # naive estimator
  K <- length(table(W)) - 1
  mu.hat.naive <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  tau.hat.naive <- est.tau.dm(mu.hat.naive)

  # variance estimates
  sigma2.mu.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]))
  n.k <- purrr::map_dbl(0:K, ~sum(W == .x))
  sigma2.tau.hat <- sigma2.mu.hat[2:(K + 1)] / n.k[2:(K + 1)] +
    sigma2.mu.hat[1] / n.k[1]

  # Rosenman James-Stein estimator
  rawShrinkFactor <- (1 -  (K - 2) * sigma2.tau.hat / sum(tau.hat.naive^2))
  if (posPart) {
    shrinkFactor <- pmax(rawShrinkFactor, 0)
  } else {
    shrinkFactor <- rawShrinkFactor
  }
  tau.hat.js <- tau.hat.naive * shrinkFactor

  return(tau.hat.js)
}

############################
# Estimate naive estimators
############################

# calculate mean of each arm
est.mu.naive <- function(Yobs, W)
{
  K <- length(table(W)) - 1
  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  return(mu.hat)
}

# calculate tau using difference in means
est.tau.dm <- function(mu.hat)
{
  # difference in means for treatment effects
  tau.hat <- purrr::map_dbl(mu.hat[2:length(mu.hat)], ~.x - mu.hat[1])
  return(tau.hat)
}

############################
# Estimate sequential estimators
############################

# calculate mean of each arm
est.tau.bana <- function(Yobs, W)
{
  N <- length(Yobs)
  N1 <- N / 2
  N2 <- N / 2

  mu.hat.naive.b1  <- est.mu.naive(Yobs[1:N1],
                                   W[1:N1])
  tau.hat.b1       <- est.tau.dm(mu.hat.naive.b1)
  mu.hat.naive.b2  <- est.mu.naive(Yobs[(N1 + 1):(N1 + N2)],
                                   W[(N1 + 1):(N1 + N2)])
  tau.hat.b2       <- est.tau.dm(mu.hat.naive.b2)

  tau.hat <- (N1 / (N1 + N2)) * tau.hat.b1 + (N2 / (N1 + N2)) * tau.hat.b2

  return(tau.hat)
}

############################
# Analyze data from one simulation
# static experiment
# calculate each treatment effect tau
############################

analyze.data.tau.static <- function(sim.data)
{
  # for convenience
  K <- length(table(sim.data$W)) - 1
  tau.names <- paste0("Tau", 1:K)

  # calculate naive tau
  mu.hat.naive  <- est.mu.naive(Yobs = sim.data$Yobs, W = sim.data$W)
  tau.hat.naive <- est.tau.dm(mu.hat.naive)
  names(tau.hat.naive) <- tau.names

  # calculate Dimmery tau
  mu.hat.dimm.js <- est.mu.dimmery.js(Yobs = sim.data$Yobs, W = sim.data$W)
  tau.hat.dimm.js <- est.tau.dm(mu.hat.dimm.js)
  names(tau.hat.dimm.js) <- tau.names

  # calculate Rosenman tau
  tau.hat.rosenman.js <- est.tau.rosenman.js(Yobs = sim.data$Yobs,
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
# Analyze data from one simulation
# BANA experiment
# calculate each treatment effect tau
############################

analyze.data.tau.bana <- function(sim.data)
{
  # for convenience
  K <- length(table(sim.data$W)) - 1
  tau.names <- paste0("Tau", 1:K)

  # estimate naive tau
  mu.hat.naive  <- est.mu.naive(Yobs = sim.data$Yobs,
                                 W = sim.data$W)
  tau.hat.naive <- est.tau.dm(mu.hat.naive)
  names(tau.hat.naive) <- tau.names

  # estimate BANA tau
  tau.hat.bana <- est.tau.bana(Yobs = sim.data$Yobs,
                               W = sim.data$W)
  names(tau.hat.bana) <- tau.names

  # collect results
  tau.results <- bind_rows(tau.hat.naive,
                           tau.hat.bana) %>%
    add_column(.before = "Tau1",
               estimator = c("naive", "bana"))

  return(tau.results)
}

############################
# Run one experiment
# calculate each treatment effect tau
# within an experiment, tau is fixed
############################

run.one.experiment.tau <- function(
    seed,
    N,
    tau, Sigma, mu0,
    n.sims
  )
{
  # run across all simulations
  tau.experiment.results <- purrr::map_dfr(
    1:n.sims,
    ~run.one.sim.tau(1, N = N, mu0 = mu0, tau = tau, Sigma = Sigma),
    .id = "simID"
  ) %>%
  mutate(simID = as.integer(simID))

  # add the true DGP values to the results df for later reference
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

############################
# Summarise and process output
############################

summarise.output.tau <- function(sim.output.tau)
{
  # true DGP values
  truth.results.tau <- sim.output.tau %>%
    filter(estimator == "truth")

  # simulation results
  sim.results.tau <- sim.output.tau %>%
    filter(estimator != "truth")

  expIDs <- unique(sim.results.tau$expID)

  # calculate squared error (se)
  se.results.tau <- NULL
  for (e in expIDs)
  {
    # filter to this experiment only
    exp.output.tau <- sim.results.tau %>%
      filter(expID == e)
    exp.output.truth <- truth.results.tau %>%
      filter(expID == e)

    # (estimated value - true value)^2
    exp.se.results <- map2_dfr(
      exp.output.tau[, 4:(K + 3)],
      exp.output.truth[, 4:(K + 3)],
      ~(.x - .y)^2
    )
    exp.se.results <- bind_cols(exp.output.tau[,1:3], exp.se.results)
    se.results.tau <- bind_rows(se.results.tau, exp.se.results)
  }

  # calculate mean squared error across simulations
  mse.results.tau <- se.results.tau %>%
    group_by(expID, estimator) %>%
    summarise(across(starts_with("Tau"), mean))

  # calculate compound mean squared error across arms
  compound.mse.tau <- mse.results.tau %>%
    mutate(compound.mse = rowSums(across(starts_with("Tau")))) %>%
    dplyr::select(expID, estimator, compound.mse)

  return(compound.mse.tau)
}

############################
# generate plot: figure 3
# change in compound MSE between naive and shrinkage estimator
############################

gen.fig3 <- function(compound.mse.tau)
{
  # wrangle data into plotting format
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

  # generate plot
  plot.tau <-
    ggplot(plot.data.tau, aes(x = percent.change,
                              y = expID,
                              colour = estimator)) +
    geom_point() +
    geom_vline(xintercept = 0) +
    xlab("Percent Change in Compound MSE") +
    ylab("Experiment") +
    theme_minimal() +
    # scale_y_continuous(breaks = seq(0, n.sims, 1)) +
    ggtitle("Estimation of Tau")

  return(plot.tau)
}

############################
# generate plot: figure 2
# comparison of naive and shrinkage estimators for each arm
############################

gen.fig2 <- function(sim.output.tau)
{
  # simulation results without the true values
  sim.results.tau <- sim.output.tau %>%
    filter(estimator != "truth")

  # calculate the mean mu across arms for each simulation
  # this is to allow calculate the "relative" effect
  # compared to the overall average within each experiment
  # (Fig 2 in Dimmery)
  sim.mean.tau <- sim.results.tau %>%
    mutate(sim.mean = rowMeans(pick(starts_with("Tau")))) %>%
    dplyr::select(expID, simID, estimator, sim.mean) %>%
    filter(estimator == "naive") %>%
    dplyr::select(-estimator)

  # wrangle simulation results into plotting format
  sim.results.long <- sim.results.tau %>%
    pivot_longer(cols = starts_with("Tau")) %>%
    pivot_wider(names_from = estimator,
                values_from = value)
  plot.data.shrink <- left_join(sim.results.long, sim.mean.tau,
                                by = c("expID", "simID"))

  # compare arm mean relative to the overall average
  # currently not being used!
  plot.data.shrink <- plot.data.shrink %>%
    mutate(rel.effect.naive = abs(naive - sim.mean),
           rel.effect.dimmery = abs(dimmery - sim.mean),
           rel.effect.rosenman = abs(rosenman - sim.mean))


  # generate plot
  # note: currently plot shows absolute effects,
  # not relative effects like in Fig 2
  plot.shrink.dimmery <-
    ggplot(plot.data.shrink,
           aes(x = naive,
               y = dimmery)) +
    geom_point(colour = "blue") +
    geom_abline(slope = 1, intercept = 0)

  plot.shrink.rosenman <-
    ggplot(plot.data.shrink,
           aes(x = naive,
               y = rosenman)) +
    geom_point(colour = "darkgreen") +
    geom_abline(slope = 1, intercept = 0)

  return(list(plot.shrink.dimmery, plot.shrink.rosenman))
}


############################
# calculate James-Stein estimator risk
############################

calc.js.risk <- function(sigma, mu)
{
  # component functions
  f <- function(t) {
    prod(1 + 2 * t * B)^(-1/2)
  }
  g <- function(t) {
    exp(1 / 2 * (sum(xi^2 / (1 + 2 * t * sigma)) - sum(xi^2)))
  }
  h <- function(t) {
    sum(sigma^3 / (1 + 2 * t * sigma) +
        sigma^3 * xi^2 / (1 + 2 * t * sigma)^2)
  }

  # integrand function
  integrand <- function(t) {
    (K + 2) * f(t) * g(t) * h(t) * t^(q - 1) - 2 * sum(sigma^2) * f(t) * g(t)
  }

  # compute preliminaries
  xi <- sigma^(-1/2) * mu
  K <- length(xi)

  # construct the matrices
  A <- diag(sigma^3)
  B <- diag(sigma)
  p <- 1
  q <- 2

  # return the integral
  invisible(capture.output(
    val <- 1/K*(sum(sigma) + (K - 2) /
          gamma(q)*(pracma::quadinf(integrand, xa = 0, xb = Inf)$Q))))

  return(val)
}

############################
# calculate James-Stein estimator risk
# wrapper function
############################


# wrapper function to provide the variances
jsRiskWrapper <- function(ns, tau, V, ctrlArm = TRUE) {

  # compute preliminaries
  if (ctrlArm) {
    K <- length(tau) - 1
    sigma <- (V/ns)[-1] + (V/ns)[1]
    mu <- (tau[-1] - tau[1])

  } else {
    K <- length(tau)
    sigma <- (V/ns)
    mu <- tau
  }

  jsRisk(sigma, mu)
}
################################################################################
# Code for calculating mu instead of tau
# arm means instead of treatment effects
# not currently in use
################################################################################


############################
# Run one simulation
# calculate mean of each treatment arm mu
############################

# run.one.sim.mu <- function(N, mu, Sigma)
# {
#   # generate simulated data
#   sim.data <- gen.data.static(N, mu, Sigma)
#
#   # for convenience
#   K <- nrow(Sigma) - 1
#   mu.names <- paste0("Mu", 0:K)
#
#   # calculate naive mu
#   mu.hat.naive   <- calc.naive.mu(Yobs = sim.data$Yobs, W = sim.data$W)
#   names(mu.hat.naive) <- mu.names
#
#   # calculate Dimmery mu
#   mu.hat.dimm.js <- calc.dimmery.mu.js(Yobs = sim.data$Yobs, W = sim.data$W)
#   names(mu.hat.dimm.js) <- mu.names
#
#   # collect results
#   mu.results <- bind_rows(mu.hat.naive,
#                           mu.hat.dimm.js) %>%
#     add_column(.before = "Mu0",
#                estimator = c("naive", "dimmery"))
#
#   return(mu.results)
# }

# ############################
# # Run one experiment
# # calculate mean of each treatment arm mu
# # within an experiment, tau is fixed
# ############################
#
# run.one.experiment.mu <- function(seed,
#                                   N,
#                                   tau.mean, tau.sd,
#                                   mu0, Sigma,
#                                   n.sims)
# {
#   # generate treatment effect and arm means
#   set.seed(seed)
#   tau <- rnorm(K, mean = tau.mean, sd = tau.sd)
#   mu <- c(mu0, mu0 + tau)
#
#   # run across all simulations
#   mu.experiment.results <- purrr::map_dfr(
#     1:n.sims,
#     ~run.one.sim.mu(N = N, mu = mu, Sigma = Sigma),
#     .id = "simID"
#   ) %>%
#     mutate(simID = as.integer(simID))
#
#   # add the true DGP values to the results df for later reference
#   mu.names <- paste0("Mu", 0:K)
#   truth <- tibble(simID = 0, estimator = "truth")
#   for (k in 0:K)
#   {
#     truth <- bind_cols(truth, !!(mu.names[k + 1]) := mu[k + 1])
#   }
#   mu.experiment.results <- mu.experiment.results %>%
#     add_row(truth, .before = 1)
#
#   return(mu.experiment.results)
# }
#
# # experiments that calculate mu
# sim.output.mu <-
#   purrr::map_dfr(
#     seeds,
#     ~run.one.experiment.mu(seed = .x, N = N,
#                            tau.mean = tau.mean, tau.sd = tau.sd,
#                            mu0 = mu0, Sigma = Sigma,
#                            n.sims = n.sims),
#     .id = "expID"
#   ) %>%
#   mutate(expID = as.integer(expID))

# #####
# # mu
# #####
#
# # true DGP values
# truth.results.mu <- sim.output.mu %>%
# filter(estimator == "truth")
#
# # simulation results
# sim.results.mu <- sim.output.mu %>%
#   filter(estimator != "truth")
#
# # calculate squared error (se)
# se.results.mu <- NULL
# for (e in 1:n.experiments)
# {
#   # filter to this experiment only
#   exp.output.mu <- sim.results.mu %>%
#     filter(expID == e)
#
#   # (estimated value - true value)^2
#   exp.se.results <- map2_dfr(exp.output.mu[, 4:(K + 4)],
#                              truth.results.mu[e, 4:(K + 4)],
#                              ~(.x - .y)^2)
#   exp.se.results <- bind_cols(exp.output.mu[,1:3], exp.se.results)
#   se.results.mu <- bind_rows(se.results.mu, exp.se.results)
# }
#
# # calculate mean squared error across simulations
# mse.results.mu <- se.results.mu %>%
#   group_by(expID, estimator) %>%
#   summarise(across(starts_with("Mu"), mean))
#
# # calculate compound mean squared error across arms
# compound.mse.mu <- mse.results.mu %>%
#   mutate(compound.mse = rowSums(across(starts_with("Mu")))) %>%
#   dplyr::select(expID, estimator, compound.mse)
#
#
# # wrangle data into plotting format
# plot.data.mu <- compound.mse.mu %>%
#   pivot_wider(names_from = estimator, values_from = compound.mse) %>%
#   mutate(dimm.percent.change = 100 * (dimmery - naive)/naive) %>%
#   arrange(expID) %>%
#   dplyr::select(expID, dimm.percent.change) %>%
#   pivot_longer(cols = c(dimm.percent.change),
#                names_to = "estimator",
#                values_to = "percent.change") %>%
#   mutate(estimator = recode(estimator, dimm.percent.change = "Dimmery"))
#
# # generate plot
# plot.mu <-
#   ggplot(plot.data.mu, aes(x = percent.change,
#                            y = expID,
#                            colour = estimator)) +
#   geom_point() +
#   geom_vline(xintercept = 0) +
#   xlab("Percent Change in Compound MSE") +
#   ylab("Experiment") +
#   theme_minimal() +
#   scale_y_continuous(breaks = seq(0, n.sims, 1)) +
#   ggtitle("Estimation of Mu")
# #####
# # Figure 2
# #####
# calculate the mean mu across arms for each simulation
# this is to allow calculate the "relative" effect
# compared to the overall average within each experiment
# (Fig 2 in Dimmery)
# sim.mean.mu <- sim.results.mu %>%
#   mutate(sim.mean = rowMeans(pick(starts_with("Mu")))) %>%
#   dplyr::select(expID, simID, estimator, sim.mean) %>%
#   filter(estimator == "naive") %>%
#   dplyr::select(-estimator)
#
# # wrangle simulation results into plotting format
# sim.results.long <- sim.results.mu %>%
#   pivot_longer(cols = starts_with("Mu")) %>%
#   pivot_wider(names_from = estimator,
#               values_from = value)
# plot.data.shrink <- left_join(sim.results.long, sim.mean.mu,
#                               by = c("expID", "simID"))
#
# # compare arm mean relative to the overall average
# plot.data.shrink <- plot.data.shrink %>%
#   mutate(rel.effect.naive = abs(naive - sim.mean),
#          rel.effect.dimmery = abs(dimmery - sim.mean))
#
#
# # generate plot
# # note: currently plot shows absolute effects,
# # not relative effects like in Fig 2
# plot.shrink <-
#   ggplot(plot.data.shrink,
#          aes(x = naive,
#              y = dimmery,
#              colour = expID)) +
#   geom_point() +
#   geom_abline(slope = 1, intercept = 0)
# plot.shrink
