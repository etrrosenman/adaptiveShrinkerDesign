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
# design: completely randomized (static)
############################

gen.data.cr <- function(N, mu0, tau, Sigma, b1 = NULL)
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
# design: BANA--batch adaptive Neyman allocation
# Blackwell 2022
# NOTE: very inefficient!
############################

gen.data.bana <- function(N, mu0, tau, Sigma, b1)
{
  K <- nrow(Sigma) - 1
  mu <- c(mu0, mu0 + tau)

  # generate true potential outcomes
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # two batches for BANA
  N1 <- b1
  N2 <- N - b1

  #######
  # first batch: b1
  #######

  # we need the total number assigned to all treatment arms to add
  # up to the total number of units
  # to get the number per treatment arm:
  # take probability * total number per batch
  # and just round...see if it works
  n.each.arm <- round(N1 / (K + 1))
  # vector of number of units in each arm
  n.per.k.b1 <- rep(n.each.arm, K + 1)
  if (sum(n.per.k.b1) != N1)
  {
    # if simple rounding doesn't work, adjust the total count
    # using the last arm
    n.per.k.b1[K + 1] <- N1 - sum(n.per.k.b1[1:K])
  }

  # generate W treatment assignment with complete randomization
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, n.per.k.b1[k + 1])) }
  W.b1 <- sample(ind)

  # generate Yobs
  Yobs.b1 <- NULL
  for (i in 1:N1) { Yobs.b1[i] <- Y[i, W.b1[i] + 1] }

  #######
  # second batch: b2
  #######

  # calculate variances from first batch
  s2 <- purrr::map_dbl(0:K, ~var(Yobs.b1[W.b1 == .x]))
  # calculate treatment probabilities
  pi <- purrr::map_dbl(s2, ~sqrt(.x)/sum(sqrt(s2)))

  # we need the total number assigned to all treatment arms to add
  # up to the total number of units
  # to get the number per treatment arm:
  # take probability * total number per batch
  # and just round...see if it works
  n.per.k.b2 <- round(pi * N2)
  if (sum(n.per.k.b2) != N2)
  {
    # if simple rounding doesn't work, adjust the total count
    # using the last arm
    n.per.k.b2[K + 1] <- N2 - sum(n.per.k.b2[1:K])
  }

  # complete randomization
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, n.per.k.b2[k + 1])) }
  W.b2 <- sample(ind)

  # generate Yobs
  Yobs.b2 <- NULL
  for (i in 1:N2) { Yobs.b2[i] <- Y[i, W.b2[i] + 1] }

  # save final data
  sim.data <- tibble(
    W = c(W.b1, W.b2),
    Yobs = c(Yobs.b1, Yobs.b2),
    batch = c(rep(1, N1), rep(2, N2))
  )

  return(sim.data)
}


############################
# Generate simulated data
# Sequential risk minimization (rm) approach
############################

gen.data.rm <- function(N, mu0, tau, Sigma, b1)
{
  K <- nrow(Sigma) - 1
  mu <- c(mu0, mu0 + tau)

  # generate true potential outcomes
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # store treatment assignment and Yobs
  W <- NULL
  Yobs <- NULL

  # for fast computation of means and variances
  running.sums <- rep(0, K + 1)
  running.square.sums <- rep(0, K + 1)
  running.sample.sizes <- rep(0, K + 1)

  # NOTE: for loop to be replaced if too slow
  for (i in 1:N)
  {
    # print progress
    if (i %% 100 == 0)
    {
      system(sprintf('echo "%s"', i))
    }

    if (i <= b1)
    {
      W[i] <- i %% (K + 1)
    } else
    {
      mean.ests <- running.sums / running.sample.sizes
      var.ests <- running.square.sums / running.sample.sizes - mean.ests^2

      # # slow version
      # # estimate current mean for each arm
      # mean.ests <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
      # # estimate current variance for each arm
      # var.ests <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]) *
      #                                 (sum(W == .x) - 1) / sum(W == .x))
      # # sample sizes for each arm
      # sample.sizes2 <- purrr::map_dbl(0:K, ~sum(W == .x))

      # estimate risk for each arm
      riskFunction <- function(k)
      {
        ss <- running.sample.sizes
        ss[k + 1] <- ss[k + 1] + 1
        return(calc.js.wrisk.wrapper(ss, mean.ests, var.ests))
      }
      risks <- purrr::map_dbl(0:K, ~riskFunction(.x))

      # select the treatment assignment
      W[i] <- which.min(risks) - 1
    }

    # record observed outcome
    Yobs[i] <- Y[i, W[i] + 1]

    # update all the running data
    running.sums[W[i] + 1] <- running.sums[W[i] + 1] + Yobs[i]
    running.square.sums[W[i] + 1] <- running.square.sums[W[i] + 1] + Yobs[i]^2
    running.sample.sizes[W[i] + 1] <- running.sample.sizes[W[i] + 1] + 1
  }

  # save final data
  sim.data <- tibble(
    W = W,
    Yobs = Yobs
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
est.tau.bana <- function(Yobs, W, b1)
{
  N1 <- b1
  N2 <- N - b1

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
############################

# estimators = list of estimators to use
# naive is estimated by default in addition
# b1 = size of first batch

analyze.data.tau <- function(sim.data,
                             estimators = c("bana", "dimmery", "rosenman"))
{
  # estimate naive tau
  mu.hat.naive  <- est.mu.naive(Yobs = sim.data$Yobs,
                                W = sim.data$W)
  tau.hat.naive <- est.tau.dm(mu.hat.naive)

  # function to convert a vector of taus into a nice dataframe
  convert.vector <- function(tau.hat.vec, estimator.name)
  {
    tau.results <- data.frame(t(tau.hat.vec)) %>%
      mutate(estimator = estimator.name) %>%
      relocate(estimator, .before = 0)
    colnames(tau.results) <- c("estimator", paste0("Tau", 1:K))
    return(tau.results)
  }

  # prepare to collect results
  tau.results <- convert.vector(tau.hat.naive, "naive")

  if ("bana" %in% estimators)
  {
    # estimate BANA tau
    tau.hat.bana <- est.tau.bana(Yobs = sim.data$Yobs,
                                 W = sim.data$W,
                                 b1 = b1)
    tau.results <- bind_rows(tau.results,
                             convert.vector(tau.hat.bana, "bana"))
  }
  if ("dimmery" %in% estimators)
  {
    # estimate Dimmery tau
    mu.hat.dimm.js <- est.mu.dimmery.js(Yobs = sim.data$Yobs, W = sim.data$W)
    tau.hat.dimm.js <- est.tau.dm(mu.hat.dimm.js)
    tau.results <- bind_rows(tau.results,
                             convert.vector(tau.hat.dimm.js, "dimmery"))
  }
  if ("rosenman" %in% estimators)
  {
    # estimate Rosenman tau
    tau.hat.rosenman.js <- est.tau.rosenman.js(Yobs = sim.data$Yobs,
                                               W = sim.data$W)
    tau.results <- bind_rows(tau.results,
                             convert.vector(tau.hat.rosenman.js, "rosenman"))
  }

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
    tau, Sigma, mu0, b1 = NULL,
    n.sims,
    estimators
  )
{
  # run across all simulations
  tau.experiment.results <- purrr::map_dfr(
    1:n.sims,
    ~run.one.sim.tau(1, N = N, mu0 = mu0, tau = tau, Sigma = Sigma, b1 = b1,
                     estimators = estimators),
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

# exp.design = experimental design

summarise.output.tau <- function(sim.output.tau, exp.design)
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

  compound.mse.tau <- compound.mse.tau %>%
    mutate(design = exp.design)

  return(compound.mse.tau)
}

############################
# generate plot
# compound MSE
############################

gen.plot.compound.mse <- function(compound.mse.data)
{

  # generate plot
  plot.tau <-
    ggplot(compound.mse.data, aes(x = compound.mse,
                              y = expID,
                              colour = design,
                              shape = estimator)) +
    geom_point() +
    xlab("Compound MSE") +
    ylab("Experiment") +
    theme_minimal() +
    # scale_y_continuous(breaks = seq(0, n.sims, 1)) +
    ggtitle("Estimation of Tau")

  return(plot.tau)
}

############################
# generate plot
# percent change in compound MSE between naive and shrinkage estimator
# figure 3 in Dimmery et. al.
############################

gen.plot.change.compound.mse <- function(compound.mse.data)
{

  plot.data.tau <- compound.mse.data %>%
    pivot_wider(names_from = estimator, values_from = compound.mse) %>%
    ungroup() %>%
    mutate(across(!c(expID, design, naive),
                  ~ 100 * (.x - naive)/naive)) %>%
    arrange(expID) %>%
    dplyr::select(!naive) %>%
    pivot_longer(cols = !c(expID, design),
                 names_to = "estimator",
                 values_to = "percent.change")


  # generate plot
  plot.tau <-
    ggplot(plot.data.tau, aes(x = percent.change,
                              y = expID,
                              colour = design,
                              shape = estimator)) +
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
# plot
# comparison of naive and shrinkage estimators for each arm
# figure 2 in Dimmery et. al.
############################

gen.plot.shrinkage <- function(sim.output.tau)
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


