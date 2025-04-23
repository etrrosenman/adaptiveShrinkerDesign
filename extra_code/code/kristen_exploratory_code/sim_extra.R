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
# Estimate Dimmery JS estimator
############################

est.mu.dimmery.js <- function(Yobs, W)
{
  # Yobs = sim.data$Yobs; W = sim.data$W

  # naive difference in means estimator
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
    tau.hat.rosenman.js <- est.tau.rosenman.js.wrapper(
      Yobs = sim.data$Yobs, W = sim.data$W
    )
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
    n.sims
)
{
  # run across all simulations
  tau.experiment.results <- purrr::map_dfr(
    1:n.sims,
    ~gen.data.rm(1, N = N, mu0 = mu0, tau = tau, Sigma = Sigma, b1 = b1),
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
# Estimate Rosenman JS estimator
############################

# if given Yobs and W
est.tau.rosenman.js.wrapper <- function(Yobs, W, pos.part = TRUE)
{
  # naive difference in means estimator
  K <- length(table(W)) - 1
  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  tau.hat.dm <- est.tau.dm(mu.hat)

  # variance estimates
  v.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]))
  n.k <- purrr::map_dbl(0:K, ~sum(W == .x))
  sigma2.hat.dm <- v.hat[2:(K + 1)] / n.k[2:(K + 1)] +
    v.hat[1] / n.k[1]

  tau.hat.js <- est.tau.rosenman.js(tau.hat.dm, sigma2.hat.dm,
                                    pos.part = pos.part)

  return(tau.hat.js)
}



# remove the first few rows of "burn-in"
# where we don't have enough units to calculate anything
# tau.hat.dm <- tau.hat.dm[(2 * K + 2):N,]
# sigma.hat.dm <- sigma.hat.dm[(2 * K + 2):N,]

# calculate the L2 norm of tau
# sum of squares function
l2.fn <- function(x){ sum(x^2) }
tau.hat.dm.l2 <- tau.hat.dm %>%
  rowwise() %>%
  mutate(ss = l2.fn(c_across(everything())))

# calculate the tr(Sigma)
tr.Sigma <- sigma.hat.dm %>%
  rowwise() %>%
  mutate(s = sum(c_across(everything())))



test_that("Compare Sigma hat to vcov", {

  N <- 40
  K <- 3
  ss <- rep(10, K + 1)
  mu <- c(1, 3, 4, 5)
  Sigma <- diag(rep(2, K + 1))
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # generate treatment assignment
  ind <- NULL
  for (k in 0:K) { ind <- c(ind, rep(k, ss[k + 1])) }
  W <- sample(ind)

  # generate Yobs
  Yobs <- NULL
  for (i in 1:N) { Yobs[i] <- Y[i, W[i] + 1] }

  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  V.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]))

  # data frame
  Yobs.matrix <- matrix(
    c(Yobs[W == 0], Yobs[W == 1], Yobs[W == 2], Yobs[W == 3]),
    byrow = FALSE, nrow = 10, ncol = K + 1
  )





  vals <- calc.tau.Sigma(ss, mu.hat, V.hat)
  vals$Sigma.hat

  Yobs.est <- cov(vals$tau.hat)

})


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
