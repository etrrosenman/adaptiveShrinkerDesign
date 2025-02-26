############################
# Generate simulated data
# Sequential risk minimization (rm) approach
############################

gen.data.rm <- function(N, mu0, tau, Sigma, b1, riskFunction = calc.js.risk)
{
  # debug
  # riskFunction = calc.js.risk

  # generate true potential outcomes
  K  <- nrow(Sigma) - 1
  mu <- c(mu0, mu0 + tau)
  Y <- mvrnorm(n = N, mu = mu, Sigma = Sigma)

  # store treatment assignment and Yobs
  W    <- NULL
  Yobs <- NULL

  # for fast computation of means and variances
  running.sums         <- rep(0, K + 1)
  running.square.sums  <- rep(0, K + 1)
  running.sample.sizes <- rep(0, K + 1)

  # save out running results
  tau.hat.dm <- data.frame(matrix(NA, nrow = N, ncol = K))
  sigma2.hat.dm  <- data.frame(matrix(NA, nrow = N, ncol = K))

  # NOTE: for loop to be replaced if too slow
  for (i in 1:N)
  {
    # print progress
    if (i %% 100 == 0)
    {
      system(sprintf('echo "Progress: %s out of %s"', i, N))
    }

    # calculate current estimates of mean and variance
    mu.hat <- running.sums / running.sample.sizes
    v.hat <- running.square.sums / running.sample.sizes - mu.hat^2

    # difference in means estimates and variances
    # first value of the vector mu.hat, v.hat is the control arm
    tau.hat.dm[i,] <- mu.hat[-1] - mu.hat[1]
    sigma2.hat.dm[i,] <- v.hat[-1] + v.hat[1]

    if (i <= b1)
    {
      W[i] <- i %% (K + 1)
    } else
    {
      # estimate the projected risk for each arm
      projected.risk.function <- function(k)
      {
        ss <- running.sample.sizes
        ss[k + 1] <- ss[k + 1] + 1
        return(calc.risk.wrapper(ss, mu.hat, v.hat, riskFunc = riskFunction))
      }
      risks <- purrr::map_dbl(0:K, ~projected.risk.function(.x))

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

  # evaluate simulation by calculating the true risk

  # calculate the true risk for difference in means
  tau.hat.dm.risks <- evaluate.risks(tau.hat.dm, tau)
  # take the sum of each row to get compound risk
  tau.hat.dm.compound.risk <- rowSums(tau.hat.dm.risks)

  # to be made faster later
  tau.hat.js <- data.frame(matrix(NA, nrow = N, ncol = K))
  for (i in 1:N)
  {
    tau.hat.dm.row <- tau.hat.dm[i, ]
    sigma2.hat.dm.row <- sigma2.hat.dm[i, ]
    tau.hat.js[i, ] <- est.tau.rosenman.js(tau.hat.dm.row, sigma2.hat.dm.row)
  }
  tau.hat.js.risks <- evaluate.risks(tau.hat.js, tau)
  # take the sum of each row to get compound risk
  tau.hat.js.compound.risk <- rowSums(tau.hat.js.risks)

  # save final data
  sim.data <- tibble(
    id = 1:N,
    W = W,
    Yobs = Yobs,
    dm.risk = tau.hat.dm.compound.risk,
    js.risk = tau.hat.js.compound.risk
  )

  return(sim.data)
}

############################
# evaluate a simulation by calculating the TRUE risk
# compared to the true DGP value tau
############################

# for any data frame of estimators
# and vector of true values
evaluate.risks <- function(tau.hat, tau)
{
  # subtract true value of tau from each row
  diff <- sweep(tau.hat, 2, tau)
  # square them all
  tau.hat.risks <- diff^2

  return(tau.hat.risks)
}

############################
# Estimate Bock estimator
############################

# if we already know tau hat, sigma2.tau.hat
est.tau.bock <- function(tau.hat.dm, sigma2.tau.hat)
{
  K <- length(tau.hat.dm)
  # Rosenman James-Stein estimator
  rawShrinkFactor <- (1 -  (K - 2) * sigma2.tau.hat / sum(tau.hat.dm^2))
  if (posPart) {
    shrinkFactor <- pmax(rawShrinkFactor, 0)
  } else {
    shrinkFactor <- rawShrinkFactor
  }
  tau.hat.js <- tau.hat.dm * shrinkFactor

  return(tau.hat.js)
}


############################
# Estimate Rosenman JS estimator
############################

# if we already know tau hat, sigma2.tau.hat
est.tau.rosenman.js <- function(tau.hat.dm, sigma2.hat.dm, pos.part = TRUE)
{
  K <- length(tau.hat.dm)

  # Rosenman James-Stein estimator
  raw.shrinkage.factor <- (1 -  (K - 2) * sigma2.hat.dm / sum(tau.hat.dm^2))
  if (pos.part) {
    shrinkage.factor <- pmax(raw.shrinkage.factor, 0)
  } else {
    shrinkage.factor <- raw.shrinkage.factor
  }
  tau.hat.js <- tau.hat.dm * shrinkage.factor

  return(tau.hat.js)
}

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

############################
# Estimate difference in means estimator
############################

# calculate tau using difference in means
est.tau.dm <- function(mu.hat)
{
  # difference in means for treatment effects
  tau.hat <- purrr::map_dbl(mu.hat[2:length(mu.hat)], ~.x - mu.hat[1])
  return(tau.hat)
}




