############################
# Generate simulated data
# Sequential risk minimization (rm) approach
############################

gen.data.rm <- function(N, mu0, tau, Sigma, b1, riskFunction = calc.js.risk)
{
  # debug
  # riskFunction = calc.js.risk
  # riskFunction = calc.bock.risk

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
  tau.hat.dm.list <- list()
  Sigma.hat.dm.list <- list()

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

    # estimate variance components
    V.hat <- running.square.sums / running.sample.sizes - mu.hat^2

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
        return(calc.risk.wrapper(ss, mu.hat, V.hat,
                                 riskFunction = riskFunction))
      }
      risks <- purrr::map_dbl(0:K, ~projected.risk.function(.x))

      # select the treatment assignment
      W[i] <- which.min(risks) - 1
    }

    # record observed outcome
    Yobs[i] <- Y[i, W[i] + 1]

    # save out the values in order to calculate risk later
    vals <- calc.tau.Sigma(running.sample.sizes, mu.hat, V.hat)
    tau.hat.dm.list[[i]] <- vals$tau.hat
    Sigma.hat.dm.list[[i]] <- vals$Sigma.hat

    # update all the running data
    running.sums[W[i] + 1] <- running.sums[W[i] + 1] + Yobs[i]
    running.square.sums[W[i] + 1] <- running.square.sums[W[i] + 1] + Yobs[i]^2
    running.sample.sizes[W[i] + 1] <- running.sample.sizes[W[i] + 1] + 1
  }

  # evaluate simulation by calculating the true risk

  # calculate the true risk for difference in means
  tau.hat.dm.risks <- evaluate.risks(tau.hat.dm.list, tau)
  # take the sum of each row to get compound risk
  tau.hat.dm.compound.risk <- rowSums(tau.hat.dm.risks)

  # same for JS estimator
  tau.hat.js.list <- map2(
    tau.hat.dm.list,
    Sigma.hat.dm.list,
    ~est.delta.b(tau.hat.dm = .x, Sigma.hat.dm = .y)
  )
  tau.hat.js.risks <- evaluate.risks(tau.hat.js.list, tau)
  tau.hat.js.compound.risk <- rowSums(tau.hat.js.risks)

  # save final data
  sim.data <- tibble(
    id = 1:N,
    W = W,
    Yobs = Yobs,
    risk.dm = tau.hat.dm.compound.risk,
    risk.js = tau.hat.js.compound.risk
  )

  return(sim.data)
}

############################
# evaluate a simulation by calculating the TRUE risk
# compared to the true DGP value tau
############################

# tau.hat.list: list of estimators
# tau: vector of true values
evaluate.risks <- function(tau.hat.list, tau)
{
  calc.risk <- function(tau.hat)
  {
    risks <- (tau.hat - tau)^2
    risks.df <- data.frame(matrix(risks, ncol = length(tau)))
    return(risks.df)
  }

  tau.hat.risks <- purrr::map(tau.hat.list, ~calc.risk(tau.hat = .x)) %>%
    list_rbind()

  return(tau.hat.risks)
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

############################
# Estimate Bock JS estimator
############################

# if we already know tau.hat, Sigma.hat for naive difference in means
est.delta.b <- function(tau.hat.dm, Sigma.hat.dm)
{
  # check we are in a reasonable setting
  # with a well-defined covariance matrix
  check1 <- sum(is.na(Sigma.hat.dm)) == 0
  check2 <- sum(is.nan(Sigma.hat.dm)) == 0
  check3 <- all(diag(Sigma.hat.dm) > 0)

  if (check1 & check2 & check3)
  {
    tr.Sigma <- sum(diag(Sigma.hat.dm))
    lambda.max <- max(eigen(Sigma.hat.dm)$values)
    p.tilde <- tr.Sigma/lambda.max
    effect.scaled <- c(t(tau.hat.dm) %*% solve(Sigma.hat.dm) %*% tau.hat.dm)

    shrinkage.factor <- 1 - ( (p.tilde - 2) / effect.scaled )
    delta.b <- shrinkage.factor * tau.hat.dm
  } else
  {
    delta.b <- rep(NA, length(tau.hat.dm))
  }

  return(delta.b)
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


############################
# Calculate tau and sigma
############################

calc.tau.Sigma <- function(ss, mu.hat, V.hat)
{
  # compute tau.hat
  tau.hat <- mu.hat[-1] - mu.hat[1]

  # compute Sigma
  V.ctrl <- V.hat[1] / ss[1]
  # diagonals
  diag <- diag(V.hat[-1] / ss[-1])
  # everything else
  V.ctrl.matrix <- matrix(V.ctrl, ncol = K, nrow = K)
  # construct Sigma matrix
  Sigma.hat <- V.ctrl.matrix + diag

  return(list(tau.hat = tau.hat, Sigma.hat = Sigma.hat))
}
